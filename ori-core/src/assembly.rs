//! Gibson and Golden Gate assembly: join linear fragments into a circular
//! plasmid and design the primers that produce them.
//!
//! Both methods assemble to the plain concatenation of the fragments, in the
//! order given; what differs is how the junctions are made.
//!
//! **Gibson.** Each junction is one homology arm. The downstream fragment's
//! forward primer carries a 5' tail copying the last `homology` bases of the
//! upstream fragment, so the two amplicons share that stretch and the
//! exonuclease-chewed ends anneal there. Only one primer per junction gets a
//! tail, so the overlap appears once in the product.
//!
//! **Golden Gate.** Each junction is a 4 nt overhang (3 nt for SapI), equal to
//! the first bases of the downstream fragment. A type IIS enzyme cuts outside
//! its own site, so a tail of `spacer + site + spacer bases` puts the cut
//! exactly at the fragment boundary and leaves no scar. The upstream
//! fragment's reverse primer encodes the complement of the same overhang, so
//! the two ends anneal and the bases appear once.
//!
//! Fragment coordinates are fragment-relative; the assembled plasmid's
//! features are the fragments' features shifted by each fragment's offset.

use crate::dna;
use crate::domesticate;
use crate::enzymes::{self, Enzyme, Overhang};
use crate::plasmid::{Feature, Plasmid, Strand, region_len};
use crate::primer::{self, TmConditions};

/// 5' bases before the recognition site: type IIS enzymes cut poorly at the
/// very end of a blunt fragment.
const SPACER: &[u8] = b"TT";
/// Below this, a Gibson overlap anneals too weakly to be reliable.
const MIN_OVERLAP_TM: f64 = 48.0;
/// Shortest fragment we will design primers for.
pub const MIN_FRAGMENT: usize = 30;
/// Allowed Gibson homology arm lengths.
pub const HOMOLOGY_RANGE: std::ops::RangeInclusive<usize> = 15..=60;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Method {
    Gibson { homology: usize },
    GoldenGate { enzyme: &'static Enzyme },
}

#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyError(pub String);

impl std::fmt::Display for AssemblyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for AssemblyError {}

/// One linear piece of DNA to be assembled, with its own annotations.
#[derive(Debug, Clone, PartialEq)]
pub struct Fragment {
    pub name: String,
    pub seq: Vec<u8>,
    /// Coordinates are relative to this fragment.
    pub features: Vec<Feature>,
}

impl Fragment {
    /// A fragment of raw sequence with no annotations.
    pub fn linear(name: &str, seq: &[u8]) -> Fragment {
        Fragment { name: name.to_string(), seq: dna::clean(seq), features: vec![] }
    }

    /// Cut `[start, end)` out of a plasmid, carrying the annotations that
    /// overlap it (clipped at the ends, as an edit would).
    pub fn from_region(p: &Plasmid, start: usize, end: usize, name: &str) -> Fragment {
        let seq = p.subseq(start, end);
        let (n, flen) = (p.len(), seq.len());
        let mut features = vec![];
        for f in &p.features {
            // Feature start as an offset into the fragment, then clipped.
            let rel = (f.start + n - start) % n.max(1);
            let len = region_len(n, p.circular, f.start, f.end);
            if let Some((s, e)) = clip(rel as i64, len, flen, n) {
                features.push(Feature { start: s, end: e, ..f.clone() });
            }
        }
        Fragment { name: name.to_string(), seq, features }
    }

    /// The whole of a circular plasmid, opened (linearised) at `at`.
    pub fn opened_at(p: &Plasmid, at: usize, name: &str) -> Fragment {
        Fragment::from_region(p, at, at, name)
    }

    /// Internal sites of `enzyme`, which Golden Gate would cut the assembly
    /// apart at. These are what [`Fragment::domesticated`] removes.
    pub fn internal_sites(&self, enzyme: &'static Enzyme) -> Vec<enzymes::CutSite> {
        enzymes::find_sites(&self.seq, false, enzyme)
    }

    /// The same fragment with `enzyme`'s internal sites mutated away, plus the
    /// plan that says what changed. Annotated proteins are preserved; the bases
    /// at each end are left alone, since they are the junction overhangs the
    /// rest of the design is built on.
    pub fn domesticated(&self, enzyme: &'static Enzyme) -> (Fragment, domesticate::Plan) {
        self.domesticated_with(enzyme, None)
    }

    /// [`Fragment::domesticated`], with a protein model's per-residue numbers on
    /// hand so a site nothing silent can fix comes back with ranked
    /// substitutions to offer (see [`domesticate::plan_with`]).
    ///
    /// The returned fragment is the same either way: an offered substitution
    /// changes a protein, so it is never applied here. Apply one with
    /// [`Fragment::with`].
    pub fn domesticated_with(
        &self,
        enzyme: &'static Enzyme,
        tol: Option<&dyn domesticate::Tolerance>,
    ) -> (Fragment, domesticate::Plan) {
        let n = self.seq.len();
        let k = overhang_len(enzyme).min(n);
        let frozen = [(0, k), (n - k, n)];
        let plan = domesticate::plan_with(&self.seq, false, &self.features, &[enzyme], &frozen, tol);
        (Fragment { seq: plan.seq.clone(), ..self.clone() }, plan)
    }

    /// This fragment with one substitution from a plan applied — the deliberate,
    /// one-at-a-time way a protein-changing rescue reaches the design.
    pub fn with(&self, plan: &domesticate::Plan, c: &domesticate::Change) -> Fragment {
        Fragment { seq: plan.with(c), ..self.clone() }
    }
}

/// Intersect a feature at offset `rel` of length `len` with `[0, flen)`,
/// trying both the direct placement and the one wrapped back by `n`.
fn clip(rel: i64, len: usize, flen: usize, n: usize) -> Option<(usize, usize)> {
    [rel, rel - n as i64]
        .into_iter()
        .map(|s| (s.max(0), (s + len as i64).min(flen as i64)))
        .filter(|(s, e)| e > s)
        .max_by_key(|(s, e)| e - s)
        .map(|(s, e)| (s as usize, e as usize))
}

/// A primer with a 5' tail that does not anneal to the template.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyPrimer {
    pub name: String,
    /// Homology arm (Gibson) or enzyme site (Golden Gate); empty if neither.
    pub tail: Vec<u8>,
    /// The part that anneals to the template.
    pub anneal: Vec<u8>,
    /// Tm of the annealing part only, which is what sets the PCR cycle.
    pub tm: f64,
    pub gc: f64,
}

impl AssemblyPrimer {
    pub fn seq(&self) -> Vec<u8> {
        [self.tail.clone(), self.anneal.clone()].concat()
    }

    pub fn len(&self) -> usize {
        self.tail.len() + self.anneal.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn new(name: String, tail: Vec<u8>, anneal: primer::Primer) -> AssemblyPrimer {
        let whole = [tail.clone(), anneal.seq.clone()].concat();
        AssemblyPrimer { name, tail, gc: dna::gc_fraction(&whole), anneal: anneal.seq, tm: anneal.tm }
    }
}

/// Where two fragments meet in the finished plasmid.
#[derive(Debug, Clone, PartialEq)]
pub struct Junction {
    pub upstream: String,
    pub downstream: String,
    /// Position in the assembled plasmid where `downstream` starts.
    pub at: usize,
    /// The Golden Gate overhang, or the Gibson homology arm.
    pub bases: Vec<u8>,
    /// Tm of a Gibson overlap (None for Golden Gate).
    pub tm: Option<f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Assembly {
    pub plasmid: Plasmid,
    pub primers: Vec<AssemblyPrimer>,
    pub junctions: Vec<Junction>,
    /// Things that would likely make the reaction fail or misassemble.
    pub warnings: Vec<String>,
}

/// Design the primers and build the assembled plasmid.
///
/// Fragments are joined in the order given and circularised, so the last
/// fragment's junction is with the first.
pub fn design(
    fragments: &[Fragment],
    method: Method,
    name: &str,
    target_tm: f64,
    cond: TmConditions,
) -> Result<Assembly, AssemblyError> {
    if fragments.is_empty() {
        return Err(AssemblyError("pick at least one fragment".into()));
    }
    for f in fragments {
        if f.seq.len() < MIN_FRAGMENT {
            return Err(AssemblyError(format!(
                "{} is {} bp; fragments need at least {MIN_FRAGMENT} bp to design primers",
                f.name,
                f.seq.len()
            )));
        }
        if let Some(&bad) = f.seq.iter().find(|&&b| !b"ACGT".contains(&b)) {
            return Err(AssemblyError(format!("{} contains {:?}, which can't be amplified", f.name, bad as char)));
        }
    }
    if let Method::Gibson { homology } = method
        && !HOMOLOGY_RANGE.contains(&homology)
    {
        return Err(AssemblyError(format!(
            "homology arms must be {}-{} bp",
            HOMOLOGY_RANGE.start(),
            HOMOLOGY_RANGE.end()
        )));
    }

    // The product is the fragments end to end; each junction's bases are
    // shared, never duplicated.
    let mut seq = Vec::new();
    let mut offsets = Vec::with_capacity(fragments.len());
    for f in fragments {
        offsets.push(seq.len());
        seq.extend_from_slice(&f.seq);
    }
    let total = seq.len();

    let mut features = Vec::new();
    for (f, &off) in fragments.iter().zip(&offsets) {
        features.push(Feature {
            kind: "misc_feature".into(),
            label: f.name.clone(),
            start: off,
            end: (off + f.seq.len()) % total,
            strand: Strand::None,
            qualifiers: vec![("label".into(), f.name.clone()), ("note".into(), "assembly fragment".into())],
        });
        for ft in &f.features {
            features.push(Feature { start: off + ft.start, end: (off + ft.end) % total, ..ft.clone() });
        }
    }

    let mut warnings = Vec::new();
    let next = |i: usize| (i + 1) % fragments.len();

    // Junction i joins fragment i to the next one.
    let junctions: Vec<Junction> = (0..fragments.len())
        .map(|i| {
            let (up, down) = (&fragments[i], &fragments[next(i)]);
            let (bases, tm) = match method {
                Method::Gibson { homology } => {
                    let arm = up.seq[up.seq.len() - homology..].to_vec();
                    let tm = primer::tm(&arm, cond);
                    (arm, tm)
                }
                Method::GoldenGate { enzyme } => (down.seq[..overhang_len(enzyme)].to_vec(), None),
            };
            Junction {
                upstream: up.name.clone(),
                downstream: down.name.clone(),
                at: offsets[next(i)],
                bases,
                tm,
            }
        })
        .collect();

    let mut primers = Vec::new();
    for (i, f) in fragments.iter().enumerate() {
        // Junction (i-1 -> i) feeds this fragment's forward primer; (i -> i+1)
        // its reverse primer.
        let before = &junctions[(i + fragments.len() - 1) % fragments.len()];
        let after = &junctions[i];
        let (f_tail, r_tail) = match method {
            Method::Gibson { .. } => (before.bases.clone(), vec![]),
            Method::GoldenGate { enzyme } => {
                (iis_tail(enzyme, &[]), iis_tail(enzyme, &dna::revcomp(&after.bases)))
            }
        };
        let fwd = grow(&f.seq, target_tm, cond, &f.name)?;
        let rev = grow(&dna::revcomp(&f.seq), target_tm, cond, &f.name)?;
        primers.push(AssemblyPrimer::new(format!("{}_F", f.name), f_tail, fwd));
        primers.push(AssemblyPrimer::new(format!("{}_R", f.name), r_tail, rev));
    }

    match method {
        Method::Gibson { homology } => {
            for j in &junctions {
                if j.tm.is_some_and(|t| t < MIN_OVERLAP_TM) {
                    warnings.push(format!(
                        "{} → {}: the {} bp overlap melts at {:.0} °C; use a longer arm (Gibson wants ≥ {:.0} °C)",
                        j.upstream,
                        j.downstream,
                        homology,
                        j.tm.unwrap_or_default(),
                        MIN_OVERLAP_TM
                    ));
                }
                // An arm that occurs twice can pair with the wrong fragment.
                if count_occurrences(&seq, &j.bases) > 1 {
                    warnings.push(format!(
                        "{} → {}: the overlap occurs more than once in the product, so fragments could join in the wrong order",
                        j.upstream, j.downstream
                    ));
                }
            }
            for f in fragments {
                if f.seq.len() < 2 * homology {
                    warnings.push(format!(
                        "{} is {} bp, barely longer than the two {homology} bp arms; short fragments assemble poorly",
                        f.name,
                        f.seq.len()
                    ));
                }
            }
        }
        Method::GoldenGate { enzyme } => {
            if !matches!(enzyme.overhang(), Overhang::FivePrime(_)) {
                warnings.push(format!("{} doesn't leave a 5' overhang; Golden Gate needs one", enzyme.name));
            }
            for j in &junctions {
                let oh = &j.bases;
                if dna::revcomp(oh) == *oh {
                    warnings.push(format!(
                        "{} → {}: overhang {} is its own reverse complement, so fragments can join backwards",
                        j.upstream,
                        j.downstream,
                        show(oh)
                    ));
                }
                if oh.iter().all(|&b| b == oh[0]) {
                    warnings.push(format!(
                        "{} → {}: overhang {} is a single repeated base, which ligates inefficiently",
                        j.upstream,
                        j.downstream,
                        show(oh)
                    ));
                }
            }
            // Two junctions with the same (or complementary) overhang can swap.
            for (a, b) in pairs(junctions.len()) {
                let (x, y) = (&junctions[a].bases, &junctions[b].bases);
                if x == y || dna::revcomp(x) == *y {
                    warnings.push(format!(
                        "junctions {} → {} and {} → {} share the overhang {}; fragments could assemble in the wrong order",
                        junctions[a].upstream,
                        junctions[a].downstream,
                        junctions[b].upstream,
                        junctions[b].downstream,
                        show(x)
                    ));
                }
            }
            // A site left inside a fragment gets cut again in the reaction.
            for f in fragments {
                let inside = enzymes::find_sites(&f.seq, false, enzyme).len();
                if inside > 0 {
                    warnings.push(format!(
                        "{} contains {inside} internal {} site{}; the assembly would be cut apart — domesticate the fragment to mutate them away",
                        f.name,
                        enzyme.name,
                        if inside == 1 { "" } else { "s" }
                    ));
                }
            }
        }
    }

    let plasmid = Plasmid {
        name: name.to_string(),
        description: match method {
            Method::Gibson { homology } => format!("Gibson assembly of {} fragments ({homology} bp arms)", fragments.len()),
            Method::GoldenGate { enzyme } => {
                format!("Golden Gate assembly of {} fragments ({})", fragments.len(), enzyme.name)
            }
        },
        seq,
        circular: true,
        features,
    };
    Ok(Assembly { plasmid, primers, junctions, warnings })
}

/// Overhang length left by a type IIS enzyme (4 for BsaI/BsmBI, 3 for SapI).
pub fn overhang_len(e: &Enzyme) -> usize {
    match e.overhang() {
        Overhang::FivePrime(k) | Overhang::ThreePrime(k) => k as usize,
        Overhang::Blunt => 0,
    }
}

/// Enzymes that cut outside their recognition site, so they can leave a
/// scarless junction: the ones Golden Gate is done with.
pub fn type_iis() -> Vec<&'static Enzyme> {
    enzymes::ENZYMES
        .iter()
        .filter(|e| {
            e.cut_top as usize > e.site.len() && matches!(e.overhang(), Overhang::FivePrime(k) if k >= 3)
        })
        .collect()
}

/// `spacer + site + filler` so the enzyme cuts exactly where the extra bases
/// end, followed by whatever the junction needs.
fn iis_tail(e: &Enzyme, extra: &[u8]) -> Vec<u8> {
    let filler = (e.cut_top as usize).saturating_sub(e.site.len());
    [SPACER, e.site.as_bytes(), &b"A".repeat(filler), extra].concat()
}

fn grow(template: &[u8], target_tm: f64, cond: TmConditions, name: &str) -> Result<primer::Primer, AssemblyError> {
    primer::grow_primer(template, target_tm, cond)
        .ok_or_else(|| AssemblyError(format!("couldn't design a primer for {name}")))
}

fn count_occurrences(hay: &[u8], needle: &[u8]) -> usize {
    if needle.is_empty() || needle.len() > hay.len() {
        return 0;
    }
    // Circular product: search the sequence doubled, minus the repeat at the end.
    let doubled = [hay, &hay[..needle.len() - 1]].concat();
    doubled.windows(needle.len()).filter(|w| *w == needle).count()
}

fn pairs(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..n).flat_map(move |a| (a + 1..n).map(move |b| (a, b)))
}

fn show(seq: &[u8]) -> String {
    String::from_utf8_lossy(seq).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cond() -> TmConditions {
        TmConditions::default()
    }

    /// Deterministic pseudo-random DNA, so fragments have no accidental repeats.
    fn dna_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    fn frags() -> Vec<Fragment> {
        vec![
            Fragment::linear("vector", &dna_seq(400, 1)),
            Fragment::linear("gfp", &dna_seq(300, 2)),
            Fragment::linear("term", &dna_seq(200, 3)),
        ]
    }

    fn gibson() -> Method {
        Method::Gibson { homology: 25 }
    }

    fn golden() -> Method {
        Method::GoldenGate { enzyme: Enzyme::by_name("BsaI").unwrap() }
    }

    #[test]
    fn product_is_the_fragments_end_to_end() {
        let f = frags();
        for m in [gibson(), golden()] {
            let a = design(&f, m, "p", 60.0, cond()).unwrap();
            assert_eq!(a.plasmid.seq, [f[0].seq.clone(), f[1].seq.clone(), f[2].seq.clone()].concat());
            assert_eq!(a.plasmid.len(), 900);
            assert!(a.plasmid.circular);
            assert_eq!(a.junctions.len(), 3);
            assert_eq!(a.primers.len(), 6);
        }
    }

    #[test]
    fn gibson_tails_copy_the_upstream_end() {
        let f = frags();
        let a = design(&f, gibson(), "p", 60.0, cond()).unwrap();
        // gfp's forward primer starts with the last 25 bases of vector.
        let gfp_f = a.primers.iter().find(|p| p.name == "gfp_F").unwrap();
        assert_eq!(gfp_f.tail, f[0].seq[375..].to_vec());
        assert!(gfp_f.anneal.starts_with(&f[1].seq[..15]));
        // Reverse primers carry no tail, so each junction has exactly one overlap.
        assert!(a.primers.iter().filter(|p| p.name.ends_with("_R")).all(|p| p.tail.is_empty()));
        // The first fragment's tail comes from the last one: the circle closes.
        let vec_f = a.primers.iter().find(|p| p.name == "vector_F").unwrap();
        assert_eq!(vec_f.tail, f[2].seq[175..].to_vec());
        assert!(a.warnings.is_empty(), "{:?}", a.warnings);
    }

    #[test]
    fn gibson_primers_amplify_their_fragment() {
        let f = frags();
        let a = design(&f, gibson(), "p", 60.0, cond()).unwrap();
        for (i, frag) in f.iter().enumerate() {
            let fwd = &a.primers[i * 2];
            let rev = &a.primers[i * 2 + 1];
            assert!(frag.seq.starts_with(&fwd.anneal));
            assert!(frag.seq.ends_with(&dna::revcomp(&rev.anneal)));
            assert!((fwd.tm - 60.0).abs() < 5.0 && (rev.tm - 60.0).abs() < 5.0, "{fwd:?} {rev:?}");
        }
    }

    #[test]
    fn golden_gate_tail_puts_the_cut_at_the_fragment_edge() {
        let f = frags();
        let bsai = Enzyme::by_name("BsaI").unwrap();
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        let gfp_f = a.primers.iter().find(|p| p.name == "gfp_F").unwrap();
        let whole = gfp_f.seq();
        // Cutting the primer leaves exactly the annealing part.
        let site = enzymes::find_sites(&whole, false, bsai);
        assert_eq!(site.len(), 1);
        assert_eq!(site[0].cut, gfp_f.tail.len());
        assert_eq!(&whole[site[0].cut..], &gfp_f.anneal[..]);

        // The reverse primer encodes the complement of the next junction's overhang.
        let gfp_r = a.primers.iter().find(|p| p.name == "gfp_R").unwrap();
        let j = a.junctions.iter().find(|j| j.upstream == "gfp").unwrap();
        assert_eq!(j.bases, f[2].seq[..4].to_vec());
        let cut = enzymes::find_sites(&gfp_r.seq(), false, bsai)[0].cut;
        assert_eq!(&gfp_r.seq()[cut..cut + 4], &dna::revcomp(&j.bases)[..]);
    }

    #[test]
    fn golden_gate_overhangs_sit_at_the_junctions() {
        let f = frags();
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        for j in &a.junctions {
            assert_eq!(a.plasmid.seq[j.at..j.at + 4], j.bases[..]);
        }
        assert_eq!(a.junctions.iter().map(|j| j.at).collect::<Vec<_>>(), vec![400, 700, 0]);
    }

    #[test]
    fn warns_about_duplicate_and_palindromic_overhangs() {
        // Two fragments starting with the same 4 bases share an overhang.
        let mut f = frags();
        let start = f[0].seq[..4].to_vec();
        f[1].seq.splice(0..4, start);
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(a.warnings.iter().any(|w| w.contains("share the overhang")), "{:?}", a.warnings);

        // GATC is its own reverse complement.
        let mut f = frags();
        f[1].seq.splice(0..4, *b"GATC");
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(a.warnings.iter().any(|w| w.contains("own reverse complement")), "{:?}", a.warnings);
    }

    #[test]
    fn warns_about_internal_enzyme_sites() {
        let mut f = frags();
        f[1].seq.splice(100..106, *b"GGTCTC");
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(a.warnings.iter().any(|w| w.contains("internal BsaI site")), "{:?}", a.warnings);
    }

    #[test]
    fn domesticating_a_fragment_clears_the_warning() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        let mut f = frags();
        f[1].seq.splice(100..106, *b"GGTCTC");
        assert_eq!(f[1].internal_sites(bsai).len(), 1);

        let (clean, plan) = f[1].domesticated(bsai);
        assert!(plan.is_clean() && plan.changes.len() == 1, "{plan:?}");
        assert!(clean.internal_sites(bsai).is_empty());
        // Same length and name, so the design around it is untouched...
        assert_eq!((clean.seq.len(), clean.name.as_str()), (f[1].seq.len(), "gfp"));
        // ...including the overhangs at both ends, which the junctions depend on.
        assert_eq!(&clean.seq[..4], &f[1].seq[..4]);
        assert_eq!(&clean.seq[clean.seq.len() - 4..], &f[1].seq[f[1].seq.len() - 4..]);

        f[1] = clean;
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(!a.warnings.iter().any(|w| w.contains("internal BsaI site")), "{:?}", a.warnings);
        assert_eq!(a.junctions.iter().map(|j| j.at).collect::<Vec<_>>(), vec![400, 700, 0]);
    }

    #[test]
    fn domestication_keeps_a_fragment_s_proteins() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let vector = Fragment::opened_at(&p, 100, "pBR322");
        assert!(!vector.internal_sites(bsmbi).is_empty());

        let (clean, plan) = vector.domesticated(bsmbi);
        assert!(clean.internal_sites(bsmbi).is_empty(), "{plan:?}");
        // Every whole CDS the fragment carries still codes for the same protein.
        for ft in clean.features.iter().filter(|f| f.kind == "CDS" && (f.end - f.start) % 3 == 0) {
            let read = |s: &[u8]| {
                let region = &s[ft.start..ft.end];
                dna::translate(&if ft.strand == Strand::Reverse { dna::revcomp(region) } else { region.to_vec() })
            };
            assert_eq!(read(&vector.seq), read(&clean.seq), "{} changed", ft.label);
        }
    }

    #[test]
    fn warns_about_weak_and_repeated_gibson_arms() {
        let mut f = frags();
        // An AT-only tail melts far below the Gibson working range.
        let n = f[0].seq.len();
        f[0].seq.splice(n - 20..n, b"ATATATATATATATATATAT".iter().copied());
        let a = design(&f, Method::Gibson { homology: 20 }, "p", 60.0, cond()).unwrap();
        assert!(a.warnings.iter().any(|w| w.contains("melts at")), "{:?}", a.warnings);

        // The same arm at the end of two fragments is ambiguous.
        let mut f = frags();
        let arm = f[0].seq[375..].to_vec();
        let n = f[1].seq.len();
        f[1].seq.splice(n - 25..n, arm);
        let a = design(&f, gibson(), "p", 60.0, cond()).unwrap();
        assert!(a.warnings.iter().any(|w| w.contains("occurs more than once")), "{:?}", a.warnings);
    }

    #[test]
    fn features_move_with_their_fragment() {
        let mut f = frags();
        f[1].features.push(Feature {
            kind: "CDS".into(),
            label: "gfp".into(),
            start: 10,
            end: 280,
            strand: Strand::Forward,
            qualifiers: vec![],
        });
        let a = design(&f, gibson(), "p", 60.0, cond()).unwrap();
        let cds = a.plasmid.features.iter().find(|x| x.kind == "CDS").unwrap();
        assert_eq!((cds.start, cds.end), (410, 680));
        assert_eq!(a.plasmid.subseq(cds.start, cds.end), f[1].seq[10..280].to_vec());
        // Each fragment is annotated so the layout is visible on the map.
        let names: Vec<&str> = a.plasmid.features.iter().filter(|x| x.kind == "misc_feature").map(|x| x.label.as_str()).collect();
        assert_eq!(names, vec!["vector", "gfp", "term"]);
    }

    #[test]
    fn region_fragments_carry_clipped_features() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        // tet is 85..1276; take a window overlapping its start.
        let f = Fragment::from_region(&p, 1000, 2000, "piece");
        assert_eq!(f.seq, p.subseq(1000, 2000));
        let tet = f.features.iter().find(|x| x.label == "tet").unwrap();
        assert_eq!((tet.start, tet.end), (0, 276));

        // Opening a circular plasmid rotates it without losing bases.
        let whole = Fragment::opened_at(&p, 500, "vec");
        assert_eq!(whole.seq.len(), p.len());
        assert_eq!(&whole.seq[..10], &p.seq[500..510]);
    }

    #[test]
    fn assembling_a_plasmid_round_trips_through_a_cut_site() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        let ecori = Enzyme::by_name("EcoRI").unwrap();
        let cut = enzymes::find_sites(&p.seq, true, ecori)[0].cut;
        let vector = Fragment::opened_at(&p, cut, "pBR322");
        let insert = Fragment::linear("insert", &dna_seq(500, 7));
        let a = design(&[vector, insert], gibson(), "pBR322-insert", 60.0, cond()).unwrap();
        assert_eq!(a.plasmid.len(), p.len() + 500);
        // The vector's own sequence survives intact, just rotated.
        assert_eq!(&a.plasmid.seq[..p.len()], &p.subseq(cut, cut)[..]);
        assert!(a.plasmid.features.iter().any(|f| f.label == "bla"));
        assert!(a.warnings.is_empty(), "{:?}", a.warnings);
    }

    #[test]
    fn rejects_bad_input() {
        assert!(design(&[], gibson(), "p", 60.0, cond()).is_err());
        let short = vec![Fragment::linear("tiny", b"ACGTACGTAC")];
        assert!(design(&short, gibson(), "p", 60.0, cond()).is_err());
        let ambiguous = vec![Fragment::linear("n", &dna_seq(100, 4).iter().map(|_| b'N').collect::<Vec<_>>())];
        assert!(design(&ambiguous, gibson(), "p", 60.0, cond()).is_err());
        assert!(design(&frags(), Method::Gibson { homology: 5 }, "p", 60.0, cond()).is_err());
    }

    #[test]
    fn type_iis_catalogue() {
        let names: Vec<&str> = type_iis().iter().map(|e| e.name).collect();
        for want in ["BsaI", "BsmBI", "BbsI", "SapI"] {
            assert!(names.contains(&want), "{want} missing from {names:?}");
        }
        // Ordinary palindromic cutters leave a scar, so they're excluded.
        assert!(!names.contains(&"EcoRI"));
        assert_eq!(overhang_len(Enzyme::by_name("BsaI").unwrap()), 4);
        assert_eq!(overhang_len(Enzyme::by_name("SapI").unwrap()), 3);
    }
}
