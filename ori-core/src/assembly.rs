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
/// How far a Golden Gate junction may be moved when looking for a better
/// overhang. Past about ten bases the junction isn't where the user put it any
/// more, and they would rather be told to re-cut the fragment.
pub const MAX_SHIFT: i64 = 10;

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
        self.domesticated_with(enzyme, domesticate::Advice::default())
    }

    /// [`Fragment::domesticated`], told which host's codon preferences to rank
    /// synonyms by and, where there is one, a protein model's per-residue
    /// numbers so a site nothing silent can fix comes back with ranked
    /// substitutions to offer (see [`domesticate::plan_with`]).
    ///
    /// The returned fragment is the same either way: an offered substitution
    /// changes a protein, so it is never applied here. Apply one with
    /// [`Fragment::with`].
    pub fn domesticated_with(
        &self,
        enzyme: &'static Enzyme,
        advice: domesticate::Advice,
    ) -> (Fragment, domesticate::Plan) {
        let n = self.seq.len();
        let k = overhang_len(enzyme).min(n);
        let frozen = [(0, k), (n - k, n)];
        let plan =
            domesticate::plan_with(&self.seq, false, &self.features, &[enzyme], &frozen, advice);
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
///
/// Shared with [`crate::ligate`], which carries annotations onto the pieces a
/// digest gives: a feature clipped into a fragment is the same arithmetic
/// whichever module asked, and two copies of it would be two chances to get
/// the wrapped placement wrong.
pub(crate) fn clip(rel: i64, len: usize, flen: usize, n: usize) -> Option<(usize, usize)> {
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
            // One line per junction rather than one per clashing pair: each
            // names a junction that can be moved, which is what the reader
            // can actually act on.
            warnings.extend((0..junctions.len()).filter_map(|i| overhang_clash(&junctions, i)));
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

/// Whether junction `i`'s overhang is a problem, and in what way.
///
/// [`design`] builds the Golden Gate warnings from this, and the UI asks it
/// which junctions to offer a move for, so the two can't drift apart. It reads
/// only the overhangs, which is what makes [`suggest_shifts`] cheap: moving one
/// junction changes that junction's overhang and no other.
pub fn overhang_clash(junctions: &[Junction], i: usize) -> Option<String> {
    let j = junctions.get(i)?;
    let oh = &j.bases;
    let (a, b) = (&j.upstream, &j.downstream);
    if oh.is_empty() {
        return None;
    }
    if dna::revcomp(oh) == *oh {
        return Some(format!(
            "{a} → {b}: overhang {} is its own reverse complement, so fragments can join backwards",
            show(oh)
        ));
    }
    if oh.iter().all(|&x| x == oh[0]) {
        return Some(format!("{a} → {b}: overhang {} is a single repeated base, which ligates inefficiently", show(oh)));
    }
    for (k, other) in junctions.iter().enumerate() {
        if k == i {
            continue;
        }
        let (x, y) = (&other.upstream, &other.downstream);
        match closeness(oh, &other.bases) {
            0 => {
                return Some(format!(
                    "{a} → {b}: overhang {} is also {x} → {y}'s, so fragments could assemble in the wrong order",
                    show(oh)
                ));
            }
            1 => {
                return Some(format!(
                    "{a} → {b}: overhang {} differs from {x} → {y}'s {} in one base only, which is where misligation happens",
                    show(oh),
                    show(&other.bases)
                ));
            }
            _ => {}
        }
    }
    None
}

/// How many bases separate two overhangs, counting an overhang and the reverse
/// complement of the other as the same thing: a sticky end anneals either way
/// round, so a 4 nt set has to be distinct in both orientations.
fn closeness(a: &[u8], b: &[u8]) -> usize {
    let hamming = |x: &[u8]| {
        if x.len() == a.len() { a.iter().zip(x).filter(|(p, q)| p != q).count() } else { usize::MAX }
    };
    hamming(b).min(hamming(&dna::revcomp(b)))
}

/// One way to move a junction so its overhang stops clashing.
#[derive(Debug, Clone, PartialEq)]
pub struct Shift {
    pub junction: usize,
    /// Bases the boundary moves. Positive moves it downstream, lengthening the
    /// upstream fragment and shortening the downstream one.
    pub delta: i64,
    /// The overhang the junction would have instead.
    pub bases: Vec<u8>,
}

/// Ways to move junction `i` so its overhang is clash-free, nearest first.
///
/// The product is the fragments concatenated, so moving a boundary doesn't
/// change the assembled sequence at all — only which fragment each base is
/// amplified on, and so which bases become the sticky end. That is why this can
/// be offered as a one-click fix rather than a redesign: nothing about the
/// finished plasmid is up for negotiation, only where the seam falls.
///
/// A candidate has to be clean on its own terms (not palindromic, not one base
/// repeated) and at least two bases away from every other overhang in the set,
/// in both orientations. It also must not pull a recognition site that used to
/// straddle the boundary into one of the fragments, which would trade a
/// misligation for a cut-up product.
///
/// Empty for a single fragment: there is no neighbour to trade bases with, and
/// the only way to change that overhang is to open the vector elsewhere.
pub fn suggest_shifts(fragments: &[Fragment], enzyme: &'static Enzyme, i: usize) -> Vec<Shift> {
    let n = fragments.len();
    let k = overhang_len(enzyme);
    if n < 2 || i >= n || k == 0 {
        return vec![];
    }
    // Every other junction's overhang, which the candidate has to stay clear
    // of. Junction j's overhang is the start of fragment j+1, and moving
    // junction i leaves every other fragment's start where it was.
    let others: Vec<Vec<u8>> = (0..n)
        .filter(|&j| j != i)
        .map(|j| fragments[(j + 1) % n].seq[..k.min(fragments[(j + 1) % n].seq.len())].to_vec())
        .collect();
    let before = |f: &Fragment| enzymes::find_sites(&f.seq, false, enzyme).len();
    let was = before(&fragments[i]) + before(&fragments[(i + 1) % n]);

    let mut out: Vec<Shift> = (-MAX_SHIFT..=MAX_SHIFT)
        .filter(|&d| d != 0)
        .filter_map(|delta| {
            let moved = shifted(fragments, i, delta).ok()?;
            let bases = moved[(i + 1) % n].seq.get(..k)?.to_vec();
            if dna::revcomp(&bases) == bases || bases.iter().all(|&x| x == bases[0]) {
                return None;
            }
            if others.iter().any(|o| closeness(&bases, o) < 2) {
                return None;
            }
            if before(&moved[i]) + before(&moved[(i + 1) % n]) > was {
                return None;
            }
            Some(Shift { junction: i, delta, bases })
        })
        .collect();
    // Nearest first: the user put the junction where it is on purpose, so the
    // least disturbance wins. Only then prefer a sticky end with both a weak
    // and a strong base in it.
    out.sort_by_key(|s| (s.delta.abs(), gc_penalty(&s.bases), s.delta));
    out
}

/// All-A/T overhangs anneal weakly and all-G/C ones are the ones that form
/// hairpins; a mix is the band commercial kits are designed around. A tiebreak,
/// not a rule — a clash-free overhang beats a well-balanced one.
fn gc_penalty(oh: &[u8]) -> usize {
    let gc = oh.iter().filter(|&&b| b == b'G' || b == b'C').count();
    usize::from(gc == 0 || gc == oh.len())
}

/// A set of junction moves that leaves *every* overhang clean at once.
#[derive(Debug, Clone, PartialEq)]
pub struct CleanSet {
    /// The moves to make, in junction order. Empty when the set was already
    /// clean and there is nothing to do.
    pub shifts: Vec<Shift>,
    /// The fragments with every move applied.
    pub fragments: Vec<Fragment>,
}

impl CleanSet {
    pub fn is_empty(&self) -> bool {
        self.shifts.is_empty()
    }

    /// Total distance the boundaries move, which is what the user is being
    /// asked to accept.
    pub fn total_shift(&self) -> i64 {
        self.shifts.iter().map(|s| s.delta.abs()).sum()
    }
}

/// Give up rather than grind: the search is tiny for a sane assembly, and a
/// pathological one isn't worth a frozen tab.
const MAX_SEARCH_NODES: u32 = 200_000;

/// Move as few junctions as possible, as little as possible, so that no
/// overhang clashes with any other.
///
/// [`suggest_shifts`] fixes one junction against the others as they stand,
/// which is the right offer when a single overhang is the problem. When
/// several clash at once it can be a dead end: each junction's best move is
/// blocked by an overhang that is itself about to move. This searches for the
/// whole arrangement instead.
///
/// It is a small constraint problem rather than a greedy walk, and cheap for
/// the reason the module header gives: junction *i*'s overhang is the start of
/// fragment *i+1*, so moving junction *i* changes that overhang and no other.
/// The choices are therefore independent, and only the fragment-length floor
/// couples neighbours — which is why the answer is *built and checked* at the
/// end rather than trusted.
///
/// Fewest junctions moved comes first (the arrangement is the user's, and each
/// move is a different primer to order), then least total displacement. None
/// when no combination within [`MAX_SHIFT`] works, which is a real answer: the
/// fragments need redesigning, not nudging.
pub fn clean_set(fragments: &[Fragment], enzyme: &'static Enzyme) -> Option<CleanSet> {
    let n = fragments.len();
    let k = overhang_len(enzyme);
    if n < 2 || k == 0 {
        return None;
    }

    // What each junction could become, including staying put. Only the checks
    // a single overhang can fail on its own are applied here; keeping the set
    // apart is what the search is for.
    let options: Vec<Vec<(i64, Vec<u8>)>> =
        (0..n).map(|i| junction_options(fragments, enzyme, i, k)).collect();
    if options.iter().any(|o| o.is_empty()) {
        return None;
    }

    // Fewest moves first: ask for a solution that leaves at least `n - budget`
    // junctions alone, and stop at the first budget that can deliver one.
    for budget in 0..=n {
        let mut chosen: Vec<(i64, Vec<u8>)> = Vec::with_capacity(n);
        let mut nodes = 0u32;
        if search(&options, budget, &mut chosen, &mut nodes)
            && let Some(set) = build(fragments, enzyme, &chosen)
        {
            return Some(set);
        }
    }
    None
}

/// Every delta junction `i` could take, with the overhang it would produce.
/// Ordered nearest-first, with staying put first of all.
fn junction_options(
    fragments: &[Fragment],
    enzyme: &'static Enzyme,
    i: usize,
    k: usize,
) -> Vec<(i64, Vec<u8>)> {
    let n = fragments.len();
    let before = |f: &Fragment| enzymes::find_sites(&f.seq, false, enzyme).len();
    let was = before(&fragments[i]) + before(&fragments[(i + 1) % n]);
    let mut out: Vec<(i64, Vec<u8>)> = (-MAX_SHIFT..=MAX_SHIFT)
        .filter_map(|delta| {
            let moved = if delta == 0 { fragments.to_vec() } else { shifted(fragments, i, delta).ok()? };
            let bases = moved[(i + 1) % n].seq.get(..k)?.to_vec();
            // The faults an overhang has all by itself.
            if dna::revcomp(&bases) == bases || bases.iter().all(|&x| x == bases[0]) {
                return None;
            }
            // And the one that would trade a misligation for a cut-up product.
            if delta != 0 && before(&moved[i]) + before(&moved[(i + 1) % n]) > was {
                return None;
            }
            Some((delta, bases))
        })
        .collect();
    out.sort_by_key(|(d, b)| (d.abs(), gc_penalty(b), *d));
    out
}

/// Depth-first over the junctions, keeping the chosen overhangs two bases
/// apart, moving at most `budget` of them.
fn search(
    options: &[Vec<(i64, Vec<u8>)>],
    budget: usize,
    chosen: &mut Vec<(i64, Vec<u8>)>,
    nodes: &mut u32,
) -> bool {
    let i = chosen.len();
    if i == options.len() {
        return true;
    }
    for (delta, bases) in &options[i] {
        *nodes += 1;
        if *nodes > MAX_SEARCH_NODES {
            return false;
        }
        if *delta != 0 && budget == 0 {
            continue;
        }
        if chosen.iter().any(|(_, b)| closeness(bases, b) < 2) {
            continue;
        }
        chosen.push((*delta, bases.clone()));
        let left = if *delta == 0 { budget } else { budget - 1 };
        if search(options, left, chosen, nodes) {
            return true;
        }
        chosen.pop();
    }
    false
}

/// Apply the chosen moves and check the result really is clean.
///
/// The moves are applied in junction order, which works because moving a
/// junction shifts its own boundary by `delta` whatever happened upstream: the
/// fragment it lengthens or shortens has already absorbed the earlier move.
/// What this cannot assume is that the combination is *legal* — two junctions
/// moving towards each other can squeeze the fragment between them under the
/// length floor — so the set is built and then put through [`design`] and
/// [`overhang_clash`], the same path the panel's warnings come from.
fn build(
    fragments: &[Fragment],
    enzyme: &'static Enzyme,
    chosen: &[(i64, Vec<u8>)],
) -> Option<CleanSet> {
    let mut moved = fragments.to_vec();
    let mut shifts = Vec::new();
    for (i, (delta, bases)) in chosen.iter().enumerate() {
        if *delta == 0 {
            continue;
        }
        moved = shifted(&moved, i, *delta).ok()?;
        shifts.push(Shift { junction: i, delta: *delta, bases: bases.clone() });
    }
    let a = design(&moved, Method::GoldenGate { enzyme }, "check", 60.0, TmConditions::default()).ok()?;
    if (0..a.junctions.len()).any(|i| overhang_clash(&a.junctions, i).is_some()) {
        return None;
    }
    Some(CleanSet { shifts, fragments: moved })
}

/// The fragments with junction `junction` moved by `delta` bases.
///
/// The bases change hands between the two fragments either side; the product is
/// unchanged. Annotations come along and are clipped where they now cross the
/// boundary, the same way cutting the region there would have clipped them.
///
/// Moving the *last* junction trades bases across the product's origin, so the
/// assembled sequence comes out rotated by `delta`. It is the same circular
/// molecule, numbered from a different base.
pub fn shifted(fragments: &[Fragment], junction: usize, delta: i64) -> Result<Vec<Fragment>, AssemblyError> {
    let n = fragments.len();
    if n < 2 {
        return Err(AssemblyError(
            "a single fragment has no neighbour to trade bases with; open the vector somewhere else instead".into(),
        ));
    }
    if junction >= n {
        return Err(AssemblyError(format!("there is no junction {}", junction + 1)));
    }
    if delta == 0 {
        return Ok(fragments.to_vec());
    }
    let (i, j) = (junction, (junction + 1) % n);
    let (up, down) = (&fragments[i], &fragments[j]);
    let total = (up.seq.len() + down.seq.len()) as i64;
    let cut = up.seq.len() as i64 + delta;
    if cut < MIN_FRAGMENT as i64 || total - cut < MIN_FRAGMENT as i64 {
        return Err(AssemblyError(format!(
            "moving that junction {} bases would leave a fragment under {MIN_FRAGMENT} bp",
            delta.abs()
        )));
    }
    let (a, b) = rejoin(up, down, cut as usize);
    let mut out = fragments.to_vec();
    out[i] = a;
    out[j] = b;
    Ok(out)
}

/// Re-cut two fragments that meet, at `cut` bases from the start of the first.
fn rejoin(up: &Fragment, down: &Fragment, cut: usize) -> (Fragment, Fragment) {
    let seq = [up.seq.clone(), down.seq.clone()].concat();
    let off = up.seq.len();
    let mut feats = up.features.clone();
    feats.extend(
        down.features.iter().map(|f| Feature { start: f.start + off, end: f.end + off, ..f.clone() }),
    );
    // A feature wholly on one side keeps its identity; one spanning the new
    // boundary appears clipped on both, which is what a fragment can express.
    let part = |lo: usize, hi: usize| -> Vec<Feature> {
        feats
            .iter()
            .filter_map(|f| {
                let (s, e) = (f.start.max(lo), f.end.min(hi));
                (e > s).then(|| Feature { start: s - lo, end: e - lo, ..f.clone() })
            })
            .collect()
    };
    (
        Fragment { name: up.name.clone(), seq: seq[..cut].to_vec(), features: part(0, cut) },
        Fragment { name: down.name.clone(), seq: seq[cut..].to_vec(), features: part(cut, seq.len()) },
    )
}

/// Enzymes that cut outside their recognition site, so they can leave a
/// scarless junction: the ones Golden Gate is done with.
pub fn type_iis() -> Vec<&'static Enzyme> {
    // Prototypes, and `cut_top` compared as a signed number rather than cast
    // to `usize`: a cast would turn any negative offset into a huge one and
    // call the enzyme type IIS.
    enzymes::prototypes()
        .filter(|e| {
            e.cut_top > e.site.len() as i32 && matches!(e.overhang(), Overhang::FivePrime(k) if k >= 3)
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

pub(crate) fn count_occurrences(hay: &[u8], needle: &[u8]) -> usize {
    if needle.is_empty() || needle.len() > hay.len() {
        return 0;
    }
    // Circular product: search the sequence doubled, minus the repeat at the end.
    let doubled = [hay, &hay[..needle.len() - 1]].concat();
    doubled.windows(needle.len()).filter(|w| *w == needle).count()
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
        assert!(a.warnings.iter().any(|w| w.contains("is also")), "{:?}", a.warnings);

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
    fn moving_a_junction_leaves_the_product_alone() {
        let f = frags();
        let before = design(&f, golden(), "p", 60.0, cond()).unwrap();
        for (junction, delta) in [(0i64, 3i64), (0, -3), (1, 7), (2, 1)] {
            let junction = junction as usize;
            let g = shifted(&f, junction, delta).unwrap();
            let after = design(&g, golden(), "p", 60.0, cond()).unwrap();
            // The bases change hands, so the two fragments either side change
            // length by the same amount in opposite directions.
            assert_eq!(g[junction].seq.len() as i64, f[junction].seq.len() as i64 + delta);
            let d = (junction + 1) % f.len();
            assert_eq!(g[d].seq.len() as i64, f[d].seq.len() as i64 - delta);
            // The assembled molecule is the same one. Moving the last junction
            // trades across the origin, so it comes out rotated by delta.
            let want = if junction + 1 == f.len() {
                // The last junction's bases cross the origin, so the product is
                // renumbered: the first `delta` bases move to the end.
                let mut s = before.plasmid.seq.clone();
                s.rotate_left(delta as usize);
                s
            } else {
                before.plasmid.seq.clone()
            };
            assert_eq!(after.plasmid.seq, want, "junction {junction} by {delta}");
            // ...and the overhang really did move.
            assert_ne!(after.junctions[junction].bases, before.junctions[junction].bases);
        }
    }

    #[test]
    fn a_shared_overhang_gets_a_shift_that_clears_it() {
        let mut f = frags();
        // Make gfp start with the same 4 bases as vector: junctions 2 (term →
        // vector) and 0 (vector → gfp) then share an overhang.
        let start = f[0].seq[..4].to_vec();
        f[1].seq.splice(0..4, start);
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        let bad: Vec<usize> =
            (0..a.junctions.len()).filter(|&i| overhang_clash(&a.junctions, i).is_some()).collect();
        assert_eq!(bad, vec![0, 2], "{:?}", a.warnings);

        let bsai = Enzyme::by_name("BsaI").unwrap();
        let shifts = suggest_shifts(&f, bsai, 0);
        assert!(!shifts.is_empty());
        // Nearest first, and every one named is genuinely clash-free.
        assert!(shifts[0].delta.abs() <= shifts[shifts.len() - 1].delta.abs());
        for s in &shifts {
            let g = shifted(&f, 0, s.delta).unwrap();
            let b = design(&g, golden(), "p", 60.0, cond()).unwrap();
            assert_eq!(b.junctions[0].bases, s.bases);
            assert_eq!(overhang_clash(&b.junctions, 0), None, "shift by {} still clashes", s.delta);
        }
        // Taking the first one clears the warning for both junctions of the
        // pair, since there was only ever one collision.
        let g = shifted(&f, 0, shifts[0].delta).unwrap();
        let b = design(&g, golden(), "p", 60.0, cond()).unwrap();
        assert!(!b.warnings.iter().any(|w| w.contains("overhang")), "{:?}", b.warnings);
    }

    #[test]
    fn a_palindromic_overhang_gets_a_shift_too() {
        let mut f = frags();
        f[1].seq.splice(0..4, *b"GATC");
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(overhang_clash(&a.junctions, 0).unwrap().contains("own reverse complement"));
        let shifts = suggest_shifts(&f, Enzyme::by_name("BsaI").unwrap(), 0);
        let g = shifted(&f, 0, shifts[0].delta).unwrap();
        let b = design(&g, golden(), "p", 60.0, cond()).unwrap();
        assert_eq!(overhang_clash(&b.junctions, 0), None);
    }

    #[test]
    fn reordering_the_fragments_is_a_different_plasmid_and_fixes_nothing() {
        // Both methods take a junction's bases from *one* fragment: Golden Gate
        // from the downstream fragment's start, Gibson from the upstream
        // fragment's end. So the set of overhangs — or of homology arms — is
        // whatever the fragments themselves begin and end with, in any order,
        // and `overhang_clash` compares every overhang against every other
        // rather than only its neighbours. Reordering therefore cannot clear a
        // clash. What it does do is build a different molecule.
        for method in [golden(), gibson()] {
            // Each method needs its own collision, which is the asymmetry
            // itself: Golden Gate reads fragment starts, Gibson fragment ends.
            let mut f = frags();
            match method {
                Method::GoldenGate { .. } => {
                    let shared = f[0].seq[..4].to_vec();
                    f[1].seq.splice(0..4, shared);
                }
                Method::Gibson { homology } => {
                    let tail = f[0].seq[f[0].seq.len() - homology..].to_vec();
                    let end = f[1].seq.len() - homology;
                    f[1].seq.splice(end.., tail);
                }
            }
            let swapped = vec![f[0].clone(), f[2].clone(), f[1].clone()];
            let a = design(&f, method, "p", 60.0, cond()).unwrap();
            let b = design(&swapped, method, "p", 60.0, cond()).unwrap();
            // The root of it: the set of junction bases is whatever the
            // fragments themselves begin or end with, in any order.
            let bases = |x: &Assembly| {
                let mut v: Vec<Vec<u8>> = x.junctions.iter().map(|j| j.bases.clone()).collect();
                v.sort();
                v
            };
            assert_eq!(bases(&a), bases(&b), "{method:?}: the set of junction bases moved");
            // Two of them are the same, and stay the same, in both orders.
            let collided = bases(&a);
            assert!(collided.windows(2).any(|w| w[0] == w[1]), "{method:?}: the fixture should collide");

            // Golden Gate's clash check reads only that set, so it can't move
            // either. (Gibson's own warnings are a separate function; this
            // asserts nothing about them beyond the bases above.)
            if matches!(method, Method::GoldenGate { .. }) {
                let bad = |x: &Assembly| {
                    (0..x.junctions.len())
                        .filter(|&i| overhang_clash(&x.junctions, i).is_some())
                        .count()
                };
                assert!(bad(&a) > 0);
                assert_eq!(bad(&a), bad(&b));
            }

            // ...and the product is not the same molecule, nor a rotation of it.
            let (x, y) = (a.plasmid.seq.clone(), b.plasmid.seq.clone());
            assert_eq!(x.len(), y.len());
            let doubled = [x.clone(), x].concat();
            assert!(
                !doubled.windows(y.len()).any(|w| w == y.as_slice()),
                "{method:?}: reordering gave the same molecule back"
            );
        }
    }

    #[test]
    fn a_whole_clean_set_when_every_overhang_clashes() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        let mut f = frags();
        // Every fragment starting with the same four bases: all three
        // junctions share one overhang, and no single move can fix that —
        // whichever one is moved, the other two still share theirs.
        let shared = f[0].seq[..4].to_vec();
        f[1].seq.splice(0..4, shared.iter().copied());
        f[2].seq.splice(0..4, shared.iter().copied());
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        let bad: Vec<usize> =
            (0..a.junctions.len()).filter(|&i| overhang_clash(&a.junctions, i).is_some()).collect();
        assert_eq!(bad, vec![0, 1, 2], "{:?}", a.warnings);

        // One at a time really is a dead end, not merely slower.
        let one = suggest_shifts(&f, bsai, 0);
        assert!(!one.is_empty());
        let after_one = shifted(&f, 0, one[0].delta).unwrap();
        let b = design(&after_one, golden(), "p", 60.0, cond()).unwrap();
        assert!(
            (0..b.junctions.len()).any(|i| overhang_clash(&b.junctions, i).is_some()),
            "one move shouldn't have been enough"
        );

        // The whole arrangement, in one answer.
        let set = clean_set(&f, bsai).expect("a clean arrangement exists");
        // Two is the minimum: three equal overhangs need two of them moved.
        assert_eq!(set.shifts.len(), 2, "{:?}", set.shifts);
        assert!(set.shifts.iter().all(|s| s.delta != 0 && s.delta.abs() <= MAX_SHIFT));
        assert!(set.total_shift() > 0);

        let c = design(&set.fragments, golden(), "p", 60.0, cond()).unwrap();
        assert!(
            (0..c.junctions.len()).all(|i| overhang_clash(&c.junctions, i).is_none()),
            "{:?}",
            c.warnings
        );
        // Each promised overhang is the one the design actually ends up with.
        for s in &set.shifts {
            assert_eq!(c.junctions[s.junction].bases, s.bases, "junction {}", s.junction);
        }
        // And the product is the same molecule: moving a boundary only trades
        // bases between neighbours. Moving the *last* junction rotates the
        // numbering, so this is equality up to rotation.
        let before = a.plasmid.seq.clone();
        let after = c.plasmid.seq.clone();
        assert_eq!(before.len(), after.len());
        let doubled = [before.clone(), before].concat();
        assert!(doubled.windows(after.len()).any(|w| w == after.as_slice()), "the product changed");
    }

    #[test]
    fn a_clean_set_asks_for_nothing_when_there_is_nothing_to_fix() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        // Three overhangs chosen to be at least two bases apart in both
        // orientations, because the generated fixture's own starts are not:
        // ACGA / TTCG / GAGC, none of them palindromic.
        let mut f = frags();
        f[0].seq.splice(0..4, b"GAGC".iter().copied()); // junction 2's overhang
        f[1].seq.splice(0..4, b"ACGA".iter().copied()); // junction 0's
        f[2].seq.splice(0..4, b"TTCG".iter().copied()); // junction 1's
        let f = f;
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(
            (0..a.junctions.len()).all(|i| overhang_clash(&a.junctions, i).is_none()),
            "{:?}",
            a.warnings
        );

        let set = clean_set(&f, bsai).unwrap();
        assert!(set.is_empty());
        assert_eq!(set.total_shift(), 0);
        assert_eq!(set.fragments, f);

        // Nothing to arrange with one fragment, and nothing to arrange for an
        // enzyme that leaves blunt ends.
        assert!(clean_set(&f[..1], bsai).is_none());
        assert!(clean_set(&f, Enzyme::by_name("EcoRV").unwrap()).is_none());
    }

    #[test]
    fn a_clean_set_never_buries_an_enzyme_site() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        let mut f = frags();
        // All three overhangs shared, *and* a BsaI site straddling the first
        // boundary — internal to neither fragment until something moves.
        let shared = f[0].seq[..4].to_vec();
        f[1].seq.splice(0..4, shared.iter().copied());
        f[2].seq.splice(0..4, shared.iter().copied());
        let n = f[0].seq.len();
        f[0].seq.splice(n - 3..n, b"GGT".iter().copied());
        f[1].seq.splice(0..3, b"CTC".iter().copied());
        let was: usize = f.iter().map(|x| x.internal_sites(bsai).len()).sum();

        if let Some(set) = clean_set(&f, bsai) {
            let now: usize = set.fragments.iter().map(|x| x.internal_sites(bsai).len()).sum();
            assert!(now <= was, "the arrangement cut the assembly apart");
            let c = design(&set.fragments, golden(), "p", 60.0, cond()).unwrap();
            assert!((0..c.junctions.len()).all(|i| overhang_clash(&c.junctions, i).is_none()));
        }
    }

    #[test]
    fn a_shift_is_never_offered_that_swallows_an_enzyme_site() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        let mut f = frags();
        // A BsaI site straddling the vector → gfp boundary: it is internal to
        // neither fragment as staged, but almost any shift pulls it into one.
        let n = f[0].seq.len();
        f[0].seq.splice(n - 3..n, b"GGT".iter().copied());
        f[1].seq.splice(0..3, b"CTC".iter().copied());
        assert!(f[0].internal_sites(bsai).is_empty() && f[1].internal_sites(bsai).is_empty());
        for s in suggest_shifts(&f, bsai, 0) {
            let g = shifted(&f, 0, s.delta).unwrap();
            assert!(
                g[0].internal_sites(bsai).is_empty() && g[1].internal_sites(bsai).is_empty(),
                "shift by {} buries the site inside a fragment",
                s.delta
            );
        }
    }

    #[test]
    fn a_moved_junction_carries_the_annotations_across() {
        let mut f = frags();
        // A CDS ending 2 bases before the vector → gfp boundary, and one
        // starting 2 bases into gfp.
        let n = f[0].seq.len();
        for (i, start, end, label) in [(0usize, 100, n - 2, "left"), (1, 2, 200, "right")] {
            f[i].features.push(Feature {
                kind: "CDS".into(),
                label: label.into(),
                start,
                end,
                strand: Strand::Forward,
                qualifiers: vec![],
            });
        }
        // Move the boundary 6 bases downstream: `right` now starts 4 bases
        // before it, so it is clipped onto both fragments, and `left` is
        // untouched because it ends short of the new boundary either way.
        let g = shifted(&f, 0, 6).unwrap();
        let find = |frag: &Fragment, l: &str| {
            frag.features.iter().find(|x| x.label == l).map(|x| (x.start, x.end))
        };
        assert_eq!(find(&g[0], "left"), Some((100, n - 2)));
        assert_eq!(find(&g[0], "right"), Some((n + 2, n + 6)));
        assert_eq!(find(&g[1], "right"), Some((0, 194)));
        // Whatever the clipping did, the bases under each piece are the ones
        // that were under it before.
        let whole = [f[0].seq.clone(), f[1].seq.clone()].concat();
        assert_eq!(g[0].seq, whole[..n + 6]);
        assert_eq!(g[1].seq, whole[n + 6..]);
    }

    #[test]
    fn a_junction_cant_be_moved_off_the_end_of_a_fragment() {
        let f = frags();
        // term is 200 bp; taking 180 of them leaves less than MIN_FRAGMENT.
        assert!(shifted(&f, 1, 180).is_err());
        assert!(shifted(&f, 0, -400).is_err());
        assert!(shifted(&f, 9, 1).is_err());
        assert_eq!(shifted(&f, 0, 0).unwrap(), f);
        // One fragment has nothing to trade with, so it gets told to re-open
        // the vector rather than offered a shift.
        let one = vec![Fragment::linear("only", &dna_seq(400, 5))];
        assert!(shifted(&one, 0, 2).is_err());
        assert!(suggest_shifts(&one, Enzyme::by_name("BsaI").unwrap(), 0).is_empty());
    }

    #[test]
    fn overhangs_one_base_apart_are_a_clash_of_their_own() {
        let mut f = frags();
        // Spelled out rather than derived, because a one-base change to a
        // random overhang lands on a palindrome often enough to matter and the
        // palindrome check would then be what fired.
        for (i, oh) in [(0usize, b"ACGG"), (1, b"ACGA"), (2, b"TTAC")] {
            f[i].seq.splice(0..4, oh.iter().copied());
        }
        let a = design(&f, golden(), "p", 60.0, cond()).unwrap();
        assert!(
            overhang_clash(&a.junctions, 0).unwrap().contains("one base only"),
            "{:?}",
            a.warnings
        );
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
