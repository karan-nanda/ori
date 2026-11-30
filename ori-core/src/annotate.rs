//! Naming the parts of an unannotated sequence — by measuring, not by
//! recognising.
//!
//! Open a plasmid somebody pasted or a vendor sent as bare bases and the map
//! is empty. Every other tool answers this with a **curated feature library**:
//! a few thousand named parts, matched at high identity. That is the right
//! answer and Ori does not have one, for a reason that is not technical —
//! the only compiled library of the kind is descended from a commercial
//! product's curation and arrives from a GPL-3.0 repository with no separate
//! statement, and Ori is MIT. See "Auto-annotation" in NOTES.md.
//!
//! # So this names parts out of sequences you already have
//!
//! Your own library, the file open beside this one, whatever you point it
//! at. For a team that is not a consolation prize, it is the better
//! reference: **constructs on one bench are made from each other**, so the
//! backbone in an unannotated file is usually annotated already, three
//! entries away in the same library — under the name that team calls it,
//! which no public database knows.
//!
//! It needs no new data, no download and nobody's licence.
//!
//! # It reports a measurement, and that is the whole design
//!
//! Everything else in Ori reports something measured: a cut position, a Tm,
//! a CAI. Naming a feature **asserts an identity**, and a map labelled
//! `AmpR` over a kanamycin cassette is worse than a blank map, because
//! nothing downstream can tell. So a hit is never a bare label. It is
//! *"`bla`, 99% of pBR322 86..1276"* — a claim with its evidence and its
//! source attached, which the reader can check and Ori can be wrong about
//! visibly.
//!
//! Nothing is applied on its own. [`suggest`] proposes; a person accepts.
//!
//! # Why near-exact matching is the right tool
//!
//! Engineered parts are **copied, not inherited**. An AmpR cassette moved
//! between vectors is the same bases, not a homologue, so finding it is
//! near-exact matching rather than homology search — no aligner, no scoring
//! matrix, no e-values. [`crate::align`] already does this for sequencing
//! reads, and a feature's sequence is the same shape of problem: a few
//! hundred bases to place on a molecule, on either strand. Reused whole.

use crate::align::{self, Aligned};
use crate::plasmid::{Feature, Plasmid, Strand, region_len};

/// Identity a match must reach to be worth showing, as a fraction.
///
/// An input with a usual value, not a fact. Published tools use 98% for
/// this; it is set a little lower because the references here are a team's
/// own constructs, which carry the silent changes and junction scars the
/// bench put there — the very edits that make a part *theirs* rather than
/// the catalogue's.
pub const USUAL_IDENTITY: f64 = 0.95;

/// Shortest reference feature worth matching.
///
/// Below this a hit means nothing: a 20 base primer site or a 6 base
/// restriction site occurs by chance in any plasmid, and a map painted with
/// those is unreadable and wrong at the same time. `align` needs 12 bases to
/// seed at all, so the floor is a judgement rather than a limitation.
pub const MIN_FEATURE: usize = 40;

/// How much of the reference feature has to be found, as a fraction. A
/// quarter of a gene is not that gene.
pub const MIN_COVERAGE: f64 = 0.80;

/// Annotations that describe a whole record rather than a part of it, and
/// so say nothing when carried onto another molecule.
const NOT_PARTS: [&str; 4] = ["source", "gene", "misc_feature", "mobile_element"];

/// One proposed annotation, with the evidence for it.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    /// The feature as it would sit on the query.
    pub feature: Feature,
    /// Which molecule it was recognised from.
    pub source: String,
    /// Where it sits on that molecule, 1-based and inclusive, for reading.
    pub source_at: (usize, usize),
    /// Matching bases over aligned columns.
    pub identity: f64,
    /// How much of the reference feature was found.
    pub coverage: f64,
    /// True when the query already annotates this stretch.
    pub already: bool,
    /// What other references call this same stretch, best match first.
    ///
    /// Not noise to be collapsed away: two independent files agreeing that
    /// a stretch is *something*, while disagreeing about its name, is the
    /// strongest evidence this module can produce — and the disagreement is
    /// the user's to settle, since one of those names is probably their
    /// team's. pBR322 calls it `bla`; a Gateway vector calls the identical
    /// 858 bases `ampR`.
    pub also_called: Vec<(String, String)>,
}

impl Hit {
    /// The claim and its evidence, in the order a reader needs them.
    ///
    /// The percentage is not decoration. It is the difference between "this
    /// is AmpR" — which Ori is in no position to say — and "this is 99% of
    /// something called AmpR on a molecule you already have", which is a
    /// fact about two sequences.
    pub fn line(&self) -> String {
        format!(
            "{} — {:.0}% of {} {}..{}{}",
            self.feature.label,
            self.identity * 100.0,
            self.source,
            self.source_at.0,
            self.source_at.1,
            if self.coverage < 0.999 {
                format!(", {:.0}% of it", self.coverage * 100.0)
            } else {
                String::new()
            },
        )
    }

    /// The other names, for a reader deciding which to keep.
    pub fn also_line(&self) -> Option<String> {
        (!self.also_called.is_empty()).then(|| {
            let names: Vec<String> = self
                .also_called
                .iter()
                .map(|(label, src)| format!("{label} on {src}"))
                .collect();
            format!("also called {}", names.join(", "))
        })
    }

    pub fn len(&self, query_len: usize, circular: bool) -> usize {
        region_len(query_len, circular, self.feature.start, self.feature.end)
    }
}

/// What a run over some references found.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Suggestions {
    /// Best first: longest, then most certain.
    pub hits: Vec<Hit>,
    /// References that were looked through.
    pub searched: usize,
    /// Reference features skipped for being too short to mean anything.
    pub too_short: usize,
}

impl Suggestions {
    pub fn is_empty(&self) -> bool {
        self.hits.is_empty()
    }

    /// The hits that would actually add something.
    pub fn fresh(&self) -> impl Iterator<Item = &Hit> {
        self.hits.iter().filter(|h| !h.already)
    }

    /// Bases of the query that some fresh hit lands on, counted once.
    ///
    /// A union rather than a sum: overlapping proposals are normal, and
    /// adding their lengths once reported a plasmid as 164% annotated.
    // ponytail: a byte per base, which is nothing at plasmid sizes; an
    // interval list if this ever meets a chromosome.
    pub fn covered(&self, query: &Plasmid) -> usize {
        let n = query.len();
        if n == 0 {
            return 0;
        }
        let mut seen = vec![false; n];
        for h in self.fresh() {
            let len = region_len(n, query.circular, h.feature.start, h.feature.end);
            for k in 0..len {
                seen[(h.feature.start + k) % n] = true;
            }
        }
        seen.iter().filter(|x| **x).count()
    }

    /// The answer in a sentence.
    pub fn verdict(&self, query: &Plasmid) -> String {
        let fresh = self.fresh().count();
        if self.searched == 0 {
            return "Nothing to recognise from: add constructs to your library, or open a file to match against.".into();
        }
        if self.hits.is_empty() {
            return format!(
                "Nothing in {} reference{} matches {} closely enough to name.",
                self.searched,
                if self.searched == 1 { "" } else { "s" },
                query.name
            );
        }
        let covered = self.covered(query);
        format!(
            "{fresh} part{} recognised from {} reference{}, covering {:.0}% of {}. Each is a match against a sequence you already have, not an identification — check the percentage before trusting the name.",
            if fresh == 1 { "" } else { "s" },
            self.searched,
            if self.searched == 1 { "" } else { "s" },
            100.0 * covered as f64 / query.len().max(1) as f64,
            query.name,
        )
    }
}

/// Look for `references`' annotated parts in `query`.
///
/// `identity` is the fraction a match must reach; [`USUAL_IDENTITY`] is the
/// usual answer. References are searched in the order given and a part found
/// twice keeps its best match, so putting the most trusted reference first
/// decides nothing — the measurement does.
pub fn suggest(query: &Plasmid, references: &[&Plasmid], identity: f64) -> Suggestions {
    let mut out = Suggestions { searched: references.len(), ..Default::default() };
    if query.seq.is_empty() {
        return out;
    }

    for reference in references {
        // A reference with the *same bases* as the query is not skipped,
        // though the first version skipped it as "a molecule cannot
        // recognise itself". That was wrong, and the browser check is what
        // showed it: holding pBR322 in your library and opening an
        // unannotated copy of pBR322 is not a degenerate case, it is the
        // single most useful thing this feature does. What makes a hit
        // redundant is the query *already having that annotation*, which
        // `already` answers directly — so the identical-but-bare file is
        // fully recognised and the identical-and-annotated one offers
        // nothing fresh, both without a special case.
        for f in &reference.features {
            let flen = region_len(reference.len(), reference.circular, f.start, f.end);
            if flen < MIN_FEATURE || is_whole_record(f, reference) {
                out.too_short += 1;
                continue;
            }
            let part = reference.feature_seq(f);
            let Some(hit) = align::align(&query.seq, query.circular, &part) else { continue };
            let coverage = hit.covered() as f64 / flen.max(1) as f64;
            if hit.identity() < identity || coverage < MIN_COVERAGE {
                continue;
            }
            out.hits.push(place(query, f, &hit, reference, flen));
        }
    }

    // A part found on several references is one part. Keep the best-matching
    // claim for each stretch rather than listing the same gene five times
    // under five names, which is what a library harvested out of other
    // people's files looks like.
    // A specific name first, so the kept proposal for a stretch is `bla`
    // rather than `mobile_element`: both are true of the same 1.2 kb, and
    // only one of them tells the reader anything.
    out.hits.sort_by(|a, b| {
        specificity(&b.feature.kind)
            .cmp(&specificity(&a.feature.kind))
            .then(b.identity.partial_cmp(&a.identity).unwrap_or(std::cmp::Ordering::Equal))
            .then(b.coverage.partial_cmp(&a.coverage).unwrap_or(std::cmp::Ordering::Equal))
            // A deterministic last word, so which of two equally good names
            // wins is not down to the order the references were passed in.
            .then(b.feature.label.len().cmp(&a.feature.label.len()).reverse())
            .then(a.feature.label.cmp(&b.feature.label))
    });
    let mut kept: Vec<Hit> = Vec::new();
    for h in out.hits.drain(..) {
        // Grouped by the **stretch**, not by the name. Matching on the name
        // too was the first version, and running it for real showed why it
        // is wrong: pBR322's `bla` and a Gateway vector's `ampR` are the
        // same 858 bases, so the map got two overlapping features for one
        // gene, and the coverage summed both and reported 164% of the
        // molecule. One stretch is one proposal, carrying the other names.
        match kept.iter_mut().find(|k| same_stretch(query, &k.feature, &h.feature)) {
            Some(k) => {
                if !k.feature.label.eq_ignore_ascii_case(&h.feature.label)
                    && !k.also_called.iter().any(|(l, _)| l.eq_ignore_ascii_case(&h.feature.label))
                {
                    k.also_called.push((h.feature.label.clone(), h.source.clone()));
                }
            }
            None => kept.push(h),
        }
    }
    kept.sort_by(|a, b| {
        b.len(query.len(), query.circular)
            .cmp(&a.len(query.len(), query.circular))
            .then(b.identity.partial_cmp(&a.identity).unwrap_or(std::cmp::Ordering::Equal))
    });
    out.hits = kept;
    out
}

/// Turn an alignment into the feature it proposes on the query.
fn place(query: &Plasmid, f: &Feature, hit: &Aligned, from: &Plasmid, flen: usize) -> Hit {
    // The alignment's strand *is* the answer, and composing it with the
    // reference feature's own strand double-counts.
    //
    // `feature_seq` already returns a part read 5'→3' along its own strand,
    // so what was aligned is the coding sequence itself; whichever strand of
    // the query it was found on is the strand the part sits on there. The
    // first version composed the two and placed every reverse-strand gene
    // the right way up on the wrong strand — `bla` came back as the reverse
    // complement of itself, on bases that were otherwise exactly correct.
    let strand = match f.strand {
        Strand::None => Strand::None,
        _ => hit.strand,
    };
    let n = from.len().max(1);
    Hit {
        feature: Feature {
            start: hit.start,
            end: hit.end,
            strand,
            qualifiers: with_note(f, from, hit),
            ..f.clone()
        },
        source: from.name.clone(),
        source_at: (f.start + 1, (f.start + flen - 1) % n + 1),
        identity: hit.identity(),
        coverage: hit.covered() as f64 / flen.max(1) as f64,
        already: covered_already(query, hit),
        also_called: vec![],
    }
}

/// The provenance, written into the annotation itself.
///
/// It travels with the feature into the saved file, so a construct annotated
/// this way still says where its names came from after it has been mailed to
/// somebody — which is the difference between a measurement and a rumour.
fn with_note(f: &Feature, from: &Plasmid, hit: &Aligned) -> Vec<(String, String)> {
    let mut q: Vec<(String, String)> =
        f.qualifiers.iter().filter(|(k, _)| k != "note").cloned().collect();
    q.push((
        "note".into(),
        format!("recognised by Ori: {:.0}% identical to {} here", hit.identity() * 100.0, from.name),
    ));
    q
}

/// Does the query already annotate this stretch? Not a reason to hide the
/// hit — it is a reason not to add a second copy of a feature somebody
/// already has, and worth saying either way.
fn covered_already(query: &Plasmid, hit: &Aligned) -> bool {
    query.features.iter().any(|f| {
        let len = region_len(query.len(), query.circular, f.start, f.end);
        let hit_len = region_len(query.len(), query.circular, hit.start, hit.end);
        let near = f.start.abs_diff(hit.start) < len.max(hit_len) / 2;
        near && len.abs_diff(hit_len) < len.max(hit_len) / 2
    })
}

/// Two proposed features covering roughly the same bases.
fn same_stretch(query: &Plasmid, a: &Feature, b: &Feature) -> bool {
    let (n, c) = (query.len(), query.circular);
    let (la, lb) = (region_len(n, c, a.start, a.end), region_len(n, c, b.start, b.end));
    a.start.abs_diff(b.start) < la.max(lb) / 2 && la.abs_diff(lb) < la.max(lb) / 2
}

/// How much a feature kind actually says. `misc_feature` over a stretch is
/// a shrug; `CDS` over the same stretch names a protein.
fn specificity(kind: &str) -> u8 {
    match kind.to_ascii_lowercase().as_str() {
        "cds" => 3,
        "source" | "misc_feature" | "mobile_element" | "repeat_region" | "misc_recomb" => 0,
        _ => 2,
    }
}

/// A feature describing the record rather than a part of it.
///
/// `source` spans the whole molecule by definition, and a `gene` or
/// `misc_feature` that does is the file saying "this record is X" — true of
/// the reference and meaningless carried across.
fn is_whole_record(f: &Feature, p: &Plasmid) -> bool {
    let len = region_len(p.len(), p.circular, f.start, f.end);
    NOT_PARTS.iter().any(|k| f.kind.eq_ignore_ascii_case(k)) && len >= p.len().saturating_sub(1)
}

/// Add accepted hits to a molecule.
///
/// Separate from [`suggest`] on purpose: proposing and accepting are
/// different acts, and Ori never does the second on its own.
pub fn apply(query: &Plasmid, hits: &[Hit]) -> Plasmid {
    let mut p = query.clone();
    p.features.extend(hits.iter().map(|h| h.feature.clone()));
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "pBR322").unwrap()
    }

    fn puc19() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pUC19_M77789.gb"), "pUC19").unwrap()
    }

    fn stripped(p: &Plasmid) -> Plasmid {
        Plasmid { features: vec![], name: format!("{} (bare)", p.name), ..p.clone() }
    }

    /// The headline claim, on a real plasmid: strip pBR322 of every
    /// annotation, show Ori a copy that still has them, and the parts come
    /// back where they were.
    #[test]
    fn a_stripped_plasmid_is_annotated_again_from_a_reference_that_has_them() {
        let real = pbr322();
        // Not byte-identical, or `suggest` rightly refuses to let a molecule
        // recognise itself: rotate the bare copy, which is also the harder
        // and more realistic case.
        let rotated = Plasmid {
            seq: [&real.seq[500..], &real.seq[..500]].concat(),
            features: vec![],
            name: "mystery".into(),
            ..real.clone()
        };

        let s = suggest(&rotated, &[&real], USUAL_IDENTITY);
        assert!(!s.is_empty(), "nothing was recognised at all");

        // The genes the vector is chosen for must be among them.
        let names: Vec<&str> = s.hits.iter().map(|h| h.feature.label.as_str()).collect();
        assert!(
            names.iter().any(|n| n.contains("tet")),
            "tet is 1,191 bp of real gene and must be found: {names:?}"
        );

        // And each is placed on the bases it names, which is the claim that
        // matters — a coordinate out by a few looks right on a map.
        // The source feature is found by **where it is**, not by what it is
        // called. pBR322 labels four different features `bla` — the gene,
        // the CDS, the signal peptide and the mature peptide — so pairing
        // by name compares one span against another and reads exactly like
        // a strand bug. `source_at` says which one the hit came from.
        for h in &s.hits {
            let want_f = real
                .features
                .iter()
                .find(|f| f.start + 1 == h.source_at.0 && f.label == h.feature.label)
                .unwrap_or_else(|| panic!("no source feature at {:?} for {}", h.source_at, h.feature.label));
            let want = real.feature_seq(want_f);
            let got = rotated.subseq(h.feature.start, h.feature.end);
            let got = if h.feature.strand == Strand::Reverse { crate::dna::revcomp(&got) } else { got };
            assert_eq!(
                String::from_utf8_lossy(&got),
                String::from_utf8_lossy(&want),
                "{} ({}..{} on the reference) was placed on the wrong bases",
                h.feature.label,
                h.source_at.0,
                h.source_at.1,
            );
        }
    }

    /// Every hit has to be a measurement a reader can check, or the feature
    /// is asserting an identity it has no standing to assert.
    #[test]
    fn every_hit_carries_its_percentage_and_its_source() {
        let real = pbr322();
        let rotated = Plasmid {
            seq: [&real.seq[500..], &real.seq[..500]].concat(),
            features: vec![],
            name: "mystery".into(),
            ..real.clone()
        };
        let s = suggest(&rotated, &[&real], USUAL_IDENTITY);
        let h = s.hits.first().expect("a hit");

        assert!(h.identity >= USUAL_IDENTITY);
        assert_eq!(h.source, real.name, "the source is the reference's own name");
        assert!(h.line().contains('%') && h.line().contains(&real.name), "{}", h.line());
        // The provenance travels in the annotation, so it survives being
        // saved and sent to somebody else.
        let note = h.feature.qualifiers.iter().find(|(k, _)| k == "note").expect("a note");
        assert!(note.1.contains("recognised by Ori"), "{}", note.1);
        assert!(note.1.contains(&real.name));
    }

    /// Two real plasmids that genuinely share parts, and genuinely do not
    /// share others. pUC19 and pBR322 both descend from pMB1, so the origin
    /// and the β-lactamase are shared — and pBR322's tet is not in pUC19.
    #[test]
    fn it_finds_what_two_real_vectors_share_and_does_not_invent_the_rest() {
        let s = suggest(&stripped(&puc19()), &[&pbr322()], USUAL_IDENTITY);
        let names: Vec<String> =
            s.hits.iter().map(|h| h.feature.label.to_ascii_lowercase()).collect();

        // tet is 1,191 bp of pBR322 and is not in pUC19 at all. Claiming it
        // would be exactly the failure this module is written to avoid.
        assert!(
            !names.iter().any(|n| n == "tet"),
            "tet is not in pUC19 and must not be claimed: {names:?}"
        );
        for h in &s.hits {
            assert!(h.identity >= USUAL_IDENTITY, "{} slipped under the floor", h.line());
        }
    }

    /// A short feature matches by chance and means nothing.
    #[test]
    fn features_too_short_to_mean_anything_are_not_matched() {
        let mut reference = pbr322();
        reference.features = vec![Feature {
            kind: "primer_bind".into(),
            label: "a 20mer".into(),
            start: 100,
            end: 120,
            strand: Strand::Forward,
            qualifiers: vec![],
        }];
        let s = suggest(&stripped(&puc19()), &[&reference], USUAL_IDENTITY);
        assert!(s.is_empty(), "a 20 base site is not evidence of anything");
        assert_eq!(s.too_short, 1);
    }

    /// A molecule cannot recognise itself, and the empty library has to say
    /// so rather than looking like a failure to find anything.
    #[test]
    fn what_it_refuses() {
        // A fully annotated molecule offered its own annotations back has
        // nothing *fresh* to add, and says so — rather than being refused
        // outright, which would also refuse the useful case of an
        // unannotated copy of something already in the library.
        let p = pbr322();
        let itself = suggest(&p, &[&p], USUAL_IDENTITY);
        assert_eq!(itself.fresh().count(), 0, "it already has every one of them");
        assert!(itself.hits.iter().all(|h| h.already));

        let none = suggest(&stripped(&p), &[], USUAL_IDENTITY);
        assert!(none.is_empty());
        assert!(none.verdict(&p).contains("add constructs to your library"), "{}", none.verdict(&p));
    }

    /// Nothing is applied on its own, and applying is reversible by not
    /// doing it: `suggest` must not touch the molecule it was given.
    #[test]
    fn suggesting_changes_nothing_and_applying_is_a_separate_act() {
        let real = pbr322();
        let bare = Plasmid {
            seq: [&real.seq[500..], &real.seq[..500]].concat(),
            features: vec![],
            name: "mystery".into(),
            ..real.clone()
        };
        let s = suggest(&bare, &[&real], USUAL_IDENTITY);
        assert!(bare.features.is_empty(), "suggest must not annotate anything itself");

        let done = apply(&bare, &s.hits);
        assert_eq!(done.features.len(), s.hits.len());
        assert_eq!(done.seq, bare.seq, "annotating must not touch a single base");
    }

    /// A hit on a stretch the file already annotates is marked, not hidden:
    /// the reader wants to know Ori agrees with their own file.
    #[test]
    fn a_part_the_file_already_names_is_flagged_rather_than_offered_twice() {
        let real = pbr322();
        let rotated = Plasmid {
            seq: [&real.seq[500..], &real.seq[..500]].concat(),
            features: vec![],
            name: "mystery".into(),
            ..real.clone()
        };
        let first = suggest(&rotated, &[&real], USUAL_IDENTITY);
        let annotated = apply(&rotated, &first.hits);

        let again = suggest(&annotated, &[&real], USUAL_IDENTITY);
        assert!(
            again.fresh().count() < first.fresh().count(),
            "running it twice must not keep offering the same parts"
        );
        assert!(again.hits.iter().any(|h| h.already), "and it should say which it already has");
    }
}

#[cfg(test)]
mod what_running_it_for_real_found {
    //! Two bugs that every unit test above was happy with, and that showed
    //! up the moment the output was read as sentences on real plasmids.

    use super::*;

    fn load(bytes: &[u8], name: &str) -> Plasmid {
        Plasmid::parse(bytes, name).unwrap()
    }

    fn pbr322() -> Plasmid {
        load(include_bytes!("../../samples/pBR322.gb"), "pBR322")
    }

    fn donr() -> Plasmid {
        load(include_bytes!("../../tools/refs/pDONR221.gb"), "pDONR221")
    }

    fn dest() -> Plasmid {
        load(include_bytes!("../../tools/refs/pDestTol2pA2.gb"), "pDestTol2pA2")
    }

    fn bare_puc() -> Plasmid {
        let p = load(include_bytes!("../../samples/pUC19_M77789.gb"), "pUC19");
        Plasmid { features: vec![], name: "mystery".into(), ..p }
    }

    /// **Coverage is a union, not a sum.**
    ///
    /// Overlapping proposals are the normal case, not an edge case: pUC19's
    /// β-lactamase is matched by pBR322 *and* by a Gateway vector. Adding
    /// their lengths reported "covering 164% of mystery.gb", which is the
    /// kind of number that is obviously wrong to a reader and invisible to
    /// an assertion about hit counts.
    #[test]
    fn a_molecule_is_never_more_than_entirely_annotated() {
        let q = bare_puc();
        let s = suggest(&q, &[&pbr322(), &donr(), &dest()], USUAL_IDENTITY);
        assert!(!s.is_empty(), "three real vectors should recognise something in pUC19");
        assert!(
            s.covered(&q) <= q.len(),
            "{} bases covered of {}",
            s.covered(&q),
            q.len()
        );
        let v = s.verdict(&q);
        let pct: f64 = v
            .split("covering ")
            .nth(1)
            .and_then(|r| r.split('%').next())
            .and_then(|n| n.parse().ok())
            .expect("a percentage in the verdict");
        assert!((0.0..=100.0).contains(&pct), "verdict says {pct}%: {v}");
    }

    /// **One stretch is one proposal, whatever it is called.**
    ///
    /// pBR322 calls it `bla`, a Gateway vector calls the same 858 bases
    /// `ampR`, and pBR322 also covers them with a `mobile_element`. Three
    /// overlapping features on the map for one gene is the failure mode of
    /// every harvested annotation library, and the disagreement is worth
    /// showing rather than hiding — one of those names is probably the
    /// reader's own.
    #[test]
    fn the_same_gene_under_three_names_is_one_proposal_carrying_the_others() {
        let q = bare_puc();
        let s = suggest(&q, &[&pbr322(), &donr(), &dest()], USUAL_IDENTITY);

        let amp = s
            .hits
            .iter()
            .find(|h| h.len(q.len(), q.circular) > 800)
            .expect("the ~858 bp resistance gene");
        let names: Vec<String> = std::iter::once(amp.feature.label.to_ascii_lowercase())
            .chain(amp.also_called.iter().map(|(l, _)| l.to_ascii_lowercase()))
            .collect();
        assert!(names.iter().any(|n| n == "bla"), "{names:?}");
        assert!(names.iter().any(|n| n == "ampr"), "{names:?}");
        assert!(amp.also_line().is_some_and(|l| l.contains("on ")), "the other names must say where from");

        // And only one proposal covers that stretch.
        let over_it = s
            .hits
            .iter()
            .filter(|h| same_stretch(&q, &h.feature, &amp.feature))
            .count();
        assert_eq!(over_it, 1, "one gene, one proposal");

        // A vague kind never wins the name when a specific one is available.
        assert_ne!(amp.feature.kind.to_ascii_lowercase(), "mobile_element");
    }

    /// The names are not decided by the order the references happened to
    /// arrive in, or the same file annotates differently run to run.
    #[test]
    fn the_answer_does_not_depend_on_the_order_of_the_references() {
        let q = bare_puc();
        let (a, b, c) = (pbr322(), donr(), dest());
        let one = suggest(&q, &[&a, &b, &c], USUAL_IDENTITY);
        let two = suggest(&q, &[&c, &b, &a], USUAL_IDENTITY);
        let labels = |s: &Suggestions| -> Vec<String> {
            s.hits.iter().map(|h| h.feature.label.clone()).collect()
        };
        assert_eq!(labels(&one), labels(&two));
    }
}
