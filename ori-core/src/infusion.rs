//! In-Fusion cloning: one PCR, no ligase, and the insert goes in one way round.
//!
//! The vector is cut (see [`crate::ligate`]); the insert is amplified with two
//! primers whose 5′ tails copy the vector's own ends. The enzyme mix chews the
//! ends back, the copied stretches anneal, and the join leaves no scar — so
//! unlike restriction cloning there is no site to find in the product and no
//! overhang to match.
//!
//! It is the same chemistry as Gibson, and [`crate::assembly`] already designs
//! Gibson. This module exists because the *workflow* is a different question,
//! and answering it through `assembly::design` would answer the wrong one:
//!
//! - **Only the insert is amplified.** `assembly::design` designs primers for
//!   every fragment it is given, vector included — four primers and two PCRs
//!   where the bench runs one. Here the vector arrives already cut, so the
//!   answer is exactly two primers.
//! - **The arms are read off the cut, not off a blunt sequence.**
//!   `assembly::Fragment` is a bare run of bases with no ends, so it cannot
//!   know where the vector's strands actually stop. A [`Piece`] can, and that
//!   is the whole of the arithmetic here: **a piece's two strands do not cover
//!   the same bases**, so the last 15 bases of the top strand are not the last
//!   15 base *pairs* of the duplex. Cut with PstI, whose 3′ overhang puts four
//!   bases on the other strand, an arm measured off the duplex is four bases
//!   out — and four bases out is a primer that looks entirely right on a map
//!   and anneals to nothing in particular.
//!
//! What it refuses to do: pick the insert's ends, pick which piece of a digest
//! is the vector (`ligate::plans` ranks digests; a person chooses), and invent
//! a melting temperature the arms must clear. Fifteen bases of an AT-rich
//! vector end melt near 30 °C and the kit works anyway, because an exonuclease
//! and not annealing is what holds the join together before transformation —
//! so a Tm threshold borrowed from Gibson would condemn designs that are fine.
//! The arm length is an input with the usual default, like every other number
//! in Ori that a supplier could change tomorrow.

use crate::assembly::{AssemblyPrimer, count_occurrences};
use crate::dna;
use crate::ligate::Piece;
use crate::plasmid::{Feature, Plasmid, Strand};
use crate::primer::{self, TmConditions};

/// The homology the kit asks for: 15 bases of each vector end.
pub const ARM: usize = 15;
/// Arms a person may ask for. Below 15 the join stops working; past 30 the
/// primer is long and dear and buys nothing.
pub const ARM_RANGE: std::ops::RangeInclusive<usize> = 15..=30;
/// Shortest insert worth designing primers for: an arm at each end plus
/// something to anneal to.
pub const MIN_INSERT: usize = 30;
/// Where a primer stops being an ordinary oligo. Not chemistry — a price
/// break, named in the warning so it can be ignored knowingly.
pub const LONG_PRIMER: usize = 60;

#[derive(Debug, Clone, PartialEq)]
pub struct InFusionError(pub String);

impl std::fmt::Display for InFusionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for InFusionError {}

/// Two primers, the plasmid they make, and what would go wrong.
#[derive(Debug, Clone, PartialEq)]
pub struct Design {
    /// Carries the tail that copies the vector's right-hand end.
    pub forward: AssemblyPrimer,
    /// Carries the reverse complement of the vector's left-hand end.
    pub reverse: AssemblyPrimer,
    pub plasmid: Plasmid,
    /// Where the insert sits in the product, `[start, end)`.
    pub insert_at: (usize, usize),
    /// The two stretches copied onto the primers, upstream end first.
    pub arms: (Vec<u8>, Vec<u8>),
    pub warnings: Vec<String>,
}

impl Design {
    /// The length of each primer as ordered, tail included.
    pub fn primer_lens(&self) -> (usize, usize) {
        (self.forward.len(), self.reverse.len())
    }

    /// The answer in a sentence.
    ///
    /// It states the orientation as a property of the method rather than a
    /// finding, because that is what it is: the two arms come from opposite
    /// ends of the vector, so a product carrying one at each end can only have
    /// gone in one way round. The one case where that stops being true — a
    /// vector whose two ends read alike — is a warning, not a silent change of
    /// tune, since somebody reading this line is deciding whether to screen
    /// their colonies for orientation at all.
    pub fn verdict(&self) -> String {
        let (f, r) = self.primer_lens();
        format!(
            "{} bp insert into {} bp of cut vector, one way round only: order two primers of {f} and {r} bases, carrying {} bases of the vector's own ends.",
            self.insert_at.1 - self.insert_at.0,
            self.insert_at.0,
            self.arms.0.len(),
        )
    }
}

/// Design the two primers that put `insert` into an already-cut `vector`.
///
/// `arm` is how many bases of each vector end to copy; [`ARM`] is the usual
/// answer. The product is the vector's top strand followed by the insert,
/// circularised — the same construction [`crate::ligate::insert_into`] uses,
/// so the two methods cannot disagree about what the plasmid is.
pub fn design(
    vector: &Piece,
    insert: &[u8],
    insert_name: &str,
    name: &str,
    arm: usize,
    target_tm: f64,
    cond: TmConditions,
) -> Result<Design, InFusionError> {
    let insert = dna::clean(insert);
    if !ARM_RANGE.contains(&arm) {
        return Err(InFusionError(format!(
            "arms must be {}-{} bases",
            ARM_RANGE.start(),
            ARM_RANGE.end()
        )));
    }
    if insert.len() < MIN_INSERT {
        return Err(InFusionError(format!(
            "the insert is {} bp; at least {MIN_INSERT} bp is needed to design primers for it",
            insert.len()
        )));
    }
    if let Some(&bad) = insert.iter().find(|&&b| !b"ACGT".contains(&b)) {
        return Err(InFusionError(format!(
            "the insert contains {:?}, which can't be amplified",
            bad as char
        )));
    }
    // Borrowed rather than re-derived: a piece too short to carry its own
    // overhangs is not a vector, and `ligate` already knows why.
    if !vector.could_exist() {
        return Err(InFusionError(
            "that piece could not exist as a molecule — the two cuts are too close together for both ends to be real".into(),
        ));
    }
    if vector.top.len() < arm {
        return Err(InFusionError(format!(
            "the cut vector's strand is {} bases, shorter than the {arm} base arms",
            vector.top.len()
        )));
    }

    // The product, and with it the arms. The insert follows the vector's top
    // strand, so the bases immediately before the insert are that strand's
    // last ones and the bases immediately after it are its first — overhangs
    // included, because an overhang is part of the strand it sits on.
    let upstream = vector.top[vector.top.len() - arm..].to_vec();
    let downstream = vector.top[..arm].to_vec();

    let mut seq = vector.top.clone();
    let insert_at = (seq.len(), seq.len() + insert.len());
    seq.extend_from_slice(&insert);
    let total = seq.len();

    let fwd = primer::grow_primer(&insert, target_tm, cond)
        .ok_or_else(|| InFusionError(format!("couldn't design a forward primer for {insert_name}")))?;
    let rev = primer::grow_primer(&dna::revcomp(&insert), target_tm, cond)
        .ok_or_else(|| InFusionError(format!("couldn't design a reverse primer for {insert_name}")))?;

    let forward = tailed(format!("{insert_name}_IF_F"), upstream.clone(), fwd);
    let reverse = tailed(format!("{insert_name}_IF_R"), dna::revcomp(&downstream), rev);

    let mut features = vector.features.clone();
    features.push(Feature {
        kind: "misc_feature".into(),
        label: insert_name.to_string(),
        start: insert_at.0,
        end: insert_at.1 % total,
        strand: Strand::None,
        qualifiers: vec![
            ("label".into(), insert_name.to_string()),
            ("note".into(), "In-Fusion insert".into()),
        ],
    });

    let mut warnings = Vec::new();
    // An arm that reads the same at both ends makes the two primers' tails
    // interchangeable, and with them the orientation.
    if upstream == downstream {
        warnings.push(format!(
            "the vector's two ends read the same for {arm} bases, so the arms are identical and the insert can go in either way round — the one thing this method normally saves you from"
        ));
    }
    for (which, a) in [("upstream", &upstream), ("downstream", &downstream)] {
        if count_occurrences(&seq, a) > 1 {
            warnings.push(format!(
                "the {which} arm occurs more than once in the product, so the insert could land in the wrong place or the vector recombine with itself"
            ));
        }
    }
    // A vector cut with one enzyme, or two leaving the same overhang, closes
    // with no insert in it. In-Fusion mixes carry no ligase, but the ends are
    // still compatible once a cell gets hold of them.
    if vector.self_closes() {
        warnings.push(format!(
            "the cut vector's own ends are compatible ({} and {}), so it can close again with no insert — expect background colonies",
            vector.left.enzyme, vector.right.enzyme
        ));
    }
    // The quiet wrong product: re-amplifying something that already carries
    // the vector's end duplicates it.
    if insert.starts_with(&upstream) {
        warnings.push(
            "the insert already begins with the upstream arm, so the product would carry those bases twice — leave the tail off the forward primer".into(),
        );
    }
    if insert.ends_with(&downstream) {
        warnings.push(
            "the insert already ends with the downstream arm, so the product would carry those bases twice — leave the tail off the reverse primer".into(),
        );
    }
    for p in [&forward, &reverse] {
        if p.len() > LONG_PRIMER {
            warnings.push(format!(
                "{} is {} bases; over {LONG_PRIMER} it costs more and is synthesised less cleanly — a shorter annealing part or shorter arms would fix it",
                p.name,
                p.len()
            ));
        }
    }

    Ok(Design {
        plasmid: Plasmid {
            name: name.to_string(),
            description: format!(
                "In-Fusion of {insert_name} ({} bp) into {} bp of vector cut with {} and {} ({arm} bp arms)",
                insert.len(),
                vector.top.len(),
                vector.left.enzyme,
                vector.right.enzyme,
            ),
            seq,
            circular: true,
            features,
        },
        forward,
        reverse,
        insert_at,
        arms: (upstream, downstream),
        warnings,
    })
}

fn tailed(name: String, tail: Vec<u8>, anneal: primer::Primer) -> AssemblyPrimer {
    let whole = [tail.clone(), anneal.seq.clone()].concat();
    AssemblyPrimer {
        name,
        tail,
        gc: dna::gc_fraction(&whole),
        anneal: anneal.seq,
        tm: anneal.tm,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enzymes;
    use crate::ligate;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "pBR322").unwrap()
    }

    fn enz(name: &str) -> &'static enzymes::Enzyme {
        enzymes::Enzyme::by_name(name).unwrap()
    }

    /// Filler with no accidental repeats: a cycled motif is a direct repeat,
    /// which once failed four of another module's tests on its scaffolding.
    fn filler(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(seed >> 33) as usize % 4]
            })
            .collect()
    }

    fn cut_with(names: &[&str]) -> ligate::Piece {
        let p = pbr322();
        let es: Vec<_> = names.iter().map(|n| enz(n)).collect();
        ligate::cut(&p, &es).into_iter().max_by_key(|x| x.len()).unwrap()
    }

    fn design_into(vector: &ligate::Piece, insert: &[u8]) -> Design {
        design(vector, insert, "gfp", "pBR322-gfp", ARM, 60.0, TmConditions::default()).unwrap()
    }

    /// The claim, not the arithmetic: each arm must be the bases the vector
    /// really ends in, so the primer copies where the join has to happen.
    /// Read back out of the product rather than recomputed as `design` did it.
    #[test]
    fn each_arm_is_the_stretch_of_product_next_to_the_insert() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let d = design_into(&v, &filler(600, 7));
        let (s, e) = d.insert_at;
        let seq = &d.plasmid.seq;

        assert_eq!(d.forward.tail, seq[s - ARM..s], "the forward tail must copy the bases before the insert");
        // The product is circular and the insert ends at its end, so the
        // bases "after" the insert are the ones it closes onto at position 0.
        assert_eq!(e, seq.len());
        assert_eq!(
            d.reverse.tail,
            dna::revcomp(&seq[..ARM]),
            "the reverse tail must copy the bases after the insert, on the other strand"
        );
    }

    /// The whole reason this takes a `Piece`: an overhang sits on one strand
    /// only, so an arm measured off the duplex is wrong by the overhang.
    ///
    /// PstI leaves a four-base 3' overhang, so the strand the forward primer
    /// copies protrudes four bases past the stretch both strands share.
    ///
    /// Note the strands are the same *length* here — a circle cut once cuts
    /// each strand once — so comparing lengths cannot find this. What matters
    /// is that they cover different bases, which is why the duplex ends four
    /// bases before the top strand does.
    #[test]
    fn an_overhang_moves_the_arm_and_the_duplex_is_the_wrong_place_to_measure() {
        let v = cut_with(&["PstI"]);
        assert_eq!(v.right.seq.len(), 4, "PstI should leave four single-stranded bases");
        assert!(
            v.top.ends_with(&v.right.seq),
            "a 3' overhang protrudes on the strand the forward primer copies"
        );

        let d = design_into(&v, &filler(600, 11));
        let duplex_end = v.top.len() - v.right.seq.len();
        let off_by_overhang = v.top[duplex_end - ARM..duplex_end].to_vec();
        assert_ne!(
            d.forward.tail, off_by_overhang,
            "measuring the arm off the duplex must not accidentally agree"
        );
        assert_eq!(d.forward.tail, v.top[v.top.len() - ARM..]);
    }

    /// The product must be the molecule restriction cloning would have made,
    /// or the two methods disagree about what the plasmid is.
    #[test]
    fn the_product_is_the_molecule_ligation_would_have_given() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let insert = filler(600, 3);
        let d = design_into(&v, &insert);

        assert!(d.plasmid.circular);
        assert_eq!(d.plasmid.seq.len(), v.top.len() + insert.len());
        assert_eq!(&d.plasmid.seq[..v.top.len()], &v.top[..], "the vector's strand comes first");
        assert_eq!(&d.plasmid.seq[v.top.len()..], &insert[..], "then the insert, with no scar");
    }

    /// A vector is chosen for what is on it, so the product must still say so.
    #[test]
    fn the_product_keeps_the_vectors_annotations_and_names_the_insert() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let d = design_into(&v, &filler(600, 5));
        assert!(
            d.plasmid.features.iter().any(|f| f.label.contains("bla") || f.label.contains("Amp")),
            "the resistance marker the vector was chosen for must survive"
        );
        let ins = d.plasmid.features.iter().find(|f| f.label == "gfp").unwrap();
        // Ori writes a feature that runs to the end of a circle as ending at
        // 0, the same as `assembly` and `ligate` do.
        assert_eq!((ins.start, ins.end), (d.insert_at.0, 0));
    }

    /// Two different ends mean one orientation, which is the method's selling
    /// point — so the one case where that fails has to be said out loud.
    #[test]
    fn identical_ends_are_warned_about_because_the_insert_can_then_go_in_backwards() {
        let two = cut_with(&["EcoRI", "BamHI"]);
        let d = design_into(&two, &filler(600, 9));
        assert_ne!(d.arms.0, d.arms.1);
        assert!(
            !d.warnings.iter().any(|w| w.contains("either way round")),
            "two different ends: nothing to warn about"
        );

        // A vector whose two ends read alike, built by hand: no digest of
        // pBR322 gives one.
        let arm = filler(ARM, 21);
        let mut top = arm.clone();
        top.extend(filler(400, 22));
        top.extend(&arm);
        let blunt =
            ligate::End { kind: enzymes::Overhang::Blunt, seq: vec![], enzyme: "SmaI" };
        let same = ligate::Piece {
            bottom: dna::revcomp(&top),
            left: blunt.clone(),
            right: blunt,
            from: 0,
            features: vec![],
            shift: top.len(),
            top,
        };
        let d = design_into(&same, &filler(600, 23));
        assert_eq!(d.arms.0, d.arms.1);
        assert!(d.warnings.iter().any(|w| w.contains("either way round")), "{:?}", d.warnings);
    }

    /// A single-enzyme cut re-closes empty, which is where a plate of
    /// background colonies comes from.
    #[test]
    fn a_vector_that_closes_on_itself_says_so() {
        let one = cut_with(&["EcoRI"]);
        assert!(one.self_closes());
        let d = design_into(&one, &filler(600, 13));
        assert!(
            d.warnings.iter().any(|w| w.contains("close again with no insert")),
            "{:?}",
            d.warnings
        );

        let two = cut_with(&["EcoRI", "BamHI"]);
        assert!(!two.self_closes());
        let d = design_into(&two, &filler(600, 13));
        assert!(!d.warnings.iter().any(|w| w.contains("close again")));
    }

    /// Re-amplifying something that already carries the vector's end is the
    /// quiet failure: the product gains fifteen bases and nothing says so.
    #[test]
    fn an_insert_that_already_carries_an_arm_is_caught() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let plain = design_into(&v, &filler(600, 17));
        assert!(plain.warnings.iter().all(|w| !w.contains("twice")));

        let mut doubled = plain.arms.0.clone();
        doubled.extend(filler(600, 17));
        let d = design_into(&v, &doubled);
        assert!(d.warnings.iter().any(|w| w.contains("those bases twice")), "{:?}", d.warnings);
    }

    /// What gets ordered is the tail plus the annealing part, and the Tm
    /// quoted is the annealing part's: the tail does not anneal to the
    /// template in the PCR that makes the insert.
    #[test]
    fn the_ordered_primer_is_the_tail_plus_what_anneals() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let insert = filler(600, 19);
        let d = design_into(&v, &insert);

        assert_eq!(d.forward.seq(), [d.forward.tail.clone(), d.forward.anneal.clone()].concat());
        assert!(insert.starts_with(&d.forward.anneal), "the forward primer must anneal to the insert");
        assert!(
            dna::revcomp(&insert).starts_with(&d.reverse.anneal),
            "the reverse primer must anneal to the insert's other strand"
        );
        assert!(d.forward.len() > ARM && d.reverse.len() > ARM);
        assert_eq!(d.primer_lens(), (d.forward.len(), d.reverse.len()));
    }

    #[test]
    fn what_it_refuses() {
        let v = cut_with(&["EcoRI", "BamHI"]);
        let cond = TmConditions::default();
        let d = |ins: &[u8], arm: usize| design(&v, ins, "x", "p", arm, 60.0, cond);

        assert!(d(&filler(600, 1), 5).unwrap_err().0.contains("arms must be"));
        assert!(d(&filler(600, 1), 99).unwrap_err().0.contains("arms must be"));
        assert!(d(&filler(10, 1), ARM).unwrap_err().0.contains("at least"));
        let withn = b"ACGTNACGT".repeat(10);
        assert!(d(&withn, ARM).unwrap_err().0.contains("can't be amplified"));
    }
}

#[cfg(test)]
mod reads_as_english {
    //! The verdict as somebody reads it, asserted whole. Every number here has
    //! at some point been right inside a sentence that was wrong.

    use super::*;
    use crate::enzymes;
    use crate::ligate;

    #[test]
    fn the_verdict_for_a_real_vector_and_a_real_gene() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "pBR322").unwrap();
        let es: Vec<_> = ["EcoRI", "BamHI"].iter().map(|n| enzymes::Enzyme::by_name(n).unwrap()).collect();
        let vector = ligate::cut(&p, &es).into_iter().max_by_key(|x| x.len()).unwrap();
        // tet out of the same plasmid, as something real to put in.
        let insert = p.subseq(86, 1276);

        let d = design(&vector, &insert, "tet", "pBR322-tet", ARM, 60.0, TmConditions::default())
            .unwrap();
        let (f, r) = d.primer_lens();
        assert_eq!(
            d.verdict(),
            format!(
                "1190 bp insert into {} bp of cut vector, one way round only: order two primers of {f} and {r} bases, carrying 15 bases of the vector's own ends.",
                vector.top.len()
            )
        );
        assert!(d.plasmid.description.starts_with("In-Fusion of tet (1190 bp) into"));
        assert!(d.plasmid.description.contains("EcoRI"), "{}", d.plasmid.description);
    }
}
