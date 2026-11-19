//! Turning a molecule round: where base 1 sits, and which strand is the top.
//!
//! Two operations every cloner needs and neither of which is an edit to the
//! DNA — the same molecule comes out, written down differently:
//!
//! - **[`rotate`]**: make some other base number 1. A circular plasmid has no
//!   real beginning, so two maps of the same construct can disagree entirely
//!   about coordinates; turning one until a known feature starts at 1 is how
//!   they are compared, and how a construct is written down for somebody else.
//! - **[`flip`]**: read the other strand as the top one. A fragment cloned the
//!   wrong way round, a gene that came out antisense: the molecule is right,
//!   the orientation it is recorded in is not.
//!
//! What makes these honest is that **every feature has to come out saying the
//! same thing**. The bases a feature covers must be the same bases afterwards
//! (reverse-complemented, for a flip), its reading frame must still begin
//! where it began, and a feature that ends up straddling the new origin has to
//! be written as straddling it rather than silently clipped. The tests check
//! exactly that, by reading each feature's sequence back out of the result
//! rather than by comparing coordinates.

use crate::dna;
use crate::plasmid::{Plasmid, Strand};

/// Why a molecule could not be turned round.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrientError {
    /// A linear molecule has a first base already: moving it would be cutting
    /// the molecule somewhere and joining it somewhere else, which is an edit.
    NotCircular,
    Empty,
    /// The position given is not a base of this molecule.
    OutOfRange,
}

impl std::fmt::Display for OrientError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            OrientError::NotCircular => write!(f, "only a circular molecule can be turned: a linear one already has a first base"),
            OrientError::Empty => write!(f, "there is no sequence"),
            OrientError::OutOfRange => write!(f, "that position is not in this molecule"),
        }
    }
}

/// Make `at` (0-based) the first base, turning the plasmid under its features.
///
/// Circular only. Every feature moves with the sequence, keeping the bases it
/// covered; one that now straddles the origin is written the way the formats
/// write such a feature, with its start after its end.
pub fn rotate(p: &Plasmid, at: usize) -> Result<Plasmid, OrientError> {
    let n = p.len();
    if n == 0 {
        return Err(OrientError::Empty);
    }
    if !p.circular {
        return Err(OrientError::NotCircular);
    }
    if at >= n {
        return Err(OrientError::OutOfRange);
    }
    let mut out = p.clone();
    out.seq = [&p.seq[at..], &p.seq[..at]].concat();
    for f in &mut out.features {
        f.start = (f.start + n - at) % n;
        // `end` is exclusive and may legitimately be `n` (a feature ending on
        // the last base), so it is moved as a point one past the last base and
        // kept in 1..=n rather than 0..n — a feature of zero length is not the
        // same thing as a feature of the whole molecule.
        let last = (f.end + n - 1) % n;
        f.end = (last + n - at) % n + 1;
    }
    Ok(out)
}

/// Read the other strand as the top one: the sequence is reverse-complemented
/// and every feature moves with it, swapping strand.
///
/// Works on either topology. A feature that ran through the origin of a
/// circular molecule still does afterwards, at the mirrored place.
pub fn flip(p: &Plasmid) -> Plasmid {
    let n = p.len();
    let mut out = p.clone();
    out.seq = dna::revcomp(&p.seq);
    if n == 0 {
        return out;
    }
    for f in &mut out.features {
        // A feature over [start, end) becomes the mirror of the same bases:
        // the base at i is at n-1-i afterwards, so the span that ended one
        // past `end - 1` now starts at `n - end`.
        let last = (f.end + n - 1) % n; // last base, inclusive
        let new_start = (n - 1 - last) % n;
        let new_last = (n - 1 - f.start) % n;
        f.start = new_start;
        f.end = new_last + 1;
        f.strand = match f.strand {
            Strand::Forward => Strand::Reverse,
            Strand::Reverse => Strand::Forward,
            Strand::None => Strand::None,
        };
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enzymes;
    use crate::plasmid::Feature;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    /// The point of the whole module: the molecule is the same afterwards.
    /// Checked by reading every feature's bases back out of the result, which
    /// is the thing coordinates are only a claim about.
    #[test]
    fn rotating_keeps_every_feature_over_its_own_bases() {
        let p = pbr322();
        let before: Vec<Vec<u8>> = p.features.iter().map(|f| p.feature_seq(f)).collect();
        for at in [1, 500, 2180, 4360] {
            let r = rotate(&p, at).unwrap();
            assert_eq!(r.len(), p.len());
            assert_eq!(r.features.len(), p.features.len());
            let after: Vec<Vec<u8>> = r.features.iter().map(|f| r.feature_seq(f)).collect();
            assert_eq!(after, before, "a feature's bases changed when rotated to {at}");
            // And the ring itself is the same ring, read from `at`.
            assert_eq!(r.seq, [&p.seq[at..], &p.seq[..at]].concat());
        }
    }

    /// Rotating is reversible, and rotating by nothing changes nothing.
    #[test]
    fn rotating_there_and_back_is_where_you_started() {
        let p = pbr322();
        let n = p.len();
        assert_eq!(rotate(&p, 0).unwrap(), p);
        for at in [1, 777, 4000] {
            let there = rotate(&p, at).unwrap();
            let back = rotate(&there, n - at).unwrap();
            assert_eq!(back.seq, p.seq);
            // Sorted by coordinates alone: Strand has no order, and the
            // strands are checked by the flip tests anyway.
            let mut a: Vec<_> = back.features.iter().map(|f| (f.start, f.end)).collect();
            let mut b: Vec<_> = p.features.iter().map(|f| (f.start, f.end)).collect();
            a.sort();
            b.sort();
            assert_eq!(a, b, "a round trip moved a feature");
        }
    }

    /// Where the enzymes cut moves with the sequence, and no site appears or
    /// vanishes — a site that spans the old origin is the awkward one.
    #[test]
    fn rotating_moves_the_cut_sites_and_loses_none() {
        let p = pbr322();
        let eco = enzymes::Enzyme::by_name("EcoRI").unwrap();
        let before = enzymes::find_sites(&p.seq, true, eco).len();
        for at in [1, 4359, 4360] {
            let r = rotate(&p, at).unwrap();
            assert_eq!(enzymes::find_sites(&r.seq, true, eco).len(), before, "rotated to {at}");
        }
    }

    /// A linear molecule has a first base already; saying otherwise would be
    /// an edit dressed up as a view.
    #[test]
    fn a_linear_molecule_refuses_to_be_turned() {
        let mut p = pbr322();
        p.circular = false;
        assert_eq!(rotate(&p, 10), Err(OrientError::NotCircular));
        assert_eq!(rotate(&pbr322(), 4361), Err(OrientError::OutOfRange));
    }

    /// Flipping gives the other strand's reading of the same molecule: each
    /// feature covers the reverse complement of the bases it covered, and has
    /// changed strand.
    #[test]
    fn flipping_gives_each_feature_the_other_strand() {
        let p = pbr322();
        let before: Vec<Vec<u8>> = p.features.iter().map(|f| p.feature_seq(f)).collect();
        let q = flip(&p);
        assert_eq!(q.len(), p.len());
        assert_eq!(q.seq, dna::revcomp(&p.seq));
        for (i, f) in q.features.iter().enumerate() {
            // `feature_seq` already reads a reverse feature on its own strand,
            // so a gene's own sequence — and its protein — is untouched.
            assert_eq!(q.feature_seq(f), before[i], "feature {} reads differently after a flip", f.label);
        }
        let strands_swapped = p
            .features
            .iter()
            .zip(&q.features)
            .all(|(a, b)| match a.strand {
                Strand::Forward => b.strand == Strand::Reverse,
                Strand::Reverse => b.strand == Strand::Forward,
                Strand::None => b.strand == Strand::None,
            });
        assert!(strands_swapped);
    }

    /// Flipping twice is where you started, bases and features alike.
    #[test]
    fn flipping_twice_is_where_you_started() {
        let p = pbr322();
        let q = flip(&flip(&p));
        assert_eq!(q.seq, p.seq);
        let a: Vec<_> = q.features.iter().map(|f| (f.start, f.end, f.strand, f.label.clone())).collect();
        let b: Vec<_> = p.features.iter().map(|f| (f.start, f.end, f.strand, f.label.clone())).collect();
        assert_eq!(a, b);
    }

    /// A gene's protein is the thing a flip must not touch.
    #[test]
    fn a_genes_protein_survives_a_flip() {
        let p = pbr322();
        let q = flip(&p);
        for (a, b) in p.features.iter().zip(&q.features).filter(|(a, _)| a.kind == "CDS") {
            assert_eq!(dna::translate(&q.feature_seq(b)), dna::translate(&p.feature_seq(a)), "{}", a.label);
        }
    }

    /// The awkward case both ways: a feature that runs through the origin.
    #[test]
    fn a_feature_through_the_origin_stays_whole() {
        let mut p = Plasmid {
            name: "x".into(),
            description: String::new(),
            seq: b"AAAACCCCGGGGTTTTACGT".to_vec(),
            circular: true,
            features: vec![Feature {
                kind: "misc_feature".into(),
                label: "wrapped".into(),
                start: 17, // runs 17,18,19,0,1,2
                end: 3,
                strand: Strand::Forward,
                qualifiers: vec![],
            }],
        };
        p.features[0].qualifiers.push(("label".into(), "wrapped".into()));
        let bases = p.feature_seq(&p.features[0]);
        assert_eq!(bases, b"CGTAAA".to_vec());

        // Rotated so the feature no longer wraps.
        let r = rotate(&p, 17).unwrap();
        assert_eq!(r.feature_seq(&r.features[0]), bases);
        assert_eq!((r.features[0].start, r.features[0].end), (0, 6));

        // Rotated so it wraps differently.
        let r2 = rotate(&p, 19).unwrap();
        assert_eq!(r2.feature_seq(&r2.features[0]), bases);

        // And flipped: the same bases, read the other way.
        let q = flip(&p);
        assert_eq!(q.feature_seq(&q.features[0]), bases);
        assert_eq!(q.features[0].strand, Strand::Reverse);
    }
}
