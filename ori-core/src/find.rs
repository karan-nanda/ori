//! Motif search: where does this sequence occur?
//!
//! Two searches, because people arrive with two different things in hand.
//! [`find_dna`] takes bases — a tag, a Shine-Dalgarno sequence, a degenerate
//! consensus like `TATAWAW` — and reads both strands, through the origin on a
//! circular molecule, with a mismatch budget. [`find_protein`] takes residues
//! and reads all six frames, which is how you find a His tag or an active-site
//! motif in a plasmid nobody has annotated.
//!
//! Coordinates come out the same way they do everywhere else in `ori-core`:
//! half-open on the top strand, `end` in `1..=n`, and `end <= start` when the
//! match runs through the origin.

use crate::dna;
use crate::plasmid::Strand;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Match {
    pub start: usize,
    pub end: usize,
    /// Which strand the motif reads 5'->3' on.
    pub strand: Strand,
    /// How many positions didn't match. Always 0 for a protein search.
    pub mismatches: usize,
}

/// Cap on the mismatch budget. A pattern allowed to miss most of itself
/// matches everywhere, which is the same as matching nothing.
pub const MAX_MISMATCHES: usize = 5;

/// Keep `end` in `1..=n`, so `end <= start` means (and only means) that the
/// range runs through the origin.
fn norm_end(n: usize, end: usize) -> usize {
    let e = end % n;
    if e == 0 { n } else { e }
}

/// Find `pattern` on both strands. The pattern may use IUPAC ambiguity codes
/// (`N`, `R`, `W`, …); the sequence may not — an `N` in the *sequence* counts
/// as a mismatch rather than matching everything, the same way
/// [`crate::enzymes::find_sites`] treats it.
///
/// On a circular sequence the search runs through the origin. A palindromic
/// pattern is reported once, not twice, since both strands read it identically.
pub fn find_dna(seq: &[u8], circular: bool, pattern: &[u8], max_mismatches: usize) -> Vec<Match> {
    let n = seq.len();
    let pat = dna::clean(pattern);
    let m = pat.len();
    if m == 0 || n == 0 || m > n || !pat.iter().all(|b| b"ACGTURYSWKMBDHVN".contains(b)) {
        return vec![];
    }
    let budget = max_mismatches.min(MAX_MISMATCHES);
    let rc = dna::revcomp(&pat);
    // Reading the reverse strand is reading revcomp(pattern) along the top one,
    // so the footprint is the same [pos, pos+m) either way and needs no mapping.
    let palindromic = rc == pat;
    let last = if circular { n } else { n - m + 1 };
    let at = |i: usize| seq[i % n];

    let mut out = Vec::new();
    for pos in 0..last {
        for (probe, strand) in [(&pat, Strand::Forward), (&rc, Strand::Reverse)] {
            if strand == Strand::Reverse && palindromic {
                continue;
            }
            let mm = (0..m).filter(|&i| !dna::iupac_matches(probe[i], at(pos + i))).count();
            if mm <= budget {
                out.push(Match { start: pos, end: norm_end(n, pos + m), strand, mismatches: mm });
            }
        }
    }
    out.sort_by_key(|h| (h.start, h.end, h.mismatches));
    out
}

/// Map a strand-local half-open range onto top-strand coordinates.
///
/// `st` is in `0..n` and `en` may run past `n`, which is how a match through
/// the origin arrives here.
fn to_top(n: usize, st: usize, en: usize, strand: Strand) -> (usize, usize) {
    let (start, end) = match strand {
        // Reverse-strand [st, en) covers top-strand [n - en, n - st).
        Strand::Reverse => ((2 * n - en) % n, n - st),
        _ => (st % n, en),
    };
    (start, norm_end(n, end))
}

/// Find a peptide in any of the six reading frames.
///
/// `X` in the query matches any residue, and `*` matches a stop codon, so
/// `HHHHHH` finds a His tag and `GXGXXG` finds a P-loop. Nothing is assumed
/// about annotation: this reads the DNA itself, which is the point — the
/// sequences where you most need to find a motif are the ones with no features
/// on them.
///
/// A codon with an ambiguous base translates to `X`, and since `X` in the
/// *query* is the wildcard, such a codon matches only an explicit query `X`.
pub fn find_protein(seq: &[u8], circular: bool, peptide: &[u8]) -> Vec<Match> {
    let n = seq.len();
    let pep: Vec<u8> = peptide
        .iter()
        .filter(|b| b.is_ascii_alphabetic() || **b == b'*')
        .map(|b| b.to_ascii_uppercase())
        .collect();
    let m = pep.len();
    // A peptide longer than the molecule can't be in it, and the guard is also
    // what keeps a match from wrapping past its own start below.
    if m == 0 || n < 3 * m {
        return vec![];
    }

    let mut out = Vec::new();
    for strand in [Strand::Forward, Strand::Reverse] {
        let s = if strand == Strand::Forward { seq.to_vec() } else { dna::revcomp(seq) };
        // Two copies let a frame read through the origin; starts are then kept
        // to the first copy so each match is found exactly once.
        let text = if circular { [&s[..], &s[..]].concat() } else { s };
        for frame in 0..3 {
            let aas: Vec<u8> =
                text[frame..].as_chunks::<3>().0.iter().map(|c| dna::translate_codon(c)).collect();
            for k in 0..aas.len().saturating_sub(m - 1) {
                if !(0..m).all(|j| pep[j] == b'X' || pep[j] == aas[k + j]) {
                    continue;
                }
                let (st, en) = (frame + 3 * k, frame + 3 * (k + m));
                if st < n {
                    let (start, end) = to_top(n, st, en, strand);
                    out.push(Match { start, end, strand, mismatches: 0 });
                }
            }
        }
    }
    out.sort_by_key(|h| (h.start, h.end));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn spans(hits: &[Match]) -> Vec<(usize, usize, Strand)> {
        hits.iter().map(|h| (h.start, h.end, h.strand)).collect()
    }

    #[test]
    fn finds_a_motif_on_both_strands() {
        //          0123456789
        let seq = b"TTGAATTCTTGAATTCAA";
        // EcoRI's site is palindromic, so each occurrence is reported once.
        let hits = find_dna(seq, false, b"GAATTC", 0);
        assert_eq!(spans(&hits), vec![(2, 8, Strand::Forward), (10, 16, Strand::Forward)]);

        // A non-palindromic motif: present forward at 2, and its reverse
        // complement (GGTCTC -> GAGACC) is not here at all.
        let seq = b"AAGGTCTCAAGAGACCAA";
        let hits = find_dna(seq, false, b"GGTCTC", 0);
        assert_eq!(spans(&hits), vec![(2, 8, Strand::Forward), (10, 16, Strand::Reverse)]);
    }

    #[test]
    fn iupac_codes_and_a_mismatch_budget() {
        let seq = b"CCTATAAAACC";
        // TATAWAW: W is A or T, so this is a real consensus match.
        assert_eq!(spans(&find_dna(seq, false, b"TATAWAW", 0)), vec![(2, 9, Strand::Forward)]);
        // One base off (TATAAA[T] against TATAAA[A]): nothing at 0 mismatches,
        // found at 1.
        assert!(find_dna(seq, false, b"TATAAAT", 0).is_empty());
        let hits = find_dna(seq, false, b"TATAAAT", 1);
        assert_eq!(hits.len(), 1);
        assert_eq!((hits[0].start, hits[0].mismatches), (2, 1));

        // An N in the *sequence* is a mismatch, not a free pass: it is not
        // known to be anything, and reporting it as a match would be a claim
        // about a base nobody has read.
        assert!(find_dna(b"CCGANTTCGG", false, b"GAATTC", 0).is_empty());
        assert_eq!(find_dna(b"CCGANTTCGG", false, b"GAATTC", 1).len(), 1);

        // The budget is capped, and a pattern that isn't DNA finds nothing.
        assert!(find_dna(b"ACGTACGT", false, b"ACGT", 99).len() <= 8);
        assert!(find_dna(b"ACGTACGT", false, b"ACGZ", 0).is_empty());
        assert!(find_dna(b"ACGT", false, b"ACGTACGT", 0).is_empty());
    }

    #[test]
    fn a_match_through_the_origin() {
        // TTC...GAA reads GAATTC across the origin, as in enzymes::find_sites.
        let seq = b"TTCAAAAAAAGAA";
        assert!(find_dna(seq, false, b"GAATTC", 0).is_empty());
        let hits = find_dna(seq, true, b"GAATTC", 0);
        assert_eq!(spans(&hits), vec![(10, 3, Strand::Forward)]);
        // end <= start is the wrap, and the region really is the motif.
        let p = Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: seq.to_vec(),
            circular: true,
            features: vec![],
        };
        assert_eq!(p.subseq(hits[0].start, hits[0].end), b"GAATTC");
    }

    #[test]
    fn a_peptide_in_any_frame() {
        // MKPG* in frame 0, and the same protein on the reverse strand.
        let fwd = b"CCCATGAAACCCGGGTAACC";
        let hits = find_protein(fwd, false, b"MKPG");
        assert_eq!(spans(&hits), vec![(3, 15, Strand::Forward)]);
        assert_eq!(dna::translate(&fwd[3..15]), "MKPG");

        let rc = dna::revcomp(fwd);
        let hits = find_protein(&rc, false, b"MKPG");
        assert_eq!(spans(&hits), vec![(rc.len() - 15, rc.len() - 3, Strand::Reverse)]);
        // The footprint, read on the strand the hit is on, is the peptide.
        assert_eq!(dna::translate(&dna::revcomp(&rc[hits[0].start..hits[0].end])), "MKPG");

        // X is the wildcard, * matches a stop, and a peptide longer than the
        // sequence finds nothing.
        assert_eq!(find_protein(fwd, false, b"MXPG").len(), 1);
        assert_eq!(find_protein(fwd, false, b"MKPG*").len(), 1);
        assert!(find_protein(fwd, false, b"MWPG").is_empty());
        assert!(find_protein(b"ATGAAA", false, b"MKPGMKPG").is_empty());
    }

    #[test]
    fn a_peptide_through_the_origin() {
        // ATG CCC | origin | GGG AAA: the codons run across the join.
        let seq = b"GGGAAACCCCCCCCCATGCCC";
        let n = seq.len();
        assert!(find_protein(seq, false, b"MPGK").is_empty());
        let hits = find_protein(seq, true, b"MPGK");
        assert_eq!(spans(&hits), vec![(15, 6, Strand::Forward)]);
        // Reading it as a circle gives the peptide back.
        let wrapped: Vec<u8> = [&seq[15..], &seq[..6]].concat();
        assert_eq!(dna::translate(&wrapped), "MPGK");
        assert_eq!(hits[0].start, n - 6);
    }

    #[test]
    fn real_motifs_in_pbr322() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();

        // A peptide taken out of each annotated CDS is found again, in the
        // right place and on the right strand, with nothing but the DNA.
        for f in p.features.iter().filter(|f| f.kind == "CDS") {
            let prot = dna::translate(&p.feature_seq(f));
            let window = &prot.as_bytes()[10..22]; // 12 aa: unique in 4.3 kb
            let hits = find_protein(&p.seq, p.circular, window);
            let want = match f.strand {
                Strand::Reverse => (f.end - 66, f.end - 30),
                _ => (f.start + 30, f.start + 66),
            };
            assert!(
                hits.iter().any(|h| (h.start, h.end) == want && h.strand == f.strand),
                "{} ({:?}): wanted {want:?}, got {:?}",
                f.label,
                f.strand,
                spans(&hits)
            );
        }

        // pBR322's single BsaI site, found as DNA on whichever strand it reads.
        let bsai = find_dna(&p.seq, p.circular, b"GGTCTC", 0);
        assert_eq!(bsai.len(), 1);
        let sites = crate::enzymes::find_sites(&p.seq, p.circular, crate::enzymes::Enzyme::by_name("BsaI").unwrap());
        assert_eq!(sites.len(), 1);
        assert_eq!(bsai[0].start, sites[0].site_start);
    }
}
