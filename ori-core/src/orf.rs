//! Open reading frame finder (ATG..stop) in all six frames.
//!
//! Circular plasmids: an ORF may run through the origin. We scan the
//! sequence written three times (`SSS`) and only keep ORFs whose start
//! falls in the middle copy, so every ORF has a full plasmid length of
//! context upstream (to find the previous stop) and downstream.

use crate::dna;
use crate::plasmid::Strand;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Orf {
    /// Half-open on the top strand; `end <= start` means it wraps the origin.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Amino acids, excluding the stop codon.
    pub aa_len: usize,
}

/// Longest ORFs (first ATG after an in-frame stop) of at least `min_aa`
/// codons, sorted by start.
pub fn find_orfs(seq: &[u8], circular: bool, min_aa: usize) -> Vec<Orf> {
    let n = seq.len();
    let mut out = Vec::new();
    for strand in [Strand::Forward, Strand::Reverse] {
        let s = if strand == Strand::Forward { seq.to_vec() } else { dna::revcomp(seq) };
        // Strand-local (st, en): 0 <= st < n, st < en <= st + n (en > n => wrapped).
        for (st, en) in scan(&s, circular, min_aa) {
            let (start, end) = match strand {
                Strand::Forward => (st, if en > n { en - n } else { en }),
                // Reverse-strand [st, en) is top-strand [n - en, n - st).
                _ => ((2 * n - en) % n, n - st),
            };
            // Convention: end in 1..=n; the ORF wraps iff end <= start.
            out.push(Orf { start, end, strand, aa_len: (en - st) / 3 - 1 });
        }
    }
    out.sort_by_key(|o| (o.start, o.end));
    out
}

/// Returns ORFs as strand-local (start, end) with end possibly > n (wrapped).
fn scan(s: &[u8], circular: bool, min_aa: usize) -> Vec<(usize, usize)> {
    let n = s.len();
    let (text, lo, hi) = if circular {
        let mut t = Vec::with_capacity(3 * n);
        for _ in 0..3 {
            t.extend_from_slice(s);
        }
        (t, n, 2 * n)
    } else {
        (s.to_vec(), 0, n)
    };

    let mut out = Vec::new();
    for frame in 0..3 {
        // In linear mode, an ATG before any stop is still a valid start.
        let mut open: Option<usize> = None;
        let mut seen_stop = !circular;
        let mut i = frame;
        while i + 3 <= text.len() {
            let c = &text[i..i + 3];
            if dna::is_stop(c) {
                if let Some(st) = open.take() {
                    let end = i + 3;
                    let aa = (end - st) / 3 - 1;
                    // ORFs longer than the plasmid itself are artefacts of the tripling.
                    if (lo..hi).contains(&st) && aa >= min_aa && end - st <= n {
                        out.push((st - lo, end - lo));
                    }
                }
                seen_stop = true;
            } else if open.is_none() && seen_stop && dna::is_start(c) {
                open = Some(i);
            }
            i += 3;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_forward_orf() {
        //            0   ATG at 3 ............ stop TAA ends at 18
        let seq = b"CCCATGAAACCCGGGTAACC";
        let orfs = find_orfs(seq, false, 3);
        assert_eq!(orfs, vec![Orf { start: 3, end: 18, strand: Strand::Forward, aa_len: 4 }]);
    }

    #[test]
    fn reverse_orf_maps_to_top_strand() {
        let fwd = b"CCCATGAAACCCGGGTAACC";
        let rc = dna::revcomp(fwd);
        let orfs = find_orfs(&rc, false, 3);
        assert_eq!(orfs.len(), 1);
        let o = orfs[0];
        assert_eq!(o.strand, Strand::Reverse);
        assert_eq!((o.start, o.end), (rc.len() - 18, rc.len() - 3));
        // Reading the region on the bottom strand gives back the ORF.
        assert_eq!(dna::translate(&dna::revcomp(&rc[o.start..o.end])), "MKPG*");
    }

    #[test]
    fn nested_atg_is_not_reported_separately() {
        let seq = b"TAAATGATGAAAATGCCCTAG";
        let orfs: Vec<_> = find_orfs(seq, false, 1).into_iter().filter(|o| o.strand == Strand::Forward).collect();
        assert_eq!(orfs.len(), 1);
        assert_eq!(orfs[0].start, 3);
    }

    #[test]
    fn orf_through_origin() {
        // idx:     0     6    11 14
        let seq = b"GGGTAACCCCCTGAATGCCC";
        // In-frame stop TGA at 11, ATG at 14, then CCC | origin | GGG TAA.
        // => ATG CCC GGG TAA: starts at 14, ends at 6 after wrapping, 3 aa.
        let orfs = find_orfs(seq, true, 3);
        let o = orfs.iter().find(|o| o.strand == Strand::Forward).expect("wrapping ORF found");
        assert_eq!(*o, Orf { start: 14, end: 6, strand: Strand::Forward, aa_len: 3 });
        // Linear: the same ORF is cut off by the end of the sequence.
        assert!(find_orfs(seq, false, 3).iter().all(|o| o.start != 14));
    }

    #[test]
    fn pbr322_tet_and_bla_found() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = crate::plasmid::Plasmid::parse(data, "x").unwrap();
        let orfs = find_orfs(&p.seq, true, 100);
        for f in p.features.iter().filter(|f| f.kind == "CDS" && (f.label == "tet" || f.label == "bla")) {
            assert!(
                orfs.iter().any(|o| o.end == f.end && o.strand == f.strand || o.start == f.start && o.strand == f.strand),
                "annotated CDS {} ({}..{} {:?}) not recovered",
                f.label,
                f.start,
                f.end,
                f.strand
            );
        }
    }
}
