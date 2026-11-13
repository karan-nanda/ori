//! Codon optimisation: rewrite a coding sequence in the codons a host reads
//! most, without changing one residue of the protein.
//!
//! This is the other half of what [`crate::dna::Host`] is for. Domestication
//! uses the tables to break a tie — of the synonyms that clear an enzyme site,
//! take the one the host likes. Here the tables *are* the decision: every
//! codon with a choice is written as the host's favourite, which is what
//! people mean by optimising a gene for expression.
//!
//! What it deliberately does not do:
//!
//! - **Touch the stop codon.** TAA, TAG and TGA are synonyms in the genetic
//!   code's sense, but a stop is not a residue and swapping one is a change to
//!   termination, not to translation speed. It is left exactly as written.
//! - **Avoid enzyme sites.** Rewriting codons can create a site, and whether
//!   that matters depends on the molecule around the gene, which this function
//!   never sees. [`crate::domesticate`] is the tool for that, and it runs on
//!   the result: optimise, then domesticate against the enzymes you care about.
//! - **Smooth anything out.** Real optimisation services also flatten GC,
//!   break up repeats and avoid hairpins. This is the codon-usage part only,
//!   and [`Rewrite::cai_after`] is the number it actually improves.

use crate::dna::{self, Host};

/// One codon rewritten.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CodonChange {
    /// 0-based index of the codon within the coding sequence.
    pub index: usize,
    pub from: [u8; 3],
    pub to: [u8; 3],
    /// The amino acid both codons encode. Unchanged, by construction.
    pub aa: u8,
}

impl CodonChange {
    /// 1-based residue number, as a mutation would be written.
    pub fn residue(&self) -> usize {
        self.index + 1
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Rewrite {
    /// The rewritten coding sequence. Substitutions only, so it is the same
    /// length as the input and every annotation keeps its coordinates.
    pub seq: Vec<u8>,
    pub changes: Vec<CodonChange>,
    /// Codon adaptation index before and after. None when the sequence has no
    /// codon that could be scored — see [`cai`].
    pub cai_before: Option<f64>,
    pub cai_after: Option<f64>,
}

impl Rewrite {
    pub fn is_empty(&self) -> bool {
        self.changes.is_empty()
    }

    /// Bases that differ from the input.
    pub fn changed_bases(&self) -> usize {
        self.changes.iter().map(|c| (0..3).filter(|&i| c.from[i] != c.to[i]).count()).sum()
    }
}

/// Codon adaptation index: the geometric mean of how close each codon is to
/// the host's favourite for the same amino acid (Sharp & Li, 1987).
///
/// 1.0 means every codon is the preferred one. Codons with no choice to make
/// are left out, as the original definition leaves them out: the three stops,
/// and Met and Trp, which have one codon each. A codon with an ambiguous base
/// is skipped too, since it names no amino acid. None when that leaves
/// nothing — a sequence of nothing but ATG has no adaptation to index.
pub fn cai(seq: &[u8], host: &Host) -> Option<f64> {
    let mut sum = 0.0;
    let mut n = 0u32;
    for codon in seq.as_chunks::<3>().0 {
        let aa = dna::translate_codon(codon);
        if aa == b'X' || aa == b'*' || dna::synonyms(codon).len() < 2 {
            continue;
        }
        let w = host.relative_codon_usage(codon);
        if w <= 0.0 {
            continue;
        }
        sum += w.ln();
        n += 1;
    }
    (n > 0).then(|| (sum / n as f64).exp())
}

/// Rewrite every codon that has a better synonym in this host.
///
/// `seq` is a coding sequence read 5'->3' in frame, as
/// [`crate::plasmid::Plasmid::feature_seq`] returns one. A trailing one or two
/// bases — a CDS clipped mid-codon — are copied through untouched, since
/// their frame is unknown and guessing at it is how you break a protein.
pub fn optimize(seq: &[u8], host: &Host) -> Rewrite {
    let mut out = seq.to_vec();
    let mut changes = Vec::new();
    for (index, codon) in seq.as_chunks::<3>().0.iter().enumerate() {
        let aa = dna::translate_codon(codon);
        if aa == b'X' || aa == b'*' {
            continue;
        }
        let mut syn = dna::synonyms(codon);
        if syn.len() < 2 {
            continue;
        }
        // Best by relative usage; ties go to the alphabetically first codon,
        // so the same sequence and host always give the same answer.
        syn.sort_by(|a, b| {
            host.relative_codon_usage(b)
                .partial_cmp(&host.relative_codon_usage(a))
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.cmp(b))
        });
        let best = syn[0];
        if best != *codon {
            out[index * 3..index * 3 + 3].copy_from_slice(&best);
            changes.push(CodonChange { index, from: *codon, to: best, aa });
        }
    }
    Rewrite { cai_before: cai(seq, host), cai_after: cai(&out, host), seq: out, changes }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn ecoli() -> &'static Host {
        Host::ecoli()
    }

    #[test]
    fn the_protein_is_never_touched() {
        // A gene written in codons E. coli reads rarely.
        let seq = b"ATGCTACGACCCGGAAGTATAACGTAA";
        let r = optimize(seq, ecoli());
        assert_eq!(r.seq.len(), seq.len());
        assert_eq!(dna::translate(&r.seq), dna::translate(seq));
        assert_eq!(dna::translate(seq), "MLRPGSIT*");
        // Every rare codon moved, and the start and the stop did not.
        assert_eq!(r.changes.len(), 7);
        assert_eq!(&r.seq[..3], b"ATG");
        assert_eq!(&r.seq[seq.len() - 3..], b"TAA");
        // E. coli's textbook favourites.
        assert_eq!(&r.seq[3..6], b"CTG"); // Leu
        assert_eq!(&r.seq[6..9], b"CGC"); // Arg
        assert_eq!(&r.seq[9..12], b"CCG"); // Pro
        assert_eq!(&r.seq[12..15], b"GGC"); // Gly
        assert_eq!(&r.seq[15..18], b"AGC"); // Ser
        assert_eq!(&r.seq[18..21], b"ATT"); // Ile
        assert_eq!(&r.seq[21..24], b"ACC"); // Thr

        // Each change is synonymous and is reported against its residue.
        for c in &r.changes {
            assert_eq!(dna::translate_codon(&c.from), dna::translate_codon(&c.to));
            assert_eq!(dna::translate_codon(&c.from), c.aa);
            assert_eq!(c.residue(), c.index + 1);
        }
        assert_eq!(r.changes[0].residue(), 2); // the Leu, not the Met
        assert!(r.changed_bases() >= r.changes.len());
    }

    #[test]
    fn optimising_twice_changes_nothing_the_second_time() {
        let seq = b"ATGCTACGACCCGGAAGTATAACGTAA";
        let once = optimize(seq, ecoli());
        let twice = optimize(&once.seq, ecoli());
        assert!(twice.is_empty(), "{:?}", twice.changes);
        assert_eq!(twice.seq, once.seq);
        assert_eq!(twice.cai_after, Some(1.0));
    }

    #[test]
    fn cai_runs_from_the_worst_codons_to_the_best() {
        let host = ecoli();
        let worst = b"CTACGACCCGGAAGTATAACG"; // rare codons throughout
        let r = optimize(worst, host);
        let (before, after) = (r.cai_before.unwrap(), r.cai_after.unwrap());
        assert!(before < 0.3, "{before}");
        assert!((after - 1.0).abs() < 1e-12, "{after}");

        // The index leaves out codons with no choice: a run of Met and Trp has
        // nothing to score, and stops don't count either.
        assert_eq!(cai(b"ATGATGTGG", host), None);
        assert_eq!(cai(b"TAATAGTGA", host), None);
        assert_eq!(cai(b"", host), None);
        // A codon with an ambiguous base is skipped rather than guessed at.
        assert_eq!(cai(b"NNN", host), None);
        assert_eq!(cai(b"NNNCTG", host), Some(1.0));
        // A trailing part-codon is ignored by both.
        assert_eq!(cai(b"CTGA", host), cai(b"CTG", host));
        assert_eq!(optimize(b"CTAA", host).seq, b"CTGA");
    }

    #[test]
    fn the_host_decides_the_answer() {
        // The case the eight tables exist for: the same gene optimised for
        // E. coli and for yeast comes out differently, because their favourite
        // Leu and Arg codons are each other's rare ones.
        let seq = b"ATGCTGCGCCTGCGCTAA";
        let ec = optimize(seq, ecoli());
        let yeast = optimize(seq, Host::by_name("Yeast").unwrap());
        assert!(ec.is_empty(), "already E. coli's favourites: {:?}", ec.changes);
        assert_eq!(dna::translate(&yeast.seq), dna::translate(seq));
        assert_eq!(&yeast.seq[3..6], b"TTG"); // yeast's Leu
        assert_eq!(&yeast.seq[6..9], b"AGA"); // yeast's Arg
        // And each is at the top of its own host's index while being poor on
        // the other's, which is what makes the picker worth having.
        assert_eq!(cai(&yeast.seq, Host::by_name("Yeast").unwrap()), Some(1.0));
        assert!(cai(&yeast.seq, ecoli()).unwrap() < 0.4);
    }

    #[test]
    fn a_real_gene_keeps_its_protein_and_its_length() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        for f in p.features.iter().filter(|f| f.kind == "CDS") {
            let cds = p.feature_seq(f);
            let r = optimize(&cds, ecoli());
            assert_eq!(r.seq.len(), cds.len(), "{}", f.label);
            assert_eq!(dna::translate(&r.seq), dna::translate(&cds), "{}", f.label);
            // A natural E. coli gene is already decent and still has room.
            let (before, after) = (r.cai_before.unwrap(), r.cai_after.unwrap());
            assert!((0.2..0.9).contains(&before), "{} CAI {before}", f.label);
            assert!(after > before, "{} {before} -> {after}", f.label);
            assert!((after - 1.0).abs() < 1e-12, "{} {after}", f.label);
            // It is a rewrite, not a replacement: most of the gene stays put.
            assert!(r.changes.len() < cds.len() / 3, "{}", f.label);
        }
    }
}
