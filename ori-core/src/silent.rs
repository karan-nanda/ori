//! Silent mutagenesis: write a restriction site *into* a coding sequence
//! without changing one residue of the protein.
//!
//! This is [`crate::domesticate`] run backwards, and it is the older trick of
//! the two. You want to subclone a gene, or screen colonies by digest, and
//! there is no site where you need one — so you move the third base of a few
//! codons until the site is there, and the protein never knows. The genetic
//! code's redundancy is what pays for it.
//!
//! What makes an offer here honest:
//!
//! - **Every rewritten codon must be synonymous.** Not "nearly", not "a
//!   conservative substitution": the translation of the whole coding sequence
//!   has to come out identical, and the test asserts exactly that for every
//!   candidate it returns.
//! - **The site has to be really there afterwards.** Each candidate is checked
//!   by writing it in and asking [`crate::enzymes::find_sites`], the same
//!   function the rest of Ori uses, rather than by trusting the pattern match
//!   that proposed it.
//! - **A codon whose frame or identity is unclear is left alone.** An
//!   ambiguous base, or a part-codon at the end of a clipped feature, is a
//!   place where "silent" cannot be claimed, so nothing is offered there.
//!
//! What it cannot know: whether the enzyme cuts somewhere else in the
//! molecule. This works on one coding sequence, with no view of what surrounds
//! it, so the caller is the one that has to care about uniqueness.

use crate::dna::{self, Host};
use crate::enzymes::Enzyme;

/// Most bases a single candidate may change. Three is already a long
/// mutagenic primer; beyond that you would synthesise the fragment instead.
pub const MAX_CHANGES: usize = 3;

/// How many candidates to return. A ranked shortlist is a decision; every
/// position in the gene is a list.
pub const MAX_CANDIDATES: usize = 24;

/// A place where an enzyme's site can be written in silently.
#[derive(Debug, Clone, PartialEq)]
pub struct SilentSite {
    pub enzyme: &'static Enzyme,
    /// Offset of the recognition site within the coding sequence.
    pub at: usize,
    /// The site reads on the opposite strand, so its reverse complement is
    /// what gets written in. Never set for a palindromic site.
    pub reverse: bool,
    /// The bases that change: `(offset in the coding sequence, from, to)`.
    pub changes: Vec<(usize, u8, u8)>,
    /// Indices of the codons rewritten, which is what a primer has to span.
    pub codons: Vec<usize>,
    /// The relative codon usage of the *worst* codon this introduces, in the
    /// chosen host. 1.0 means every rewritten codon is still the host's
    /// favourite; a low number means the site is bought with a rare codon.
    pub worst_usage: f64,
}

impl SilentSite {
    /// The coding sequence with this site written in.
    pub fn apply(&self, seq: &[u8]) -> Vec<u8> {
        let mut out = seq.to_vec();
        for &(at, _, to) in &self.changes {
            if let Some(b) = out.get_mut(at) {
                *b = to;
            }
        }
        out
    }

    /// `1234 G→A, 1236 T→C`, offset by `base` and 1-based for display.
    pub fn describe(&self, base: usize) -> String {
        self.changes
            .iter()
            .map(|&(at, from, to)| format!("{} {}→{}", base + at + 1, from as char, to as char))
            .collect::<Vec<_>>()
            .join(", ")
    }
}

/// Every place `enzyme`'s site can be written into `seq` silently, best first.
///
/// `seq` is a coding sequence read 5'->3' in frame from its first base, as
/// [`crate::plasmid::Plasmid::feature_seq`] returns one. Ranking is by fewest
/// bases changed, then by the best worst-codon in `host`, then by position —
/// so the cheapest change that costs the cell least comes first.
pub fn silent_sites(seq: &[u8], enzyme: &'static Enzyme, host: &Host) -> Vec<SilentSite> {
    let site = enzyme.site.as_bytes();
    let m = site.len();
    let n = seq.len();
    if m == 0 || n < m {
        return vec![];
    }
    let rc = dna::revcomp(site);
    let palindromic = rc == site;
    let codons = seq.as_chunks::<3>().0;

    let mut out = Vec::new();
    for at in 0..=n - m {
        for (pattern, reverse) in [(site, false), (&rc[..], true)] {
            if reverse && palindromic {
                continue;
            }
            if let Some(c) = candidate(seq, codons, enzyme, pattern, at, reverse, host) {
                out.push(c);
            }
        }
    }
    out.sort_by(|a, b| {
        a.changes
            .len()
            .cmp(&b.changes.len())
            .then_with(|| b.worst_usage.partial_cmp(&a.worst_usage).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| a.at.cmp(&b.at))
    });
    out.truncate(MAX_CANDIDATES);
    out
}

/// One placement, or None if it can't be had silently.
fn candidate(
    seq: &[u8],
    codons: &[[u8; 3]],
    enzyme: &'static Enzyme,
    pattern: &[u8],
    at: usize,
    reverse: bool,
    host: &Host,
) -> Option<SilentSite> {
    let mut changes = Vec::new();
    for (j, &p) in pattern.iter().enumerate() {
        let have = seq[at + j];
        if b"ACGT".contains(&p) {
            if have != p {
                changes.push((at + j, have, p));
            }
        } else if !dna::iupac_matches(p, have) {
            // An ambiguous position the sequence doesn't already satisfy would
            // need a choice made for it. The catalogue's ambiguous positions
            // are all N, which everything satisfies, so this is only reached
            // by a sequence that isn't plain ACGT — and there "silent" can't
            // be claimed anyway.
            return None;
        }
    }
    // Nothing to do: the site is already here. That's a fact about the
    // sequence, not an offer.
    if changes.is_empty() || changes.len() > MAX_CHANGES {
        return None;
    }

    // Every codon the change touches has to still encode what it encoded.
    let touched: Vec<usize> = {
        let mut v: Vec<usize> = changes.iter().map(|&(at, _, _)| at / 3).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut worst_usage = 1.0f64;
    for &ci in &touched {
        let old = *codons.get(ci)?; // a part-codon at the end: frame unknown
        let aa = dna::translate_codon(&old);
        if aa == b'X' || aa == b'*' {
            // An ambiguous codon can't be called synonymous, and a stop is not
            // a residue: moving it is not a silent change to a protein.
            return None;
        }
        let mut new = old;
        for &(at, _, to) in &changes {
            if at / 3 == ci {
                new[at % 3] = to;
            }
        }
        if dna::translate_codon(&new) != aa {
            return None;
        }
        worst_usage = worst_usage.min(host.relative_codon_usage(&new));
    }

    let c = SilentSite { enzyme, at, reverse, changes, codons: touched, worst_usage };
    // Believe the catalogue's own site finder, not the match that proposed
    // this: if writing it in doesn't put a site here, it isn't a candidate.
    let mutated = c.apply(seq);
    crate::enzymes::find_sites(&mutated, false, enzyme)
        .iter()
        .any(|s| s.site_start == at)
        .then_some(c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn enzyme(name: &str) -> &'static Enzyme {
        Enzyme::by_name(name).unwrap()
    }

    #[test]
    fn a_site_written_in_one_base() {
        let host = Host::ecoli();
        // GAATTC needs one change in the third base of a codon:
        //   GAA TTA -> GAA TTC  (Glu Leu, and TTA/TTC are not synonyms!)
        // so that one must be refused. GAA TTT -> GAA TTC is Phe to Phe.
        let seq = b"ATGGAATTTAAATAA";
        let hits = silent_sites(seq, enzyme("EcoRI"), host);
        assert_eq!(hits.len(), 1);
        let h = &hits[0];
        assert_eq!((h.at, h.reverse), (3, false));
        assert_eq!(h.changes, vec![(8, b'T', b'C')]);
        assert_eq!(h.codons, vec![2]);
        assert_eq!(dna::translate(&h.apply(seq)), dna::translate(seq));
        assert_eq!(h.describe(0), "9 T→C");
        assert_eq!(h.describe(100), "109 T→C");

        // The non-synonymous neighbour really is refused.
        let seq = b"ATGGAATTAAAATAA";
        assert!(silent_sites(seq, enzyme("EcoRI"), host).iter().all(|h| h.at != 3));
    }

    #[test]
    fn a_site_that_is_already_there_is_not_an_offer() {
        let seq = b"ATGGAATTCAAATAA";
        assert!(silent_sites(seq, enzyme("EcoRI"), Host::ecoli()).iter().all(|h| h.at != 3));
    }

    #[test]
    fn a_non_palindromic_enzyme_is_offered_either_way_round() {
        let host = Host::ecoli();
        // BsaI's GGTCTC isn't palindromic, so both orientations are candidates
        // and the reverse ones are flagged as such.
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let bla = p.features.iter().find(|f| f.kind == "CDS" && f.label == "bla").unwrap();
        let cds = p.feature_seq(bla);
        let hits = silent_sites(&cds, enzyme("BsaI"), host);
        assert!(hits.iter().any(|h| h.reverse));
        assert!(hits.iter().any(|h| !h.reverse));
        // A palindromic one is only ever offered one way round.
        assert!(silent_sites(&cds, enzyme("EcoRI"), host).iter().all(|h| !h.reverse));
    }

    #[test]
    fn every_candidate_keeps_the_protein_and_really_makes_a_site() {
        let host = Host::ecoli();
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let mut total = 0;
        for f in p.features.iter().filter(|f| f.kind == "CDS") {
            let cds = p.feature_seq(f);
            let protein = dna::translate(&cds);
            for name in ["EcoRI", "BamHI", "HindIII", "NotI", "BsaI", "XhoI", "SfiI"] {
                let e = enzyme(name);
                for h in silent_sites(&cds, e, host) {
                    total += 1;
                    let mutated = h.apply(&cds);
                    // Same length, same protein, and the site is there now.
                    assert_eq!(mutated.len(), cds.len());
                    assert_eq!(dna::translate(&mutated), protein, "{name} at {}", h.at);
                    assert!(
                        crate::enzymes::find_sites(&mutated, false, e)
                            .iter()
                            .any(|s| s.site_start == h.at),
                        "{name} at {} didn't make a site",
                        h.at
                    );
                    // And it really is a change, within budget.
                    assert!((1..=MAX_CHANGES).contains(&h.changes.len()));
                    assert!(h.changes.iter().all(|&(at, from, to)| cds[at] == from && from != to));
                    assert!(h.worst_usage > 0.0 && h.worst_usage <= 1.0);
                }
            }
            // NotI (GCGGCCGC, 8 bp of pure GC) is the hard case: it is not
            // reachable everywhere, and that is the honest answer.
            assert!(silent_sites(&cds, enzyme("NotI"), host).len() < 5);
        }
        // The sanity floor: pBR322's two genes do have somewhere to put a site.
        assert!(total > 20, "only {total} candidates across both genes");
    }

    #[test]
    fn the_shortlist_is_ranked_and_bounded() {
        let host = Host::ecoli();
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let tet = p.features.iter().find(|f| f.kind == "CDS" && f.label == "tet").unwrap();
        let hits = silent_sites(&p.feature_seq(tet), enzyme("EcoRI"), host);
        assert!(!hits.is_empty() && hits.len() <= MAX_CANDIDATES);
        // Fewest changes first, then the kindest codon.
        for w in hits.windows(2) {
            let (a, b) = (&w[0], &w[1]);
            assert!(
                a.changes.len() < b.changes.len()
                    || (a.changes.len() == b.changes.len() && a.worst_usage >= b.worst_usage - 1e-12),
                "{a:?} before {b:?}"
            );
        }
    }
}
