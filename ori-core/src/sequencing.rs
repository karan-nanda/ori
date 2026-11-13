//! A set of primers that between them read the whole molecule.
//!
//! The step after building a construct is proving it is the construct: you
//! send it off with primers spaced so that every base is read by something.
//! Ori could already design a pair to amplify a region, which is a different
//! job — this walks the molecule and reports the set, where each one reads,
//! and whether anything is left over.
//!
//! What makes the set trustworthy rather than merely plausible:
//!
//! - **Every primer is unique.** A sequencing primer that binds twice gives a
//!   mixed trace, and a plasmid is full of repeated elements, so each
//!   candidate goes through [`crate::primer::find_binding_sites`] and is
//!   rejected unless it binds exactly once, forward, with no mismatches.
//! - **Reaching the gap is a requirement, not a preference.** A primer is only
//!   a candidate if its *reliable* read actually covers the first base not yet
//!   read. Choosing on melting temperature alone leaves tens of bases
//!   unread between consecutive primers, which is how the first version of
//!   this was wrong.
//! - **The dead zone is counted.** The bases immediately after a primer aren't
//!   readable, so a read doesn't start where the primer ends, and the spacing
//!   is worked out against the readable part.
//! - **Leftovers are reported, not hidden.** On a linear molecule nothing
//!   facing forward can read the first bases, and [`Walk::uncovered`] says so.

use crate::plasmid::{Plasmid, Strand};
use crate::primer::{self, Primer, TmConditions};

/// Bases of usable trace from one Sanger reaction. Conservative: 850–1000 is
/// commonly quoted, and a primer set built on an optimistic figure leaves
/// gaps in the middle of the thing you were trying to verify.
pub const READ_LEN: usize = 800;

/// Bases after the primer that aren't reliably readable, where the dye blobs
/// and the peaks haven't settled.
pub const DEAD_ZONE: usize = 40;

/// Shortest and longest primer [`crate::primer::grow_primer`] will return.
const MIN_PRIMER: usize = 15;
const MAX_PRIMER: usize = 35;

/// How far back from the ideal position to look for a primer worth using.
const SEARCH_WINDOW: usize = 90;

/// A primer this far off the target melting temperature is used only if
/// nothing better turns up in the window.
const TM_TOLERANCE: f64 = 4.0;

/// Stop rather than loop: a molecule needing more than this many reactions is
/// not what this is for.
const MAX_PRIMERS: usize = 64;

/// One primer in the walk, and the stretch it reads.
#[derive(Debug, Clone, PartialEq)]
pub struct SeqPrimer {
    pub primer: Primer,
    /// The primer's footprint on the top strand, half-open; may wrap.
    pub start: usize,
    pub end: usize,
    /// First base of the reliable read.
    pub reads_start: usize,
    /// Half-open end of it, in `1..=n`; `reads_end <= reads_start` means the
    /// read runs through the origin.
    pub reads_end: usize,
    /// How many bases it reads reliably. This is the authoritative figure —
    /// a read can be as long as the whole molecule, where the start and end
    /// coincide and say nothing on their own.
    pub reads_len: usize,
}

impl SeqPrimer {
    /// 1-based position of the primer's 5' end, for an order sheet.
    pub fn position(&self) -> usize {
        self.start + 1
    }

    /// Does the reliable read cover this base?
    fn covers(&self, base: usize, n: usize) -> bool {
        n > 0 && (base + n - self.reads_start % n.max(1)) % n < self.reads_len
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Walk {
    pub primers: Vec<SeqPrimer>,
    /// Bases no read covers. Zero is the point of the exercise.
    pub uncovered: usize,
}

impl Walk {
    pub fn is_complete(&self) -> bool {
        self.uncovered == 0 && !self.primers.is_empty()
    }
}

/// Design forward primers that read the whole molecule.
///
/// Greedy: each primer is placed as far along as it can be while its reliable
/// read still reaches the first base not yet read, so the set comes out about
/// as small as it can be without an exhaustive search. Every primer faces
/// forward, which is what a primer walk is.
pub fn walk(p: &Plasmid, target_tm: f64, cond: TmConditions) -> Walk {
    let n = p.len();
    let mut primers: Vec<SeqPrimer> = Vec::new();
    // Too short to grow a primer in, let alone walk.
    if n < MIN_PRIMER + DEAD_ZONE + MAX_PRIMER {
        return Walk { primers, uncovered: n };
    }
    let mut covered = vec![false; n];
    let mut cursor = 0usize;

    while primers.len() < MAX_PRIMERS {
        match pick(p, cursor, target_tm, cond) {
            Some(sp) => {
                for i in 0..sp.reads_len {
                    covered[(sp.reads_start + i) % n] = true;
                }
                let from = sp.reads_end;
                primers.push(sp);
                // The next gap: the first base after this read that nothing
                // covers. None means the molecule is done.
                match (0..n).map(|i| (from + i) % n).find(|&i| !covered[i]) {
                    Some(next) => cursor = next,
                    None => break,
                }
            }
            None => {
                // Nothing usable can reach this base — the start of a linear
                // molecule, or an awkward stretch. Step past it rather than
                // abandoning the rest of the molecule.
                cursor += SEARCH_WINDOW;
                if cursor >= n {
                    break;
                }
            }
        }
    }

    Walk { uncovered: covered.iter().filter(|c| !**c).count(), primers }
}

/// The furthest-along primer whose read still covers `must_cover`.
///
/// Hard requirements: it binds exactly once, it ends in G or C, and its
/// reliable read covers `must_cover`. Among those, the first one found —
/// walking backwards from the latest possible position, so the walk makes as
/// much progress as it can — whose melting temperature is within
/// [`TM_TOLERANCE`]; failing that, whichever in the window comes closest.
fn pick(p: &Plasmid, must_cover: usize, target_tm: f64, cond: TmConditions) -> Option<SeqPrimer> {
    let n = p.len();
    let read_len = (READ_LEN - DEAD_ZONE).min(n);
    // The latest a primer could start: a shortest primer, then the dead zone,
    // lands the read's first base exactly on the base we have to cover.
    let latest = must_cover.saturating_sub(MIN_PRIMER + DEAD_ZONE);
    let mut fallback: Option<(f64, SeqPrimer)> = None;

    for back in 0..SEARCH_WINDOW {
        let s = if p.circular {
            (latest + n - back % n) % n
        } else if let Some(s) = latest.checked_sub(back) {
            s
        } else {
            break;
        };
        // A linear molecule has no bases past its end to grow a primer into.
        if !p.circular && s + MAX_PRIMER > n {
            continue;
        }
        let template = p.subseq(s, (s + MAX_PRIMER) % n);
        let Some(primer) = primer::grow_primer(&template, target_tm, cond) else { continue };
        if !primer.gc_clamp {
            continue;
        }
        let m = primer.seq.len();
        let three_prime = s + m;
        let reads_start = (three_prime + DEAD_ZONE) % n;
        // A linear molecule's read stops at its end.
        let reads_len = if p.circular { read_len } else { read_len.min(n.saturating_sub(reads_start)) };
        if reads_len == 0 {
            continue;
        }
        let end = (reads_start + reads_len) % n;
        let sp = SeqPrimer {
            start: s,
            end: three_prime % n,
            reads_start,
            reads_end: if end == 0 { n } else { end },
            reads_len,
            primer,
        };
        if !sp.covers(must_cover, n) {
            continue;
        }
        let hits = primer::find_binding_sites(p, &sp.primer.seq, sp.primer.seq.len(), 0);
        if hits.len() != 1 || hits[0].strand != Strand::Forward {
            continue;
        }
        let off = (sp.primer.tm - target_tm).abs();
        if off <= TM_TOLERANCE {
            return Some(sp);
        }
        if fallback.as_ref().is_none_or(|(b, _)| off < *b) {
            fallback = Some((off, sp));
        }
    }
    fallback.map(|(_, sp)| sp)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Everything the walk claims, checked against the primer code rather
    /// than against the walk's own arithmetic.
    fn check(p: &Plasmid) -> Walk {
        let cond = TmConditions::default();
        let w = walk(p, 58.0, cond);
        let n = p.len();
        for sp in &w.primers {
            // The primer is really the sequence at its reported position...
            assert_eq!(p.subseq(sp.start, sp.end), sp.primer.seq);
            // ...it binds exactly once, forward, with no mismatches...
            let hits = primer::find_binding_sites(p, &sp.primer.seq, sp.primer.seq.len(), 0);
            assert_eq!(hits.len(), 1, "{:?} binds {} times", sp.primer.seq, hits.len());
            assert_eq!(hits[0].strand, Strand::Forward);
            // ...and it is a primer someone would actually order.
            assert!((MIN_PRIMER..=MAX_PRIMER).contains(&sp.primer.seq.len()));
            assert!(sp.primer.gc_clamp);
            assert!((45.0..70.0).contains(&sp.primer.tm), "Tm {}", sp.primer.tm);
            // The read starts after the dead zone and is as long as claimed.
            assert_eq!(sp.reads_start, (sp.end + DEAD_ZONE) % n);
            assert_eq!(sp.reads_len, p.region_len(sp.reads_start, sp.reads_end).min(sp.reads_len));
        }
        // Every base is either covered by some read, or counted as uncovered.
        let unread = (0..n).filter(|&b| !w.primers.iter().any(|sp| sp.covers(b, n))).count();
        assert_eq!(unread, w.uncovered);
        w
    }

    #[test]
    fn a_walk_reads_all_of_puc19() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let w = check(&p);
        assert!(w.is_complete(), "{} bp of {} unread", w.uncovered, p.len());
        // 2686 bp at 760 readable bases a reaction: four, give or take one for
        // where the primers can sit.
        assert!((4..=6).contains(&w.primers.len()), "{} primers", w.primers.len());
    }

    #[test]
    fn a_walk_reads_all_of_pbr322() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let w = check(&p);
        assert!(w.is_complete(), "{} bp of {} unread", w.uncovered, p.len());
        assert!((6..=10).contains(&w.primers.len()), "{} primers", w.primers.len());
        // No primer is used twice, and none is redundant: dropping any one of
        // them leaves part of the molecule unread.
        let n = p.len();
        for skip in 0..w.primers.len() {
            let rest: Vec<&SeqPrimer> = w.primers.iter().enumerate().filter(|(i, _)| *i != skip).map(|(_, s)| s).collect();
            assert!(
                (0..n).any(|b| !rest.iter().any(|sp| sp.covers(b, n))),
                "primer {skip} adds nothing"
            );
        }
    }

    #[test]
    fn a_linear_molecule_says_what_it_cannot_read() {
        let mut p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        p.circular = false;
        let w = check(&p);
        assert!(!w.primers.is_empty());
        // Nothing facing forward can read the bases before the first read
        // begins, and the walk reports them rather than claiming them.
        assert!(w.uncovered > 0 && w.uncovered < 200, "{} uncovered", w.uncovered);
        assert!(!w.is_complete());
        for sp in &w.primers {
            assert!(sp.end > sp.start, "a linear walk shouldn't wrap");
            assert!(sp.reads_end > sp.reads_start);
            assert!(sp.reads_end <= p.len());
        }
    }

    #[test]
    fn nothing_is_attempted_on_something_too_short() {
        let p = Plasmid {
            name: "tiny".into(),
            description: String::new(),
            seq: b"ACGTACGTACGT".to_vec(),
            circular: true,
            features: vec![],
        };
        let w = walk(&p, 58.0, TmConditions::default());
        assert!(w.primers.is_empty());
        assert_eq!(w.uncovered, p.len());
        assert!(!w.is_complete());
    }
}
