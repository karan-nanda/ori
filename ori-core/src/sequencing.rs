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
//! - **Both strands, when you ask for them.** A base read once has been read
//!   by one trace; a base read from both directions has been read by two that
//!   had to agree. [`walk_both`] designs the second set, and
//!   [`Walk::single_stranded`] counts what only one of them reached.
//!
//! The reverse half is not a second algorithm. A reverse primer is a forward
//! primer on the other strand, so [`walk_both`] runs the same greedy walk over
//! the reverse complement and mirrors the coordinates back — which means the
//! uniqueness check, the dead zone and the reach-the-gap rule are the same
//! code, and can't drift into saying different things about the two strands.

use crate::dna;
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
    /// Which strand the primer reads along. A forward primer's read runs up
    /// the coordinates from its 3' end; a reverse primer's runs down from its.
    pub strand: Strand,
    /// The primer's footprint on the top strand, half-open; may wrap. `end` is
    /// kept in `1..=n`, so `end <= start` means it wraps. For a reverse primer
    /// the 3' end is at `start`, the left end of the footprint.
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
    /// 1-based top-strand position of the primer's 5' end, for an order sheet.
    /// A reverse primer's 5' end is the *right*-hand end of its footprint.
    pub fn position(&self) -> usize {
        match self.strand {
            Strand::Reverse => self.end,
            _ => self.start + 1,
        }
    }

    /// `F` or `R`, for a primer name on an order sheet.
    pub fn letter(&self) -> char {
        match self.strand {
            Strand::Reverse => 'R',
            _ => 'F',
        }
    }

    /// Does the reliable read cover this base?
    fn covers(&self, base: usize, n: usize) -> bool {
        n > 0 && (base + n - self.reads_start % n.max(1)) % n < self.reads_len
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Walk {
    pub primers: Vec<SeqPrimer>,
    /// Bases no read covers, on either strand. Zero is the point of the
    /// exercise.
    pub uncovered: usize,
    /// Bases read from one direction only.
    ///
    /// For a one-strand [`walk`] this is simply every base that is covered at
    /// all — a forward walk reads the whole molecule once, by definition, and
    /// saying so is not a complaint. It is [`walk_both`] that it is a
    /// measurement of: there, anything left here is a base where the two
    /// strands could not both be reached, and the usual cause is a linear
    /// molecule's two ends.
    pub single_stranded: usize,
}

impl Walk {
    /// Every base is read by something.
    pub fn is_complete(&self) -> bool {
        self.uncovered == 0 && !self.primers.is_empty()
    }

    /// Every base is read from both directions — the claim a submitted
    /// sequence is usually expected to come with.
    pub fn is_confirmed(&self) -> bool {
        self.is_complete() && self.single_stranded == 0
    }
}

/// Design forward primers that read the whole molecule.
///
/// Greedy: each primer is placed as far along as it can be while its reliable
/// read still reaches the first base not yet read, so the set comes out about
/// as small as it can be without an exhaustive search.
pub fn walk(p: &Plasmid, target_tm: f64, cond: TmConditions) -> Walk {
    tally(p, forward_primers(p, target_tm, cond))
}

/// Design primers that read the whole molecule from *both* directions.
///
/// The reverse set is the same greedy walk run over the reverse complement,
/// with its coordinates mirrored back onto the top strand, so the two halves
/// are the same code and the same guarantees. The sets are designed
/// independently — each covers the molecule on its own — because a base read
/// only once has not been confirmed, however many of its neighbours were.
///
/// Expect roughly twice as many primers as [`walk`], and don't be surprised by
/// [`Walk::single_stranded`] on a linear molecule: nothing facing forward
/// reads its first bases and nothing facing back reads its last.
pub fn walk_both(p: &Plasmid, target_tm: f64, cond: TmConditions) -> Walk {
    let n = p.len();
    let mut primers = forward_primers(p, target_tm, cond);
    let back = flipped(p);
    primers.extend(forward_primers(&back, target_tm, cond).iter().map(|sp| mirrored(sp, n)));
    tally(p, primers)
}

/// The molecule as its other strand reads it: position `i` here was position
/// `n - 1 - i` there. Features are dropped — a walk never looks at them, and
/// carrying them would mean mirroring them for nothing.
fn flipped(p: &Plasmid) -> Plasmid {
    Plasmid {
        name: p.name.clone(),
        description: String::new(),
        seq: dna::revcomp(&p.seq),
        circular: p.circular,
        features: vec![],
    }
}

/// A primer designed on [`flipped`], expressed in the original's coordinates.
///
/// A half-open range `[a, a + len)` over there is `[n - a - len, n - a)` here,
/// because the mirror reverses the direction the range is read in. The primer
/// sequence itself is untouched: it is already written 5'->3' on the strand it
/// anneals to, which is what you order.
fn mirrored(sp: &SeqPrimer, n: usize) -> SeqPrimer {
    let m = sp.primer.seq.len();
    // A mirrored end that lands exactly on the origin is `n`, not 0.
    let wrap = |x: usize| if x.is_multiple_of(n) { n } else { x % n };
    SeqPrimer {
        primer: sp.primer.clone(),
        strand: Strand::Reverse,
        start: (n + n - sp.start - m) % n,
        end: wrap(n + n - sp.start),
        reads_start: (n + n - sp.reads_start - sp.reads_len) % n,
        reads_end: wrap(n + n - sp.reads_start),
        reads_len: sp.reads_len,
    }
}

/// Count what the set reads, from the set itself rather than from the
/// bookkeeping the search happened to keep.
fn tally(p: &Plasmid, primers: Vec<SeqPrimer>) -> Walk {
    let n = p.len();
    let mut fwd = vec![false; n];
    let mut rev = vec![false; n];
    for sp in &primers {
        let seen = if sp.strand == Strand::Reverse { &mut rev } else { &mut fwd };
        for i in 0..sp.reads_len {
            seen[(sp.reads_start + i) % n] = true;
        }
    }
    Walk {
        uncovered: (0..n).filter(|&i| !fwd[i] && !rev[i]).count(),
        single_stranded: (0..n).filter(|&i| fwd[i] != rev[i]).count(),
        primers,
    }
}

/// The greedy walk itself. Every primer faces forward along `p`; the reverse
/// half of [`walk_both`] gets its direction by flipping the molecule instead.
fn forward_primers(p: &Plasmid, target_tm: f64, cond: TmConditions) -> Vec<SeqPrimer> {
    let n = p.len();
    let mut primers: Vec<SeqPrimer> = Vec::new();
    // Too short to grow a primer in, let alone walk.
    if n < MIN_PRIMER + DEAD_ZONE + MAX_PRIMER {
        return primers;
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
                //
                // On a linear molecule the search must *stop* at the end
                // rather than wrap. Its first bases can't be reached by
                // anything facing forward, so wrapping sends the cursor back
                // to a base no primer can cover, `pick` returns nothing, the
                // cursor steps on, and the walk re-places primers it has
                // already placed until it hits `MAX_PRIMERS`. That produced 64
                // primers for a 4.4 kb linear molecule, all but seven of them
                // duplicates, while still reporting the coverage correctly —
                // which is why `a_linear_walk_has_no_redundant_primers` counts
                // them rather than trusting `uncovered`.
                let next = if p.circular {
                    (0..n).map(|i| (from + i) % n).find(|&i| !covered[i])
                } else {
                    (from.min(n)..n).find(|&i| !covered[i])
                };
                match next {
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

    primers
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
            strand: Strand::Forward,
            start: s,
            end: if three_prime % n == 0 { n } else { three_prime % n },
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
    fn check(p: &Plasmid, w: Walk) -> Walk {
        let n = p.len();
        for sp in &w.primers {
            // The primer is really the sequence at its reported position, read
            // along the strand it says it reads...
            let footprint = p.subseq(sp.start, sp.end);
            let expect =
                if sp.strand == Strand::Reverse { dna::revcomp(&footprint) } else { footprint };
            assert_eq!(expect, sp.primer.seq, "{:?} is not the sequence at {}", sp.primer.seq, sp.position());
            // ...it binds exactly once, that way round, with no mismatches...
            let hits = primer::find_binding_sites(p, &sp.primer.seq, sp.primer.seq.len(), 0);
            assert_eq!(hits.len(), 1, "{:?} binds {} times", sp.primer.seq, hits.len());
            assert_eq!(hits[0].strand, sp.strand);
            assert_eq!(hits[0].start, sp.start);
            // ...and it is a primer someone would actually order.
            assert!((MIN_PRIMER..=MAX_PRIMER).contains(&sp.primer.seq.len()));
            assert!(sp.primer.gc_clamp);
            assert!((45.0..70.0).contains(&sp.primer.tm), "Tm {}", sp.primer.tm);
            // The read begins a dead zone past the 3' end, which is the right
            // end of the footprint going forward and the left end going back.
            // `end`/`reads_end` are kept in `1..=n`, so compare through `% n`.
            match sp.strand {
                Strand::Reverse => assert_eq!(sp.reads_end % n, (sp.start + n - DEAD_ZONE) % n),
                _ => assert_eq!(sp.reads_start, (sp.end + DEAD_ZONE) % n),
            }
            assert_eq!(sp.reads_len, p.region_len(sp.reads_start, sp.reads_end).min(sp.reads_len));
        }
        // Every base is either covered by some read, or counted as uncovered;
        // and the one-strand count is the bases only one direction reached.
        let on = |b: usize, s: Strand| w.primers.iter().any(|sp| sp.strand == s && sp.covers(b, n));
        let unread = (0..n).filter(|&b| !on(b, Strand::Forward) && !on(b, Strand::Reverse)).count();
        assert_eq!(unread, w.uncovered);
        let once = (0..n).filter(|&b| on(b, Strand::Forward) != on(b, Strand::Reverse)).count();
        assert_eq!(once, w.single_stranded);
        w
    }

    fn fwd(p: &Plasmid) -> Walk {
        check(p, walk(p, 58.0, TmConditions::default()))
    }

    fn both(p: &Plasmid) -> Walk {
        check(p, walk_both(p, 58.0, TmConditions::default()))
    }

    #[test]
    fn a_walk_reads_all_of_puc19() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let w = fwd(&p);
        assert!(w.is_complete(), "{} bp of {} unread", w.uncovered, p.len());
        // 2686 bp at 760 readable bases a reaction: four, give or take one for
        // where the primers can sit.
        assert!((4..=6).contains(&w.primers.len()), "{} primers", w.primers.len());
    }

    /// A forward walk reads every base — once. It says so rather than
    /// implying the molecule has been confirmed.
    #[test]
    fn one_strand_is_read_once_and_does_not_claim_otherwise() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let w = fwd(&p);
        assert!(w.is_complete());
        assert!(!w.is_confirmed());
        assert_eq!(w.single_stranded, p.len());
        assert!(w.primers.iter().all(|sp| sp.strand == Strand::Forward));
    }

    #[test]
    fn a_walk_reads_all_of_pbr322() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let w = fwd(&p);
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
        let w = fwd(&p);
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

    /// The claim [`walk_both`] exists to make: every base of a circular
    /// plasmid read from both directions, with each primer annealing exactly
    /// where and which way round it says — which `check` verifies against
    /// `find_binding_sites` rather than against the mirror arithmetic that
    /// produced the reverse half.
    #[test]
    fn both_strands_of_pbr322_are_read_end_to_end() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let w = both(&p);
        assert!(w.is_confirmed(), "{} unread, {} once only", w.uncovered, w.single_stranded);
        let rev = w.primers.iter().filter(|sp| sp.strand == Strand::Reverse).count();
        let fwd_n = w.primers.len() - rev;
        assert!(rev > 0 && fwd_n > 0, "{fwd_n} forward, {rev} reverse");
        // Two independent sets over one molecule: about twice one set.
        assert!((12..=20).contains(&w.primers.len()), "{} primers", w.primers.len());
        // The forward half is exactly the one-strand walk, unchanged.
        let one = walk(&p, 58.0, TmConditions::default());
        assert_eq!(w.primers[..fwd_n], one.primers[..]);
    }

    /// A reverse primer reads *backwards*, which is the whole point and also
    /// the easiest thing to get the sign of wrong. Pin it against the
    /// sequence: the bases its trace would show are the reverse complement of
    /// the top strand just before its footprint.
    #[test]
    fn a_reverse_read_runs_back_down_the_molecule() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let n = p.len();
        let w = both(&p);
        let sp = w.primers.iter().find(|sp| sp.strand == Strand::Reverse).expect("a reverse primer");
        // The read sits below the primer, not above it.
        assert_eq!(sp.reads_end % n, (sp.start + n - DEAD_ZONE) % n);
        assert_eq!(sp.reads_start, (sp.reads_end % n + n - sp.reads_len) % n);
        // And the trace reads the other strand of exactly that stretch.
        let trace = dna::revcomp(&p.subseq(sp.reads_start, sp.reads_end % n));
        assert_eq!(trace.len(), sp.reads_len);
        assert!(trace.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')));
    }

    /// Coverage being right does not make the set right. A linear walk used to
    /// come back with 64 primers for 4.4 kb — the cap — because the search for
    /// the next gap wrapped past the end onto bases nothing facing forward can
    /// reach, and then re-placed primers it already had. Every check there was
    /// still passed: each duplicate was a real, unique-binding primer and the
    /// uncovered count was exact. So count them, and count them on both
    /// strands, where the same wrap happens at the other end.
    #[test]
    fn a_linear_walk_has_no_redundant_primers() {
        for sample in [&include_bytes!("../../samples/pUC19.gb")[..], &include_bytes!("../../samples/pBR322.gb")[..]] {
            let mut p = Plasmid::parse(sample, "x").unwrap();
            p.circular = false;
            let n = p.len();
            for w in [fwd(&p), both(&p)] {
                // About one reaction per 760 readable bases, per strand walked.
                let strands = if w.primers.iter().any(|sp| sp.strand == Strand::Reverse) { 2 } else { 1 };
                let ceiling = strands * (n / (READ_LEN - DEAD_ZONE) + 2);
                assert!(w.primers.len() <= ceiling, "{} primers for {n} bp, expected at most {ceiling}", w.primers.len());
                // And none of them is doing nothing: drop any one and some
                // base it was the only reader of goes unread on that strand.
                for skip in 0..w.primers.len() {
                    let gone = &w.primers[skip];
                    let rest = w.primers.iter().enumerate().filter(|(i, _)| *i != skip);
                    let kept: Vec<_> = rest.filter(|(_, sp)| sp.strand == gone.strand).map(|(_, sp)| sp).collect();
                    assert!(
                        (0..n).any(|b| gone.covers(b, n) && !kept.iter().any(|sp| sp.covers(b, n))),
                        "primer {skip} ({}) adds nothing",
                        gone.position()
                    );
                }
            }
        }
    }

    /// On a linear molecule neither strand can be read end to end on its own —
    /// forward misses the first bases, reverse the last. Walking both ways
    /// covers every base, and the ends are still single-stranded, which is a
    /// real limitation and is reported rather than rounded off.
    #[test]
    fn walking_both_ways_reaches_a_linear_molecules_ends() {
        let mut p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        p.circular = false;
        let one = fwd(&p);
        let w = both(&p);
        assert!(one.uncovered > 0, "a forward walk should miss the start");
        assert_eq!(w.uncovered, 0, "{} bp still unread", w.uncovered);
        assert!(w.is_complete());
        // ...but not confirmed: the two ends are read one way each.
        assert!(!w.is_confirmed());
        assert!(w.single_stranded >= one.uncovered, "{} once only", w.single_stranded);
        assert!(w.single_stranded < 400, "{} once only", w.single_stranded);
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
        for w in [walk(&p, 58.0, TmConditions::default()), walk_both(&p, 58.0, TmConditions::default())] {
            assert!(w.primers.is_empty());
            assert_eq!(w.uncovered, p.len());
            assert_eq!(w.single_stranded, 0);
            assert!(!w.is_complete());
            assert!(!w.is_confirmed());
        }
    }
}


