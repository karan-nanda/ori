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
use crate::fold;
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
    /// The name it already has, when this is a primer that was in hand rather
    /// than one designed here. These are free coverage: they cost nothing to
    /// use and don't belong on an order sheet.
    pub owned: Option<String>,
}

/// Primers already in hand — the ones saved in the file, or a lab's standard
/// set — offered to the walk so it designs around them instead of over them.
#[derive(Debug, Clone, Default)]
pub struct Owned {
    pub name: String,
    pub seq: Vec<u8>,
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
    /// Whether a reverse set was *designed*. Not the same as "some primer in
    /// here is reverse": a primer already in hand can be a reverse one in a
    /// one-direction walk, and reading that as "both strands were walked"
    /// makes the summary explain a result nobody asked for.
    pub both_strands: bool,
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
    walk_with(p, target_tm, cond, false, &[])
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
    walk_with(p, target_tm, cond, true, &[])
}

/// The walk, told which primers are already in hand.
///
/// A plasmid usually arrives with primers attached — SnapGene files carry
/// them, and every lab has a drawer of M13 and T7 oligos that bind the common
/// backbones. Designing a fresh primer to read a stretch one of those already
/// reads is work and money spent on nothing, so an owned primer that binds
/// exactly once is taken as coverage and the walk fills in around it.
///
/// What it refuses to do:
///
/// - **An owned primer that doesn't bind exactly once is ignored**, silently
///   as far as the set goes. Two sites give a mixed trace, so it is not
///   coverage; and a primer for a different plasmid in the same file is the
///   normal case, not an error worth stopping for.
/// - **It never counts an owned primer's coverage without including the
///   primer.** The returned set holds them, marked with [`SeqPrimer::owned`],
///   so the reader can see what the gaps were designed around.
/// - **An owned reverse primer is not forward coverage.** It is real coverage
///   of the molecule and counts in [`Walk::uncovered`], but the forward set is
///   still designed to read everything forward, because that is what a
///   one-direction walk claims.
pub fn walk_with(
    p: &Plasmid,
    target_tm: f64,
    cond: TmConditions,
    both_strands: bool,
    owned: &[Owned],
) -> Walk {
    let n = p.len();
    let have = in_hand(p, cond, owned);
    let facing = |s: Strand| -> Vec<SeqPrimer> {
        have.iter().filter(|sp| sp.strand == s).cloned().collect()
    };
    let mut primers = forward_primers(p, target_tm, cond, &facing(Strand::Forward));
    if both_strands {
        let back = flipped(p);
        // An owned reverse primer is a forward one over there.
        let free: Vec<SeqPrimer> =
            facing(Strand::Reverse).iter().map(|sp| mirrored(sp, n, Strand::Forward)).collect();
        primers.extend(
            forward_primers(&back, target_tm, cond, &free)
                .iter()
                .map(|sp| mirrored(sp, n, Strand::Reverse)),
        );
    }
    primers.extend(have);
    Walk { both_strands, ..tally(p, primers) }
}

/// Turn primers someone already has into reads, dropping the ones that can't
/// be trusted to give a clean trace on this molecule.
fn in_hand(p: &Plasmid, cond: TmConditions, owned: &[Owned]) -> Vec<SeqPrimer> {
    let n = p.len();
    let back = flipped(p);
    let mut out = Vec::new();
    for o in owned {
        let seq = dna::clean(&o.seq);
        if seq.len() < MIN_PRIMER || seq.len() > n {
            continue;
        }
        let hits = primer::find_binding_sites(p, &seq, seq.len(), 0);
        if hits.len() != 1 {
            continue;
        }
        let Some(primer) = primer::Primer::measure(seq, cond) else { continue };
        let (h, m) = (hits[0], primer.seq.len());
        // A reverse binder is a forward one on the flipped molecule, so it is
        // built there and mirrored back. That way the dead zone, the read
        // length and the end-of-a-linear-molecule clipping are decided by the
        // same code for every primer in the set, owned or designed.
        let (mol, start) = match h.strand {
            Strand::Reverse => (&back, (n + n - h.start - m) % n),
            _ => (p, h.start),
        };
        let Some(mut sp) = placed(mol, primer, start) else { continue };
        sp.owned = Some(o.name.clone());
        out.push(if h.strand == Strand::Reverse { mirrored(&sp, n, Strand::Reverse) } else { sp });
    }
    out
}

/// A forward primer sitting at `start` on `mol`, with where it reads worked
/// out. `None` when there is nothing left of the molecule to read.
fn placed(mol: &Plasmid, primer: Primer, start: usize) -> Option<SeqPrimer> {
    let n = mol.len();
    let m = primer.seq.len();
    let three_prime = start + m;
    let reads_start = (three_prime + DEAD_ZONE) % n;
    let read_len = (READ_LEN - DEAD_ZONE).min(n);
    // A linear molecule's read stops at its end.
    let reads_len =
        if mol.circular { read_len } else { read_len.min(n.saturating_sub(reads_start)) };
    if reads_len == 0 {
        return None;
    }
    // An end landing exactly on the origin is `n`, not 0.
    let wrap = |x: usize| if x.is_multiple_of(n) { n } else { x % n };
    Some(SeqPrimer {
        primer,
        strand: Strand::Forward,
        start,
        end: wrap(three_prime),
        reads_start,
        reads_end: wrap(reads_start + reads_len),
        reads_len,
        owned: None,
    })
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
/// The mirror is its own inverse, so `becomes` says which way this crossing
/// goes: `Reverse` for a primer designed on the flip and brought back,
/// `Forward` for an owned reverse primer being sent over to be measured.
fn mirrored(sp: &SeqPrimer, n: usize, becomes: Strand) -> SeqPrimer {
    let m = sp.primer.seq.len();
    // A mirrored end that lands exactly on the origin is `n`, not 0.
    let wrap = |x: usize| if x.is_multiple_of(n) { n } else { x % n };
    SeqPrimer {
        primer: sp.primer.clone(),
        strand: becomes,
        start: (n + n - sp.start - m) % n,
        end: wrap(n + n - sp.start),
        reads_start: (n + n - sp.reads_start - sp.reads_len) % n,
        reads_end: wrap(n + n - sp.reads_start),
        reads_len: sp.reads_len,
        owned: sp.owned.clone(),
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
        both_strands: false,
        primers,
    }
}

/// The greedy walk itself. Every primer faces forward along `p`; the reverse
/// half of [`walk_both`] gets its direction by flipping the molecule instead.
fn forward_primers(
    p: &Plasmid,
    target_tm: f64,
    cond: TmConditions,
    free: &[SeqPrimer],
) -> Vec<SeqPrimer> {
    let n = p.len();
    let mut primers: Vec<SeqPrimer> = Vec::new();
    // Too short to grow a primer in, let alone walk.
    if n < MIN_PRIMER + DEAD_ZONE + MAX_PRIMER {
        return primers;
    }
    // Coverage already in hand. The walk designs around it rather than over
    // it, and starts at the first base none of it reaches.
    let mut covered = vec![false; n];
    for sp in free {
        for i in 0..sp.reads_len {
            covered[(sp.reads_start + i) % n] = true;
        }
    }
    let mut cursor = match (0..n).find(|&i| !covered[i]) {
        Some(gap) => gap,
        // Nothing left to design: what was already in hand reads all of it.
        None => return primers,
    };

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
///
/// One tie-break on top of that: a primer whose own 3′ end is held down —
/// by a fold back on itself, or by two copies annealing there — is passed
/// over for the next one in the window that is not. The window is already
/// being walked, so this costs nothing but the structure search, and a
/// primer that cannot be extended gives a blank trace and leaves the
/// stretch it was for unread.
///
/// It is a **preference and never a filter**. If every position in the
/// window is held down, the best one is still returned: an unread stretch
/// is a worse answer than a primer that might work, and Ori does not claim
/// the ones it returns are clean either way. The panel says what it found.
fn pick(p: &Plasmid, must_cover: usize, target_tm: f64, cond: TmConditions) -> Option<SeqPrimer> {
    let n = p.len();
    // The latest a primer could start: a shortest primer, then the dead zone,
    // lands the read's first base exactly on the base we have to cover.
    let latest = must_cover.saturating_sub(MIN_PRIMER + DEAD_ZONE);
    let mut fallback: Option<(f64, SeqPrimer)> = None;
    // The best-placed primer that *is* held down at its 3′ end, kept in case
    // nothing in the window is free of one.
    let mut blocked: Option<SeqPrimer> = None;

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
        let Some(sp) = placed(p, primer, s) else { continue };
        if !sp.covers(must_cover, n) {
            continue;
        }
        let hits = primer::find_binding_sites(p, &sp.primer.seq, sp.primer.seq.len(), 0);
        if hits.len() != 1 || hits[0].strand != Strand::Forward {
            continue;
        }
        let off = (sp.primer.tm - target_tm).abs();
        if off <= TM_TOLERANCE {
            let len = sp.primer.seq.len();
            if !fold::concerns(&sp.primer.seq, cond).blocks_the_three_prime_end(len) {
                return Some(sp);
            }
            // Good enough on temperature, but nothing can start from it.
            // Keep the first such — it is the best placed — and look on.
            blocked.get_or_insert(sp);
            continue;
        }
        if fallback.as_ref().is_none_or(|(b, _)| off < *b) {
            fallback = Some((off, sp));
        }
    }
    // A primer at the right temperature whose 3′ end is held down still
    // beats one at the wrong temperature: the fold is a risk and the
    // temperature is a certainty.
    blocked.or(fallback.map(|(_, sp)| sp))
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
            // ...and, if we designed it, it is one someone would order. An
            // owned primer is held to the binding checks above but not to
            // these: it already exists, and refusing to use M13 forward
            // because it ends in T would be advice nobody asked for.
            if sp.owned.is_none() {
                assert!((MIN_PRIMER..=MAX_PRIMER).contains(&sp.primer.seq.len()));
                assert!(sp.primer.gc_clamp);
            }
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
        assert!(!w.both_strands);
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

    const M13_F: &str = "GTAAAACGACGGCCAGT";
    const M13_R: &str = "CAGGAAACAGCTATGAC";

    fn owned(pairs: &[(&str, &str)]) -> Vec<Owned> {
        pairs.iter().map(|(n, s)| Owned { name: (*n).into(), seq: s.as_bytes().to_vec() }).collect()
    }

    /// pUC19 is the case this is for: it has the M13 sites, so anyone
    /// sequencing one already owns two of the primers a walk would design.
    /// Using them is a reaction and an oligo saved each, and the set has to
    /// say which ones they are so nobody orders them twice.
    #[test]
    fn a_primer_already_in_hand_is_used_instead_of_designing_another() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let plain = fwd(&p);
        let have = owned(&[("M13-F", M13_F), ("M13-R", M13_R)]);
        let w = check(&p, walk_with(&p, 58.0, TmConditions::default(), false, &have));
        assert!(w.is_complete(), "{} bp unread", w.uncovered);
        // Both are really in the set, named, and the forward one is counted
        // as forward coverage.
        let mine: Vec<&str> = w.primers.iter().filter_map(|sp| sp.owned.as_deref()).collect();
        assert_eq!(mine.len(), 2, "{mine:?}");
        assert!(mine.contains(&"M13-F") && mine.contains(&"M13-R"));
        let m13f = w.primers.iter().find(|sp| sp.owned.as_deref() == Some("M13-F")).unwrap();
        assert_eq!(m13f.strand, Strand::Forward);
        assert_eq!(m13f.primer.seq, M13_F.as_bytes());
        // An owned reverse primer in a one-direction walk is not a reverse
        // walk, and the set must not claim to be one.
        assert!(!w.both_strands);
        assert!(w.primers.iter().any(|sp| sp.strand == Strand::Reverse));
        // And the point of it: fewer primers to order than without them.
        let designed = w.primers.iter().filter(|sp| sp.owned.is_none()).count();
        assert!(designed < plain.primers.len(), "{designed} designed vs {} before", plain.primers.len());
    }

    /// M13 reverse binds the other way round, and that is how it is used.
    /// A walk that took it as forward coverage would leave a real gap while
    /// reporting none, which is the failure this whole module is built to
    /// avoid.
    #[test]
    fn an_owned_primer_is_coverage_only_on_the_strand_it_reads() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let have = owned(&[("M13-R", M13_R)]);
        let w = check(&p, walk_with(&p, 58.0, TmConditions::default(), true, &have));
        let m13r = w.primers.iter().find(|sp| sp.owned.as_deref() == Some("M13-R")).unwrap();
        assert_eq!(m13r.strand, Strand::Reverse);
        assert!(w.both_strands);
        // Its read runs back down the molecule from its 3' end, like any
        // other reverse primer's.
        let n = p.len();
        assert_eq!(m13r.reads_end % n, (m13r.start + n - DEAD_ZONE) % n);
        // The forward half of the set still reads everything forward: a
        // reverse primer is not forward coverage, however much it reads.
        let reach = |s: Strand| {
            (0..n).all(|b| w.primers.iter().any(|sp| sp.strand == s && sp.covers(b, n)))
        };
        assert!(reach(Strand::Forward) && reach(Strand::Reverse));
        assert!(w.is_confirmed());
    }

    /// Free coverage has to be coverage you can believe. A primer that binds
    /// twice gives a mixed trace and reads nothing reliably; one for a
    /// different plasmid in the same file binds not at all. Neither is an
    /// error worth stopping for, and neither may be counted.
    #[test]
    fn a_primer_that_cannot_give_a_clean_trace_is_not_free_coverage() {
        // A plasmid with a repeated element in it — a duplicated promoter or
        // terminator is ordinary enough — so that a real primer out of it
        // genuinely has two sites.
        let mut p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let repeat = p.subseq(100, 160);
        p.seq.extend_from_slice(&repeat);
        let twice = String::from_utf8(p.subseq(100, 122)).unwrap();
        assert_eq!(primer::find_binding_sites(&p, twice.as_bytes(), twice.len(), 0).len(), 2);

        let plain = walk(&p, 58.0, TmConditions::default());
        let have = owned(&[
            ("elsewhere", "TTTTTTTTTTTTTTTTTTTTGGGGGGGGCCCCCCCC"),
            ("ambiguous", &twice),
        ]);
        let w = walk_with(&p, 58.0, TmConditions::default(), false, &have);
        assert!(w.primers.iter().all(|sp| sp.owned.is_none()), "a doubtful primer was counted");
        assert_eq!(w.primers.len(), plain.primers.len());
        assert_eq!(w.uncovered, plain.uncovered);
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

    /// A primer the polymerase cannot start from is not a primer, so the
    /// walk steps back rather than ordering it.
    ///
    /// The trap is planted at exactly the position `pick` looks at first,
    /// and the test proves that twice over: it checks that the primer
    /// growing from that very position *is* held down at its 3′ end — so
    /// the old code would have ordered it — and then that the one `pick`
    /// returns is not, and still covers the base it had to reach.
    #[test]
    fn a_primer_that_cannot_be_extended_is_passed_over() {
        let cond = TmConditions::default();
        // An arm, a loop, and the arm's reverse complement: whatever length
        // `grow_primer` settles on, the 3′ end is in the stem.
        let trap = b"GGGGCCGCATTTTTGCGGCCCC";
        // Filler with no structure and no repeats, so every other position
        // in the window grows an ordinary primer that binds once.
        let mut seq = Vec::new();
        let mut x: u64 = 0x5eed;
        while seq.len() < 3000 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seq.push(b"ACGT"[(x >> 33) as usize % 4]);
        }
        // Plant it where the first candidate starts.
        let must_cover = 1500;
        let latest = must_cover - (MIN_PRIMER + DEAD_ZONE);
        seq[latest..latest + trap.len()].copy_from_slice(trap);
        let p = Plasmid {
            name: "trap".into(),
            description: String::new(),
            seq,
            circular: true,
            features: vec![],
        };

        // The trap is really a trap: the primer at the ideal position has
        // its own 3′ end held down, and is otherwise good enough to be
        // chosen — right temperature, G/C at the end.
        let at_latest = primer::grow_primer(&p.subseq(latest, latest + 60), 60.0, cond)
            .expect("a primer grows there");
        assert!(at_latest.gc_clamp);
        assert!((at_latest.tm - 60.0).abs() <= TM_TOLERANCE, "Tm {}", at_latest.tm);
        let len = at_latest.seq.len();
        assert!(
            fold::concerns(&at_latest.seq, cond).blocks_the_three_prime_end(len),
            "the trap does not actually trap: {:?}",
            String::from_utf8_lossy(&at_latest.seq)
        );

        // And `pick` does not take it.
        let got = pick(&p, must_cover, 60.0, cond).expect("some primer is found");
        assert_ne!(got.primer.seq, at_latest.seq, "the held-down primer was chosen anyway");
        let n = p.len();
        assert!(got.covers(must_cover, n), "stepping back lost the base it had to read");
        assert!(
            !fold::concerns(&got.primer.seq, cond)
                .blocks_the_three_prime_end(got.primer.seq.len()),
            "the one chosen instead cannot be extended either: {:?}",
            String::from_utf8_lossy(&got.primer.seq)
        );
    }

    /// Stepping back must not cost coverage — the preference is a
    /// tie-break inside a window that was already being walked, not a
    /// filter that can empty it.
    ///
    /// Two claims, and the first is the one that matters: pBR322 is still
    /// read end to end (`both_strands_of_pbr322_are_read_end_to_end` and
    /// the other walk tests say so on the same code path). The second is
    /// that on a real molecule nothing the walk hands over is held down at
    /// its 3′ end, which is the outcome the preference exists for.
    #[test]
    fn a_real_walk_hands_over_nothing_that_cannot_start() {
        let cond = TmConditions::default();
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let w = walk_both(&p, 60.0, cond);
        assert!(w.is_complete(), "the walk stopped covering the molecule");
        for sp in &w.primers {
            if sp.owned.is_some() {
                continue;
            }
            let len = sp.primer.seq.len();
            assert!(
                !fold::concerns(&sp.primer.seq, cond).blocks_the_three_prime_end(len),
                "{} at {} cannot be extended: {:?}",
                String::from_utf8_lossy(&sp.primer.seq),
                sp.position(),
                fold::concerns(&sp.primer.seq, cond)
                    .lines(len)
                    .iter()
                    .map(|l| l.text.clone())
                    .collect::<Vec<_>>()
            );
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


