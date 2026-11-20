//! Putting a read where it belongs on a plasmid.
//!
//! The question underneath "is my construct right?": given a sequencing read,
//! which stretch of the molecule is it a reading of, which way round, and
//! where exactly does it disagree?
//!
//! Three things make this harder than matching two strings, and all three are
//! ordinary rather than exotic:
//!
//! - A read may be of **either strand**. A trace from a reverse primer reads
//!   the bottom strand, and nothing in the file says so.
//! - A plasmid is **circular**, so a read can run off the end and carry on at
//!   base 1. Aligning against the sequence as written would cut such a read in
//!   half and report both halves as poor.
//! - A trace is **dirty at both ends**. The first few dozen bases and the last
//!   couple of hundred are routinely unreadable, and forcing them into the
//!   alignment turns a perfect construct into one with sixty differences.
//!
//! So: the strand is decided by trying both, the circle by aligning against
//! the sequence written twice, and the dirty ends by aligning **locally** —
//! the result is the stretch that genuinely matches, and the read's own ends
//! are reported as clipped rather than counted as errors.
//!
//! What this module deliberately does not do is judge. It says what the read
//! says; whether a difference matters is [`crate::verify`]'s question.

use std::collections::HashMap;

use crate::dna;
use crate::plasmid::Strand;

/// Length of the exact matches used to find roughly where a read sits.
///
/// Twelve bases occur by chance about once in sixteen million, so in a
/// plasmid a shared 12-mer means something; short enough that a read with a
/// difference every fifty bases still has plenty of them.
const SEED: usize = 12;

/// Seeds agreeing on one position before it is believed. One can be a repeat
/// — a plasmid is full of them — and two can be bad luck.
const MIN_SEEDS: usize = 3;

/// How far either side of the seeded position the alignment may wander, to
/// leave room for insertions and deletions.
const MARGIN: usize = 60;

const MATCH: i32 = 2;
const MISMATCH: i32 = -4;
/// One gap costs more than a mismatch on purpose: in a Sanger read a
/// substitution is the common fault and an indel the rare one, so the
/// alignment should not buy its way out of a mismatch with a gap.
const GAP: i32 = -6;

/// What happened at one position of an alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Step {
    /// Same base in both.
    Same,
    /// Different base in the read.
    Swap,
    /// A base in the read that the template does not have.
    Insert,
    /// A base in the template that the read does not have.
    Delete,
}

/// Where a read sits on a molecule, and how well.
#[derive(Debug, Clone, PartialEq)]
pub struct Aligned {
    /// Which strand the read is a reading of. `Reverse` means the read as
    /// given is the reverse complement of the template stretch.
    pub strand: Strand,
    /// First template base covered (0-based). May be anywhere on a circle.
    pub start: usize,
    /// One past the last template base covered; wraps on a circle, so this
    /// can be less than `start`.
    pub end: usize,
    /// The part of the read that aligned, as given (before any
    /// reverse-complementing), `[from, to)`.
    pub read_from: usize,
    pub read_to: usize,
    /// One entry per aligned column, template 5'→3'.
    pub steps: Vec<Step>,
    pub matches: usize,
    pub mismatches: usize,
    /// Bases in the read that are not in the template.
    pub inserted: usize,
    /// Bases in the template that are missing from the read.
    pub deleted: usize,
}

impl Aligned {
    /// Matching bases as a fraction of the aligned columns.
    pub fn identity(&self) -> f64 {
        let total = self.matches + self.mismatches + self.inserted + self.deleted;
        if total == 0 { 0.0 } else { self.matches as f64 / total as f64 }
    }

    /// Template bases this read covers.
    pub fn covered(&self) -> usize {
        self.matches + self.mismatches + self.deleted
    }

    /// Bases of the read left out at its ends: the dirty start and the tail
    /// that ran out of signal. Reported rather than counted as errors.
    pub fn clipped(&self, read_len: usize) -> (usize, usize) {
        (self.read_from, read_len - self.read_to)
    }

    /// Where the aligned stretch sits in the read **as the aligner turned it
    /// round** — the reverse complement, for a reverse-strand hit.
    ///
    /// [`Aligned::read_from`] and `read_to` name bases of the read as the
    /// caller gave it, which is what a person wants to be told. Anything
    /// walking the steps alongside the read's own bases or scores needs the
    /// other one, and getting them mixed up reads a trace's quality
    /// backwards — which looks like it works, because a wrongly scored
    /// difference is still a difference.
    pub fn oriented_span(&self, read_len: usize) -> (usize, usize) {
        match self.strand {
            Strand::Reverse => (read_len - self.read_to, read_len - self.read_from),
            _ => (self.read_from, self.read_to),
        }
    }
}

/// Align `read` to `template`, trying both strands.
///
/// `None` when the read does not belong to this molecule at all — which is an
/// answer, and a common one: a trace from the wrong tube.
pub fn align(template: &[u8], circular: bool, read: &[u8]) -> Option<Aligned> {
    if template.is_empty() || read.len() < SEED {
        return None;
    }
    let index = index_template(template, circular, read.len());
    let fwd = align_one(circular, read, &index, Strand::Forward);
    let rc = dna::revcomp(read);
    let rev = align_one(circular, &rc, &index, Strand::Reverse);
    match (fwd, rev) {
        (Some(a), Some(b)) => Some(if score_of(&a) >= score_of(&b) { a } else { b }),
        (a, b) => a.or(b),
    }
}

/// How good an alignment is, for choosing between the two strands: length
/// matters as well as identity, or a flawless twenty-base agreement would
/// beat a real one across the whole read.
fn score_of(a: &Aligned) -> i32 {
    a.matches as i32 * MATCH + a.mismatches as i32 * MISMATCH + (a.inserted + a.deleted) as i32 * GAP
}

/// A `SEED`-mer as a number, two bits a base. `None` for anything with an
/// ambiguity code in it, which cannot anchor anything anyway.
pub(crate) fn packed(k: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in k {
        v = (v << 2)
            | match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return None,
            };
    }
    Some(v)
}

/// The template as the aligner sees it: written twice when circular, so a
/// read through the origin is one stretch rather than two halves.
struct Index {
    /// Template, possibly doubled.
    seq: Vec<u8>,
    /// Real length, for bringing positions back onto the molecule.
    n: usize,
    /// Where each `SEED`-mer of `seq` occurs, by its packed value.
    seeds: HashMap<u64, Vec<usize>>,
}

fn index_template(template: &[u8], circular: bool, read_len: usize) -> Index {
    let n = template.len();
    let mut seq = template.to_vec();
    if circular {
        // Enough of a second copy for any read to cross the origin whole.
        let extra = (read_len + MARGIN).min(n);
        seq.extend_from_slice(&template[..extra]);
    }
    let mut seeds: HashMap<u64, Vec<usize>> = HashMap::new();
    if seq.len() >= SEED {
        for i in 0..=seq.len() - SEED {
            if let Some(k) = packed(&seq[i..i + SEED]) {
                seeds.entry(k).or_default().push(i);
            }
        }
    }
    Index { seq, n, seeds }
}

fn align_one(circular: bool, read: &[u8], index: &Index, strand: Strand) -> Option<Aligned> {
    // Where the read sits, by majority vote of its seeds. A diagonal is
    // "template position minus read position": every seed of a correctly
    // placed read votes for the same one, give or take its indels.
    let mut votes: HashMap<i64, usize> = HashMap::new();
    for (r, w) in read.windows(SEED).enumerate() {
        let Some(key) = packed(w) else { continue };
        if let Some(hits) = index.seeds.get(&key) {
            // A seed matching all over the molecule says nothing about where
            // this read is; it is a repeat, and it votes for nothing.
            if hits.len() > 4 {
                continue;
            }
            for &t in hits {
                *votes.entry(t as i64 - r as i64).or_default() += 1;
            }
        }
    }
    let (diag, n_seeds) = votes.into_iter().max_by_key(|&(d, c)| (c, -d))?;
    if n_seeds < MIN_SEEDS {
        return None;
    }

    // The window of template the read could possibly cover.
    let from = (diag - MARGIN as i64).max(0) as usize;
    let to = ((diag + read.len() as i64 + MARGIN as i64).max(0) as usize).min(index.seq.len());
    if to <= from {
        return None;
    }
    let window = &index.seq[from..to];

    let (steps, t_off, t_len, r_off, r_len) = smith_waterman(window, read)?;
    let (mut matches, mut mismatches, mut inserted, mut deleted) = (0, 0, 0, 0);
    for s in &steps {
        match s {
            Step::Same => matches += 1,
            Step::Swap => mismatches += 1,
            Step::Insert => inserted += 1,
            Step::Delete => deleted += 1,
        }
    }
    if matches == 0 {
        return None;
    }

    let n = index.n;
    let start = (from + t_off) % n;
    let end = if circular { (from + t_off + t_len) % n } else { from + t_off + t_len };
    // Reported against the read as the caller gave it, so a reverse-strand
    // hit names bases of the file they handed over and not of our copy.
    let (read_from, read_to) = match strand {
        Strand::Reverse => (read.len() - r_off - r_len, read.len() - r_off),
        _ => (r_off, r_off + r_len),
    };

    Some(Aligned {
        strand,
        start,
        end,
        read_from,
        read_to,
        steps,
        matches,
        mismatches,
        inserted,
        deleted,
    })
}

/// Local alignment: the best-matching stretch of the two, with the ends left
/// out rather than forced in.
///
/// Returns the steps template 5'→3', the offset and length used in each.
#[allow(clippy::type_complexity)]
fn smith_waterman(t: &[u8], r: &[u8]) -> Option<(Vec<Step>, usize, usize, usize, usize)> {
    let (tn, rn) = (t.len(), r.len());
    if tn == 0 || rn == 0 {
        return None;
    }
    // Traceback: 0 = stop, 1 = diagonal, 2 = up (gap in template), 3 = left.
    let mut back = vec![0u8; (tn + 1) * (rn + 1)];
    let mut prev = vec![0i32; rn + 1];
    let mut cur = vec![0i32; rn + 1];
    let (mut best, mut best_at) = (0i32, (0usize, 0usize));

    for i in 1..=tn {
        cur[0] = 0;
        for j in 1..=rn {
            let same = t[i - 1].eq_ignore_ascii_case(&r[j - 1]);
            let diag = prev[j - 1] + if same { MATCH } else { MISMATCH };
            let up = prev[j] + GAP; // template base, no read base: a deletion
            let left = cur[j - 1] + GAP; // read base, no template base
            let (score, dir) = [(diag, 1u8), (up, 2), (left, 3)]
                .into_iter()
                .fold((0i32, 0u8), |acc, (s, d)| if s > acc.0 { (s, d) } else { acc });
            cur[j] = score;
            back[i * (rn + 1) + j] = dir;
            if score > best {
                best = score;
                best_at = (i, j);
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    if best == 0 {
        return None;
    }

    let (mut i, mut j) = best_at;
    let (end_i, end_j) = (i, j);
    let mut steps = Vec::new();
    loop {
        match back[i * (rn + 1) + j] {
            1 => {
                steps.push(if t[i - 1].eq_ignore_ascii_case(&r[j - 1]) { Step::Same } else { Step::Swap });
                i -= 1;
                j -= 1;
            }
            2 => {
                steps.push(Step::Delete);
                i -= 1;
            }
            3 => {
                steps.push(Step::Insert);
                j -= 1;
            }
            _ => break,
        }
    }
    steps.reverse();
    Some((steps, i, end_i - i, j, end_j - j))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmpl() -> Vec<u8> {
        // 240 bases with no long repeat, so seeding is unambiguous.
        let mut v = Vec::new();
        let mut x: u64 = 12345;
        while v.len() < 240 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            v.push(b"ACGT"[(x >> 33) as usize % 4]);
        }
        v
    }

    /// A clean read of a stretch lands exactly on it, both ways round.
    #[test]
    fn a_perfect_read_lands_where_it_came_from() {
        let t = tmpl();
        let read = t[50..170].to_vec();
        let a = align(&t, true, &read).expect("forward read should align");
        assert_eq!((a.strand, a.start, a.end), (Strand::Forward, 50, 170));
        assert_eq!((a.matches, a.mismatches, a.inserted, a.deleted), (120, 0, 0, 0));
        assert_eq!(a.identity(), 1.0);

        let b = align(&t, true, &dna::revcomp(&read)).expect("reverse read should align");
        assert_eq!((b.strand, b.start, b.end), (Strand::Reverse, 50, 170));
        assert_eq!(b.mismatches, 0);
    }

    /// The whole point of aligning rather than comparing: a difference is
    /// found at the base it is at, and the rest still matches.
    #[test]
    fn a_single_substitution_is_one_difference_and_nothing_else() {
        let t = tmpl();
        let mut read = t[40..160].to_vec();
        let at = 60;
        read[at] = if read[at] == b'A' { b'C' } else { b'A' };
        let a = align(&t, true, &read).unwrap();
        assert_eq!((a.mismatches, a.inserted, a.deleted), (1, 0, 0));
        assert_eq!(a.matches, 119);
        // And it is at the base it was put at.
        let swaps: Vec<usize> = a.steps.iter().enumerate().filter(|(_, s)| **s == Step::Swap).map(|(i, _)| i).collect();
        assert_eq!(swaps, vec![at]);
    }

    /// A deleted base is a deletion, not a run of mismatches from there on.
    /// This is the case a straight comparison gets wrong, and gets wrong
    /// loudly: every base after the deletion reads as different.
    #[test]
    fn a_dropped_base_is_one_deletion_not_a_shifted_read() {
        let t = tmpl();
        let mut read = t[40..160].to_vec();
        read.remove(60);
        let a = align(&t, true, &read).unwrap();
        assert_eq!((a.deleted, a.inserted), (1, 0), "{:?}", a.steps);
        assert!(a.mismatches <= 1, "{} mismatches: {:?}", a.mismatches, a.steps);
        assert!(a.identity() > 0.98);
    }

    /// An extra base is an insertion, by the same argument.
    #[test]
    fn an_extra_base_is_one_insertion() {
        let t = tmpl();
        let mut read = t[40..160].to_vec();
        read.insert(60, b'A');
        let a = align(&t, true, &read).unwrap();
        assert_eq!(a.inserted, 1, "{:?}", a.steps);
        assert_eq!(a.deleted, 0);
    }

    /// The reason the template is written twice: a read across base 1 is one
    /// stretch of a circle, not two poor halves.
    #[test]
    fn a_read_through_the_origin_is_one_alignment() {
        let t = tmpl();
        let n = t.len();
        let mut read = t[n - 60..].to_vec();
        read.extend_from_slice(&t[..60]);
        let a = align(&t, true, &read).unwrap();
        assert_eq!((a.start, a.end), (n - 60, 60), "{a:?}");
        assert_eq!(a.mismatches, 0);
        assert_eq!(a.covered(), 120);
        // On a linear molecule the same read is not one stretch, and the
        // alignment must not pretend otherwise: only one half can match.
        let lin = align(&t, false, &read).unwrap();
        assert!(lin.covered() <= 70, "linear: {lin:?}");
    }

    /// A trace is unreadable at both ends. Those bases are clipped, not
    /// counted as the construct being wrong — the difference between "your
    /// plasmid is perfect" and "your plasmid has sixty errors".
    #[test]
    fn dirty_ends_are_clipped_rather_than_called_differences() {
        let t = tmpl();
        let mut read = b"TTTTTTTTTTTTTTTTTTTT".to_vec(); // 20 bases of junk
        read.extend_from_slice(&t[80..180]);
        read.extend_from_slice(b"GGGGGGGGGGGGGGGGGGGG");
        let a = align(&t, true, &read).unwrap();
        assert_eq!((a.start, a.end), (80, 180), "{a:?}");
        assert!(a.mismatches <= 2, "{} mismatches", a.mismatches);
        let (head, tail) = a.clipped(read.len());
        assert!(head >= 18 && tail >= 18, "clipped {head}/{tail}");
    }

    /// Real DNA, real read length. pBR322 is 4361 bp and full of the
    /// repeats and skewed composition a generated template has none of, and
    /// a Sanger read is ~900 bases with a handful of miscalls in it.
    #[test]
    fn a_realistic_read_of_a_real_plasmid() {
        let p = crate::plasmid::Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let (from, len) = (1500usize, 900usize);
        let mut read = p.seq[from..from + len].to_vec();
        // Miscalls at a rate a good trace has in its middle.
        for at in [37usize, 198, 402, 655, 870] {
            read[at] = match read[at] {
                b'A' => b'G',
                b'G' => b'A',
                b'C' => b'T',
                _ => b'C',
            };
        }
        let a = align(&p.seq, p.circular, &read).expect("should align");
        assert_eq!((a.start, a.end), (from, from + len));
        assert_eq!(a.mismatches, 5, "{:?}", a.steps.iter().filter(|s| **s != Step::Same).count());
        assert_eq!((a.inserted, a.deleted), (0, 0));
        assert!(a.identity() > 0.99);

        // The same read the other way round is the same stretch.
        let b = align(&p.seq, p.circular, &dna::revcomp(&read)).unwrap();
        assert_eq!((b.strand, b.start, b.end), (Strand::Reverse, from, from + len));
        assert_eq!(b.mismatches, 5);
    }

    /// Walking the steps means indexing the read the aligner actually used,
    /// which for a reverse hit is the reverse complement. The span has to
    /// point at the same bases from either end.
    #[test]
    fn the_oriented_span_names_the_same_bases_from_either_end() {
        let t = tmpl();
        let mut read = b"TTTTTTTTTTTTTTTTTTTT".to_vec();
        read.extend_from_slice(&t[80..180]);
        let rc = dna::revcomp(&read);
        let a = align(&t, true, &rc).unwrap();
        assert_eq!(a.strand, Strand::Reverse);
        let (o_from, o_to) = a.oriented_span(rc.len());
        // The oriented read is the reverse complement of what we handed over,
        // and its aligned stretch is the template's own bases.
        let oriented = dna::revcomp(&rc);
        assert_eq!(&oriented[o_from..o_to], &t[a.start..a.end]);
        // A forward hit's two spans are the same thing.
        let f = align(&t, true, &read).unwrap();
        assert_eq!(f.oriented_span(read.len()), (f.read_from, f.read_to));
    }

    /// A read from another tube belongs to no part of this molecule, and
    /// saying so is the answer. Reporting its best 20-base agreement as an
    /// alignment would be worse than useless.
    #[test]
    fn a_read_of_something_else_does_not_align() {
        let t = tmpl();
        let other: Vec<u8> = (0..300).map(|i| b"ACGT"[(i * 7 + i / 4) % 4]).collect();
        assert!(align(&t, true, &other).is_none());
        // Nor does something too short to seed at all.
        assert!(align(&t, true, b"ACGT").is_none());
    }
}
