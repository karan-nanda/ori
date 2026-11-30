//! Joining overlapping Sanger reads into one sequence, with no reference.
//!
//! Every other way Ori reads a trace back asks *"is this the construct I
//! designed?"* — and that is the better question, because it can be answered
//! with a verdict. This module is for the case where there is nothing to ask
//! it against: a plasmid somebody sent in a tube, a stock with no file, an
//! insert whose provenance was lost. The reads are all there is, so the
//! sequence has to come out of them agreeing with each other.
//!
//! That makes it the one thing in Ori whose output is **not** a verdict, and
//! the honesty has to be built differently. A contig is a claim about a
//! molecule that nothing independent has checked, so every weakness in it is
//! carried on the result rather than smoothed over:
//!
//! - **Depth is per base** ([`Contig::depth`]). A base read once has been
//!   read once; it is in the contig because something had to be, not because
//!   two reads agreed about it. [`Contig::read_once`] counts them, and that
//!   number belongs next to the sequence wherever it is shown.
//! - **Disagreements are kept, not voted away.** Where reads differ, the
//!   majority wins the base — there has to be a base — but the loser is
//!   reported with how many reads said it and at what quality
//!   ([`Contig::disagreements`]). A heterozygous position, a mixed culture
//!   and a miscall all look like this, and Ori cannot tell them apart.
//! - **Reads that join nothing are named** ([`Assembly::unplaced`]).
//! - **Gaps are not bridged.** Reads that do not overlap give more than one
//!   contig, and the count is the answer: two contigs means a stretch in the
//!   middle that nobody read, and joining them in the order they happen to
//!   come out of the aligner would invent it.
//!
//! The overlap engine is [`crate::align`], the same local alignment that
//! places a read on a plasmid — so a read's strand is decided by trying
//! both, the dirty ends are clipped rather than counted as errors, and none
//! of that can drift away from what verification does with the same read.
//!
//! **What it refuses to do:**
//!
//! - It does not close a circle. A plasmid's two ends meeting is a claim
//!   about the molecule's topology, and overlapping sequence at both ends of
//!   a contig is also what a direct repeat looks like.
//! - It does not resolve a repeat longer than a read. Nothing can: the reads
//!   do not contain the information. Short of saying so, this is the reason a
//!   contig of a plasmid should be verified against a design once there is
//!   one.
//! - It does not merge an indel. Where one read has a base its neighbours do
//!   not, the contig keeps the length it was seeded with and the read's
//!   insertion is counted on [`Placed::indels`], because shifting every
//!   coordinate downstream on the word of one read is how a one-base miscall
//!   becomes a frameshift in somebody's gene.

use crate::align::{self, Step};
use crate::dna;
use crate::plasmid::{Feature, Plasmid, Strand};
use crate::verify::Read;

/// Aligned bases two reads must share before Ori will join them. Thirty
/// bases of agreement is not something a plasmid offers by chance, and
/// Sanger reads overlap by hundreds when the walk was designed at all.
pub const MIN_OVERLAP: usize = 30;

/// How well the overlap has to agree. Trimmed Sanger reads agree almost
/// perfectly; the slack is for the miscalls that survive trimming, not for
/// joining two things that are nearly the same.
pub const MIN_IDENTITY: f64 = 0.90;

/// Where one read sits in the contig, and how well it fits.
#[derive(Debug, Clone, PartialEq)]
pub struct Placed {
    pub name: String,
    /// Which way round the read was used. `Reverse` means the contig carries
    /// its reverse complement.
    pub strand: Strand,
    /// First contig base it covers, and one past the last. 0-based.
    pub start: usize,
    pub end: usize,
    /// Bases where it disagrees with the finished contig.
    pub mismatches: usize,
    /// Bases it has that the contig does not, plus bases the contig has that
    /// it does not. Reported, never applied — see the module note.
    pub indels: usize,
}

impl Placed {
    pub fn len(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// One position where the reads do not say the same thing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Disagreement {
    /// Contig position, 0-based.
    pub at: usize,
    /// The base the contig carries: what the majority said.
    pub kept: u8,
    /// What the rest said. Only the commonest dissenter, since a third
    /// opinion at one base of a Sanger read is noise.
    pub other: u8,
    pub votes_kept: usize,
    pub votes_other: usize,
    /// The best quality score behind the dissenting base. A disagreement at
    /// Q40 is a different thing from one at Q8, and the number is the only
    /// way to tell.
    pub best_q_other: u8,
}

/// A stretch of sequence the reads agree on, and everything known about how
/// well they agree.
#[derive(Debug, Clone, PartialEq)]
pub struct Contig {
    pub bases: Vec<u8>,
    /// Reads covering each base. Saturates at 255, which no Sanger pile
    /// reaches.
    pub depth: Vec<u8>,
    /// Which strands covered each base: bit 1 forward, bit 2 reverse, so 3
    /// is both. A base read from both directions was read by two traces that
    /// had to agree.
    pub strands: Vec<u8>,
    pub reads: Vec<Placed>,
    pub disagreements: Vec<Disagreement>,
    /// Bases at the end of the contig that read the same as its start, when
    /// there are enough of them to mean something.
    ///
    /// This is what a plasmid walked right round looks like: the last reads
    /// run back into the first, and the join is written twice — 141 bases of
    /// tandem duplication in the case that found this, in a contig longer
    /// than the molecule it came from. It is *also* what a direct repeat
    /// looks like, and the reads cannot tell the two apart, so Ori reports
    /// the measurement and neither trims the contig nor closes it.
    pub ends_repeat: Option<usize>,
}

impl Contig {
    pub fn len(&self) -> usize {
        self.bases.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// Bases only one read reached. Nothing checked these.
    pub fn read_once(&self) -> usize {
        self.depth.iter().filter(|&&d| d == 1).count()
    }

    /// Bases read in both directions.
    pub fn both_strands(&self) -> usize {
        self.strands.iter().filter(|&&s| s == 3).count()
    }

    /// The contig as a construct, carrying its own evidence as annotations:
    /// where each read sat, every base only one read reached, and every
    /// position the reads disagreed about.
    ///
    /// The annotations are the whole point of returning a [`Plasmid`] rather
    /// than a sequence. A bare contig on screen looks exactly like a file
    /// somebody deposited — the map, the translations and the digest all
    /// behave the same — and the one thing that makes it different is that
    /// nothing has checked it. Put on the molecule, that difference is in
    /// front of whoever opens it, in the map and the feature list, and it
    /// travels with the sequence into GenBank or `.dna` instead of living in
    /// a panel they had to be looking at.
    ///
    /// **Linear, always.** Overlapping sequence at both ends of a contig is
    /// what a closed circle looks like and also what a direct repeat looks
    /// like, and Ori cannot tell them apart from the reads.
    pub fn to_plasmid(&self, name: &str) -> Plasmid {
        let mut features = Vec::new();
        for r in &self.reads {
            features.push(feature(
                "misc_feature",
                &r.name,
                r.start,
                r.end,
                r.strand,
                "sequencing read",
            ));
        }
        // Every run of bases one read reached, as one feature per run: the
        // stretches to re-read, which is the one thing somebody does about a
        // contig.
        let mut at = 0;
        while at < self.depth.len() {
            if self.depth[at] > 1 {
                at += 1;
                continue;
            }
            let from = at;
            while at < self.depth.len() && self.depth[at] <= 1 {
                at += 1;
            }
            features.push(feature(
                "misc_feature",
                "read once",
                from,
                at,
                Strand::None,
                "only one read covers this: nothing has checked it",
            ));
        }
        for d in &self.disagreements {
            features.push(feature(
                "variation",
                &format!("{}/{}", d.kept as char, d.other as char),
                d.at,
                d.at + 1,
                Strand::None,
                &format!(
                    "{} read(s) called {}, {} called {} (best Q{})",
                    d.votes_kept, d.kept as char, d.votes_other, d.other as char, d.best_q_other
                ),
            ));
        }
        // The duplicated join of a circle read right round, on the molecule
        // where it will be seen: it is the one thing here somebody has to
        // act on, since those bases are written twice.
        if let Some(n) = self.ends_repeat {
            features.push(feature(
                "repeat_region",
                "same as the start",
                self.bases.len() - n,
                self.bases.len(),
                Strand::None,
                "these bases also read at the start of the contig: a circle read right round, \
                 or a repeat — the reads cannot say which",
            ));
        }
        Plasmid {
            name: name.to_string(),
            description: format!("Contig assembled from {} sequencing read(s)", self.reads.len()),
            seq: self.bases.clone(),
            circular: false,
            features,
        }
    }
}

/// A feature with its `/label` set, which is what carries the name through a
/// save — a label put only in the struct is lost the moment the file is
/// written.
fn feature(kind: &str, label: &str, start: usize, end: usize, strand: Strand, note: &str) -> Feature {
    Feature {
        kind: kind.to_string(),
        label: label.to_string(),
        start,
        end,
        strand,
        qualifiers: vec![
            ("label".into(), label.to_string()),
            ("note".into(), note.to_string()),
        ],
    }
}

/// What came out of a pile of reads.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Assembly {
    /// Longest first. More than one means the reads leave a gap.
    pub contigs: Vec<Contig>,
    /// Reads that produced nothing at all, and why: too short to carry an
    /// overlap, or — which should not happen — placed while the contig was
    /// growing and not on the finished one.
    ///
    /// A long read that simply matches nothing else is *not* here. It
    /// becomes a contig of its own, which is the honest answer for it, and
    /// [`Assembly::summary`] says it is one read rather than a contig.
    pub unplaced: Vec<(String, String)>,
}

impl Assembly {
    /// One line, the way somebody would say it out loud — including the
    /// reads that joined nothing, which belong in the same sentence as the
    /// contig rather than in a panel somebody has to go and find.
    pub fn summary(&self) -> String {
        // Nothing came out: then the reasons *are* the answer, so they are
        // given rather than the count. The reasons differ — a read too
        // short to carry an overlap and a read of one base repeated, which
        // seeds a contig and then cannot be aligned back to it, are not the
        // same news — and one sentence covering both said neither.
        if self.contigs.is_empty() && !self.unplaced.is_empty() {
            let why: Vec<String> =
                self.unplaced.iter().map(|(n, w)| format!("{n} ({w})")).collect();
            return format!("Nothing to join: {}.", why.join("; "));
        }
        let mut s = self.about_contigs();
        if let Some(n) = self.contigs.first().and_then(|c| c.ends_repeat) {
            s += &format!(
                " Its last {n} bases read the same as its first: either it was read right round a \
                 circle, or those bases are a repeat — the reads cannot say which."
            );
        }
        if !self.unplaced.is_empty() {
            let names: Vec<&str> = self.unplaced.iter().map(|(n, _)| n.as_str()).collect();
            s += &format!(" {} read(s) joined nothing: {}.", names.len(), names.join(", "));
        }
        s
    }

    fn about_contigs(&self) -> String {
        let Some(first) = self.contigs.first() else {
            return "Nothing to join: no read here is long enough to overlap another.".to_string();
        };
        let joined: usize = self.contigs.iter().map(|c| c.reads.len()).sum();
        if self.contigs.len() > 1 {
            return format!(
                "These reads do not join into one sequence: {} contigs, the longest {} bases. \
                 Something between them was not read.",
                self.contigs.len(),
                first.len()
            );
        }
        if first.reads.len() < 2 {
            return format!(
                "One read, {} bases, joined to nothing else. This is a read, not a contig.",
                first.len()
            );
        }
        let once = first.read_once();
        format!(
            "{} bases from {joined} reads{}{}.",
            first.len(),
            if once > 0 { format!(", {once} of them read only once") } else { String::new() },
            if first.disagreements.is_empty() {
                String::new()
            } else {
                format!(", {} position(s) where the reads disagree", first.disagreements.len())
            }
        )
    }
}

/// The part of a read worth assembling, and its scores, turned to face the
/// way the contig does.
struct Oriented {
    bases: Vec<u8>,
    quality: Vec<u8>,
}

impl Oriented {
    fn of(r: &Read, strand: Strand) -> Oriented {
        let (from, to) = r.usable();
        let bases = r.bases[from..to].to_vec();
        let quality = if r.quality.len() == r.bases.len() {
            r.quality[from..to].to_vec()
        } else {
            Vec::new()
        };
        match strand {
            Strand::Reverse => Oriented {
                bases: dna::revcomp(&bases),
                quality: quality.into_iter().rev().collect(),
            },
            _ => Oriented { bases, quality },
        }
    }

    fn q(&self, at: usize) -> u8 {
        self.quality.get(at).copied().unwrap_or(0)
    }
}

/// Join what overlaps.
///
/// Greedy, seeded on the longest read: a contig grows by whichever remaining
/// read overlaps it, and when none does the rest start another contig.
///
// ponytail: greedy with one consensus pass, no re-layout. A Sanger pile is
// a handful of reads of one molecule, where greedy and optimal agree; if
// this ever meets hundreds of reads of a repeat-rich template, the upgrade
// is an overlap graph, not a bigger loop.
pub fn assemble(reads: &[Read]) -> Assembly {
    let mut out = Assembly::default();
    let mut left: Vec<usize> = (0..reads.len()).collect();

    // Too short to carry an overlap is an answer about that read, not a
    // failure of the assembly, and it is said about the trimmed read because
    // that is the part anything is built from.
    left.retain(|&i| {
        let (from, to) = reads[i].usable();
        if to - from >= MIN_OVERLAP {
            true
        } else {
            out.unplaced.push((
                reads[i].name.clone(),
                format!("{} good bases, under the {MIN_OVERLAP} needed to overlap", to - from),
            ));
            false
        }
    });
    // Longest first: a long seed gives short reads somewhere to land, where
    // the other way round grows the contig a few bases at a time and can
    // strand a read that overlapped the whole of it.
    left.sort_by_key(|&i| {
        let (from, to) = reads[i].usable();
        std::cmp::Reverse(to - from)
    });

    while !left.is_empty() {
        let seed = left.remove(0);
        let mut bases = Oriented::of(&reads[seed], Strand::Forward).bases;
        let mut members = vec![seed];

        // Keep sweeping: a read that could not reach the contig may overlap
        // what the last one added to it.
        loop {
            let mut joined = None;
            for (slot, &i) in left.iter().enumerate() {
                let fwd = Oriented::of(&reads[i], Strand::Forward);
                let Some(a) = align::align(&bases, false, &fwd.bases) else { continue };
                if a.covered() < MIN_OVERLAP || a.identity() < MIN_IDENTITY {
                    continue;
                }
                let o = Oriented::of(&reads[i], a.strand);
                let (from, to) = a.oriented_span(o.bases.len());
                // Only the bases that hang off the ends are new. The rest of
                // what the aligner clipped sits inside the contig already,
                // and appending it would write the overlap down twice.
                let before = from.saturating_sub(a.start);
                let after = (o.bases.len() - to).saturating_sub(bases.len() - a.end);
                if after > 0 {
                    let tail = o.bases[o.bases.len() - after..].to_vec();
                    bases.extend_from_slice(&tail);
                }
                if before > 0 {
                    let mut head = o.bases[..before].to_vec();
                    head.extend_from_slice(&bases);
                    bases = head;
                }
                joined = Some(slot);
                break;
            }
            match joined {
                Some(slot) => members.push(left.remove(slot)),
                None => break,
            }
        }

        let (contig, lost) = finish(reads, &members, bases);
        out.unplaced.extend(lost);
        // Sequence no read could be placed back on is not a contig, it is a
        // leftover of how it was built. A read of one base repeated — a
        // poly-A tail, a tract of Ns — seeds a contig and then cannot be
        // aligned to it, because every one of its 12-mers is a repeat and a
        // repeat votes for nothing. The sequence was still on screen, with
        // no read behind it and a summary that called it one read and said
        // in the same breath that the read had joined nothing.
        if contig.reads.is_empty() {
            continue;
        }
        out.contigs.push(contig);
    }

    out.contigs.sort_by_key(|c| std::cmp::Reverse(c.len()));
    out
}

/// Place every member on the finished contig and let them vote.
///
/// The placements made while the contig was growing were against a shorter
/// sequence, so they are thrown away and done again here. That costs one
/// alignment per read and removes the whole class of bug where a coordinate
/// was right when it was recorded and wrong by the time it was read.
fn finish(reads: &[Read], members: &[usize], bases: Vec<u8>) -> (Contig, Vec<(String, String)>) {
    let n = bases.len();
    let mut depth = vec![0u8; n];
    let mut strands = vec![0u8; n];
    // Per position: how many reads called each base, and the best score
    // behind each call.
    let mut votes: Vec<[(usize, u8); 4]> = vec![[(0, 0); 4]; n];
    let mut placed = Vec::new();
    let mut lost = Vec::new();

    for &i in members {
        let fwd = Oriented::of(&reads[i], Strand::Forward);
        let Some(a) = align::align(&bases, false, &fwd.bases) else {
            lost.push((reads[i].name.clone(), "did not place on the finished contig".into()));
            continue;
        };
        let o = Oriented::of(&reads[i], a.strand);
        let (from, _) = a.oriented_span(o.bases.len());
        let bit = if a.strand == Strand::Reverse { 2 } else { 1 };
        let (mut ci, mut ri) = (a.start, from);
        for step in &a.steps {
            match step {
                Step::Same | Step::Swap => {
                    if ci < n && ri < o.bases.len() {
                        depth[ci] = depth[ci].saturating_add(1);
                        strands[ci] |= bit;
                        if let Some(k) = slot_of(o.bases[ri]) {
                            let cell = &mut votes[ci][k];
                            cell.0 += 1;
                            cell.1 = cell.1.max(o.q(ri));
                        }
                    }
                    ci += 1;
                    ri += 1;
                }
                // A base the read has and the contig does not: counted, not
                // applied.
                Step::Insert => ri += 1,
                // A base the contig has and the read does not: no vote, and
                // no depth either — nothing read it.
                Step::Delete => ci += 1,
            }
        }
        placed.push(Placed {
            name: reads[i].name.clone(),
            strand: a.strand,
            start: a.start,
            end: a.end.min(n),
            mismatches: a.mismatches,
            indels: a.inserted + a.deleted,
        });
    }

    let mut bases = bases;
    let mut disagreements = Vec::new();
    for (at, cell) in votes.iter().enumerate() {
        let total: usize = cell.iter().map(|c| c.0).sum();
        if total == 0 {
            continue;
        }
        // The majority wins, and a tie goes to the better score — then to
        // the base the seed already put there, which is what `max_by_key`
        // leaves alone when nothing beats it.
        let seeded = slot_of(bases[at]);
        let best = (0..4)
            .max_by_key(|&k| (cell[k].0, cell[k].1, usize::from(Some(k) == seeded)))
            .unwrap();
        bases[at] = BASES[best];
        if let Some((k, c)) = (0..4)
            .filter(|&k| k != best && cell[k].0 > 0)
            .map(|k| (k, cell[k]))
            .max_by_key(|&(_, c)| (c.0, c.1))
        {
            disagreements.push(Disagreement {
                at,
                kept: BASES[best],
                other: BASES[k],
                votes_kept: cell[best].0,
                votes_other: c.0,
                best_q_other: c.1,
            });
        }
    }

    let ends_repeat = ends_repeat(&bases);
    (Contig { bases, depth, strands, reads: placed, disagreements, ends_repeat }, lost)
}

/// How many bases at the end of a contig read the same as its start.
///
/// Measured by aligning the contig's own tail against the rest of it, which
/// is the same local alignment everything else here uses — so what counts as
/// a match is one decision in one place.
fn ends_repeat(bases: &[u8]) -> Option<usize> {
    let n = bases.len();
    // Nothing to compare: the tail and the head would be the same bases.
    if n < MIN_OVERLAP * 4 {
        return None;
    }
    let tail_len = (n / 3).min(600);
    let (head, tail) = (&bases[..n - tail_len], &bases[n - tail_len..]);
    let a = align::align(head, false, tail)?;
    // It has to be the *start* it repeats, and read the same way round. A
    // tail matching the middle is an ordinary internal repeat and says
    // nothing about the ends.
    if a.strand == Strand::Reverse || a.start > MIN_OVERLAP {
        return None;
    }
    (a.covered() >= MIN_OVERLAP && a.identity() >= MIN_IDENTITY).then(|| a.covered())
}

const BASES: [u8; 4] = *b"ACGT";

fn slot_of(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    /// A read with the quality a trace really has: poor at both ends, good
    /// across the middle, so the trimming is exercised rather than bypassed.
    fn read_of(p: &Plasmid, name: &str, from: usize, len: usize, reverse: bool) -> Read {
        let n = p.len();
        let mut bases: Vec<u8> = (0..len).map(|i| p.seq[(from + i) % n]).collect();
        if reverse {
            bases = dna::revcomp(&bases);
        }
        let quality = (0..len).map(|i| if i < 20 || i + 40 > len { 8u8 } else { 45 }).collect();
        Read { name: name.to_string(), bases, quality }
    }

    /// Where the trimmed read really starts and ends on the plasmid, which
    /// is what the contig can be expected to cover — not the untrimmed span.
    ///
    /// A reverse read's trim is **mirrored** onto the plasmid: its dirty
    /// first bases are the plasmid's last. Working that out the easy way
    /// round was the first thing this test got wrong, and it is the same
    /// mistake that would read a trace's scores backwards.
    fn good_span(p: &Plasmid, from: usize, len: usize, reverse: bool) -> (usize, usize) {
        let r = read_of(p, "x", from, len, reverse);
        let (a, b) = r.usable();
        if reverse { (from + len - b, from + len - a) } else { (from + a, from + b) }
    }

    /// The thing this module exists for: reads of a molecule nobody has a
    /// file for, joined into the sequence.
    #[test]
    fn overlapping_reads_join_into_the_sequence_they_came_from() {
        let p = pbr322();
        let reads = vec![
            read_of(&p, "walk_1", 0, 800, false),
            read_of(&p, "walk_2", 600, 800, false),
            read_of(&p, "walk_3", 1200, 800, false),
        ];
        let a = assemble(&reads);
        assert_eq!(a.contigs.len(), 1, "{}", a.summary());
        assert!(a.unplaced.is_empty(), "{:?}", a.unplaced);
        let c = &a.contigs[0];
        assert_eq!(c.reads.len(), 3);

        // The contig is the plasmid over the stretch the good bases covered.
        let (start, _) = good_span(&p, 0, 800, false);
        let (_, end) = good_span(&p, 1200, 800, false);
        let expect = &p.seq[start..end];
        assert_eq!(
            String::from_utf8_lossy(&c.bases),
            String::from_utf8_lossy(expect),
            "{} bases, expected {}",
            c.len(),
            expect.len()
        );
        assert!(c.disagreements.is_empty(), "{:?}", c.disagreements);
        // Overlaps were read twice; the far ends were not, and the contig
        // says which is which rather than claiming the same confidence
        // across the whole of it.
        assert!(c.read_once() > 0);
        assert!(c.read_once() < c.len());
        assert!(c.depth.iter().any(|&d| d >= 2));
    }

    /// A read of the other strand is the ordinary case — half a sequencing
    /// walk faces backwards — and nothing in the file says so.
    #[test]
    fn a_reverse_read_is_turned_round_rather_than_rejected() {
        let p = pbr322();
        let reads = vec![
            read_of(&p, "fwd", 0, 800, false),
            read_of(&p, "rev", 600, 800, true),
        ];
        let a = assemble(&reads);
        assert_eq!(a.contigs.len(), 1, "{}", a.summary());
        let c = &a.contigs[0];
        let (start, _) = good_span(&p, 0, 800, false);
        let (_, end) = good_span(&p, 600, 800, true);
        assert_eq!(String::from_utf8_lossy(&c.bases), String::from_utf8_lossy(&p.seq[start..end]));
        let strands: Vec<Strand> = c.reads.iter().map(|r| r.strand).collect();
        assert!(strands.contains(&Strand::Reverse), "{strands:?}");
        // And the overlap was read both ways, which is the thing worth
        // knowing about it.
        assert!(c.both_strands() > 100, "{} bases both ways", c.both_strands());
    }

    /// Reads that do not meet must not be joined. Two contigs is the answer:
    /// it says there is a stretch nobody read, and inventing a join across
    /// it would be the worst thing this module could do.
    #[test]
    fn reads_that_do_not_overlap_give_two_contigs_and_say_so() {
        let p = pbr322();
        let reads = vec![
            read_of(&p, "near", 0, 800, false),
            read_of(&p, "far", 2000, 800, false),
        ];
        let a = assemble(&reads);
        assert_eq!(a.contigs.len(), 2, "{}", a.summary());
        assert!(a.summary().contains("not join"), "{}", a.summary());
        for c in &a.contigs {
            assert_eq!(c.reads.len(), 1);
        }
    }

    /// A **short** overlap is the case the length floor exists for, and it
    /// needed its own test: in every other test here the aligner refuses the
    /// read by itself, so deleting [`MIN_OVERLAP`] altogether left all of
    /// them passing. A guard nothing exercises is not a guard.
    ///
    /// The read is a real one gone wrong — a couple of dozen bases of the
    /// molecule and
    /// then three hundred of something else, which is what a chimera, a
    /// mispriming or a read whose good stretch barely clips the end looks
    /// like. Joining it would append three hundred invented bases to the
    /// sequence somebody takes to the bench.
    #[test]
    fn an_overlap_too_short_to_mean_anything_is_not_a_join() {
        let p = pbr322();
        let real = read_of(&p, "real", 0, 800, false);
        // Twenty-five bases from the end of the *trimmed* read (which stops at
        // 760, not 800), enough to seed the aligner, and then junk that
        // matches nothing.
        let mut chimera: Vec<u8> = p.seq[735..760].to_vec();
        let mut x: u64 = 12345;
        for _ in 0..300 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            chimera.push(BASES[(x >> 33) as usize % 4]);
        }
        let reads = vec![real, Read::plain("chimera", &chimera)];

        // The aligner does place it — that is the point of the test.
        let seed = Oriented::of(&reads[0], Strand::Forward).bases;
        let hit = align::align(&seed, false, &chimera).expect("the aligner finds the shared bases");
        assert!(hit.covered() < MIN_OVERLAP, "covered {} bases", hit.covered());
        assert!(hit.identity() > 0.9, "and agrees on them: {}", hit.identity());

        // And Ori refuses it anyway.
        let a = assemble(&reads);
        let mine = a.contigs.iter().find(|c| c.reads.iter().any(|r| r.name == "real")).unwrap();
        assert_eq!(mine.reads.len(), 1, "{:?}", mine.reads.iter().map(|r| &r.name).collect::<Vec<_>>());
        assert_eq!(mine.len(), seed.len(), "nothing was appended");
    }

    /// Where the reads disagree the contig still needs a base, so the
    /// majority gets it — but the dissent is reported with its score,
    /// because a miscall and a real mixture look identical here and Ori
    /// cannot tell them apart.
    #[test]
    fn a_disagreement_is_reported_and_not_voted_away_silently() {
        let p = pbr322();
        let mut odd = read_of(&p, "odd", 600, 800, false);
        // A base inside the stretch two other reads also cover, and inside
        // the good range so the trim keeps it.
        let at_in_read = 100;
        let was = odd.bases[at_in_read];
        let to = if was == b'A' { b'G' } else { b'A' };
        odd.bases[at_in_read] = to;

        let reads = vec![
            read_of(&p, "a", 0, 800, false),
            read_of(&p, "b", 400, 800, false),
            odd,
        ];
        let a = assemble(&reads);
        assert_eq!(a.contigs.len(), 1, "{}", a.summary());
        let c = &a.contigs[0];
        let d = c
            .disagreements
            .iter()
            .find(|d| d.other == to && d.kept == was)
            .unwrap_or_else(|| panic!("{:?}", c.disagreements));
        assert_eq!(d.votes_other, 1);
        assert!(d.votes_kept >= 2, "{d:?}");
        // The majority won the base, so the contig still reads as the
        // molecule does.
        assert_eq!(c.bases[d.at], was);
        // The score is carried, since Q45 dissent and Q8 dissent are
        // different news.
        assert!(d.best_q_other > 30, "{d:?}");
        assert!(a.summary().contains("disagree"), "{}", a.summary());
    }

    /// The contig as a construct has to *carry* its weaknesses, not merely
    /// know them. The last session's lesson was that an annotation nobody
    /// can see is not an annotation, so this checks the features the way a
    /// person reads them: a label, a span, and a note saying what it means.
    #[test]
    fn the_construct_carries_the_evidence_as_annotations() {
        let p = pbr322();
        let mut odd = read_of(&p, "odd", 600, 800, false);
        let was = odd.bases[100];
        odd.bases[100] = if was == b'A' { b'G' } else { b'A' };
        let reads = vec![read_of(&p, "a", 0, 800, false), read_of(&p, "b", 400, 800, false), odd];
        let a = assemble(&reads);
        let c = &a.contigs[0];
        let built = c.to_plasmid("tube_4");

        assert_eq!(built.name, "tube_4");
        assert_eq!(built.seq, c.bases);
        // Never a circle: a contig whose ends overlap is also what a direct
        // repeat looks like.
        assert!(!built.circular);

        let labels: Vec<&str> = built.features.iter().map(|f| f.label.as_str()).collect();
        for r in &c.reads {
            assert!(labels.contains(&r.name.as_str()), "{labels:?}");
        }
        // The stretch only one read reached is marked, and it is really a
        // stretch only one read reached.
        let once = built
            .features
            .iter()
            .find(|f| f.label == "read once")
            .unwrap_or_else(|| panic!("{labels:?}"));
        assert!(c.depth[once.start..once.end].iter().all(|&d| d <= 1));
        assert!(once.end > once.start);
        // The disagreement is on the molecule, at the base it is about, and
        // says what the reads said.
        let d = &c.disagreements[0];
        let var = built
            .features
            .iter()
            .find(|f| f.kind == "variation")
            .unwrap_or_else(|| panic!("{labels:?}"));
        assert_eq!(var.start, d.at);
        assert_eq!(var.end, d.at + 1);
        assert_eq!(var.label, format!("{}/{}", d.kept as char, d.other as char));
        assert!(var.qualifiers.iter().any(|(k, v)| k == "note" && v.contains("called")));
        // And every label is in a `/label` qualifier, or it is lost the
        // moment the contig is saved.
        for f in &built.features {
            assert_eq!(
                f.qualifiers.iter().find(|(k, _)| k == "label").map(|(_, v)| v.as_str()),
                Some(f.label.as_str())
            );
        }

        // It survives a round trip through GenBank, which is how it leaves
        // Ori: a contig whose annotations do not come back is a contig
        // nobody can hand to anybody.
        let written = crate::genbank::to_genbank(&built);
        let back = Plasmid::parse(written.as_bytes(), "x").unwrap();
        assert_eq!(back.seq, built.seq);
        let back_labels: Vec<&str> = back.features.iter().map(|f| f.label.as_str()).collect();
        for l in &labels {
            assert!(back_labels.contains(l), "{l} lost: {back_labels:?}");
        }
    }

    /// Two reads of one molecule, one of them reversed, with the *same*
    /// bases either side of the overlap — the convenient case. The guard
    /// that matters is the inconvenient one: a read of something else
    /// entirely must not be joined on, and must be named rather than
    /// dropped.
    #[test]
    fn a_read_of_another_molecule_joins_nothing_and_is_named() {
        let p = pbr322();
        let puc = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "y").unwrap();
        let reads = vec![
            read_of(&p, "mine_1", 0, 800, false),
            read_of(&p, "mine_2", 600, 800, false),
            read_of(&puc, "stranger", 1000, 700, false),
        ];
        let a = assemble(&reads);
        // pBR322 and pUC19 share bla and an origin, so the stranger may well
        // make a contig of its own — what it must never do is be welded into
        // the other one.
        let mine = a
            .contigs
            .iter()
            .find(|c| c.reads.iter().any(|r| r.name == "mine_1"))
            .unwrap();
        assert!(
            !mine.reads.iter().any(|r| r.name == "stranger"),
            "{:?}",
            mine.reads.iter().map(|r| &r.name).collect::<Vec<_>>()
        );
        assert_eq!(mine.reads.len(), 2);
        // And it is accounted for either way: a contig of its own or named
        // as unplaced, never silently gone.
        let seen = a.contigs.iter().any(|c| c.reads.iter().any(|r| r.name == "stranger"))
            || a.unplaced.iter().any(|(n, _)| n == "stranger");
        assert!(seen, "{:?} {:?}", a.contigs.len(), a.unplaced);
    }

    /// A read too short to carry an overlap is refused with the reason, and
    /// a pile of nothing but those is not an assembly.
    #[test]
    fn a_read_too_short_to_overlap_is_refused_with_its_reason() {
        let p = pbr322();
        let short = Read::plain("stub", &p.seq[100..115]);
        let a = assemble(&[short]);
        assert!(a.contigs.is_empty());
        assert_eq!(a.unplaced.len(), 1);
        assert!(a.unplaced[0].1.contains("under the"), "{:?}", a.unplaced);
        assert!(a.summary().contains("Nothing to join"), "{}", a.summary());
        // Named in the sentence as well as in the list: a read that was
        // dropped and not mentioned is a read somebody thinks was used.
        assert!(a.summary().contains("stub"), "{}", a.summary());
        assert_eq!(assemble(&[]).summary(), Assembly::default().summary());
    }

    /// A lone read is a read, and saying so is the point: calling one trace
    /// a contig would dress up an unchecked sequence as a confirmed one.
    #[test]
    fn one_read_is_not_called_a_contig() {
        let p = pbr322();
        let a = assemble(&[read_of(&p, "only", 0, 800, false)]);
        assert_eq!(a.contigs.len(), 1);
        assert!(a.summary().contains("not a contig"), "{}", a.summary());
        assert!(a.contigs[0].depth.iter().all(|&d| d == 1));
    }

    /// Order must not decide the answer. The greedy walk seeds on the
    /// longest read, so the same pile shuffled has to come out the same —
    /// otherwise the sequence somebody takes to the bench depends on which
    /// order their file browser listed the traces in.
    #[test]
    fn the_order_the_files_arrived_in_does_not_change_the_sequence() {
        let p = pbr322();
        let a = read_of(&p, "a", 0, 800, false);
        let b = read_of(&p, "b", 600, 800, true);
        let c = read_of(&p, "c", 1200, 800, false);
        let one = assemble(&[a.clone(), b.clone(), c.clone()]);
        let two = assemble(&[c, b, a]);
        assert_eq!(one.contigs.len(), 1, "{}", one.summary());
        assert_eq!(
            String::from_utf8_lossy(&one.contigs[0].bases),
            String::from_utf8_lossy(&two.contigs[0].bases)
        );
    }

    /// A read of one base repeated — a poly-A tail, a tract of Ns, a trace
    /// that failed — seeds a contig and then **cannot be aligned back to
    /// it**, because every 12-mer of it is a repeat and a repeat votes for
    /// nothing. That left a contig on screen with no read behind it, zero
    /// depth from end to end, and a summary that called it one read while
    /// saying in the same breath that the read had joined nothing.
    ///
    /// Sequence no read can be placed on is not a contig. It is a leftover
    /// of how the contig was built.
    #[test]
    fn sequence_no_read_can_be_placed_on_is_not_a_contig() {
        let flat = Read { name: "q0".into(), bases: vec![b'A'; 200], quality: vec![0; 200] };
        let a = assemble(&[flat]);
        assert!(a.contigs.is_empty(), "{:?}", a.contigs.first().map(|c| c.len()));
        assert_eq!(a.unplaced.len(), 1);
        // And the answer says which of the two reasons it was, since "too
        // short to overlap" and "would not place" are different news.
        assert!(a.summary().contains("q0"), "{}", a.summary());
        assert!(a.summary().contains("did not place"), "{}", a.summary());
    }

    /// A walk that goes right round a plasmid runs back into where it
    /// started, and the join is then written **twice**: in the case that
    /// found this, a 4,502-base contig of a 4,361-base molecule, with 141
    /// bases duplicated and nothing said about it.
    ///
    /// Ori will not close the circle — the same overlap is what a direct
    /// repeat looks like — but it must not stay quiet either, so it
    /// measures the repeat and hands the measurement over with both
    /// readings of it.
    #[test]
    fn a_circle_read_right_round_says_its_ends_repeat() {
        let p = pbr322();
        let n = p.len();
        let mut reads = Vec::new();
        let (mut at, mut i) = (0usize, 0);
        while at < n + 400 {
            reads.push(read_of(&p, &format!("w{i}"), at, 800, false));
            at += 600;
            i += 1;
        }
        let a = assemble(&reads);
        let c = &a.contigs[0];
        assert!(c.len() > n, "the walk went right round: {} vs {n}", c.len());
        let repeat = c.ends_repeat.unwrap_or_else(|| panic!("{} bases, no repeat found", c.len()));
        // The measurement is the overlap itself, so it has to agree with
        // the arithmetic rather than merely being non-zero.
        assert!(
            repeat.abs_diff(c.len() - n) < 20,
            "{repeat} bases claimed, {} actually duplicated",
            c.len() - n
        );
        assert!(a.summary().contains("read the same as its first"), "{}", a.summary());
        // And it is on the molecule, where somebody will see it.
        let built = c.to_plasmid("walked");
        let f = built
            .features
            .iter()
            .find(|f| f.kind == "repeat_region")
            .unwrap_or_else(|| panic!("no repeat feature"));
        assert_eq!(f.end, built.seq.len());
        assert_eq!(f.end - f.start, repeat);

        // A contig that does *not* run round says nothing of the kind: this
        // must not fire on every assembly.
        let short = assemble(&[read_of(&p, "a", 0, 800, false), read_of(&p, "b", 600, 800, false)]);
        assert_eq!(short.contigs[0].ends_repeat, None);
    }
}

#[cfg(test)]
mod sweep {
    use super::*;
    use crate::plasmid::Plasmid;

    fn rng(state: &mut u64) -> u64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *state >> 33
    }

    /// Forty piles of reads nobody chose, taken from random places on a
    /// real plasmid, in random lengths, either way round.
    ///
    /// Every hand-written test here is a case somebody thought of, and the
    /// bug that mattered most in this module — a contig with no read behind
    /// it — was in a case nobody did. The claim checked is the only one
    /// that must never break: **every base of every contig is a base of the
    /// molecule the reads came from**, in that order. A contig that is
    /// nearly right is the worst thing this module can produce, because
    /// everything downstream is built on it.
    #[test]
    fn a_random_pile_never_invents_a_base() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let n = p.len();
        let doubled: Vec<u8> = p.seq.iter().chain(p.seq.iter()).copied().collect();
        let mut st = 99u64;
        for round in 0..40 {
            let start = (rng(&mut st) as usize) % n;
            let count = 2 + (rng(&mut st) as usize) % 4;
            let mut reads = Vec::new();
            let mut spec = Vec::new();
            let mut at = start;
            for i in 0..count {
                let len = 400 + (rng(&mut st) as usize) % 500;
                let rev = rng(&mut st).is_multiple_of(2);
                let mut bases: Vec<u8> = (0..len).map(|k| p.seq[(at + k) % n]).collect();
                if rev {
                    bases = dna::revcomp(&bases);
                }
                let q: Vec<u8> = (0..len).map(|k| if k < 20 || k + 40 > len { 8 } else { 45 }).collect();
                spec.push((at, len, rev));
                reads.push(Read { name: format!("r{i}"), bases, quality: q });
                // Step less than the trimmed length, so consecutive reads
                // always overlap.
                at = (at + len / 2) % n;
            }
            let a = assemble(&reads);
            for c in &a.contigs {
                let s = String::from_utf8_lossy(&c.bases).to_string();
                let hay = String::from_utf8_lossy(&doubled).to_string();
                // A contig seeded on a reverse read is written on the
                // other strand, which is a correct answer about the same
                // molecule: nothing in a pile of traces says which strand
                // is "the" strand.
                let rc = String::from_utf8_lossy(&dna::revcomp(&c.bases)).to_string();
                if !hay.contains(&s) && !hay.contains(&rc) {
                    let good = (1..=s.len()).take_while(|&k| hay.contains(&s[..k])).count();
                    panic!(
                        "round {round}: contig of {} bases diverges at {good}; reads {:?}; placed {:?}; around: {}",
                        c.len(), spec, c.reads.iter().map(|r| (r.name.clone(), r.strand, r.start, r.end, r.mismatches, r.indels)).collect::<Vec<_>>(),
                        &s[good.saturating_sub(30)..(good + 30).min(s.len())]
                    );
                }
                assert_eq!(c.depth.len(), c.len());
                assert_eq!(c.strands.len(), c.len());
                for pl in &c.reads {
                    assert!(pl.end <= c.len(), "round {round}: {pl:?} past the end");
                    assert!(pl.start <= pl.end, "round {round}: {pl:?} backwards");
                }
                for d in &c.disagreements {
                    assert!(d.at < c.len());
                }
            }
        }
    }
}
