//! "Is my construct right?" — answered, with the evidence.
//!
//! A sequencing provider sends back a handful of traces. The question they
//! were sent to settle is whether the plasmid in the tube is the one on the
//! screen. Every editor can show you an alignment and let you squint at it;
//! what a team actually needs is the answer, the reason for it, and the
//! reason written down well enough to put in a batch record.
//!
//! So this module returns a [`Verdict`], and the verdict is only ever one of
//! three things:
//!
//! - [`Outcome::Confirmed`] — every base read, nothing disagrees. The strong
//!   claim, and the one that must never be made loosely.
//! - [`Outcome::Differs`] — something disagrees, well enough supported to be
//!   believed, and each difference says what it does to the protein.
//! - [`Outcome::Incomplete`] — nothing disagrees, but not every base was
//!   read. This is the honest answer that gets skipped, and the one that
//!   lets a wrong plasmid through: silence over a stretch nobody read is not
//!   agreement.
//!
//! **What makes a difference believable** is the thing worth being careful
//! about. A single low-quality base disagreeing is a miscall far more often
//! than it is a mutation, and reporting it as a mutation sends somebody back
//! to the bench for nothing. A difference is only *confident* when two reads
//! independently say it, or one read says it at [`CONFIDENT_Q`] or better.
//! Everything less is still reported — hiding it would be worse — but as
//! something to re-read rather than something that is true, and it never
//! turns a Confirmed into a Differs on its own.

use crate::ab1::Trace;
use crate::align::{self, Aligned, Step};
use crate::dna;
use crate::plasmid::{Feature, Plasmid, Strand};

/// Quality at which one read alone is enough to believe a difference. Q30 is
/// one wrong call in a thousand; a disagreement that good is a disagreement.
pub const CONFIDENT_Q: u8 = 30;

/// One sequencing read, whatever it came from.
#[derive(Debug, Clone, PartialEq)]
pub struct Read {
    pub name: String,
    pub bases: Vec<u8>,
    /// Phred scores, or empty when the file carried none.
    pub quality: Vec<u8>,
}

impl Read {
    pub fn from_trace(t: &Trace) -> Read {
        Read { name: t.name.clone(), bases: t.bases.clone(), quality: t.quality.clone() }
    }

    /// Plain bases, from a FASTA or a pasted read: no scores, so nothing is
    /// trimmed and nothing claims to be high quality.
    pub fn plain(name: &str, bases: &[u8]) -> Read {
        Read { name: name.to_string(), bases: dna::clean(bases), quality: Vec::new() }
    }

    /// The stretch of this read worth believing, as `[from, to)`: trimmed by
    /// its own scores when it has them, the whole read when it does not.
    pub fn usable(&self) -> (usize, usize) {
        if self.quality.len() == self.bases.len() && self.quality.iter().any(|&q| q > 0) {
            crate::ab1::good_range(&self.quality, crate::ab1::GOOD_Q)
        } else {
            (0, self.bases.len())
        }
    }
}

/// What one difference does to the molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Effect {
    /// Outside every annotated feature.
    Bare,
    /// Inside a feature that isn't coding: a promoter, an origin, a primer
    /// site. Named, not interpreted — Ori doesn't know what matters there.
    InFeature { label: String, kind: String },
    /// A coding change that leaves the protein as it was.
    Silent { gene: String, residue: usize },
    /// One residue becomes another.
    Missense { gene: String, residue: usize, from: char, to: char },
    /// A residue becomes a stop: the protein ends early.
    Nonsense { gene: String, residue: usize, from: char },
    /// An indel whose length is not a multiple of three. Everything
    /// downstream is read in the wrong frame, so this is the worst thing on
    /// the list whatever its size.
    Frameshift { gene: String, residue: usize, shift: i64 },
    /// An indel of whole codons: residues gained or lost, frame intact.
    InFrameIndel { gene: String, residue: usize, codons: i64 },
}

impl Effect {
    /// Would this stop the construct being what it says it is?
    ///
    /// A silent change still makes the molecule differ from its design, so
    /// it is still a difference — but it is not a broken protein, and the
    /// distinction is the one a person wants drawn for them.
    pub fn breaks_protein(&self) -> bool {
        matches!(self, Effect::Missense { .. } | Effect::Nonsense { .. } | Effect::Frameshift { .. } | Effect::InFrameIndel { .. })
    }
}

/// What kind of disagreement it is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Change {
    /// The read has a different base here.
    Substitution { expected: u8, found: u8 },
    /// The read is missing bases the design has.
    Missing { bases: Vec<u8> },
    /// The read has bases the design does not.
    Extra { bases: Vec<u8> },
}

/// One place where the reads and the design disagree.
#[derive(Debug, Clone, PartialEq)]
pub struct Difference {
    /// Where on the molecule, 0-based.
    pub at: usize,
    pub change: Change,
    pub effect: Effect,
    /// Which reads say so.
    pub reads: Vec<String>,
    /// The best quality any read gave it. `None` from unscored reads.
    pub best_quality: Option<u8>,
    /// Seen on both strands, which is independent evidence in a way two
    /// reads of the same strand are not.
    pub both_strands: bool,
}

impl Difference {
    /// Is this well enough supported to act on?
    pub fn confident(&self) -> bool {
        self.reads.len() >= 2 || self.best_quality.is_some_and(|q| q >= CONFIDENT_Q)
    }

    /// How many bases of the molecule it covers.
    pub fn len(&self) -> usize {
        match &self.change {
            Change::Substitution { .. } => 1,
            Change::Missing { bases } => bases.len(),
            Change::Extra { .. } => 0,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// How one read fared.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadReport {
    pub name: String,
    /// `None` when the read does not belong to this molecule — a trace from
    /// the wrong tube, which is a real answer and a common one.
    pub placed: Option<Placed>,
    /// Bases trimmed off each end before aligning.
    pub trimmed: (usize, usize),
    /// The file carried no usable quality scores, so nothing was trimmed and
    /// nothing it says can be weighed.
    pub unscored: bool,
    pub read_len: usize,
}

/// Where a read landed.
#[derive(Debug, Clone, PartialEq)]
pub struct Placed {
    pub strand: Strand,
    pub start: usize,
    pub end: usize,
    pub identity: f64,
    pub mean_quality: Option<f64>,
    pub differences: usize,
}

/// The answer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Outcome {
    /// Every base read, nothing disagrees.
    Confirmed,
    /// Something disagrees, well enough supported to believe.
    Differs,
    /// Nothing disagrees, but not all of it was read.
    Incomplete,
    /// No read could be placed on this molecule at all.
    NothingPlaced,
}

/// Everything the verdict rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct Verdict {
    pub outcome: Outcome,
    pub reads: Vec<ReadReport>,
    pub differences: Vec<Difference>,
    /// How many reads cover each base.
    pub depth: Vec<u8>,
    /// Which bases were read on each strand.
    pub both_strands: Vec<bool>,
    /// Stretches nobody read, `[start, end)`, in order.
    pub unread: Vec<(usize, usize)>,
}

impl Verdict {
    /// Bases covered by at least one read.
    pub fn covered(&self) -> usize {
        self.depth.iter().filter(|&&d| d > 0).count()
    }

    /// Bases read on both strands, which is the standard a reviewer asks for.
    pub fn confirmed_both_ways(&self) -> usize {
        self.both_strands.iter().filter(|&&b| b).count()
    }

    /// Differences solid enough to act on.
    pub fn confident(&self) -> impl Iterator<Item = &Difference> {
        self.differences.iter().filter(|d| d.confident())
    }

    /// What this check leaves in the construct's history.
    ///
    /// Short on purpose. The full account belongs in the record file, which
    /// is a page long; a history is read by scrolling, and a paragraph per
    /// entry would make the one thing a reader is looking for — *when was
    /// this last checked, and did it pass* — harder to find rather than
    /// easier. So: the verdict, then one line of what it rested on.
    pub fn history_note(&self, len: usize) -> Vec<String> {
        let placed = self.reads.iter().filter(|r| r.placed.is_some()).count();
        let n = len.max(1);
        let pct = |x: usize| (x as f64 * 100.0 / n as f64).round() as usize;
        // The entry already reads "checked by <name>", so the note picks up
        // where that leaves off rather than saying "checked" twice.
        let verdict = match self.outcome {
            Outcome::Confirmed => "confirmed against its sequencing".to_string(),
            Outcome::Differs => {
                let c = self.confident().count();
                let broken = self.confident().filter(|d| d.effect.breaks_protein()).count();
                format!(
                    "differs from its design: {c} confirmed difference(s){}",
                    if broken > 0 { format!(", {broken} changing a protein") } else { String::new() }
                )
            }
            Outcome::Incomplete => "not fully read: nothing disagreed, but not all of it was read".to_string(),
            Outcome::NothingPlaced => "no read matched this construct".to_string(),
        };
        let mut out = vec![verdict];
        if placed > 0 {
            out.push(format!(
                "{placed} read(s), {}% covered, {}% on both strands",
                pct(self.covered()),
                pct(self.confirmed_both_ways())
            ));
        }
        out
    }

    /// One line, the way somebody would say it out loud.
    pub fn summary(&self, name: &str, len: usize) -> String {
        let n = len.max(1);
        let pct = |x: usize| (x as f64 * 100.0 / n as f64).round() as usize;
        match self.outcome {
            Outcome::NothingPlaced => "No read matches this construct at all.".to_string(),
            Outcome::Confirmed => format!(
                "{} is confirmed: every base read, {}% of it on both strands.",
                name,
                pct(self.confirmed_both_ways())
            ),
            Outcome::Incomplete => format!(
                "Nothing disagrees, but {}% of {} was read — {} stretch(es) unread.",
                pct(self.covered()),
                name,
                self.unread.len()
            ),
            Outcome::Differs => {
                let c = self.confident().count();
                let broken = self.confident().filter(|d| d.effect.breaks_protein()).count();
                format!(
                    "{} differs from its design: {c} confirmed difference(s){}.",
                    name,
                    if broken > 0 { format!(", {broken} of them changing a protein") } else { String::new() }
                )
            }
        }
    }
}

/// Which called base of `read` sits at template position `at`.
///
/// The chain from "base 536 of the plasmid" to "the 412th peak of this
/// trace" runs through a trim, an alignment and — for a reverse read — two
/// reversals, and every one of them is a chance to draw the peaks for the
/// wrong base while still drawing *a* base. So it lives here with a test
/// that checks the answer against the DNA rather than against the
/// arithmetic, and the UI asks for it rather than working it out again.
///
/// Returns the index into `read.bases` as the file gives them, and which
/// strand the read was of.
pub fn base_at(p: &Plasmid, read: &Read, at: usize) -> Option<(usize, Strand)> {
    let n = p.len();
    if n == 0 {
        return None;
    }
    let (from, to) = read.usable();
    let trimmed = read.bases.get(from..to)?;
    let a = align::align(&p.seq, p.circular, trimmed)?;
    let (o_from, _) = a.oriented_span(trimmed.len());
    let (mut t, mut r) = (a.start, o_from);
    for step in &a.steps {
        match step {
            Step::Same | Step::Swap => {
                if t == at {
                    // Back out of the aligner's orientation, then out of the
                    // trim, so the index names a base of the file.
                    let in_trimmed = match a.strand {
                        Strand::Reverse => trimmed.len().checked_sub(r + 1)?,
                        _ => r,
                    };
                    return Some((from + in_trimmed, a.strand));
                }
                t = (t + 1) % n;
                r += 1;
            }
            Step::Delete => t = (t + 1) % n,
            Step::Insert => r += 1,
        }
    }
    None
}

/// Did this history note record a construct that passed?
///
/// Reads what [`Verdict::history_note`] writes, and lives next to it for
/// that reason: the two are a pair, and a test holds them to each other. A
/// marker in the library saying a construct is verified when the note says
/// it differs would be the worst single thing on the screen, so the writer
/// and the reader are never allowed to drift apart.
pub fn note_confirms(note: &str) -> bool {
    note.trim_start().starts_with("confirmed")
}

/// One library construct the reads might really be of.
#[derive(Debug, Clone, PartialEq)]
pub struct Whose {
    pub name: String,
    pub verdict: Verdict,
    /// Bases of that construct the reads cover.
    pub covered: usize,
    pub len: usize,
}

impl Whose {
    pub fn fraction(&self) -> f64 {
        if self.len == 0 { 0.0 } else { self.covered as f64 / self.len as f64 }
    }
}

/// "No read matches this construct at all." Then whose reads are they?
///
/// The worst verdict Ori can give is also the least informative, and in a
/// real lab it nearly always has the same cause: the tube was not what the
/// label said. A plate column read off by one, two preps swapped at the
/// bench, a glycerol stock named by somebody who left two years ago. The
/// team's whole library is a file Ori already has, so the question "then
/// what did I sequence?" is answerable in the same second the bad news
/// arrives — and that turns a wasted plate into a five-minute correction.
///
/// Only constructs the reads genuinely land on, best covered first. A
/// construct the reads merely graze is not an answer, and offering it as one
/// would send somebody to relabel a tube on Ori's say-so.
///
/// `at_least` is a fraction of the construct that has to be covered. The
/// caller sets it because the right floor depends on what was sequenced: one
/// primer walk covers a fraction of a plasmid on purpose.
pub fn whose(among: &[Plasmid], reads: &[Read], at_least: f64) -> Vec<Whose> {
    let mut out: Vec<Whose> = among
        .iter()
        .filter(|p| !p.seq.is_empty())
        .map(|p| {
            let verdict = verify(p, reads);
            Whose { name: p.name.clone(), covered: verdict.covered(), verdict, len: p.len() }
        })
        .filter(|w| w.verdict.outcome != Outcome::NothingPlaced && w.fraction() >= at_least)
        .collect();
    out.sort_by(|a, b| {
        let key = |w: &Whose| {
            (
                // Confirmed outright beats better-covered-but-wrong: the
                // point is to name the tube, and a construct the reads agree
                // with everywhere is the answer however little of it was read.
                u8::from(w.verdict.outcome == Outcome::Confirmed),
                (w.fraction() * 10_000.0) as i64,
                -(w.verdict.confident().count() as i64),
            )
        };
        key(b).cmp(&key(a)).then_with(|| a.name.cmp(&b.name))
    });
    out
}

/// Check a construct against its reads.
pub fn verify(p: &Plasmid, reads: &[Read]) -> Verdict {
    let n = p.len();
    let mut depth = vec![0u8; n];
    let mut seen_fwd = vec![false; n];
    let mut seen_rev = vec![false; n];
    let mut raw: Vec<(usize, Change, String, Option<u8>, Strand)> = Vec::new();
    let mut reports = Vec::new();

    for read in reads {
        let (from, to) = read.usable();
        let unscored = !(read.quality.len() == read.bases.len() && read.quality.iter().any(|&q| q > 0));
        let trimmed: Vec<u8> = read.bases.get(from..to).unwrap_or(&[]).to_vec();
        let trimmed_q: Vec<u8> = read.quality.get(from..to).unwrap_or(&[]).to_vec();
        let mut report = ReadReport {
            name: read.name.clone(),
            placed: None,
            trimmed: (from, read.bases.len().saturating_sub(to)),
            unscored,
            read_len: read.bases.len(),
        };
        let Some(a) = align::align(&p.seq, p.circular, &trimmed) else {
            reports.push(report);
            continue;
        };
        // Walk the steps against the read **as the aligner turned it round**,
        // or a reverse-strand read's scores come out backwards.
        let oriented: Vec<u8> = match a.strand {
            Strand::Reverse => dna::revcomp(&trimmed),
            _ => trimmed.clone(),
        };
        let oriented_q: Vec<u8> = match a.strand {
            Strand::Reverse => trimmed_q.iter().rev().copied().collect(),
            _ => trimmed_q.clone(),
        };
        let (o_from, _) = a.oriented_span(trimmed.len());

        let found = walk(&a, p, &oriented, &oriented_q, o_from, &mut depth, &mut seen_fwd, &mut seen_rev);
        let q_here: Vec<u8> = oriented_q.clone();
        report.placed = Some(Placed {
            strand: a.strand,
            start: a.start,
            end: a.end,
            identity: a.identity(),
            mean_quality: (!q_here.is_empty())
                .then(|| q_here.iter().map(|&x| x as f64).sum::<f64>() / q_here.len() as f64),
            differences: found.len(),
        });
        for (at, change, q) in found {
            raw.push((at, change, read.name.clone(), q, a.strand));
        }
        reports.push(report);
    }

    // Merge what the reads said: the same difference seen by two reads is one
    // difference with two witnesses, not two differences.
    let mut differences: Vec<Difference> = Vec::new();
    for (at, change, name, q, strand) in raw {
        match differences.iter_mut().find(|d| d.at == at && d.change == change) {
            Some(d) => {
                if !d.reads.contains(&name) {
                    d.reads.push(name);
                }
                d.best_quality = match (d.best_quality, q) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    (a, b) => a.or(b),
                };
                d.both_strands |= strand == Strand::Reverse;
            }
            None => differences.push(Difference {
                at,
                effect: classify(p, at, &change),
                change,
                reads: vec![name],
                best_quality: q,
                both_strands: false,
            }),
        }
    }
    // `both_strands` was accumulating "a reverse read saw it"; it only means
    // both when a forward one did too.
    for d in &mut differences {
        d.both_strands = d.both_strands && d.reads.len() >= 2;
    }
    differences.sort_by_key(|d| d.at);

    let unread = gaps(&depth);
    let outcome = if reports.iter().all(|r| r.placed.is_none()) {
        Outcome::NothingPlaced
    } else if differences.iter().any(|d| d.confident()) {
        Outcome::Differs
    } else if unread.is_empty() {
        Outcome::Confirmed
    } else {
        Outcome::Incomplete
    };

    Verdict { outcome, reads: reports, differences, depth, both_strands: both(&seen_fwd, &seen_rev), unread }
}

fn both(f: &[bool], r: &[bool]) -> Vec<bool> {
    f.iter().zip(r).map(|(a, b)| *a && *b).collect()
}

/// Walk one alignment: mark coverage and collect disagreements.
#[allow(clippy::too_many_arguments)]
fn walk(
    a: &Aligned,
    p: &Plasmid,
    read: &[u8],
    quality: &[u8],
    read_at: usize,
    depth: &mut [u8],
    fwd: &mut [bool],
    rev: &mut [bool],
) -> Vec<(usize, Change, Option<u8>)> {
    let n = p.len();
    let mut out = Vec::new();
    let (mut t, mut r) = (a.start, read_at);
    let mut i = 0;
    while i < a.steps.len() {
        match a.steps[i] {
            Step::Same | Step::Swap => {
                if t < n {
                    depth[t] = depth[t].saturating_add(1);
                    match a.strand {
                        Strand::Reverse => rev[t] = true,
                        _ => fwd[t] = true,
                    }
                }
                if a.steps[i] == Step::Swap {
                    let found = read.get(r).copied().unwrap_or(b'N');
                    out.push((
                        t,
                        Change::Substitution { expected: p.seq[t.min(n - 1)], found },
                        quality.get(r).copied(),
                    ));
                }
                t = (t + 1) % n.max(1);
                r += 1;
                i += 1;
            }
            // A run of template bases the read does not have.
            Step::Delete => {
                let at = t;
                let mut bases = Vec::new();
                while i < a.steps.len() && a.steps[i] == Step::Delete {
                    if t < n {
                        depth[t] = depth[t].saturating_add(1);
                    }
                    bases.push(p.seq[t.min(n - 1)]);
                    t = (t + 1) % n.max(1);
                    i += 1;
                }
                // Scored by the bases either side, which is the evidence a
                // missing base really has.
                let q = quality.get(r.saturating_sub(1)).copied().min(quality.get(r).copied());
                out.push((at, Change::Missing { bases }, q));
            }
            // A run of read bases the template does not have.
            Step::Insert => {
                let at = t;
                let mut bases = Vec::new();
                let mut worst: Option<u8> = None;
                while i < a.steps.len() && a.steps[i] == Step::Insert {
                    bases.push(read.get(r).copied().unwrap_or(b'N'));
                    worst = match (worst, quality.get(r).copied()) {
                        (Some(w), Some(q)) => Some(w.min(q)),
                        (w, q) => w.or(q),
                    };
                    r += 1;
                    i += 1;
                }
                out.push((at, Change::Extra { bases }, worst));
            }
        }
    }
    out
}

/// Stretches of the molecule nobody read.
fn gaps(depth: &[u8]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut start = None;
    for (i, &d) in depth.iter().enumerate() {
        match (d == 0, start) {
            (true, None) => start = Some(i),
            (false, Some(s)) => {
                out.push((s, i));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        out.push((s, depth.len()));
    }
    out
}

/// What a difference does: which feature it lands in, and for a CDS, what it
/// does to the protein.
pub(crate) fn classify(p: &Plasmid, at: usize, change: &Change) -> Effect {
    let n = p.len();
    if n == 0 {
        return Effect::Bare;
    }
    // The CDS it falls in, if any; a coding answer beats a bare one.
    let cds = p
        .features
        .iter()
        .find(|f| f.kind == "CDS" && covers(p, f, at))
        .cloned();
    let Some(f) = cds else {
        return match p.features.iter().find(|f| f.kind != "source" && covers(p, f, at)) {
            Some(f) => Effect::InFeature { label: f.label.clone(), kind: f.kind.clone() },
            None => Effect::Bare,
        };
    };
    let gene = f.label.clone();
    let Some((residue, (cs, ce))) = f.codon_at(at, n, p.circular) else {
        // In the CDS but in a trailing partial codon: no residue to name.
        return Effect::InFeature { label: gene, kind: f.kind.clone() };
    };

    match change {
        Change::Substitution { found, .. } => {
            let codon = p.subseq(cs, ce);
            let mut changed = codon.clone();
            // Which base of the codon, counting the way the codon is read.
            let idx = (at + n - cs) % n;
            if idx < 3 {
                changed[idx] = *found;
            }
            let (was, now) = (read_codon(&codon, f.strand), read_codon(&changed, f.strand));
            match (was.chars().next(), now.chars().next()) {
                (Some(a), Some(b)) if a == b => Effect::Silent { gene, residue },
                (Some(a), Some('*')) => Effect::Nonsense { gene, residue, from: a },
                (Some(a), Some(b)) => Effect::Missense { gene, residue, from: a, to: b },
                _ => Effect::InFeature { label: gene, kind: f.kind.clone() },
            }
        }
        Change::Missing { bases } => indel(gene, residue, -(bases.len() as i64)),
        Change::Extra { bases } => indel(gene, residue, bases.len() as i64),
    }
}

fn indel(gene: String, residue: usize, shift: i64) -> Effect {
    if shift % 3 == 0 {
        Effect::InFrameIndel { gene, residue, codons: shift / 3 }
    } else {
        Effect::Frameshift { gene, residue, shift }
    }
}

fn read_codon(codon: &[u8], strand: Strand) -> String {
    let c = if strand == Strand::Reverse { dna::revcomp(codon) } else { codon.to_vec() };
    dna::translate(&c)
}

/// Is this base inside the feature, origin-wrapping included?
fn covers(p: &Plasmid, f: &Feature, at: usize) -> bool {
    let n = p.len();
    if n == 0 {
        return false;
    }
    let len = p.region_len(f.start, f.end);
    let off = (at + n - f.start % n) % n;
    off < len
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    /// A read of the construct as designed, with real-looking quality: good
    /// across the middle, poor at both ends, the way a trace is.
    fn read_of(p: &Plasmid, name: &str, from: usize, len: usize, reverse: bool) -> Read {
        let n = p.len();
        let mut bases: Vec<u8> = (0..len).map(|i| p.seq[(from + i) % n]).collect();
        if reverse {
            bases = dna::revcomp(&bases);
        }
        Read { name: name.to_string(), bases, quality: trace_quality(len) }
    }

    fn trace_quality(len: usize) -> Vec<u8> {
        (0..len).map(|i| if i < 20 || i + 40 > len { 8u8 } else { 45 }).collect()
    }

    fn with_substitution(mut r: Read, at_in_read: usize, to: u8) -> Read {
        r.bases[at_in_read] = to;
        r
    }

    /// Enough reads to cover the whole molecule, both ways round.
    fn cover_all(p: &Plasmid) -> Vec<Read> {
        let n = p.len();
        let step = 700;
        let mut reads = Vec::new();
        let (mut at, mut i) = (0usize, 0usize);
        while at < n {
            let len = (step + 150).min(n - at + 150);
            reads.push(read_of(p, &format!("f{i}"), at, len, false));
            reads.push(read_of(p, &format!("r{i}"), at, len, true));
            at += step;
            i += 1;
        }
        reads
    }

    /// The worst verdict Ori can give — "no read matches this construct at
    /// all" — is also the least informative, and in a real lab it nearly
    /// always means the tube was not what the label said. The library is a
    /// file Ori already has, so the answer is available in the same second
    /// the bad news arrives.
    #[test]
    fn reads_off_the_wrong_tube_are_traced_to_the_right_construct() {
        let pbr = pbr322();
        let puc = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "y").unwrap();
        let library = vec![pbr.clone(), puc.clone()];

        // Sequenced what was labelled pBR322. It was pUC19.
        //
        // Note the verdict is *Differs*, not "nothing placed": the two share
        // bla and an origin, so some reads do land. That is the whole reason
        // the follow-up question is worth asking from an ordinary bad
        // verdict and not only from the hopeless one — a wrong tube that
        // shares a backbone looks exactly like a construct gone wrong.
        let reads = cover_all(&puc);
        let bad = verify(&pbr, &reads);
        assert_ne!(bad.outcome, Outcome::Confirmed, "the bad news first");

        let found = whose(&library, &reads, 0.5);
        assert_eq!(found.first().map(|w| w.name.as_str()), Some(puc.name.as_str()),
                   "{:?}", found.iter().map(|w| (&w.name, w.fraction())).collect::<Vec<_>>());
        assert_eq!(found[0].verdict.outcome, Outcome::Confirmed);
        assert!(found[0].fraction() > 0.99);
        // And the construct the reads are not of is not offered as an answer.
        assert_eq!(found.len(), 1, "{:?}", found.iter().map(|w| &w.name).collect::<Vec<_>>());

        // A single read off one tube still names it, since one primer walk
        // covering part of a plasmid is the ordinary case.
        let one = vec![read_of(&puc, "well-A7", 300, 800, false)];
        let found = whose(&library, &one, 0.1);
        assert_eq!(found.first().map(|w| w.name.as_str()), Some(puc.name.as_str()));

        // Reads of nothing in the library name nothing. Sending somebody to
        // relabel a tube on a guess is worse than saying nothing.
        let nonsense = vec![Read::plain("x", &vec![b'A'; 600])];
        assert!(whose(&library, &nonsense, 0.1).is_empty());
        assert!(whose(&[], &reads, 0.1).is_empty());

        // And the floor is real: a read covering a fifth of a plasmid is not
        // an answer when a half was asked for.
        assert!(whose(&library, &one, 0.5).is_empty());
    }

    /// The strong claim, and it has to be earned: every base read, nothing
    /// disagreeing.
    #[test]
    fn a_construct_read_right_through_is_confirmed() {
        let p = pbr322();
        let v = verify(&p, &cover_all(&p));
        assert_eq!(v.outcome, Outcome::Confirmed, "{:?}", v.differences);
        assert_eq!(v.covered(), p.len());
        assert!(v.unread.is_empty());
        assert!(v.differences.is_empty(), "{:?}", v.differences);
        assert!(v.confirmed_both_ways() > p.len() / 2);
        assert!(v.summary(&p.name, p.len()).contains("confirmed"));
    }

    /// The answer that gets skipped, and the one that lets a wrong plasmid
    /// through: nothing disagreed, but nobody read most of it. Silence over
    /// a stretch is not agreement.
    #[test]
    fn a_construct_only_partly_read_is_not_confirmed() {
        let p = pbr322();
        let v = verify(&p, &[read_of(&p, "one", 100, 800, false)]);
        assert_eq!(v.outcome, Outcome::Incomplete);
        assert!(v.differences.is_empty());
        assert!(v.covered() < p.len());
        assert!(!v.unread.is_empty());
        assert!(v.summary(&p.name, p.len()).contains("unread"), "{}", v.summary(&p.name, p.len()));
    }

    /// A point mutation in a gene, found and named: which residue, what it
    /// was, what it became.
    #[test]
    fn a_missense_change_is_found_and_named() {
        let p = pbr322();
        let n = p.len();
        let tet = p.features.iter().find(|f| f.label == "tet").unwrap().clone();
        // A base whose change alters the residue: try each codon position
        // until one does.
        let mut target_and_base = None;
        for k in 120..200 {
            let (_, (cs, ce)) = tet.codon_at(tet.start + k * 3, n, p.circular).unwrap();
            let codon = p.subseq(cs, ce);
            let aa = dna::translate(&codon);
            for pos in 0..3 {
                for b in b"ACGT" {
                    let mut alt = codon.clone();
                    if alt[pos] == *b {
                        continue;
                    }
                    alt[pos] = *b;
                    let now = dna::translate(&alt);
                    if now != aa && now != "*" {
                        target_and_base = Some(((cs + pos) % n, *b));
                        break;
                    }
                }
                if target_and_base.is_some() {
                    break;
                }
            }
            if target_and_base.is_some() {
                break;
            }
        }
        let (target, to) = target_and_base.expect("some base of tet must change its residue");
        let from = target - 300;
        let mut reads = Vec::new();
        for (i, rev) in [false, true].into_iter().enumerate() {
            let r = read_of(&p, &format!("t{i}"), from, 700, rev);
            let in_read = if rev { 700 - 1 - (target - from) } else { target - from };
            let base = if rev { dna::complement(to) } else { to };
            reads.push(with_substitution(r, in_read, base));
        }
        let v = verify(&p, &reads);
        assert_eq!(v.outcome, Outcome::Differs);
        let d = v.differences.iter().find(|d| d.at == target).expect("the change should be found");
        assert!(d.confident(), "{d:?}");
        assert_eq!(d.reads.len(), 2, "both reads should witness it");
        assert!(d.both_strands, "one read each way is independent evidence");
        match &d.effect {
            Effect::Missense { gene, from, to, .. } => {
                assert_eq!(gene, "tet");
                assert_ne!(from, to);
            }
            other => panic!("expected a missense change, got {other:?}"),
        }
        assert!(d.effect.breaks_protein());
    }

    /// A third-base change that leaves the protein alone is still a
    /// difference — the molecule is not what the file says — but calling it
    /// a broken protein would send somebody back to the bench for nothing.
    #[test]
    fn a_silent_change_is_reported_but_not_as_a_broken_protein() {
        let p = pbr322();
        let n = p.len();
        let tet = p.features.iter().find(|f| f.label == "tet").unwrap().clone();
        let mut found = None;
        for k in 120..200 {
            let (_, (cs, ce)) = tet.codon_at(tet.start + k * 3, n, p.circular).unwrap();
            let codon = p.subseq(cs, ce);
            let aa = dna::translate(&codon);
            for b in b"ACGT" {
                let mut alt = codon.clone();
                if alt[2] == *b {
                    continue;
                }
                alt[2] = *b;
                if dna::translate(&alt) == aa {
                    found = Some(((cs + 2) % n, *b));
                    break;
                }
            }
            if found.is_some() {
                break;
            }
        }
        let (target, to) = found.expect("tet must have a synonymous third base somewhere");
        let from = target - 200;
        let r = with_substitution(read_of(&p, "s", from, 600, false), target - from, to);
        let v = verify(&p, &[r]);
        let d = v.differences.iter().find(|d| d.at == target).expect("should be found");
        assert!(matches!(d.effect, Effect::Silent { .. }), "{:?}", d.effect);
        assert!(!d.effect.breaks_protein());
        assert!(d.confident());
        assert_eq!(v.outcome, Outcome::Differs);
    }

    /// A single dropped base is the worst thing that can happen to a gene
    /// and the easiest to miss by eye, because everything after it still
    /// looks like DNA.
    #[test]
    fn a_dropped_base_in_a_gene_is_called_a_frameshift() {
        let p = pbr322();
        let tet = p.features.iter().find(|f| f.label == "tet").unwrap().clone();
        let target = tet.start + 400;
        let from = target - 250;
        let mut r = read_of(&p, "fs", from, 600, false);
        r.bases.remove(target - from);
        r.quality.remove(target - from);
        let v = verify(&p, &[r]);
        assert_eq!(v.outcome, Outcome::Differs);
        let d = v
            .differences
            .iter()
            .find(|d| matches!(d.change, Change::Missing { .. }))
            .unwrap_or_else(|| panic!("no deletion among {:?}", v.differences));
        match &d.effect {
            Effect::Frameshift { gene, shift, .. } => {
                assert_eq!(gene, "tet");
                assert_eq!(*shift, -1);
            }
            other => panic!("expected a frameshift, got {other:?}"),
        }
        assert!(d.effect.breaks_protein());
    }

    /// The care that makes the verdict worth having: one poor base
    /// disagreeing is a miscall far more often than a mutation. It is still
    /// reported, but it does not get to condemn a construct on its own.
    #[test]
    fn a_single_poor_quality_disagreement_does_not_condemn_a_construct() {
        let p = pbr322();
        let mut reads = cover_all(&p);
        let r = &mut reads[0];
        let at = 24;
        r.bases[at] = if r.bases[at] == b'A' { b'C' } else { b'A' };
        r.quality[at] = 9;
        let v = verify(&p, &reads);
        let doubtful: Vec<&Difference> = v.differences.iter().filter(|d| !d.confident()).collect();
        for d in &doubtful {
            assert_eq!(d.reads.len(), 1, "{d:?}");
            assert!(d.best_quality.unwrap_or(0) < CONFIDENT_Q, "{d:?}");
        }
        assert_eq!(v.outcome, Outcome::Confirmed, "doubtful: {doubtful:?}");
    }

    /// Two independent reads agreeing on a change are believed even where
    /// neither would carry it alone: that is what a second read is for.
    #[test]
    fn two_reads_agreeing_are_believed_where_one_would_not_be() {
        let p = pbr322();
        let target = 2500;
        let to = if p.seq[target] == b'A' { b'C' } else { b'A' };
        let mut reads = Vec::new();
        for i in 0..2 {
            let from = target - 300 - i * 10;
            let mut r = read_of(&p, &format!("w{i}"), from, 700, false);
            let at = target - from;
            r.bases[at] = to;
            r.quality[at] = 22; // believable, but under CONFIDENT_Q
            reads.push(r);
        }
        let v = verify(&p, &reads);
        let d = v.differences.iter().find(|d| d.at == target).expect("should be found");
        assert_eq!(d.best_quality, Some(22));
        assert!(d.confident(), "two witnesses should be enough: {d:?}");
        assert_eq!(v.outcome, Outcome::Differs);
    }

    /// The chain from "base 536 of the plasmid" to "this peak of that trace"
    /// runs through a trim, an alignment and, for a reverse read, two
    /// reversals. Each is a chance to point at the wrong base while still
    /// pointing at *a* base, so the answer is checked against the DNA: the
    /// base found must be the one the template has there, complemented when
    /// the read is of the other strand.
    #[test]
    fn the_base_a_trace_shows_at_a_position_is_the_right_one() {
        let p = pbr322();
        for (from, len) in [(400usize, 700usize), (3800, 700)] {
            for rev in [false, true] {
                let r = read_of(&p, "t", from, len, rev);
                for at in [from + 100, from + 350, from + 600] {
                    let at = at % p.len();
                    let (idx, strand) = base_at(&p, &r, at).unwrap_or_else(|| panic!("{at} in {from}..{} rev={rev}", from + len));
                    assert_eq!(strand == Strand::Reverse, rev);
                    let want = if rev { dna::complement(p.seq[at]) } else { p.seq[at] };
                    assert_eq!(r.bases[idx], want, "at {at}, rev={rev}: pointed at base {idx}");
                }
            }
        }
    }

    /// A position the read does not cover has no base to show, and guessing
    /// one would draw a picture of somewhere else.
    #[test]
    fn a_position_outside_the_read_has_no_base() {
        let p = pbr322();
        let r = read_of(&p, "t", 400, 700, false);
        assert!(base_at(&p, &r, 2500).is_none());
        let stranger = Read::plain("x", &(0..400).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect::<Vec<u8>>());
        assert!(base_at(&p, &stranger, 100).is_none());
    }

    /// What a check leaves behind in the history: short, and true to the
    /// verdict. The thing a reader scrolls for is whether it passed, so
    /// that is the first thing in it.
    #[test]
    fn the_history_note_says_the_verdict_first_and_stays_short() {
        let p = pbr322();
        let good = verify(&p, &cover_all(&p));
        let note = good.history_note(p.len());
        assert!(note[0].contains("confirmed"), "{note:?}");
        assert!(note.len() <= 2, "a history entry is not a report: {note:?}");
        assert!(note[1].contains("100%"), "{note:?}");

        // Half-read is not confirmed, and the note must not imply it was.
        let partial = verify(&p, &[read_of(&p, "one", 100, 800, false)]);
        let note = partial.history_note(p.len());
        assert!(note[0].contains("not fully read"), "{note:?}");
        assert!(!note[0].contains("confirmed"), "{note:?}");

        // Nothing placed: no coverage line, because there is no coverage.
        let nothing = verify(&p, &[Read::plain("x", &vec![b'A'; 400])]);
        let note = nothing.history_note(p.len());
        assert_eq!(note.len(), 1, "{note:?}");
        assert!(note[0].contains("no read matched"), "{note:?}");
        // The entry already says "checked"; the note must not say it again.
        for v in [&good, &partial, &nothing] {
            assert!(!v.history_note(p.len())[0].starts_with("checked"), "{:?}", v.history_note(p.len()));
        }
    }

    /// The writer and the reader of a history note are a pair, so they are
    /// tested as one: every verdict Ori can reach is written down and read
    /// back, and only the one that passed may read as passing.
    #[test]
    fn only_a_confirmed_note_reads_back_as_confirmed() {
        let p = pbr322();
        let cases = [
            (verify(&p, &cover_all(&p)), true),
            (verify(&p, &[read_of(&p, "one", 100, 800, false)]), false),
            (verify(&p, &[Read::plain("x", &vec![b'A'; 400])]), false),
        ];
        for (v, should) in cases {
            let note = v.history_note(p.len());
            assert_eq!(note_confirms(&note[0]), should, "{:?} -> {note:?}", v.outcome);
        }
        // A construct that differs must never read as confirmed, however the
        // sentence happens to be worded.
        let mut reads = cover_all(&p);
        for (i, r) in reads.iter_mut().enumerate().take(2) {
            r.bases[300 + i] = if r.bases[300 + i] == b'A' { b'C' } else { b'A' };
        }
        let differs = verify(&p, &reads);
        if differs.outcome == Outcome::Differs {
            assert!(!note_confirms(&differs.history_note(p.len())[0]));
        }
        assert!(!note_confirms(""));
    }

    /// A trace from the wrong tube is real and common, and saying so is the
    /// answer. It must not be stretched onto the molecule somewhere.
    #[test]
    fn a_read_of_something_else_is_reported_as_not_belonging() {
        let p = pbr322();
        let other: Vec<u8> = (0..600).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect();
        let v = verify(&p, &[Read::plain("stranger", &other)]);
        assert_eq!(v.outcome, Outcome::NothingPlaced);
        assert_eq!(v.reads.len(), 1);
        assert!(v.reads[0].placed.is_none());
        assert!(v.differences.is_empty(), "a stranger must not generate differences");
        assert!(v.summary(&p.name, p.len()).contains("No read matches"));
    }

    /// A read across the origin is ordinary on a plasmid, and the coverage
    /// it gives has to count at both ends of the file.
    #[test]
    fn a_read_through_the_origin_covers_both_ends() {
        let p = pbr322();
        let n = p.len();
        let v = verify(&p, &[read_of(&p, "wrap", n - 300, 600, false)]);
        assert!(v.depth[n - 1] > 0, "the last base should be covered");
        assert!(v.depth[0] > 0, "and so should the first");
        assert!(v.differences.is_empty(), "{:?}", v.differences);
    }

    /// An unscored read is used whole and says so, rather than being trimmed
    /// to nothing or quietly treated as high quality.
    #[test]
    fn an_unscored_read_is_used_but_never_counts_as_confident_alone() {
        let p = pbr322();
        let target = 1800;
        let to = if p.seq[target] == b'A' { b'C' } else { b'A' };
        let from = target - 200;
        let mut bases: Vec<u8> = (0..500).map(|i| p.seq[(from + i) % p.len()]).collect();
        bases[target - from] = to;
        let v = verify(&p, &[Read::plain("noscores", &bases)]);
        assert!(v.reads[0].unscored);
        assert_eq!(v.reads[0].trimmed, (0, 0), "nothing to trim by");
        let d = v.differences.iter().find(|d| d.at == target).expect("found");
        assert_eq!(d.best_quality, None);
        assert!(!d.confident(), "one unscored read cannot carry a difference");
        assert_ne!(v.outcome, Outcome::Differs);
    }
}
