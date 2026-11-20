//! Is this the same construct?
//!
//! The question somebody actually has when two files land on their desk: the
//! map they designed, and a sequence that came back from a vendor, a
//! collaborator, or a folder nobody remembers. SnapGene's framing of this is
//! "align these two sequences" — a picture to squint at. Ori's framing is a
//! verdict: the same molecule, the same molecule written from a different
//! start point, the same molecule on the other strand, or a list of what
//! differs and what each difference does to the protein.
//!
//! That first answer is the one worth building the module for. **Two circular
//! plasmids that are identical but written from different start points are the
//! same molecule**, and a naive comparison reports thousands of differences
//! instead — which is both wrong and the single most common way the comparison
//! is asked. The same goes for a sequence handed back on the other strand.
//!
//! What it refuses to do:
//!
//! - **Guess at two sequences with little in common.** Below [`SAME_ENOUGH`]
//!   of the shorter sequence placed, the answer is [`Relation::Unrelated`]:
//!   not a diff with a thousand entries, which would read as if Ori had
//!   understood something.
//! - **Spell out a difference bigger than [`MAX_SPELL`].** A kilobase swapped
//!   for a different kilobase is one event — "1,042 bases replaced by 318" —
//!   and listing 1,042 substitutions would hide it.
//! - **Pretend a comparison is evidence of a sequencing result.** This
//!   compares two sequences somebody already has. Checking a construct
//!   against its own traces is [`crate::verify`], which weighs quality and
//!   strand coverage because reads are not sequences.

use crate::dna;
use crate::plasmid::Plasmid;
use crate::verify::Effect;
use std::collections::HashMap;

/// The anchor length. Long enough that a 14-mer is almost always unique in a
/// plasmid — 4^14 is 268 million against a few thousand positions — and short
/// enough to still sit close either side of a single-base difference.
const ANCHOR: usize = 14;

/// How far ahead to hunt for the next anchor after a difference. Past this,
/// the rest is reported as one block rather than chased: a difference that
/// runs for eight kilobases is not a difference, it is a different molecule.
const LOOK: usize = 8192;

/// A region longer than this on either side is reported as a block replaced,
/// not spelled out base by base. 400 also bounds the exact alignment within a
/// region at 160,000 cells, which is instant in a browser.
pub const MAX_SPELL: usize = 400;

/// How much of the shorter sequence has to be placed before Ori will say
/// anything at all. A quarter is deliberately generous: two plasmids sharing
/// only a backbone *are* related, and saying so with the backbone listed as
/// common is more use than refusing.
pub const SAME_ENOUGH: f64 = 0.25;

/// And how much has to be placed before they are *versions of one construct*
/// rather than merely related.
///
/// pUC19 and pBR322 share bla and an origin, which is some 60% of the smaller
/// of them — and calling pUC19 "a version of pBR322 with a protein changed"
/// would be worse than useless, because it is the sentence somebody is hoping
/// to read. Between [`SAME_ENOUGH`] and this, the answer is
/// [`Relation::Related`]: the differences are still listed, since what the two
/// have in common is exactly what a person wants to see, but the headline does
/// not claim a lineage Ori cannot see.
pub const A_VERSION: f64 = 0.75;

/// How the second sequence had to be read for the two to line up.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sense {
    /// As given.
    Given,
    /// Reverse-complemented. Not a difference — a plasmid has no inherent
    /// strand, and a vendor handing one back the other way round has handed
    /// back the same molecule.
    Flipped,
}

/// What the two sequences are to each other.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Relation {
    /// Base for base, read the same way, written from the same start.
    Identical,
    /// The same molecule, written from a different start point. Only possible
    /// for a circular molecule, where the start point is a drawing
    /// convention and nothing else.
    SameRotated {
        /// Where the other sequence starts, as a position on this one.
        by: usize,
    },
    /// The same molecule, read on the other strand.
    SameFlipped {
        /// Where the other sequence starts, as a position on this one.
        by: usize,
    },
    /// Versions of one construct, with differences listed.
    Differs,
    /// Shares real stretches — a backbone, a cassette, a resistance gene —
    /// but too much of each is somewhere else for one to be a version of the
    /// other. See [`A_VERSION`].
    Related,
    /// Not enough in common to say anything. See [`SAME_ENOUGH`].
    Unrelated,
}

impl Relation {
    /// Is this the same molecule, however it happens to be written down?
    pub fn is_same_molecule(&self) -> bool {
        matches!(self, Relation::Identical | Relation::SameRotated { .. } | Relation::SameFlipped { .. })
    }
}

/// One difference, in the vocabulary of the sequence on screen: what *this*
/// molecule has, and what the other one has instead.
///
/// Deliberately not [`crate::verify::Change`], which has no way to say that a
/// block was swapped for another block: a sequencing read is too short for
/// that to be the honest reading, and a variant no read can produce has no
/// business in the type a read produces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Change {
    /// One base for another.
    Substitution { expected: u8, found: u8 },
    /// The other sequence is missing bases this one has.
    Missing { bases: Vec<u8> },
    /// The other sequence has bases this one does not.
    Extra { bases: Vec<u8> },
    /// A stretch swapped for a different stretch, too long to spell out.
    /// Counted in bases both ways, because which is longer is the thing
    /// somebody wants to know first.
    Replaced { lost: usize, gained: usize },
}

impl Change {
    /// How the net length of the molecule changes here.
    pub fn shift(&self) -> i64 {
        match self {
            Change::Substitution { .. } => 0,
            Change::Missing { bases } => -(bases.len() as i64),
            Change::Extra { bases } => bases.len() as i64,
            Change::Replaced { lost, gained } => *gained as i64 - *lost as i64,
        }
    }

    /// The same change in the vocabulary [`crate::verify`] classifies, so one
    /// piece of code decides what a difference does to a protein and the two
    /// screens can never disagree about it.
    fn as_verify(&self) -> crate::verify::Change {
        use crate::verify::Change as V;
        match self {
            Change::Substitution { expected, found } => V::Substitution { expected: *expected, found: *found },
            Change::Missing { bases } => V::Missing { bases: bases.clone() },
            Change::Extra { bases } => V::Extra { bases: bases.clone() },
            // A block swap is judged by what it does to the frame, which is
            // what its net length says.
            Change::Replaced { lost, gained } => {
                let shift = *gained as i64 - *lost as i64;
                if shift < 0 {
                    V::Missing { bases: vec![b'N'; (-shift) as usize] }
                } else {
                    V::Extra { bases: vec![b'N'; shift as usize] }
                }
            }
        }
    }
}

/// One place where the two sequences disagree.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Difference {
    /// Where on the molecule on screen, 0-based.
    pub at: usize,
    /// Where on the other sequence, as Ori read it (flipped and rotated if it
    /// had to be). Given so a person can go and look at it.
    pub other_at: usize,
    pub change: Change,
    pub effect: Effect,
}

/// What the comparison found.
#[derive(Debug, Clone, PartialEq)]
pub struct Comparison {
    pub relation: Relation,
    /// Which way the other sequence had to be read.
    pub sense: Sense,
    /// Where the other sequence starts, as a position on this one.
    pub offset: usize,
    /// Where in the other sequence's *own file* Ori began reading, after any
    /// flip. Kept so a position in the answer can be turned back into a
    /// position somebody can find in the file they were sent — see
    /// [`Comparison::in_file`].
    pub other_start: usize,
    pub differences: Vec<Difference>,
    /// Bases of this molecule found in the other one.
    pub shared: usize,
    pub len: usize,
    pub other_len: usize,
}

impl Comparison {
    /// The fraction of this molecule the other one accounts for.
    pub fn shared_fraction(&self) -> f64 {
        if self.len == 0 {
            return 0.0;
        }
        self.shared as f64 / self.len as f64
    }

    /// Turn a position in the other sequence *as Ori read it* back into a
    /// position in the file as its owner has it, 0-based.
    ///
    /// Ori may have reversed that file and started reading it part-way
    /// through, so `other_at` is a position in Ori's frame, not theirs. The
    /// difference only matters once — when somebody opens the file they were
    /// sent and goes looking for base 1,901 — and that is the moment the
    /// whole answer is being checked, so it has to be right.
    pub fn in_file(&self, other_at: usize) -> usize {
        if self.other_len == 0 {
            return 0;
        }
        let m = self.other_len;
        let at = (other_at + self.other_start) % m;
        match self.sense {
            Sense::Given => at,
            Sense::Flipped => m - 1 - at,
        }
    }

    /// Differences that change a protein, worst first. The list a person
    /// reads before any other part of the answer.
    pub fn breaking(&self) -> Vec<&Difference> {
        self.differences.iter().filter(|d| d.effect.breaks_protein()).collect()
    }

    /// One line, the way somebody would say it out loud.
    pub fn summary(&self, mine: &str, theirs: &str) -> String {
        match &self.relation {
            Relation::Identical => format!("{theirs} is {mine}, base for base."),
            Relation::SameRotated { by } => format!(
                "{theirs} is the same molecule as {mine}, written from a different start point \
                 ({} bases round).",
                thousands(*by)
            ),
            Relation::SameFlipped { by } => {
                if *by == 0 {
                    format!("{theirs} is the same molecule as {mine}, read on the other strand.")
                } else {
                    format!(
                        "{theirs} is the same molecule as {mine}, read on the other strand and \
                         written from a different start point ({} bases round).",
                        thousands(*by)
                    )
                }
            }
            Relation::Unrelated => format!(
                "{theirs} and {mine} have too little in common to compare: \
                 {}% of {mine} could be placed.",
                (self.shared_fraction() * 100.0).round() as i64
            ),
            Relation::Related => format!(
                "{theirs} shares real stretches with {mine} — {}% of {mine} — but too much of \
                 each is somewhere else to call one a version of the other. What they have in \
                 common is listed below.",
                (self.shared_fraction() * 100.0).round() as i64
            ),
            Relation::Differs => {
                let breaking = self.breaking().len();
                let n = self.differences.len();
                let where_ = if self.sense == Sense::Flipped {
                    " (read on the other strand)"
                } else {
                    ""
                };
                let protein = if breaking == 0 {
                    "none of them change a protein".to_string()
                } else if breaking == n {
                    format!("{} of them {} a protein", breaking, if breaking == 1 { "changes" } else { "change" })
                } else {
                    format!("{breaking} of them change a protein")
                };
                format!(
                    "{theirs} is a version of {mine}{where_}: {n} difference{} — {protein}.",
                    if n == 1 { "" } else { "s" }
                )
            }
        }
    }

    /// Each difference as a line of prose, in the order they sit on the
    /// molecule.
    pub fn lines(&self) -> Vec<String> {
        self.differences.iter().map(line).collect()
    }
}

fn line(d: &Difference) -> String {
    let what = match &d.change {
        Change::Substitution { expected, found } => format!(
            "{} -> {} at {}",
            *expected as char,
            *found as char,
            thousands(d.at + 1)
        ),
        Change::Missing { bases } => format!(
            "{} base{} missing at {} ({})",
            bases.len(),
            if bases.len() == 1 { "" } else { "s" },
            thousands(d.at + 1),
            shorten(bases)
        ),
        Change::Extra { bases } => format!(
            "{} extra base{} at {} ({})",
            bases.len(),
            if bases.len() == 1 { "" } else { "s" },
            thousands(d.at + 1),
            shorten(bases)
        ),
        Change::Replaced { lost, gained } => format!(
            "{} bases at {} replaced by {}",
            thousands(*lost),
            thousands(d.at + 1),
            thousands(*gained)
        ),
    };
    format!("{what} · {}", crate::record::effect_line(&d.effect))
}

fn shorten(bases: &[u8]) -> String {
    let s = String::from_utf8_lossy(bases);
    if s.len() <= 12 {
        s.to_string()
    } else {
        format!("{}…{}", &s[..6], &s[s.len() - 3..])
    }
}

fn thousands(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// One library construct a sequence might be.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    pub name: String,
    pub comparison: Comparison,
}

impl Candidate {
    /// How much of that construct the sequence accounts for.
    pub fn score(&self) -> f64 {
        self.comparison.shared_fraction()
    }
}

/// What is this sequence, out of everything the team keeps?
///
/// The question behind the question. "It differs from my design" is where a
/// comparison usually stops, and it is the least useful place to stop: the
/// commonest reason a construct is not what it says it is, is that it is
/// something else on the same bench. A tube picked up in the wrong order, a
/// plate column read off by one, a glycerol stock with a label from two
/// students ago. Ori has the whole library in a file already, so it can say
/// *which* one — and "this is pACYC184, not pBR322" ends an afternoon that
/// otherwise ends in a repeat prep.
///
/// Best first, and only constructs it would stand behind: anything Ori would
/// call [`Relation::Unrelated`] is left out rather than listed at the bottom,
/// because a ranked list with a wrong answer at the top of it is worse than
/// no list. An exact match sorts above a near one however the near one
/// scores.
pub fn identify(among: &[Plasmid], seq: &[u8]) -> Vec<Candidate> {
    let mut out: Vec<Candidate> = among
        .iter()
        .map(|p| Candidate { name: p.name.clone(), comparison: compare(p, seq) })
        .filter(|c| c.comparison.relation != Relation::Unrelated)
        .collect();
    out.sort_by(|a, b| {
        let key = |c: &Candidate| {
            (
                // The same molecule beats any number of near misses, and a
                // version of this construct beats something that merely
                // shares a backbone with it.
                u8::from(c.comparison.relation.is_same_molecule()),
                u8::from(c.comparison.relation != Relation::Related),
                // Then how much of the construct is accounted for, and then
                // how few differences there are to explain.
                (c.score() * 10_000.0) as i64,
                -(c.comparison.differences.len() as i64),
            )
        };
        key(b).cmp(&key(a)).then_with(|| a.name.cmp(&b.name))
    });
    out
}

/// Compare the molecule on screen with another sequence.
pub fn compare(p: &Plasmid, other: &[u8]) -> Comparison {
    let mine = dna::clean(&p.seq);
    let theirs = dna::clean(other);
    let (n, m) = (mine.len(), theirs.len());
    let empty = Comparison {
        relation: Relation::Unrelated,
        sense: Sense::Given,
        offset: 0,
        other_start: 0,
        differences: Vec::new(),
        shared: 0,
        len: n,
        other_len: m,
    };
    if n == 0 || m == 0 {
        return empty;
    }

    // Which way round, and from where: the two questions that have to be
    // settled before a single difference means anything.
    let index = unique_anchors(&mine);
    let forward = place(&index, &theirs, n, p.circular);
    let flipped_seq = dna::revcomp(&theirs);
    let reverse = place(&index, &flipped_seq, n, p.circular);
    let (sense, seq, offset, _anchors) = match (forward, reverse) {
        (Some(f), Some(r)) if r.1 > f.1 => (Sense::Flipped, flipped_seq, r.0, r.1),
        (Some(f), _) => (Sense::Given, theirs.clone(), f.0, f.1),
        (None, Some(r)) => (Sense::Flipped, flipped_seq, r.0, r.1),
        (None, None) => return empty,
    };

    // Written from where this molecule starts, so positions mean the same
    // thing on both sides. A rotation is only meaningful for a circle; on a
    // linear molecule the ends are real and shifting them would be a lie.
    let (aligned, rotation, other_start) = if p.circular && offset != 0 && m > 0 {
        let start = (m - offset % m) % m;
        (rotate(&seq, start), offset % n, start)
    } else {
        (seq, 0, 0)
    };

    if aligned == mine {
        let relation = match (sense, rotation) {
            (Sense::Given, 0) => Relation::Identical,
            (Sense::Given, by) => Relation::SameRotated { by },
            (Sense::Flipped, by) => Relation::SameFlipped { by },
        };
        return Comparison {
            relation,
            sense,
            offset: rotation,
            other_start,
            differences: Vec::new(),
            shared: n,
            len: n,
            other_len: m,
        };
    }

    let (regions, shared) = walk(&mine, &aligned);
    if (shared as f64) < SAME_ENOUGH * n.min(m) as f64 {
        return Comparison { sense, offset: rotation, other_start, shared, ..empty };
    }

    let differences = regions
        .iter()
        .flat_map(|r| spell(p, &mine, &aligned, *r))
        .collect::<Vec<_>>();
    // Of the *shorter* one: a 400-base fragment of this plasmid is entirely
    // accounted for, and a plasmid sharing only a backbone is not.
    let placed = shared as f64 / n.min(m) as f64;
    Comparison {
        relation: if differences.is_empty() {
            Relation::Identical
        } else if placed < A_VERSION {
            Relation::Related
        } else {
            Relation::Differs
        },
        sense,
        offset: rotation,
        other_start,
        differences,
        shared,
        len: n,
        other_len: m,
    }
}

fn rotate(seq: &[u8], start: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    out.extend_from_slice(&seq[start..]);
    out.extend_from_slice(&seq[..start]);
    out
}

/// Every anchor-length word that occurs exactly once, and where.
///
/// Only the unique ones: a word that appears twice in a plasmid — and
/// repeats are the norm, not the exception — would place the other sequence
/// in two places at once, and guessing between them is how a comparison ends
/// up confidently wrong.
fn unique_anchors(seq: &[u8]) -> HashMap<u64, usize> {
    let mut seen: HashMap<u64, Option<usize>> = HashMap::new();
    for (i, w) in seq.windows(ANCHOR).enumerate() {
        if let Some(key) = crate::align::packed(w) {
            seen.entry(key).and_modify(|e| *e = None).or_insert(Some(i));
        }
    }
    seen.into_iter().filter_map(|(k, v)| v.map(|i| (k, i))).collect()
}

/// Where the other sequence starts on this one, by vote of its anchors.
///
/// Returns the winning start and how many anchors agreed in total, which is
/// what decides which way round to read the sequence.
///
/// **The most popular diagonal is not the answer**, which is the trap here. A
/// construct with 30 bases dropped out of the middle sits on two diagonals at
/// once, both of them real and well supported; taking the bigger one rotates
/// the molecule by 30 bases for no reason, and the deletion then shows up
/// twice — once at each end — instead of once where it is. The answer is the
/// diagonal the other sequence *starts* on, because that is the only thing
/// "written from a different start point" can mean. So: of the diagonals with
/// real support, the one reaching furthest back towards the other sequence's
/// first base wins.
///
/// One anchor is never enough on its own — a 14-mer shared by chance, or by a
/// common promoter, would decide the whole comparison — so a handful have to
/// agree, or Ori says it cannot place the sequence at all.
fn place(index: &HashMap<u64, usize>, other: &[u8], n: usize, circular: bool) -> Option<(usize, usize)> {
    if other.len() < ANCHOR || n == 0 {
        return None;
    }
    // Per diagonal: how many anchors chose it, and the earliest base of the
    // other sequence that did.
    let mut votes: HashMap<usize, (usize, usize)> = HashMap::new();
    let mut total = 0usize;
    for (j, w) in other.windows(ANCHOR).enumerate() {
        let Some(key) = crate::align::packed(w) else { continue };
        let Some(&i) = index.get(&key) else { continue };
        // Where the other sequence's base 0 would sit. On a circle that wraps;
        // on a line it is only meaningful when it does not run off the end.
        let diag = if circular {
            (i + n - j % n) % n
        } else if i >= j {
            i - j
        } else {
            continue;
        };
        total += 1;
        let e = votes.entry(diag).or_insert((0, j));
        e.0 += 1;
        e.1 = e.1.min(j);
    }
    // Enough to be a placement rather than a coincidence, scaled to what a
    // short sequence can offer: a 200-base fragment cannot produce fifty
    // anchors, and demanding them would refuse every real fragment.
    let needed = 3.max(other.len() / 500);
    let best = votes.values().map(|&(count, _)| count).max()?;
    // "Earliest" is only allowed to choose among diagonals that could
    // plausibly *be* the alignment. Without the share of the best, a handful
    // of anchors from some stretch the two sequences happen to share — a
    // resistance gene, an origin, a common promoter — would win on being
    // early, and the rest of the molecule would then be compared against the
    // wrong frame. Half is the line: in the deletion case both halves of the
    // molecule are well over it, which is the case this rule exists for.
    let contender = needed.max(best.div_ceil(2));
    let start = votes
        .iter()
        .filter(|&(_, &(count, _))| count >= contender)
        .min_by_key(|&(&diag, &(count, first))| (first, std::cmp::Reverse(count), diag))
        .map(|(&diag, _)| diag)?;
    Some((start, total))
}

/// Walk the two sequences together, anchor to anchor, and return the regions
/// where they part company — plus how many bases matched outright.
///
/// Anchor-to-anchor rather than a full alignment on purpose: a whole-plasmid
/// dynamic-programming matrix is tens of millions of cells and would stall
/// the page, and the exact path through a region nobody disputes is worth
/// nothing. The exact work is saved for the regions that disagree.
fn walk(mine: &[u8], theirs: &[u8]) -> (Vec<(usize, usize, usize, usize)>, usize) {
    let index = unique_anchors(theirs);
    let (n, m) = (mine.len(), theirs.len());
    let (mut i, mut j, mut shared) = (0, 0, 0usize);
    let mut regions = Vec::new();
    loop {
        while i < n && j < m && mine[i] == theirs[j] {
            i += 1;
            j += 1;
            shared += 1;
        }
        if i >= n || j >= m {
            if i < n || j < m {
                regions.push((i, n, j, m));
            }
            return (regions, shared);
        }
        // Find where the two sequences meet again: the nearest shared anchor
        // ahead of both cursors.
        let mut best: Option<(usize, usize, usize)> = None;
        let limit = (i + LOOK).min(n.saturating_sub(ANCHOR) + 1);
        for i2 in i..limit {
            let Some(key) = crate::align::packed(&mine[i2..i2 + ANCHOR]) else { continue };
            let Some(&j2) = index.get(&key) else { continue };
            if j2 < j {
                continue;
            }
            let cost = (i2 - i) + (j2 - j);
            if best.is_none_or(|(c, _, _)| cost < c) {
                best = Some((cost, i2, j2));
            }
            // Nothing can beat meeting again immediately.
            if cost == 0 {
                break;
            }
        }
        match best {
            Some((_, i2, j2)) if i2 > i || j2 > j => {
                regions.push((i, i2, j, j2));
                i = i2;
                j = j2;
            }
            // No common ground ahead: everything left is one difference.
            _ => {
                regions.push((i, n, j, m));
                return (regions, shared);
            }
        }
    }
}

/// Turn one disagreeing region into the differences a person can read.
fn spell(
    p: &Plasmid,
    mine: &[u8],
    theirs: &[u8],
    (a0, a1, b0, b1): (usize, usize, usize, usize),
) -> Vec<Difference> {
    let (a, b) = (&mine[a0..a1], &theirs[b0..b1]);
    let effect_at = |at: usize, change: &Change| classify(p, at, change);
    if a.is_empty() && b.is_empty() {
        return Vec::new();
    }
    if a.is_empty() {
        let change = Change::Extra { bases: b.to_vec() };
        return vec![Difference { at: a0, other_at: b0, effect: effect_at(a0, &change), change }];
    }
    if b.is_empty() {
        let change = Change::Missing { bases: a.to_vec() };
        return vec![Difference { at: a0, other_at: b0, effect: effect_at(a0, &change), change }];
    }
    if a.len() > MAX_SPELL || b.len() > MAX_SPELL {
        let change = Change::Replaced { lost: a.len(), gained: b.len() };
        return vec![Difference { at: a0, other_at: b0, effect: effect_at(a0, &change), change }];
    }
    edits(a, b)
        .into_iter()
        .map(|(da, db, change)| Difference {
            at: a0 + da,
            other_at: b0 + db,
            effect: effect_at(a0 + da, &change),
            change,
        })
        .collect()
}

/// Exactly what changed inside a short region, by global alignment.
///
/// Needleman-Wunsch with an affine-free gap cost, which is enough here: the
/// region is already known to be small and bounded by exact matches either
/// side, so there is no long gap to mis-split.
fn edits(a: &[u8], b: &[u8]) -> Vec<(usize, usize, Change)> {
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -3;
    const GAP: i32 = -4;
    let (n, m) = (a.len(), b.len());
    let w = m + 1;
    let mut score = vec![0i32; (n + 1) * w];
    for (j, cell) in score[..=m].iter_mut().enumerate() {
        *cell = GAP * j as i32;
    }
    for i in 1..=n {
        score[i * w] = GAP * i as i32;
        for j in 1..=m {
            let diag = score[(i - 1) * w + j - 1]
                + if a[i - 1] == b[j - 1] { MATCH } else { MISMATCH };
            let up = score[(i - 1) * w + j] + GAP;
            let left = score[i * w + j - 1] + GAP;
            score[i * w + j] = diag.max(up).max(left);
        }
    }
    // Back along the best path, collecting runs: a three-base deletion is one
    // event, not three.
    let mut out: Vec<(usize, usize, Change)> = Vec::new();
    let (mut i, mut j) = (n, m);
    let mut missing: Vec<u8> = Vec::new();
    let mut extra: Vec<u8> = Vec::new();
    let flush = |i: usize, j: usize, missing: &mut Vec<u8>, extra: &mut Vec<u8>, out: &mut Vec<(usize, usize, Change)>| {
        if !missing.is_empty() {
            missing.reverse();
            out.push((i, j, Change::Missing { bases: std::mem::take(missing) }));
        }
        if !extra.is_empty() {
            extra.reverse();
            out.push((i, j, Change::Extra { bases: std::mem::take(extra) }));
        }
    };
    while i > 0 || j > 0 {
        let here = score[i * w + j];
        if i > 0
            && j > 0
            && here
                == score[(i - 1) * w + j - 1] + if a[i - 1] == b[j - 1] { MATCH } else { MISMATCH }
        {
            flush(i, j, &mut missing, &mut extra, &mut out);
            if a[i - 1] != b[j - 1] {
                out.push((i - 1, j - 1, Change::Substitution { expected: a[i - 1], found: b[j - 1] }));
            }
            i -= 1;
            j -= 1;
        } else if i > 0 && here == score[(i - 1) * w + j] + GAP {
            if !extra.is_empty() {
                flush(i, j, &mut missing, &mut extra, &mut out);
            }
            missing.push(a[i - 1]);
            i -= 1;
        } else {
            if !missing.is_empty() {
                flush(i, j, &mut missing, &mut extra, &mut out);
            }
            extra.push(b[j - 1]);
            j -= 1;
        }
    }
    flush(i, j, &mut missing, &mut extra, &mut out);
    out.reverse();
    out
}

fn classify(p: &Plasmid, at: usize, change: &Change) -> Effect {
    crate::verify::classify(p, at.min(p.len().saturating_sub(1)), &change.as_verify())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::{Feature, Strand};

    fn bare(name: &str, seq: &[u8], circular: bool) -> Plasmid {
        Plasmid {
            name: name.into(),
            description: String::new(),
            seq: seq.to_vec(),
            circular,
            features: Vec::new(),
        }
    }

    fn circle(seq: &[u8]) -> Plasmid {
        bare("test", seq, true)
    }

    /// A long-enough sequence with no accidental repeats, so anchors are
    /// unique and the test is testing the comparison rather than the
    /// pseudo-random generator.
    fn backbone(n: usize) -> Vec<u8> {
        backbone_from(n, 0x2545F4914F6CDD1D)
    }

    /// Two sequences from the same seed share a prefix and really are
    /// related — which is a trap in a fixture, not in the code.
    fn backbone_from(n: usize, seed: u64) -> Vec<u8> {
        let mut s = Vec::with_capacity(n);
        let mut x = seed;
        for _ in 0..n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            s.push(b"ACGT"[(x >> 33) as usize % 4]);
        }
        s
    }

    /// The whole reason the module exists: a circular plasmid handed back
    /// from a different start point is the *same molecule*, and the answer
    /// has to say so rather than listing three thousand differences.
    #[test]
    fn a_rotated_circle_is_the_same_molecule() {
        let seq = backbone(3000);
        let p = circle(&seq);
        let rotated = rotate(&seq, 1234);
        let c = compare(&p, &rotated);
        assert_eq!(c.relation, Relation::SameRotated { by: 1234 }, "{:?}", c.relation);
        assert!(c.differences.is_empty(), "the same molecule has no differences");
        assert!(c.relation.is_same_molecule());
        assert!(c.summary("mine", "theirs").contains("same molecule"));
        assert!(c.summary("mine", "theirs").contains("1,234"));
    }

    /// And handed back on the other strand, which a vendor does routinely.
    #[test]
    fn a_flipped_circle_is_the_same_molecule() {
        let seq = backbone(2500);
        let p = circle(&seq);
        let other = dna::revcomp(&rotate(&seq, 900));
        let c = compare(&p, &other);
        assert!(
            matches!(c.relation, Relation::SameFlipped { .. }),
            "{:?} should be the same molecule flipped",
            c.relation
        );
        assert_eq!(c.sense, Sense::Flipped);
        assert!(c.differences.is_empty());
    }

    /// A linear molecule's ends are real: rotating one is not a convention,
    /// it is a different sequence, and Ori must not quietly rotate it to make
    /// the answer tidier.
    #[test]
    fn a_linear_sequence_is_not_rotated_to_fit() {
        let seq = backbone(2000);
        let p = bare("linear", &seq, false); // the ends are real
        let c = compare(&p, &rotate(&seq, 700));
        assert!(!c.relation.is_same_molecule(), "{:?}", c.relation);
    }

    #[test]
    fn identical_is_identical() {
        let seq = backbone(1200);
        let p = circle(&seq);
        let c = compare(&p, &seq);
        assert_eq!(c.relation, Relation::Identical);
        assert_eq!(c.offset, 0);
        assert!(c.summary("pUC19", "theirs").contains("base for base"));
    }

    /// One wrong base in a gene, with the protein consequence named — the
    /// answer somebody is really after.
    #[test]
    fn a_point_change_in_a_gene_is_named_as_a_protein_change() {
        let mut seq = backbone(1500);
        // ATG GCA GCA ... a real reading frame to land the change in.
        let gene = b"ATGGCAGCAGCAGCAGCAGCAGCATAA";
        seq[300..300 + gene.len()].copy_from_slice(gene);
        let mut p = circle(&seq);
        p.features.push(Feature {
            label: "gfp".into(),
            kind: "CDS".into(),
            start: 300,
            end: 300 + gene.len(),
            strand: Strand::Forward,
            qualifiers: Vec::new(),
        });
        let mut other = seq.clone();
        other[303] = b'A'; // GCA -> ACA, Ala -> Thr
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Differs);
        assert_eq!(c.differences.len(), 1, "{:?}", c.differences);
        let d = &c.differences[0];
        assert_eq!(d.at, 303);
        assert_eq!(d.change, Change::Substitution { expected: b'G', found: b'A' });
        assert!(
            matches!(&d.effect, Effect::Missense { gene, from: 'A', to: 'T', .. } if gene == "gfp"),
            "{:?}",
            d.effect
        );
        assert_eq!(c.breaking().len(), 1);
        let s = c.summary("design", "returned");
        assert!(s.contains("1 difference —"), "{s}");
        assert!(s.contains("change a protein") || s.contains("changes a protein"), "{s}");
    }

    /// A dropped stretch is one event with one position, not a run of
    /// substitutions: the whole point of aligning rather than comparing.
    #[test]
    fn a_dropped_stretch_is_one_difference() {
        let seq = backbone(2000);
        let p = circle(&seq);
        let mut other = seq.clone();
        other.drain(800..830);
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Differs);
        assert_eq!(c.differences.len(), 1, "{:?}", c.lines());
        match &c.differences[0].change {
            Change::Missing { bases } => assert_eq!(bases.len(), 30),
            other => panic!("{other:?}"),
        }
        assert_eq!(c.differences[0].change.shift(), -30);
        assert!(c.lines()[0].contains("30 bases missing"), "{:?}", c.lines());
    }

    /// An inserted tag, which is what a successful cloning looks like from
    /// the comparison's side.
    #[test]
    fn an_inserted_stretch_is_one_difference() {
        let seq = backbone(2000);
        let p = circle(&seq);
        let tag = backbone(60);
        let mut other = seq.clone();
        other.splice(1100..1100, tag.iter().copied());
        let c = compare(&p, &other);
        assert_eq!(c.differences.len(), 1, "{:?}", c.lines());
        match &c.differences[0].change {
            Change::Extra { bases } => assert_eq!(bases.len(), 60),
            other => panic!("{other:?}"),
        }
        assert!(c.differences[0].change.shift() > 0);
    }

    /// A kilobase swapped for a different kilobase is one event. Spelling it
    /// out as a thousand substitutions would bury the only fact that matters.
    #[test]
    fn a_whole_block_swap_is_reported_as_a_block() {
        let seq = backbone(4000);
        let p = circle(&seq);
        let mut other = seq.clone();
        let replacement = backbone(300);
        other.splice(1500..2600, replacement.iter().copied());
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Differs);
        let blocks: Vec<_> = c
            .differences
            .iter()
            .filter(|d| matches!(d.change, Change::Replaced { .. }))
            .collect();
        assert_eq!(blocks.len(), 1, "{:?}", c.lines());
        match blocks[0].change {
            Change::Replaced { lost, gained } => {
                assert!(lost > MAX_SPELL, "{lost}");
                assert!(gained > 0);
            }
            _ => unreachable!(),
        }
        assert!(c.lines()[0].contains("replaced by"), "{:?}", c.lines());
    }

    /// Two unrelated plasmids get an answer that says so, not a diff with a
    /// thousand entries that reads as if Ori had understood something.
    #[test]
    fn two_unrelated_sequences_are_not_forced_together() {
        let p = circle(&backbone(3000));
        let other = backbone_from(3000, 0xDEADBEEFCAFEF00D);
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Unrelated, "{:?}", c.lines());
        assert!(c.differences.is_empty(), "an unrelated sequence gets no difference list");
        assert!(c.summary("mine", "theirs").contains("too little in common"));
    }

    /// A real plasmid, not a generated one: pBR322 has the repeats, the
    /// skewed base composition and the annotated genes that a made-up
    /// sequence does not, and anchor uniqueness is exactly the assumption
    /// those break. Rotating it must still come back as one molecule.
    #[test]
    fn a_real_plasmid_rotated_and_flipped_is_still_one_molecule() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        assert!(p.circular && p.len() > 4000);
        for by in [1usize, 17, 1000, 2500, p.len() - 1] {
            let other = rotate(&p.seq, by);
            let c = compare(&p, &other);
            assert_eq!(c.relation, Relation::SameRotated { by }, "rotated by {by}");
            let flipped = compare(&p, &dna::revcomp(&other));
            assert!(
                flipped.relation.is_same_molecule(),
                "flipped at {by}: {:?}",
                flipped.relation
            );
            assert!(flipped.differences.is_empty());
        }
    }

    /// And on that real plasmid, a single wrong base inside tet is found
    /// where it is, named for the gene it breaks, and reported once.
    #[test]
    fn one_wrong_base_in_a_real_gene_is_found_and_named() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let cds = p
            .features
            .iter()
            .find(|f| f.kind == "CDS")
            .expect("pBR322 has coding features")
            .clone();
        let at = (cds.start + 30) % p.len();
        let mut other = p.seq.clone();
        other[at] = if other[at] == b'A' { b'G' } else { b'A' };
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Differs, "{:?}", c.summary("a", "b"));
        assert_eq!(c.differences.len(), 1, "{:?}", c.lines());
        assert_eq!(c.differences[0].at, at);
        assert!(
            !matches!(c.differences[0].effect, Effect::Bare),
            "a change inside a gene is not bare: {:?}",
            c.differences[0].effect
        );
    }

    /// The question behind the question. A tube picked up in the wrong
    /// order is the commonest reason a construct is not what its label
    /// says, and Ori has the whole library in a file already — so it can
    /// name what the sequence really is instead of stopping at "differs".
    #[test]
    fn a_sequence_is_identified_out_of_the_library() {
        let a = bare("pOne", &backbone_from(3000, 0x9E3779B97F4A7C15), true);
        let b = bare("pTwo", &backbone_from(2000, 0xBF58476D1CE4E5B9), true);
        let real = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let library = vec![a.clone(), b.clone(), real.clone()];

        // Handed pTwo under another name, rotated for good measure.
        let found = identify(&library, &rotate(&b.seq, 400));
        assert_eq!(found.first().map(|c| c.name.as_str()), Some("pTwo"), "{:?}", names(&found));
        assert!(found[0].comparison.relation.is_same_molecule());
        // And nothing it would not stand behind is listed at all.
        assert_eq!(found.len(), 1, "{:?}", names(&found));

        // The real plasmid, flipped, is still found as itself.
        let found = identify(&library, &dna::revcomp(&real.seq));
        assert_eq!(found.first().map(|c| c.name.as_str()), Some(real.name.as_str()));

        // An exact match beats a near one, even when the near one is listed
        // first in the library.
        let mut nearly = b.clone();
        nearly.name = "pTwo-nearly".into();
        nearly.seq[500] = if nearly.seq[500] == b'A' { b'C' } else { b'A' };
        let found = identify(&[nearly, b.clone()], &b.seq);
        assert_eq!(found.first().map(|c| c.name.as_str()), Some("pTwo"), "{:?}", names(&found));
        assert_eq!(found.len(), 2, "the near miss is still worth listing");
        assert!(!found[1].comparison.differences.is_empty());

        // And something that is in nobody's library is nobody's.
        assert!(identify(&library, &backbone_from(2500, 0x94D049BB133111EB)).is_empty());
        assert!(identify(&[], &b.seq).is_empty());
    }

    fn names(found: &[Candidate]) -> Vec<&str> {
        found.iter().map(|c| c.name.as_str()).collect()
    }

    /// Two real plasmids that genuinely share a backbone. pUC19 and pBR322
    /// have bla and an origin in common — some 60% of the smaller of them —
    /// and calling pUC19 "a version of pBR322 with a protein changed" would
    /// be worse than useless, because it is the sentence somebody comparing
    /// them is hoping to read. Found by comparing the two in the app, not by
    /// a unit test: the made-up sequences were all one thing or the other.
    #[test]
    fn sharing_a_backbone_is_not_being_a_version_of_something() {
        let pbr = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let puc = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "y").unwrap();
        let c = compare(&pbr, &puc.seq);
        assert_eq!(c.relation, Relation::Related, "{:?}", c.summary("pBR322", "pUC19"));
        assert!(!c.relation.is_same_molecule());
        // Still worth listing what they have in common, which is the useful
        // part of the answer.
        assert!(!c.differences.is_empty());
        let s = c.summary("pBR322", "pUC19");
        assert!(s.contains("shares real stretches"), "{s}");
        assert!(!s.contains("version of pBR322"), "{s}");
        // And it is symmetric in the only sense that matters: neither is a
        // version of the other.
        assert_eq!(compare(&puc, &pbr.seq).relation, Relation::Related);
        // A near relative never outranks the real thing in a library search.
        let found = identify(&[puc.clone(), pbr.clone()], &pbr.seq);
        assert_eq!(found.first().map(|c| c.name.as_str()), Some(pbr.name.as_str()), "{:?}", names(&found));
    }

    /// Nothing to compare is not a match.
    #[test]
    fn nothing_is_not_a_match() {
        let p = circle(&backbone(1000));
        assert_eq!(compare(&p, b"").relation, Relation::Unrelated);
        assert_eq!(compare(&p, b"ACGT").relation, Relation::Unrelated);
        let empty = bare("empty", b"", true);
        assert_eq!(compare(&empty, b"ACGTACGTACGT").relation, Relation::Unrelated);
    }

    /// A short fragment is a real thing to drop on a plasmid — a vendor's
    /// read of one region, a synthesised insert — and it must place rather
    /// than be refused for having few anchors.
    #[test]
    fn a_short_fragment_places_without_being_called_unrelated() {
        let seq = backbone(5000);
        let p = circle(&seq);
        let mut piece = seq[2000..2400].to_vec();
        piece[100] = if piece[100] == b'A' { b'C' } else { b'A' };
        let c = compare(&p, &piece);
        assert_eq!(c.relation, Relation::Differs, "{:?}", c.lines());
        assert!(
            c.differences.iter().any(|d| matches!(d.change, Change::Substitution { .. })),
            "the one real change is in the list: {:?}",
            c.lines()
        );
        // The rest of the plasmid is missing from a 400-base fragment, which
        // is true and has to be said rather than hidden.
        assert!(c.shared_fraction() < 0.2);
    }

    /// The region aligner's own claim: what it reports, applied, turns one
    /// sequence into the other. Checking the arithmetic of the matrix would
    /// prove nothing; checking the result is what matters.
    #[test]
    fn the_edits_it_reports_really_turn_one_into_the_other() {
        let cases: [(&[u8], &[u8]); 6] = [
            (b"ACGTACGT", b"ACGTACGT"),
            (b"ACGTACGT", b"ACGAACGT"),
            (b"ACGTACGT", b"ACGTCGT"),
            (b"ACGTACGT", b"ACGTTACGT"),
            (b"ACGTACGTAA", b"TTGGCCAATT"),
            (b"AAAAAAAA", b"AAACAAAA"),
        ];
        for (a, b) in cases {
            let mut built = Vec::new();
            let mut at = 0usize;
            for (da, _, change) in edits(a, b) {
                built.extend_from_slice(&a[at..da]);
                at = da;
                match change {
                    Change::Substitution { expected, found } => {
                        assert_eq!(a[da], expected);
                        built.push(found);
                        at += 1;
                    }
                    Change::Missing { bases } => at += bases.len(),
                    Change::Extra { bases } => built.extend_from_slice(&bases),
                    Change::Replaced { .. } => unreachable!("not produced here"),
                }
            }
            built.extend_from_slice(&a[at..]);
            assert_eq!(
                String::from_utf8_lossy(&built),
                String::from_utf8_lossy(b),
                "edits from {} to {}",
                String::from_utf8_lossy(a),
                String::from_utf8_lossy(b)
            );
        }
    }

    /// And the same claim for the whole comparison, on a molecule with three
    /// separate differences at once — which is what a real returned sequence
    /// looks like.
    #[test]
    fn every_difference_on_a_real_looking_construct_is_found() {
        let seq = backbone(6000);
        let p = circle(&seq);
        let mut other = seq.clone();
        other.splice(4000..4000, backbone(24).iter().copied()); // an insert
        other.drain(2500..2512); // a dropped stretch
        other[1000] = if other[1000] == b'G' { b'T' } else { b'G' }; // one base
        let c = compare(&p, &other);
        assert_eq!(c.relation, Relation::Differs);
        let kinds: Vec<&str> = c
            .differences
            .iter()
            .map(|d| match d.change {
                Change::Substitution { .. } => "sub",
                Change::Missing { .. } => "missing",
                Change::Extra { .. } => "extra",
                Change::Replaced { .. } => "block",
            })
            .collect();
        assert_eq!(kinds, vec!["sub", "missing", "extra"], "{:?}", c.lines());
        // In order along the molecule, which is how somebody reads them.
        let ats: Vec<usize> = c.differences.iter().map(|d| d.at).collect();
        assert!(ats.windows(2).all(|w| w[0] <= w[1]), "{ats:?}");
        assert_eq!(c.lines().len(), 3);
    }

    /// A position nobody can find is a number on a screen. Ori may have
    /// turned the other file round and started reading it part-way through,
    /// so the position it reports for *that* file has to be a position in
    /// the file as its owner has it — the moment somebody opens the vendor's
    /// file to look is the moment the whole answer is being checked.
    #[test]
    fn a_position_in_the_other_sequence_points_into_their_own_file() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        for flip in [false, true] {
            // The file as a vendor hands it back: started elsewhere, and
            // sometimes written on the other strand.
            let mut theirs = rotate(&p.seq, 1200);
            if flip {
                theirs = dna::revcomp(&theirs);
            }
            let spot = 2000;
            theirs[spot] = if theirs[spot] == b'A' { b'C' } else { b'A' };
            let c = compare(&p, &theirs);
            assert_eq!(c.differences.len(), 1, "{:?}", c.lines());
            let d = &c.differences[0];
            assert_eq!(c.in_file(d.other_at), spot, "flipped: {flip}");
            // And the base really is the one we changed, which is the claim
            // the position is making.
            assert_eq!(
                theirs[c.in_file(d.other_at)],
                match d.change {
                    Change::Substitution { found, .. } if !flip => found,
                    Change::Substitution { found, .. } => dna::revcomp(&[found])[0],
                    _ => panic!("{:?}", d.change),
                }
            );
        }
    }
}
