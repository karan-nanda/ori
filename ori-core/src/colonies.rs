//! Which colony should I pick?
//!
//! The plate is the shape the work really has. Nobody sequences *a*
//! construct: they pick eight colonies, miniprep them, send two reads each,
//! and on Monday they have sixteen trace files and a decision to make. Every
//! tool on the market will verify one of those colonies beautifully, one at
//! a time, and leave the decision — which is the whole job — on the bench.
//!
//! So this module answers the question as asked: *which one do I pick, and
//! why not the others.* It is built out of [`crate::verify`] run once per
//! colony; what it adds is the part that is easy to get wrong.
//!
//! **Ranking colonies is a judgement, and a careless one picks the colony
//! nobody sequenced.** A colony with one read covering a third of the
//! plasmid has nothing wrong with it, because there is almost nothing to be
//! wrong with. A colony read right through, with one silent change, looks
//! worse on a count of differences and is the better clone: its protein is
//! the designed protein and its sequence is known. The order below says so
//! out loud, and a half-read colony that reaches the top is told it is
//! there by default:
//!
//! 1. **Confirmed** — read right through, nothing disagrees.
//! 2. **Silent changes only** — read right through; the protein is the one
//!    that was designed.
//! 3. **Clean so far** — nothing disagrees, but not all of it was read. An
//!    unread stretch is not agreement.
//! 4. **Broken** — a confirmed change to a protein.
//! 5. **Not this construct** — no read places on it at all.
//!
//! **"None of them" is a real answer.** When every colony is broken, the
//! top of a ranked list is still a bad clone, and a tool that quietly
//! presents it as the pick has sent somebody to grow the wrong thing for a
//! week. [`advice`] says none of them rather than naming a least-bad one.

use std::collections::BTreeMap;

use crate::plasmid::Plasmid;
use crate::verify::{self, Outcome, Read, Verdict};

/// One colony's worth of sequencing.
#[derive(Debug, Clone, PartialEq)]
pub struct Colony {
    pub name: String,
    pub reads: Vec<Read>,
}

/// Split a pile of trace files into colonies by what they are called.
///
/// A guess, and deliberately a simple one. Every lab names traces
/// differently — `A1_T7.ab1`, `colony3-M13R.ab1`, `clone_7_seqF.ab1` — but
/// almost all of them put the colony first and the primer last. So: drop the
/// last token, group by what is left.
///
/// The rule is stated on screen beside the answer rather than relied on
/// silently, because the one thing worse than grouping wrongly is grouping
/// wrongly where nobody can see it. A lab that sequenced four colonies twice
/// and is shown eight colonies with one read each can tell at a glance.
///
/// Names with only one token are left alone: a file called `T7.ab1` has no
/// colony in its name, and inventing one would be worse than one colony per
/// file.
pub fn group(reads: &[Read]) -> Vec<Colony> {
    // Only drop the last token if *every* name has one to spare. A mixture
    // of `A1_T7` and `A2` would otherwise lose the colony out of half the
    // names.
    let keys: Vec<String> = reads.iter().map(|r| colony_of(&r.name)).collect();
    let usable = keys.iter().all(|k| !k.is_empty());
    let mut out: BTreeMap<String, Vec<Read>> = BTreeMap::new();
    for (r, key) in reads.iter().zip(keys) {
        let name = if usable { key } else { stem(&r.name) };
        out.entry(name).or_default().push(r.clone());
    }
    out.into_iter().map(|(name, reads)| Colony { name, reads }).collect()
}

/// The part of a trace's name that looks like a colony: everything before
/// the last separator. Empty when there is nothing before it.
fn colony_of(file: &str) -> String {
    let stem = stem(file);
    match stem.rfind(['_', '-', ' ', '.']) {
        Some(i) if i > 0 => stem[..i].to_string(),
        _ => String::new(),
    }
}

fn stem(file: &str) -> String {
    let s = file.rsplit(['/', '\\']).next().unwrap_or(file);
    match s.to_ascii_lowercase().strip_suffix(".ab1") {
        Some(_) => s[..s.len() - 4].to_string(),
        None => s.to_string(),
    }
}

/// How good a colony is, in the five kinds that matter on a plate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Grade {
    /// Read right through, nothing disagrees.
    Confirmed,
    /// Read right through; what differs leaves every protein as designed.
    SilentOnly { changes: usize },
    /// Nothing disagrees, but not all of it was read.
    CleanSoFar { unread: usize },
    /// A confirmed change to a protein.
    Broken { breaking: usize },
    /// No read places on this construct at all.
    NotThisConstruct,
}

impl Grade {
    /// The order the five kinds are offered in. See the module's note: this
    /// is the judgement, and the one way of getting it badly wrong is
    /// letting a colony nobody sequenced win on having nothing to find.
    fn order(&self) -> u8 {
        match self {
            Grade::Confirmed => 0,
            Grade::SilentOnly { .. } => 1,
            Grade::CleanSoFar { .. } => 2,
            Grade::Broken { .. } => 3,
            Grade::NotThisConstruct => 4,
        }
    }

    /// Within one kind, less is better: fewer changes, less unread.
    fn cost(&self) -> usize {
        match self {
            Grade::Confirmed | Grade::NotThisConstruct => 0,
            Grade::SilentOnly { changes } => *changes,
            Grade::CleanSoFar { unread } => *unread,
            Grade::Broken { breaking } => *breaking,
        }
    }

    /// Would somebody be right to grow this one up? Only the top two kinds,
    /// and the third is a maybe that has to be said as one.
    pub fn is_usable(&self) -> bool {
        matches!(self, Grade::Confirmed | Grade::SilentOnly { .. })
    }
}

/// One colony, judged.
#[derive(Debug, Clone, PartialEq)]
pub struct Pick {
    pub colony: String,
    pub grade: Grade,
    pub verdict: Verdict,
    /// How many traces this colony was judged on. A verdict from one read is
    /// a different thing from a verdict from six, and the count is the
    /// cheapest way to say so.
    pub reads: usize,
    pub covered: usize,
    pub len: usize,
}

impl Pick {
    /// The fraction of the construct this colony was read over.
    pub fn read_fraction(&self) -> f64 {
        if self.len == 0 { 0.0 } else { self.covered as f64 / self.len as f64 }
    }

    /// Why this colony sits where it does, in one line somebody can act on.
    pub fn why(&self) -> String {
        let pct = (self.read_fraction() * 100.0).round() as i64;
        match self.grade {
            Grade::Confirmed => {
                format!("read right through on {} trace{}, nothing disagrees", self.reads, s(self.reads))
            }
            Grade::SilentOnly { changes } => format!(
                "{} change{} that leave{} every protein as designed",
                changes,
                s(changes),
                if changes == 1 { "s" } else { "" }
            ),
            Grade::CleanSoFar { .. } => {
                format!("nothing wrong in the {pct}% that was read — the rest is unknown")
            }
            Grade::Broken { breaking } => {
                format!("{} confirmed change{} to a protein", breaking, s(breaking))
            }
            Grade::NotThisConstruct => "no read places on this construct at all".to_string(),
        }
    }
}

fn s(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

/// Judge every colony against the construct on screen, best first.
pub fn pick(p: &Plasmid, colonies: &[Colony]) -> Vec<Pick> {
    let len = p.len();
    let mut out: Vec<Pick> = colonies
        .iter()
        .map(|c| {
            let verdict = verify::verify(p, &c.reads);
            let covered = verdict.covered();
            Pick {
                colony: c.name.clone(),
                grade: grade_of(&verdict, len, covered),
                verdict,
                reads: c.reads.len(),
                covered,
                len,
            }
        })
        .collect();
    out.sort_by(|a, b| {
        (a.grade.order(), a.grade.cost(), &a.colony).cmp(&(b.grade.order(), b.grade.cost(), &b.colony))
    });
    out
}

fn grade_of(v: &Verdict, len: usize, covered: usize) -> Grade {
    let breaking = v.confident().filter(|d| d.effect.breaks_protein()).count();
    if breaking > 0 {
        return Grade::Broken { breaking };
    }
    match v.outcome {
        Outcome::NothingPlaced => Grade::NotThisConstruct,
        Outcome::Confirmed => Grade::Confirmed,
        // A change that leaves the protein alone, in a colony that was read
        // right through, is a known quantity — which is more than can be
        // said for an unread stretch.
        Outcome::Differs if covered >= len => Grade::SilentOnly { changes: v.confident().count() },
        // Differing *and* half-read: the half nobody saw is the thing to
        // say, because it is the thing that could still be anything.
        _ => Grade::CleanSoFar { unread: len.saturating_sub(covered) },
    }
}

/// What to say above the list.
///
/// The one sentence somebody reads before they decide. It names a colony
/// when there is one to name, and refuses to when there is not: the top of
/// a ranked list of bad clones is still a bad clone, and presenting it as
/// the pick sends somebody to grow the wrong thing for a week.
pub fn advice(picks: &[Pick]) -> String {
    let Some(best) = picks.first() else {
        return "No traces to judge yet.".to_string();
    };
    let also: Vec<&str> = picks
        .iter()
        .skip(1)
        .filter(|p| p.grade == best.grade)
        .map(|p| p.colony.as_str())
        .collect();
    let others = |word: &str| {
        if also.is_empty() {
            String::new()
        } else if also.len() == 1 {
            format!(" {} is {word} too.", also[0])
        } else {
            format!(" So {} {}.", join(&also), if also.len() == 1 { "is" } else { "are" })
        }
    };
    match best.grade {
        Grade::Confirmed => {
            format!("Pick {}: {}.{}", best.colony, best.why(), others("confirmed"))
        }
        Grade::SilentOnly { .. } => format!(
            "Pick {}: read right through, with {}. No protein is changed.{}",
            best.colony,
            best.why(),
            others("the same")
        ),
        // The dangerous case, said as plainly as it can be: this colony is
        // at the top because nobody found anything, and nobody looked at all
        // of it.
        Grade::CleanSoFar { .. } => format!(
            "{} is the best of these, but it is not confirmed: {}. Sequence the rest of it \
             before you trust it — an unread stretch is not agreement.",
            best.colony,
            best.why()
        ),
        Grade::Broken { .. } => format!(
            "None of these is the construct you designed. The best of them, {}, has {}. \
             Pick more colonies rather than the least bad one.",
            best.colony,
            best.why()
        ),
        Grade::NotThisConstruct => {
            "None of these traces places on this construct at all. Either the reads are off \
             another tube, or this is not the molecule they were taken from."
                .to_string()
        }
    }
}

fn join(names: &[&str]) -> String {
    match names {
        [] => String::new(),
        [one] => one.to_string(),
        [most @ .., last] => format!("{} and {}", most.join(", "), last),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    /// Reads off a molecule, named the way a sequencing service names them.
    fn traces(seq: &[u8], colony: &str, upto: usize) -> Vec<Read> {
        let n = seq.len();
        let (mut at, mut i, mut out) = (0usize, 0usize, Vec::new());
        while at < upto.min(n) {
            for (tag, rev) in [("T7", false), ("M13R", true)] {
                let len = 850.min(n - at.min(n - 1));
                let mut bases: Vec<u8> = (0..len).map(|k| seq[(at + k) % n]).collect();
                if rev {
                    bases = dna::revcomp(&bases);
                }
                let quality = (0..bases.len()).map(|k| if k < 20 { 8u8 } else { 50 }).collect();
                out.push(Read { name: format!("{colony}_{tag}{i}.ab1"), bases, quality });
            }
            at += 700;
            i += 1;
        }
        out
    }

    fn all_of(p: &Plasmid, colony: &str) -> Vec<Read> {
        traces(&p.seq, colony, p.len())
    }

    fn changed(p: &Plasmid, at: usize, to: u8) -> Vec<u8> {
        let mut seq = p.seq.clone();
        seq[at] = to;
        seq
    }

    /// The names a sequencing service hands back, split the way a person
    /// would split them.
    #[test]
    fn traces_are_grouped_into_colonies_by_their_names() {
        let named = |names: &[&str]| {
            let reads: Vec<Read> =
                names.iter().map(|n| Read::plain(n, b"ACGTACGTACGTACGT")).collect();
            group(&reads).into_iter().map(|c| c.name).collect::<Vec<_>>()
        };
        assert_eq!(named(&["A1_T7.ab1", "A1_M13R.ab1", "A2_T7.ab1"]), vec!["A1", "A2"]);
        assert_eq!(named(&["colony3-T7.ab1", "colony3-M13R.ab1"]), vec!["colony3"]);
        assert_eq!(named(&["clone_7_seqF.ab1", "clone_7_seqR.ab1"]), vec!["clone_7"]);
        // No colony in the name: one per file beats inventing one.
        assert_eq!(named(&["T7.ab1", "M13R.ab1"]), vec!["M13R", "T7"]);
        // A mixture keeps every name whole rather than losing the colony out
        // of half of them.
        assert_eq!(named(&["A1_T7.ab1", "A2.ab1"]), vec!["A1_T7", "A2"]);
    }

    /// The whole feature in one test: eight colonies, one right answer, and
    /// it is named.
    #[test]
    fn the_colony_that_is_right_is_the_one_named() {
        let p = pbr322();
        let mut colonies = vec![Colony { name: "A5".into(), reads: all_of(&p, "A5") }];
        // One with a protein broken, one with nothing placed, one barely read.
        colonies.push(Colony { name: "A1".into(), reads: traces(&breaking_change(&p, 100), "A1", p.len()) });
        colonies.push(Colony { name: "A2".into(), reads: traces(&p.seq, "A2", 700) });
        let odd: Vec<u8> = (0..3000u64)
            .map(|i| {
                let mut x = i.wrapping_mul(0x9E3779B97F4A7C15);
                x ^= x >> 29;
                b"ACGT"[(x % 4) as usize]
            })
            .collect();
        colonies.push(Colony { name: "A3".into(), reads: traces(&odd, "A3", 3000) });

        let picks = pick(&p, &colonies);
        assert_eq!(picks[0].colony, "A5", "{:?}", picks.iter().map(|x| (&x.colony, x.grade)).collect::<Vec<_>>());
        assert_eq!(picks[0].grade, Grade::Confirmed);
        assert!(advice(&picks).starts_with("Pick A5"), "{}", advice(&picks));
        // And the worst is last, with the reason attached to it rather than
        // to the list.
        assert_eq!(picks.last().unwrap().colony, "A3");
        assert_eq!(picks.last().unwrap().grade, Grade::NotThisConstruct);
        assert!(picks.last().unwrap().why().contains("places on this construct"));
    }

    /// The way of getting this wrong that would matter: a colony nobody
    /// sequenced has nothing wrong with it, because there is almost nothing
    /// there to be wrong. It must not win.
    #[test]
    fn a_colony_nobody_sequenced_does_not_win_on_having_nothing_found() {
        let p = pbr322();
        // Read right through, one silent change.
        let silent = silent_change(&p);
        let colonies = vec![
            Colony { name: "barely".into(), reads: traces(&p.seq, "barely", 400) },
            Colony { name: "whole".into(), reads: traces(&silent, "whole", p.len()) },
        ];
        let picks = pick(&p, &colonies);
        assert_eq!(picks[0].colony, "whole", "{:?}", picks.iter().map(|x| (&x.colony, x.grade)).collect::<Vec<_>>());
        assert!(matches!(picks[0].grade, Grade::SilentOnly { .. }));
        assert!(matches!(picks[1].grade, Grade::CleanSoFar { .. }));
    }

    /// And when the half-read colony *is* the best there is, it is told it
    /// is there by default rather than presented as a pass.
    #[test]
    fn a_half_read_colony_at_the_top_is_told_it_is_not_confirmed() {
        let p = pbr322();
        let colonies = vec![Colony { name: "A4".into(), reads: traces(&p.seq, "A4", 1400) }];
        let picks = pick(&p, &colonies);
        assert!(matches!(picks[0].grade, Grade::CleanSoFar { .. }));
        let said = advice(&picks);
        assert!(said.contains("not confirmed"), "{said}");
        assert!(said.contains("unread stretch is not agreement"), "{said}");
        assert!(!said.starts_with("Pick "), "a maybe must not read as a pick: {said}");
    }

    /// Every colony broken is an answer, and it is "none of them". The top
    /// of a ranked list of bad clones is still a bad clone.
    #[test]
    fn when_every_colony_is_broken_none_of_them_is_the_answer() {
        let p = pbr322();
        let mut colonies = Vec::new();
        for (i, from) in [100usize, 400, 700].iter().enumerate() {
            let seq = breaking_change(&p, *from);
            let name = format!("B{i}");
            colonies.push(Colony { name: name.clone(), reads: traces(&seq, &name, p.len()) });
        }
        let picks = pick(&p, &colonies);
        assert!(picks.iter().all(|x| matches!(x.grade, Grade::Broken { .. })), "{picks:?}");
        let said = advice(&picks);
        assert!(said.starts_with("None of these"), "{said}");
        assert!(said.contains("rather than the least bad one"), "{said}");
        assert!(!picks[0].grade.is_usable());
    }

    /// Two good colonies is the happy case, and saying only one of them
    /// would send somebody back to the plate if that one failed to grow.
    #[test]
    fn a_second_confirmed_colony_is_named_too() {
        let p = pbr322();
        let colonies = vec![
            Colony { name: "C1".into(), reads: all_of(&p, "C1") },
            Colony { name: "C2".into(), reads: all_of(&p, "C2") },
        ];
        let said = advice(&pick(&p, &colonies));
        assert!(said.starts_with("Pick C1"), "{said}");
        assert!(said.contains("C2 is confirmed too"), "{said}");
    }

    /// A change that leaves the protein alone and one that does not are not
    /// the same news, and the grade is what the ranking runs on.
    #[test]
    fn a_silent_change_and_a_broken_protein_are_graded_apart() {
        let p = pbr322();
        let silent = Colony { name: "s".into(), reads: traces(&silent_change(&p), "s", p.len()) };
        let broken = Colony { name: "b".into(), reads: traces(&breaking_change(&p, 100), "b", p.len()) };
        let picks = pick(&p, &[silent, broken]);
        assert!(matches!(picks[0].grade, Grade::SilentOnly { .. }), "{picks:?}");
        assert!(picks[0].grade.is_usable());
        assert!(matches!(picks[1].grade, Grade::Broken { .. }));
        assert!(!picks[1].grade.is_usable());
    }

    /// A change inside `tet` that really does change the protein. Picked by
    /// asking, not assumed: base 300 of pBR322 sits in a wobble position,
    /// and a fixture that quietly changed nothing would have made this
    /// whole module look like it worked.
    fn breaking_change(p: &Plasmid, from: usize) -> Vec<u8> {
        found(p, from, true)
    }

    /// A third-base change inside a codon of `tet` that leaves the amino
    /// acid alone. Found rather than assumed: the point of the fixture is
    /// that it really is silent.
    fn silent_change(p: &Plasmid) -> Vec<u8> {
        found(p, 200, false)
    }

    /// One change, confirmed, that either breaks a protein or does not —
    /// whichever was asked for.
    fn found(p: &Plasmid, from: usize, breaking: bool) -> Vec<u8> {
        for at in from..from + 300 {
            for &base in b"ACGT" {
                if base == p.seq[at] {
                    continue;
                }
                let seq = changed(p, at, base);
                let v = verify::verify(p, &traces(&seq, "probe", p.len()));
                if v.outcome == Outcome::Differs
                    && v.confident().count() == 1
                    && v.confident().any(|d| d.effect.breaks_protein()) == breaking
                {
                    return seq;
                }
            }
        }
        panic!("no {} change found from {from}", if breaking { "breaking" } else { "silent" });
    }
}
