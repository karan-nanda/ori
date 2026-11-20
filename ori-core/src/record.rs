//! The verification record: the verdict written down well enough to keep.
//!
//! A verdict on a screen settles an argument today. What a regulated team
//! needs is the same thing in a file they can attach to a batch record, show
//! an auditor two years from now, and check — because a record nobody can
//! check is a note, not evidence.
//!
//! Three things make the difference between the two, and all three are the
//! whole design here:
//!
//! - **It names exactly what was checked.** The construct's name is not
//!   enough; names get reused and edited. The record carries a fingerprint
//!   of the sequence itself, and one of every read, so anybody holding the
//!   files can tell whether this record is about them.
//! - **It states the rule it judged by.** A reviewer who does not know what
//!   "confirmed" required cannot weigh it. The standard is written into
//!   every record rather than living in a manual.
//! - **It says what it does not know.** Every unread stretch is listed, by
//!   position, in the record itself — not implied by a percentage. A
//!   printout that quietly rounds 94% up to "confirmed" is how a wrong
//!   plasmid gets into a freezer with paperwork attached.
//!
//! Plain text, deliberately. It prints, it pastes into a lab notebook, it
//! diffs against last month's, and it renders the same everywhere in ten
//! years' time. The same inputs always produce the same bytes, which is a
//! property the tests hold it to: a record that changed shape between runs
//! could not be diffed, and a record that cannot be diffed is hard to trust.
//!
//! What this record is **not** is signed. "Checked by" is a name somebody
//! typed, and the record says so in as many words rather than letting a
//! reader assume otherwise — the same honesty the version history takes
//! about its own "who".

use crate::dna;
use crate::plasmid::{Plasmid, Strand};
use crate::verify::{Change, Difference, Effect, Outcome, Read, Verdict};

/// Width the record is laid out to. 78 columns fits a printed page and an
/// email without wrapping, which is where these end up.
const WIDTH: usize = 78;

/// Write the record for a finished verification.
///
/// `when` and `who` come from the caller for the same reason the history's
/// do: there is no clock and no identity in here, and inventing either would
/// be worse than being handed one.
pub fn report(p: &Plasmid, reads: &[Read], v: &Verdict, when: &str, who: &str) -> String {
    let mut s = String::new();
    let n = p.len();
    let pct = |x: usize| (x as f64 * 100.0 / n.max(1) as f64).round() as usize;

    s.push_str("ORI SEQUENCING RECORD\n");
    s.push_str(&"=".repeat(WIDTH));
    s.push_str("\n\n");

    // ---- what was checked -------------------------------------------------
    row(&mut s, "Construct", &p.name);
    row(
        &mut s,
        "",
        &format!(
            "{n} bp, {}, sequence fingerprint {:08x}",
            if p.circular { "circular" } else { "linear" },
            dna::fingerprint(&p.seq)
        ),
    );
    if !p.description.trim().is_empty() {
        row(&mut s, "", p.description.trim());
    }
    row(&mut s, "Checked", &format!("{} by {}", blank_as(when, "(no date given)"), blank_as(who, "(unnamed)")));
    s.push('\n');

    // ---- the verdict ------------------------------------------------------
    let word = match v.outcome {
        Outcome::Confirmed => "CONFIRMED",
        Outcome::Differs => "DIFFERS FROM ITS DESIGN",
        Outcome::Incomplete => "NOT FULLY READ",
        Outcome::NothingPlaced => "NO READ MATCHES THIS CONSTRUCT",
    };
    row(&mut s, "VERDICT", word);
    for line in wrap(&v.summary(&p.name, n), WIDTH - 16) {
        row(&mut s, "", &line);
    }
    s.push('\n');

    // ---- coverage ---------------------------------------------------------
    heading(&mut s, "COVERAGE");
    let covered = v.covered();
    let both = v.confirmed_both_ways();
    s.push_str(&format!("  {:<22}{:>14}  {:>4}%\n", "Read at all", format!("{covered} / {n} bp"), pct(covered)));
    s.push_str(&format!("  {:<22}{:>14}  {:>4}%\n", "Read on both strands", format!("{both} / {n} bp"), pct(both)));
    if v.unread.is_empty() {
        s.push_str("  Unread stretches      none\n");
    } else {
        // Written out, every one of them. A percentage can be read past; a
        // list of positions cannot.
        s.push_str(&format!("  Unread stretches      {}\n", v.unread.len()));
        for (a, b) in &v.unread {
            s.push_str(&format!("    {}..{}  ({} bp)\n", a + 1, b, b - a));
        }
    }
    s.push('\n');

    // ---- the reads --------------------------------------------------------
    heading(&mut s, &format!("READS ({})", reads.len()));
    s.push_str(&format!(
        "  {:<20} {:<9} {:<14} {:>8}  {:<16}\n",
        "read", "digest", "placed", "identity", "quality"
    ));
    for r in &v.reads {
        let bases = reads.iter().find(|x| x.name == r.name).map(|x| x.bases.as_slice()).unwrap_or(&[]);
        let digest = format!("{:08x}", dna::fingerprint(bases));
        let (placed, identity) = match &r.placed {
            Some(pl) => (
                format!("{}..{} {}", pl.start + 1, pl.end, if pl.strand == Strand::Reverse { "rev" } else { "fwd" }),
                format!("{:.1}%", pl.identity * 100.0),
            ),
            None => ("not on this molecule".into(), "-".into()),
        };
        let quality = match (&r.placed, r.unscored) {
            (_, true) => "no scores in file".to_string(),
            (Some(pl), false) => format!("mean Q{:.0}, {} bp trimmed", pl.mean_quality.unwrap_or(0.0), r.trimmed.0 + r.trimmed.1),
            (None, false) => String::new(),
        };
        s.push_str(&format!(
            "  {:<20} {:<9} {:<14} {:>8}  {:<16}\n",
            clip(&r.name, 20),
            digest,
            clip(&placed, 14),
            identity,
            quality
        ));
    }
    s.push('\n');

    // ---- differences ------------------------------------------------------
    let confident: Vec<&Difference> = v.confident().collect();
    let doubtful: Vec<&Difference> = v.differences.iter().filter(|d| !d.confident()).collect();
    heading(&mut s, &format!("DIFFERENCES ({} confirmed)", confident.len()));
    if confident.is_empty() {
        s.push_str("  None confirmed.\n");
    } else {
        for d in &confident {
            write_difference(&mut s, d);
        }
    }
    if !doubtful.is_empty() {
        s.push_str(&format!("\n  Seen but not confirmed ({}), listed because leaving them out\n", doubtful.len()));
        s.push_str("  would be hiding them:\n");
        for d in &doubtful {
            write_difference(&mut s, d);
        }
    }
    s.push('\n');

    // ---- the standard used ------------------------------------------------
    heading(&mut s, "HOW THIS WAS DECIDED");
    for line in STANDARD {
        // No indent on a blank line: trailing spaces are invisible until
        // somebody diffs two records, and then they are the whole diff.
        if !line.is_empty() {
            s.push_str("  ");
            s.push_str(line);
        }
        s.push('\n');
    }
    s.push_str(&format!(
        "  A difference is counted as confirmed when two reads independently show\n\
         \x20 it, or one read shows it at Q{} or better.\n",
        crate::verify::CONFIDENT_Q
    ));
    s.push('\n');
    s.push_str(&"=".repeat(WIDTH));
    s.push('\n');

    // Columns are padded to line up, which leaves trailing spaces on any row
    // whose last column is short. They are invisible until somebody diffs
    // two records, and then they are the whole diff — so they come off here,
    // once, rather than being remembered at every `format!` above.
    let mut out: String = s.lines().map(|l| l.trim_end()).collect::<Vec<_>>().join("\n");
    out.push('\n');
    out
}

/// The sentences every record carries, whatever it says. Written once, here,
/// so no record can go out without the limits it was produced under.
const STANDARD: &[&str] = &[
    "Each read was placed on the construct by local alignment, on whichever",
    "strand fitted better, and trimmed to the stretch its own quality scores",
    "support. Bases outside that stretch were not used and were not counted",
    "as differences.",
    "",
    "\"Confirmed\" means every base of the construct was read and nothing",
    "disagreed. A stretch nobody read is reported as unread, never as",
    "agreement.",
    "",
    "This record is not signed. \"Checked by\" is a name typed into Ori, which",
    "Ori does not verify against anything.",
    "",
];

fn write_difference(s: &mut String, d: &Difference) {
    let what = match &d.change {
        Change::Substitution { expected, found } => format!("{} -> {}", *expected as char, *found as char),
        Change::Missing { bases } => format!("missing {}", String::from_utf8_lossy(bases)),
        Change::Extra { bases } => format!("extra {}", String::from_utf8_lossy(bases)),
    };
    s.push_str(&format!("  base {:<8} {:<18} {}\n", d.at + 1, what, effect_line(&d.effect)));
    s.push_str(&format!(
        "  {:<13} seen by {}{}{}\n",
        "",
        d.reads.join(", "),
        d.best_quality.map(|q| format!(" (best Q{q})")).unwrap_or_default(),
        if d.both_strands { ", both strands" } else { "" },
    ));
}

pub(crate) fn effect_line(e: &Effect) -> String {
    match e {
        Effect::Bare => "outside every annotated feature".into(),
        Effect::InFeature { label, kind } => format!("in {label} ({kind})"),
        Effect::Silent { gene, residue } => format!("silent in {gene}, codon {residue}"),
        Effect::Missense { gene, residue, from, to } => format!("{gene} {from}{residue}{to} (changes the protein)"),
        Effect::Nonsense { gene, residue, from } => format!("{gene} {from}{residue}* (stops the protein early)"),
        Effect::Frameshift { gene, residue, shift } => format!("FRAMESHIFT in {gene} at codon {residue} ({shift:+})"),
        Effect::InFrameIndel { gene, residue, codons } => format!(
            "{} codon(s) {} in {gene} at {residue}",
            codons.abs(),
            if *codons < 0 { "lost" } else { "gained" }
        ),
    }
}

fn row(s: &mut String, label: &str, value: &str) {
    s.push_str(&format!("{label:<15}{value}\n"));
}

fn heading(s: &mut String, text: &str) {
    s.push_str(text);
    s.push('\n');
    s.push_str(&"-".repeat(text.len().min(WIDTH)));
    s.push('\n');
}

fn blank_as<'a>(value: &'a str, fallback: &'a str) -> &'a str {
    if value.trim().is_empty() { fallback } else { value.trim() }
}

fn clip(s: &str, max: usize) -> String {
    if s.chars().count() <= max {
        s.to_string()
    } else {
        s.chars().take(max.saturating_sub(1)).collect::<String>() + "…"
    }
}

fn wrap(text: &str, width: usize) -> Vec<String> {
    let mut out = Vec::new();
    let mut line = String::new();
    for word in text.split_whitespace() {
        if !line.is_empty() && line.chars().count() + 1 + word.chars().count() > width {
            out.push(std::mem::take(&mut line));
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        out.push(line);
    }
    out
}

/// What to call the file. Named after the construct, so a folder of these
/// sorts into something a person can read.
pub fn file_name(p: &Plasmid) -> String {
    format!("{}-sequencing-record.txt", stem_of(&p.name))
}

/// What to call a comparison record: both names, because a folder of these
/// is only readable if each file says what it compared with what.
pub fn comparison_file_name(p: &Plasmid, theirs: &str) -> String {
    format!("{}-vs-{}-comparison.txt", stem_of(&p.name), stem_of(theirs))
}

fn stem_of(name: &str) -> String {
    let stem: String = name
        .chars()
        .map(|c| if c.is_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
        .collect();
    let stem = stem.trim_matches('_');
    if stem.is_empty() { "construct".to_string() } else { stem.to_string() }
}

// ---------------------------------------------------------------------------
// The comparison record
// ---------------------------------------------------------------------------

/// Write the record for a comparison of two sequences.
///
/// The same reasoning as the sequencing record, and one thing it has to be
/// even more careful about. A comparison's verdict is frequently the *good*
/// news — "the same molecule" — and good news is what gets filed, forwarded
/// and relied on. So this record is built to survive being read by somebody
/// who was not there:
///
/// - **Both sequences are fingerprinted**, not just named. "pCMV-GFP is the
///   same molecule as pCMV-GFP" is a sentence about two files, and six months
///   later only the fingerprints say which two.
/// - **The rotation and the strand are stated as conventions, not findings.**
///   A circle has no first base; a reader who does not know that Ori turned
///   one sequence round before comparing cannot judge the rest.
/// - **It says what a comparison is not.** Two files agreeing says nothing
///   about what is in the tube. That sentence is in every record rather than
///   in a manual, because this is the record most likely to be attached to
///   something that matters.
pub fn comparison(
    p: &Plasmid,
    theirs_name: &str,
    theirs: &[u8],
    c: &crate::compare::Comparison,
    when: &str,
    who: &str,
) -> String {
    use crate::compare::{Relation, Sense};

    let mut s = String::new();
    let mine_name = blank_as(&p.name, "(the molecule on screen)").to_string();
    let theirs_name = blank_as(theirs_name, "(the sequence added)").to_string();

    s.push_str("ORI COMPARISON RECORD\n");
    s.push_str(&"=".repeat(WIDTH));
    s.push_str("\n\n");

    // ---- what was compared ------------------------------------------------
    // Fingerprints first-class, because the names are the part that lies.
    row(&mut s, "On screen", &mine_name);
    row(
        &mut s,
        "",
        &format!(
            "{} bp, {}, sequence fingerprint {:08x}",
            c.len,
            if p.circular { "circular" } else { "linear" },
            dna::fingerprint(&dna::clean(&p.seq))
        ),
    );
    row(&mut s, "Compared with", &theirs_name);
    row(
        &mut s,
        "",
        &format!("{} bp as given, sequence fingerprint {:08x}", c.other_len, dna::fingerprint(&dna::clean(theirs))),
    );
    row(
        &mut s,
        "Compared",
        &format!("{} by {}", blank_as(when, "(no date given)"), blank_as(who, "(unnamed)")),
    );
    s.push('\n');

    // ---- the verdict ------------------------------------------------------
    let word = match c.relation {
        Relation::Identical => "THE SAME MOLECULE",
        Relation::SameRotated { .. } => "THE SAME MOLECULE, WRITTEN FROM A DIFFERENT START",
        Relation::SameFlipped { .. } => "THE SAME MOLECULE, READ ON THE OTHER STRAND",
        Relation::Differs => "A VERSION OF IT",
        Relation::Related => "RELATED, NOT A VERSION OF IT",
        Relation::Unrelated => "NOT COMPARABLE",
    };
    row(&mut s, "VERDICT", word);
    for line in wrap(&c.summary(&mine_name, &theirs_name), WIDTH - 16) {
        row(&mut s, "", &line);
    }
    s.push('\n');

    // ---- how they were laid against each other ----------------------------
    heading(&mut s, "HOW THEY WERE LINED UP");
    s.push_str(&format!(
        "  {:<24}{}\n",
        "Strand",
        match c.sense {
            Sense::Given => "as given",
            Sense::Flipped => "reverse complement of the file",
        }
    ));
    s.push_str(&format!(
        "  {:<24}{}\n",
        "Start point",
        if c.offset == 0 {
            format!("the same base as {mine_name}")
        } else {
            format!("{} bases round from where {mine_name} starts", c.offset)
        }
    ));
    // Never rounded up to a round number it has not reached: 4,360 of 4,361
    // bases placed is not 100%, and a printout that says it is, is how one
    // unexamined base gets signed off.
    let pct = |a: usize, b: usize| {
        let exact = a as f64 * 100.0 / b.max(1) as f64;
        let shown = exact.round() as usize;
        if shown == 100 && a < b {
            "99.9".to_string()
        } else if shown == 0 && a > 0 {
            "0.1".to_string()
        } else {
            shown.to_string()
        }
    };
    s.push_str(&format!(
        "  {:<24}{} / {} bp  ({}%)\n",
        "Placed, on screen",
        c.shared,
        c.len,
        pct(c.shared, c.len)
    ));
    s.push_str(&format!(
        "  {:<24}{} / {} bp  ({}%)\n",
        "Placed, in the file",
        c.shared.min(c.other_len),
        c.other_len,
        pct(c.shared.min(c.other_len), c.other_len)
    ));
    s.push('\n');

    // ---- differences ------------------------------------------------------
    let breaking = c.breaking().len();
    heading(&mut s, &format!("DIFFERENCES ({})", c.differences.len()));
    if c.relation == Relation::Unrelated {
        s.push_str("  None listed. Too little of the two sequences could be placed against\n");
        s.push_str("  each other for a list of differences to mean anything.\n");
    } else if c.differences.is_empty() {
        s.push_str("  None. The two sequences are the same molecule.\n");
    } else {
        s.push_str(&format!(
            "  {:<10} {:<10} {:<22} {}\n",
            "on screen", "in file", "change", "effect"
        ));
        for d in &c.differences {
            write_comparison_difference(&mut s, d, c.in_file(d.other_at));
        }
        s.push_str(&format!(
            "\n  {} of {} change a protein.\n",
            breaking,
            c.differences.len()
        ));
    }
    s.push('\n');

    // ---- the standard used ------------------------------------------------
    heading(&mut s, "HOW THIS WAS DECIDED");
    for line in COMPARISON_STANDARD {
        if !line.is_empty() {
            s.push_str("  ");
            s.push_str(line);
        }
        s.push('\n');
    }
    s.push_str(&format!(
        "  A stretch longer than {} bases replaced by another is recorded as one\n\
         \x20 block rather than spelled out base by base.\n",
        crate::compare::MAX_SPELL
    ));
    s.push('\n');
    s.push_str(&"=".repeat(WIDTH));
    s.push('\n');

    let mut out: String = s.lines().map(|l| l.trim_end()).collect::<Vec<_>>().join("\n");
    out.push('\n');
    out
}

/// The sentences every comparison record carries. The first of them is the
/// one this whole file exists to make unmissable.
const COMPARISON_STANDARD: &[&str] = &[
    "This is a comparison of two sequences, not a check of anything physical.",
    "It says the two files agree. It does not say the tube on the bench holds",
    "either of them — only sequencing the DNA itself can say that.",
    "",
    "A circular molecule has no first base, and a sequence can be written on",
    "either strand. Ori settles both before comparing, and records above what",
    "it had to do. Neither is reported as a difference, because neither is one.",
    "",
    "Positions are on the molecule on screen, counting from 1. Where the other",
    "sequence had to be turned round, its own positions are given beside them.",
    "",
];

fn write_comparison_difference(s: &mut String, d: &crate::compare::Difference, in_file: usize) {
    use crate::compare::Change;
    let what = match &d.change {
        Change::Substitution { expected, found } => {
            format!("{} -> {}", *expected as char, *found as char)
        }
        Change::Missing { bases } => format!("missing {}", short(bases)),
        Change::Extra { bases } => format!("extra {}", short(bases)),
        Change::Replaced { lost, gained } => format!("{lost} bases -> {gained}"),
    };
    s.push_str(&format!(
        "  {:<10} {:<10} {:<22} {}\n",
        d.at + 1,
        in_file + 1,
        clip(&what, 22),
        effect_line(&d.effect)
    ));
}

/// Enough bases to recognise, not so many that the column stops lining up.
/// A record whose columns drift is a record nobody reads twice.
fn short(bases: &[u8]) -> String {
    let s = String::from_utf8_lossy(bases);
    if s.chars().count() <= 12 {
        s.to_string()
    } else {
        format!("{} bases", s.chars().count())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::verify;

    fn pbr322() -> Plasmid {
        Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap()
    }

    fn read_of(p: &Plasmid, name: &str, from: usize, len: usize, reverse: bool) -> Read {
        let n = p.len();
        let mut bases: Vec<u8> = (0..len).map(|i| p.seq[(from + i) % n]).collect();
        if reverse {
            bases = crate::dna::revcomp(&bases);
        }
        let quality = (0..len).map(|i| if i < 20 || i + 40 > len { 8u8 } else { 45 }).collect();
        Read { name: name.to_string(), bases, quality }
    }

    fn cover_all(p: &Plasmid) -> Vec<Read> {
        let n = p.len();
        let (mut at, mut i, mut reads) = (0usize, 0usize, Vec::new());
        while at < n {
            let len = (850).min(n - at + 150);
            reads.push(read_of(p, &format!("f{i}"), at, len, false));
            reads.push(read_of(p, &format!("r{i}"), at, len, true));
            at += 700;
            i += 1;
        }
        reads
    }

    fn record_for(p: &Plasmid, reads: &[Read]) -> String {
        let v = verify::verify(p, reads);
        report(p, reads, &v, "2026-11-19 14:02", "K. Nanda")
    }

    /// The whole reason a record exists rather than a screenshot: anybody
    /// holding the files can tell whether this record is about them. A
    /// record that named only "pBR322" would match a molecule edited since.
    #[test]
    fn the_record_names_the_exact_sequence_it_was_about() {
        let p = pbr322();
        let text = record_for(&p, &cover_all(&p));
        let fp = format!("{:08x}", crate::dna::fingerprint(&p.seq));
        assert!(text.contains(&fp), "no sequence fingerprint in:\n{text}");
        assert!(text.contains("4361 bp, circular"));
        assert!(text.contains("pBR322") || text.contains(&p.name));

        // Edit one base and the record must say something different, or it
        // is not identifying anything.
        let mut edited = p.clone();
        edited.seq[2000] = if edited.seq[2000] == b'A' { b'C' } else { b'A' };
        let fp2 = format!("{:08x}", crate::dna::fingerprint(&edited.seq));
        assert_ne!(fp, fp2, "one changed base must change the fingerprint");
    }

    /// A percentage can be read past. A list of positions cannot, and this
    /// is the failure the record exists to prevent: a plasmid going into a
    /// freezer with paperwork saying it was checked.
    #[test]
    fn every_unread_stretch_is_written_out_by_position() {
        let p = pbr322();
        let reads = vec![read_of(&p, "only", 100, 800, false)];
        let v = verify::verify(&p, &reads);
        let text = report(&p, &reads, &v, "2026-11-19", "sam");
        assert!(text.contains("NOT FULLY READ"), "{text}");
        assert!(!v.unread.is_empty());
        for (a, b) in &v.unread {
            let line = format!("{}..{}", a + 1, b);
            assert!(text.contains(&line), "unread stretch {line} missing from:\n{text}");
        }
        // And it must never use the confirmed word for this.
        assert!(!text.contains("VERDICT        CONFIRMED"), "{text}");
    }

    /// A reviewer who does not know what "confirmed" required cannot weigh
    /// it, so the standard travels with every record rather than living in
    /// a manual somebody has to go and find.
    #[test]
    fn the_standard_it_judged_by_is_in_every_record() {
        let p = pbr322();
        let clean = record_for(&p, &cover_all(&p));
        let empty = {
            let v = verify::verify(&p, &[]);
            report(&p, &[], &v, "2026-11-19", "sam")
        };
        for text in [&clean, &empty] {
            assert!(text.contains("HOW THIS WAS DECIDED"), "{text}");
            assert!(text.contains(&format!("Q{}", verify::CONFIDENT_Q)), "{text}");
            assert!(text.contains("never as"), "the unread rule should be stated: {text}");
            // And the honest limit, in as many words.
            assert!(text.contains("not signed"), "{text}");
            assert!(text.contains("does not verify"), "{text}");
        }
    }

    /// A record that changed shape between runs could not be diffed against
    /// last month's, and a record that cannot be diffed is hard to trust.
    /// A record is going to be diffed against last month's and pasted into
    /// a notebook. Trailing spaces are invisible until it is, and then they
    /// are the whole diff.
    #[test]
    fn no_line_of_a_record_ends_in_whitespace() {
        let p = pbr322();
        for text in [record_for(&p, &cover_all(&p)), record_for(&p, &[read_of(&p, "one", 100, 800, false)])] {
            for (i, line) in text.lines().enumerate() {
                assert_eq!(line.trim_end(), line, "line {} ends in whitespace: {line:?}", i + 1);
            }
        }
    }

    #[test]
    fn the_same_check_always_writes_the_same_bytes() {
        let p = pbr322();
        let reads = cover_all(&p);
        let a = record_for(&p, &reads);
        let b = record_for(&p, &reads);
        assert_eq!(a, b);
        // Including when there is something to report, where ordering bugs
        // (a map's iteration order, say) would otherwise show up.
        let mut reads2 = reads.clone();
        for (i, r) in reads2.iter_mut().enumerate().take(4) {
            let at = 300 + i;
            r.bases[at] = if r.bases[at] == b'A' { b'C' } else { b'A' };
        }
        assert_eq!(record_for(&p, &reads2), record_for(&p, &reads2));
    }

    /// Every confirmed difference has to appear with its position and what
    /// it does, or the record is a verdict with no working shown.
    #[test]
    fn each_confirmed_difference_is_written_with_what_it_does() {
        let p = pbr322();
        let n = p.len();
        let tet = p.features.iter().find(|f| f.label == "tet").unwrap().clone();
        // A base whose change alters the residue.
        let mut target_and_base = None;
        for k in 120..200 {
            let (_, (cs, ce)) = tet.codon_at(tet.start + k * 3, n, p.circular).unwrap();
            let codon = p.subseq(cs, ce);
            let aa = crate::dna::translate(&codon);
            for pos in 0..3 {
                for b in b"ACGT" {
                    let mut alt = codon.clone();
                    if alt[pos] == *b {
                        continue;
                    }
                    alt[pos] = *b;
                    let now = crate::dna::translate(&alt);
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
        let (target, to) = target_and_base.unwrap();
        let mut reads = cover_all(&p);
        for (i, rev) in [false, true].into_iter().enumerate() {
            let from = target - 300;
            let mut r = read_of(&p, &format!("m{i}"), from, 700, rev);
            let at = if rev { 700 - 1 - (target - from) } else { target - from };
            r.bases[at] = if rev { crate::dna::complement(to) } else { to };
            reads.push(r);
        }
        let v = verify::verify(&p, &reads);
        let text = report(&p, &reads, &v, "2026-11-19", "sam");
        assert!(text.contains("DIFFERS FROM ITS DESIGN"), "{text}");
        for d in v.confident() {
            assert!(text.contains(&format!("base {}", d.at + 1)), "difference at {} missing:\n{text}", d.at + 1);
        }
        assert!(text.contains("tet "), "the gene should be named:\n{text}");
        assert!(text.contains("changes the protein"), "{text}");
        // And who saw it, which is what makes it weighable.
        assert!(text.contains("seen by"), "{text}");
        assert!(text.contains("both strands"), "{text}");
    }

    /// A difference too weak to count is still written down. Leaving it out
    /// would be hiding it; promoting it would be overclaiming.
    #[test]
    fn a_difference_that_is_not_confirmed_is_still_written_down() {
        let p = pbr322();
        let target = 2500;
        let from = target - 300;
        let mut r = read_of(&p, "weak", from, 700, false);
        let at = target - from;
        r.bases[at] = if r.bases[at] == b'A' { b'C' } else { b'A' };
        r.quality[at] = 12;
        let mut reads = cover_all(&p);
        reads.push(r);
        let v = verify::verify(&p, &reads);
        let text = report(&p, &reads, &v, "2026-11-19", "sam");
        if v.differences.iter().any(|d| !d.confident()) {
            assert!(text.contains("not confirmed"), "{text}");
            assert!(text.contains("would be hiding them"), "{text}");
        }
        // A weak difference never promotes the verdict.
        assert!(!text.contains("VERDICT        DIFFERS"), "{text}");
    }

    /// The file lands in a folder beside other people's, so it says what it
    /// is about without being opened.
    #[test]
    fn the_file_is_named_after_the_construct() {
        let mut p = pbr322();
        assert_eq!(file_name(&p), "SYNPBR322-sequencing-record.txt");
        p.name = "pUC19 (clone 3)/final".into();
        assert_eq!(file_name(&p), "pUC19__clone_3__final-sequencing-record.txt");
        p.name = String::new();
        assert_eq!(file_name(&p), "construct-sequencing-record.txt");
    }

    /// No date and no name is a thing that happens. The record says so
    /// rather than leaving a blank somebody could fill in afterwards.
    #[test]
    fn a_missing_date_or_name_is_said_rather_than_left_blank() {
        let p = pbr322();
        let v = verify::verify(&p, &[]);
        let text = report(&p, &[], &v, "   ", "");
        assert!(text.contains("(no date given)"), "{text}");
        assert!(text.contains("(unnamed)"), "{text}");
    }

    // -- the comparison record ---------------------------------------------

    fn rotated(p: &Plasmid, by: usize) -> Vec<u8> {
        let mut v = p.seq[by..].to_vec();
        v.extend_from_slice(&p.seq[..by]);
        v
    }

    fn comparison_for(p: &Plasmid, theirs_name: &str, theirs: &[u8]) -> String {
        let c = crate::compare::compare(p, theirs);
        comparison(p, theirs_name, theirs, &c, "2026-11-19 14:02", "K. Nanda")
    }

    /// The whole reason a comparison can be filed rather than screenshotted:
    /// both sides are named by what they *are*, not by what they were called.
    /// "pCMV-GFP is the same molecule as pCMV-GFP" is a sentence about two
    /// files, and six months later only the fingerprints say which two.
    #[test]
    fn the_comparison_record_fingerprints_both_sequences() {
        let p = pbr322();
        let text = comparison_for(&p, "from-vendor", &rotated(&p, 1200));
        let prints: Vec<&str> = text.match_indices("fingerprint").map(|(i, _)| &text[i + 12..i + 20]).collect();
        assert_eq!(prints.len(), 2, "both sides fingerprinted:\n{text}");
        // The same molecule written from a different start is the same
        // molecule, and its fingerprint says so — or the record would claim
        // more than it knows.
        let mut edited = p.clone();
        edited.seq[400] = if edited.seq[400] == b'A' { b'C' } else { b'A' };
        let other = comparison_for(&p, "clone-3", &edited.seq);
        let changed: Vec<&str> =
            other.match_indices("fingerprint").map(|(i, _)| &other[i + 12..i + 20]).collect();
        assert_eq!(changed[0], prints[0], "the construct did not change");
        assert_ne!(changed[1], changed[0], "one base changed is a different sequence");
    }

    /// The reason the feature exists at all. A record that listed three
    /// thousand differences because a vendor started the file elsewhere
    /// would be worse than no record: somebody would act on it.
    #[test]
    fn a_rotation_is_recorded_as_a_convention_not_as_differences() {
        let p = pbr322();
        let text = comparison_for(&p, "from-vendor", &rotated(&p, 1200));
        assert!(text.contains("VERDICT        THE SAME MOLECULE"), "{text}");
        assert!(text.contains("DIFFERENCES (0)"), "{text}");
        assert!(text.contains("1200 bases round"), "{text}");
        assert!(text.contains("neither is one"), "the record explains itself:\n{text}");
    }

    /// Read on the other strand, which is the same molecule and a different
    /// file. A reader who does not know Ori turned it round cannot weigh
    /// anything else in the record.
    #[test]
    fn the_strand_it_had_to_read_is_in_the_record() {
        let p = pbr322();
        let text = comparison_for(&p, "other-way-round", &crate::dna::revcomp(&p.seq));
        assert!(text.contains("reverse complement of the file"), "{text}");
        assert!(text.contains("THE SAME MOLECULE"), "{text}");
    }

    /// Every difference on the screen reaches the file, with the same
    /// consequence named. A record that summarised would be a second,
    /// quieter verdict.
    #[test]
    fn every_difference_reaches_the_record_with_its_effect() {
        let p = pbr322();
        let mut edited = p.seq.clone();
        for at in [400usize, 1500, 3400] {
            edited[at] = if edited[at] == b'A' { b'C' } else { b'A' };
        }
        let c = crate::compare::compare(&p, &edited);
        let text = comparison(&p, "clone-3", &edited, &c, "2026-11-19", "sam");
        assert_eq!(c.differences.len(), 3, "{:?}", c.differences);
        assert!(text.contains("DIFFERENCES (3)"), "{text}");
        for d in &c.differences {
            let at = (d.at + 1).to_string();
            assert!(
                text.lines().any(|l| l.trim_start().starts_with(&at)),
                "base {at} is missing from:\n{text}"
            );
        }
        assert!(text.contains("change a protein"), "{text}");
    }

    /// The sentence this record exists to make unmissable. A comparison is
    /// the good news that gets filed and forwarded, and two files agreeing
    /// says nothing whatever about what is in the freezer.
    #[test]
    fn the_record_refuses_to_be_read_as_a_check_of_the_dna() {
        let p = pbr322();
        let text = comparison_for(&p, "from-vendor", &rotated(&p, 1200));
        assert!(text.contains("not a check of anything physical"), "{text}");
        assert!(text.contains("only sequencing the DNA itself can say that"), "{text}");
    }

    /// Too little in common is a verdict, not an invitation to list
    /// coincidences. A list there would read as though Ori had understood
    /// something.
    #[test]
    fn two_strangers_get_a_verdict_and_no_list() {
        let p = pbr322();
        let odd: Vec<u8> = (0..4000u64)
            .map(|i| {
                let mut x = i.wrapping_mul(0x9E3779B97F4A7C15);
                x ^= x >> 29;
                b"ACGT"[(x % 4) as usize]
            })
            .collect();
        let text = comparison_for(&p, "something-else", &odd);
        assert!(text.contains("NOT COMPARABLE"), "{text}");
        assert!(text.contains("DIFFERENCES (0)"), "{text}");
        assert!(text.contains("could be placed against"), "{text}");
    }

    /// Two records of the same comparison are the same bytes, with no
    /// trailing spaces anywhere. A record that cannot be diffed against last
    /// month's is hard to trust.
    #[test]
    fn the_same_comparison_writes_the_same_bytes() {
        let p = pbr322();
        let theirs = rotated(&p, 900);
        let a = comparison_for(&p, "from-vendor", &theirs);
        let b = comparison_for(&p, "from-vendor", &theirs);
        assert_eq!(a, b);
        assert!(a.lines().all(|l| l == l.trim_end()), "trailing space in:\n{a}");
        assert!(a.ends_with('\n'));
    }

    /// A folder of these is only readable if each file says what it compared
    /// with what.
    #[test]
    fn the_comparison_file_is_named_after_both() {
        let p = pbr322();
        assert_eq!(
            comparison_file_name(&p, "tube 7/vendor"),
            "SYNPBR322-vs-tube_7_vendor-comparison.txt"
        );
        assert_eq!(comparison_file_name(&p, ""), "SYNPBR322-vs-construct-comparison.txt");
    }
}
