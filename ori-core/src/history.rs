//! Version history: what changed in a construct, when, and who did it.
//!
//! This is the half of "team" that the library ([`crate::library`]) leaves
//! out. A library says what the team has; a history says how it got that way,
//! and lets somebody put back a construct that was edited or deleted by
//! mistake.
//!
//! Three decisions shape the whole module:
//!
//! - **A revision keeps the whole construct, not a patch.** Patches are
//!   smaller, but a chain of patches is only as good as its weakest link, and
//!   the one moment this feature has to work is the moment somebody has
//!   already lost something. A snapshot restores on its own, even if every
//!   other revision in the file is corrupt. Constructs are a few kilobytes;
//!   [`History::trim`] is what keeps the total bounded.
//! - **The history is a file, for the same reasons the library is** — one
//!   multi-record GenBank file, one record per revision, readable by SnapGene
//!   or Biopython or anything else. A team shares it on the drive they
//!   already back up, with no server and no account, so nothing leaves the
//!   building. The revision's own facts (when, who, what changed) ride in the
//!   record's DEFINITION line, so a person who opens the file in another tool
//!   sees them written out rather than finding an unexplained pile of
//!   near-identical plasmids.
//! - **"Who" is a name the user types, not an identity Ori verifies.** With
//!   no server there is nobody to verify it against. It is a label on a lab
//!   bench, and it is useful in exactly the way a label is: it tells a
//!   colleague who to go and ask. It is not evidence, and the doc comments
//!   here say so rather than letting a reader assume otherwise.
//!
//! The English in [`describe`] is the actual product. "pUC19 changed" is
//! worth nothing; "AmpR removed, 4361 → 4355 bp" is the thing somebody reads
//! and says "that was me, and it was wrong".

use crate::genbank;
use crate::library::safe_name;
use crate::plasmid::{Feature, LoadError, Plasmid};

/// What a revision records having happened.
///
/// Deliberately coarse. The fine detail is in [`Revision::note`], in English,
/// because the fine detail is the part a person reads, and an enum of fifty
/// variants would only be a worse way of writing the same sentences.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verb {
    /// First saved into the library from the editor.
    Added,
    /// Came in from a file — somebody else's library, or a folder of constructs.
    Imported,
    /// Saved again, differing from the revision before it.
    Edited,
    /// Taken out of the library. The snapshot is what it was when it went,
    /// which is what makes [`Verb::Restored`] possible afterwards.
    Removed,
    /// Put back from an earlier revision.
    Restored,
    /// Checked against its sequencing. The molecule is unchanged — this is
    /// an observation about it, not an edit to it — and it is in the history
    /// because for a team that has to show its working, *when this was
    /// checked and by whom* is part of the construct's life.
    Checked,
}

impl Verb {
    pub fn as_str(self) -> &'static str {
        match self {
            Verb::Added => "added",
            Verb::Imported => "imported",
            Verb::Edited => "edited",
            Verb::Removed => "removed",
            Verb::Restored => "restored",
            Verb::Checked => "checked",
        }
    }

    /// The reverse of [`Verb::as_str`]. An unknown word reads as
    /// [`Verb::Edited`]: a history file written by a later version of Ori
    /// should lose the word, not the revision.
    pub fn parse(s: &str) -> Verb {
        match s.trim() {
            "added" => Verb::Added,
            "imported" => Verb::Imported,
            "removed" => Verb::Removed,
            "restored" => Verb::Restored,
            "checked" => Verb::Checked,
            _ => Verb::Edited,
        }
    }

    /// Whether this verb leaves the construct absent from the library.
    pub fn is_removal(self) -> bool {
        self == Verb::Removed
    }
}

/// One moment in a construct's life.
#[derive(Debug, Clone, PartialEq)]
pub struct Revision {
    /// The construct's name at this revision. A rename makes a new name, and
    /// [`Revision::note`] is where the old one is written down, so the two
    /// stretches of history stay linked for a reader even though they sort
    /// under different names.
    pub construct: String,
    /// When, as the caller stated it — an RFC 3339 instant in UTC, e.g.
    /// `2026-11-17T14:03:11Z`.
    ///
    /// The caller supplies it rather than this module reading a clock: core
    /// has no clock under WebAssembly, and a module that can't be told the
    /// time can't be tested. An empty string means the time is unknown, which
    /// is what a history file from elsewhere may well say.
    pub at: String,
    /// Who says they did it. Typed by the user, verified by nobody — see the
    /// module docs. Empty means unstated.
    pub who: String,
    pub verb: Verb,
    /// What changed, in English, from [`describe`]. Empty for the first
    /// revision of a construct, where there is nothing to compare against.
    pub note: Vec<String>,
    /// The construct exactly as it was. This is what [`Revision::restore`]
    /// hands back.
    pub snapshot: Plasmid,
}

impl Revision {
    /// The construct as it was at this revision, ready to go back into the
    /// library or onto the screen.
    pub fn restore(&self) -> Plasmid {
        self.snapshot.clone()
    }

    /// The note as one line, for a table cell. Empty when there is no note.
    pub fn summary(&self) -> String {
        self.note.join(", ")
    }

    /// Who did it, for display, when the field may be empty.
    pub fn who_or_unknown(&self) -> &str {
        if self.who.trim().is_empty() { "somebody" } else { self.who.trim() }
    }

    /// Just the date part of [`Revision::at`], which is what a table has room
    /// for. Empty if the time is unknown or not shaped like an instant.
    pub fn day(&self) -> &str {
        self.at.split('T').next().filter(|d| d.len() == 10).unwrap_or("")
    }
}

/// How a feature is named when it is talked about. The label if it has one,
/// otherwise its kind — an unlabelled CDS is still worth calling "CDS"
/// rather than an empty pair of quotes.
fn feature_name(f: &Feature) -> &str {
    let label = f.label.trim();
    if label.is_empty() {
        let kind = f.kind.trim();
        if kind.is_empty() { "an unnamed feature" } else { kind }
    } else {
        label
    }
}

/// "AmpR added", or "3 features added (AmpR, ori, and 1 more)".
///
/// Naming them matters more than counting them — "3 features removed" sends
/// a person looking, "AmpR removed" tells them what they are looking at — so
/// names come first and the count is only there when the list would be long.
fn listing(items: &[&Feature], verb: &str) -> Option<String> {
    const SHOWN: usize = 3;
    match items.len() {
        0 => None,
        1 => Some(format!("{} {verb}", feature_name(items[0]))),
        n => {
            let named: Vec<&str> = items.iter().take(SHOWN).map(|f| feature_name(f)).collect();
            let rest = n - named.len();
            let tail = if rest > 0 { format!(", and {rest} more") } else { String::new() };
            Some(format!("{n} features {verb} ({}{tail})", named.join(", ")))
        }
    }
}

/// What changed between two versions of a construct, in English.
///
/// Public because it is useful on its own: the editor can show the same
/// sentences before a save as the history shows after one.
///
/// What it deliberately does **not** do is claim per-base detail it cannot
/// stand behind. When two sequences differ in length, the edit could have
/// been anywhere and everything after it is shifted; counting mismatched
/// positions would report nearly the whole plasmid as changed and be a lie
/// about a one-base insertion. So a length change is reported as a length
/// change, and only same-length sequences are compared base by base.
///
/// The same reasoning drives the feature reporting, and it is the thing that
/// decides whether this module is worth having. Deleting six bases from
/// pBR322 shifts forty-one downstream features, and the first version of
/// this function dutifully listed every one of them. Nobody reads forty-one
/// lines; the one real change hides in them. A feature carried along by an
/// edit elsewhere has not been changed — the coordinates moved under it —
/// so it is counted, not named. See [`shifted`].
pub fn describe(prev: &Plasmid, next: &Plasmid) -> Vec<String> {
    /// How many lines are worth reading before a count serves better.
    const MAX_LINES: usize = 8;

    let mut out = Vec::new();

    if prev.name != next.name {
        out.push(format!("renamed from {}", prev.name));
    }
    if prev.circular != next.circular {
        out.push(if next.circular { "made circular" } else { "made linear" }.to_string());
    }
    if prev.seq != next.seq {
        let (a, b) = (prev.seq.len(), next.seq.len());
        if a == b {
            let n = prev.seq.iter().zip(&next.seq).filter(|(x, y)| x != y).count();
            out.push(format!("{n} base(s) changed"));
        } else {
            let word = if b > a { "longer" } else { "shorter" };
            out.push(format!("{a} \u{2192} {b} bp ({} {word})", b.abs_diff(a)));
        }
    }
    if prev.description.trim() != next.description.trim() {
        out.push("description changed".to_string());
    }

    // How much the molecule grew or shrank, which is what says whether a
    // feature's new position is news or merely arithmetic.
    let grew = next.seq.len() as isize - prev.seq.len() as isize;
    let mut carried = 0usize;

    // Features, matched whole first so that an untouched feature never shows
    // up as both a removal and an addition.
    //
    // When the molecule changed length, "the same feature, moved by exactly
    // that much" is tried *before* "the same feature, in the same place",
    // and the order is load-bearing. pBR322 has twelve `echinomycin` sites;
    // deleting six bases shifts them all by six, and two of them are spaced
    // six apart, so one lands exactly where its neighbour used to be.
    // Matching on position first pairs those two, leaves the real partners
    // over, and reports a move of twelve that nobody made. Preferring the
    // shift explains all twelve the way a person reading the map would.
    let mut matched = vec![false; next.features.len()];
    let mut gone: Vec<&Feature> = Vec::new();
    for f in &prev.features {
        let by_shift = if grew == 0 {
            None
        } else {
            (0..next.features.len()).find(|&i| !matched[i] && rode_along(f, &next.features[i], grew))
        };
        let rode = by_shift.is_some();
        match by_shift.or_else(|| (0..next.features.len()).find(|&i| !matched[i] && &next.features[i] == f)) {
            Some(i) => {
                matched[i] = true;
                carried += usize::from(rode);
            }
            None => gone.push(f),
        }
    }
    let fresh: Vec<&Feature> = (0..next.features.len()).filter(|&i| !matched[i]).map(|i| &next.features[i]).collect();

    // What is left over on both sides under one name is the same feature
    // changed, not one gone and another arrived. Saying "AmpR moved" rather
    // than "AmpR removed, AmpR added" is the difference between a line a
    // person understands and one that frightens them.
    //
    // Which one it paired with matters when a label is not unique: pBR322
    // has six features called `echinomycin`. Taking the first free candidate
    // mismatches them, and a mismatched pair looks like a move nobody made.
    // Taking the nearest — measured against where the edit would have put it
    // — pairs them the way a person would.
    let mut claimed = vec![false; fresh.len()];
    let mut changed: Vec<(&Feature, &Feature)> = Vec::new();
    let mut removed: Vec<&Feature> = Vec::new();
    for g in gone {
        let nearest = (0..fresh.len())
            .filter(|&i| !claimed[i] && fresh[i].kind == g.kind && fresh[i].label == g.label)
            .min_by_key(|&i| (fresh[i].start as isize - g.start as isize - grew).abs());
        match nearest {
            Some(i) => {
                claimed[i] = true;
                changed.push((g, fresh[i]));
            }
            None => removed.push(g),
        }
    }
    let added: Vec<&Feature> = (0..fresh.len()).filter(|&i| !claimed[i]).map(|i| fresh[i]).collect();

    for (g, f) in changed {
        let name = feature_name(f);
        match shifted(g, f, grew) {
            Shift::CarriedAlong => carried += 1,
            Shift::Resized => {
                let (a, b) = (g.end - g.start, f.end - f.start);
                let word = if b > a { "longer" } else { "shorter" };
                out.push(format!("{name} {} bp {word}", b.abs_diff(a)));
            }
            Shift::Moved => {
                // Displayed 1-based inclusive, the way every sequence tool
                // shows a span, though they are held 0-based half-open.
                out.push(format!("{name} moved: {}..{} \u{2192} {}..{}", g.start + 1, g.end, f.start + 1, f.end));
            }
            Shift::Flipped => out.push(format!("{name} flipped strand")),
            Shift::Reannotated => out.push(format!("{name} re-annotated")),
        }
    }
    out.extend(listing(&added, "added"));
    out.extend(listing(&removed, "removed"));

    // Two features can share a label — a gene and its CDS routinely do — and
    // then say exactly the same thing. Once is enough.
    out.dedup();

    if carried > 0 {
        // Said rather than left silent: a reader who knows the plasmid has
        // forty features should not have to wonder whether Ori looked at
        // them. Saying they moved but were not touched answers that in one
        // line instead of forty.
        out.push(format!("{carried} other feature(s) shifted with the edit, unchanged"));
    }
    if out.len() > MAX_LINES {
        let rest = out.len() - MAX_LINES;
        out.truncate(MAX_LINES);
        out.push(format!("and {rest} more change(s)"));
    }
    out
}

/// Whether `after` is `before` in every respect except that it sits exactly
/// `grew` bases further along — the signature of a feature that an edit
/// somewhere else carried with it, rather than one anybody touched.
fn rode_along(before: &Feature, after: &Feature, grew: isize) -> bool {
    after.kind == before.kind
        && after.label == before.label
        && after.strand == before.strand
        && after.qualifiers == before.qualifiers
        && after.start as isize - before.start as isize == grew
        && after.end as isize - before.end as isize == grew
}

/// What happened to one feature that is present before and after under the
/// same name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shift {
    /// Its span is the old one plus the whole length change: it sits
    /// downstream of an edit and was carried along by it. Nothing was done
    /// to this feature.
    CarriedAlong,
    /// It starts where it did and ends the length change away: the edit
    /// happened inside it, so the feature itself is longer or shorter.
    Resized,
    Moved,
    Flipped,
    Reannotated,
}

/// Tell a feature that somebody moved from one that an edit moved.
///
/// `grew` is how much the whole molecule changed length by. A feature whose
/// start *and* end both moved by exactly that much is downstream of the edit
/// and is where it always was relative to the sequence around it; one whose
/// start held while its end moved by that much had the edit inside it.
/// Anything else is a real move, and is named.
///
/// This is a heuristic, and it can be fooled — an edit that happens to shift
/// a feature by the same amount somebody else moved it will be reported as
/// arithmetic. The snapshot is still exact, so nothing is lost but a
/// sentence, and the alternative is a history nobody reads at all.
fn shifted(before: &Feature, after: &Feature, grew: isize) -> Shift {
    let (ds, de) = (after.start as isize - before.start as isize, after.end as isize - before.end as isize);
    if before.strand != after.strand {
        return Shift::Flipped;
    }
    if grew != 0 && ds == grew && de == grew {
        return Shift::CarriedAlong;
    }
    if grew != 0 && ds == 0 && de == grew {
        return Shift::Resized;
    }
    if ds != 0 || de != 0 {
        return Shift::Moved;
    }
    Shift::Reannotated
}

/// Every revision of every construct, oldest first.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct History {
    revisions: Vec<Revision>,
}

/// The marker that opens a history record's DEFINITION line.
const TAG: &str = "ori-rev";

/// Make a string safe to sit in one pipe-separated field of the tag.
fn field(s: &str) -> String {
    s.replace('|', "/").replace(['\n', '\r'], " ").trim().to_string()
}

impl History {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn revisions(&self) -> &[Revision] {
        &self.revisions
    }

    pub fn len(&self) -> usize {
        self.revisions.len()
    }

    pub fn is_empty(&self) -> bool {
        self.revisions.is_empty()
    }

    /// Total bases held across every snapshot — what says whether the history
    /// still fits where it is being kept. See [`History::trim`].
    pub fn bases(&self) -> usize {
        self.revisions.iter().map(|r| r.snapshot.len()).sum()
    }

    /// The most recent revision of this construct, if there is one.
    pub fn latest(&self, construct: &str) -> Option<&Revision> {
        self.revisions.iter().rev().find(|r| r.construct == construct)
    }

    /// Every revision of one construct, newest first — the order a person
    /// reads a history in.
    pub fn of(&self, construct: &str) -> Vec<&Revision> {
        self.revisions.iter().rev().filter(|r| r.construct == construct).collect()
    }

    /// One row per construct — its name, how many revisions it has, and the
    /// newest — most recently touched first.
    pub fn constructs(&self) -> Vec<(&str, usize, &Revision)> {
        let mut out: Vec<(&str, usize, &Revision)> = Vec::new();
        for r in self.revisions.iter().rev() {
            match out.iter_mut().find(|(n, _, _)| *n == r.construct) {
                Some((_, count, _)) => *count += 1,
                None => out.push((&r.construct, 1, r)),
            }
        }
        out
    }

    /// Record a revision, unless nothing changed.
    ///
    /// Returns whether one was written. Saving a construct that is identical
    /// to its newest revision writes nothing: pressing "add" twice is not an
    /// event, and a history padded with non-events is one nobody reads.
    /// A removal is always an event, even of something unchanged, and is
    /// recorded through [`History::record_removal`].
    pub fn record(&mut self, who: &str, at: &str, verb: Verb, p: &Plasmid) -> bool {
        let note = match self.latest(&p.name) {
            // A construct coming back after a removal is an event even when
            // the bases are the same, because its absence was one.
            Some(prev) if !prev.verb.is_removal() => {
                if &prev.snapshot == p {
                    return false;
                }
                describe(&prev.snapshot, p)
            }
            Some(_) => vec!["back in the library".to_string()],
            None => Vec::new(),
        };
        self.push(who, at, verb, note, p);
        true
    }

    /// Record that this construct was checked against its sequencing.
    ///
    /// Always recorded, unlike [`History::record`], which says nothing when
    /// the molecule has not changed. That is the right rule for an edit and
    /// the wrong one here: the whole point of a check is that the molecule
    /// did *not* change, and a second check a month later is a second event
    /// even though it says the same thing. What would be lost by collapsing
    /// them is exactly what an auditor asks for — the date.
    ///
    /// The note is the caller's: only the caller knows what the verdict was,
    /// and [`crate::verify::Verdict::history_note`] writes it.
    pub fn record_check(&mut self, who: &str, at: &str, p: &Plasmid, note: Vec<String>) {
        self.push(who, at, Verb::Checked, note, p);
    }

    /// The last time this construct was checked against its sequencing.
    ///
    /// The latest *check*, not the latest revision: a construct edited after
    /// it was checked has still been checked, and when it was is the thing
    /// worth knowing. Whether the edit has made the check stale is a
    /// judgement for the reader, who can see both dates.
    pub fn last_check(&self, construct: &str) -> Option<&Revision> {
        self.revisions
            .iter()
            .rev()
            .find(|r| r.construct == construct && r.verb == Verb::Checked)
    }

    /// Record a construct leaving the library, keeping what it was.
    pub fn record_removal(&mut self, who: &str, at: &str, p: &Plasmid) {
        self.push(who, at, Verb::Removed, Vec::new(), p);
    }

    fn push(&mut self, who: &str, at: &str, verb: Verb, note: Vec<String>, p: &Plasmid) {
        self.revisions.push(Revision {
            construct: p.name.clone(),
            at: field(at),
            who: field(who),
            verb,
            note,
            snapshot: p.clone(),
        });
    }

    /// Append a revision already made elsewhere — reading a file, mostly.
    ///
    /// Unlike [`History::record`] this asks no questions and writes no note:
    /// the revision is a finished account of something that happened, and
    /// re-describing it against whatever happens to be here would rewrite
    /// somebody else's history.
    pub fn take(&mut self, r: Revision) {
        self.revisions.push(r);
    }

    /// When this exact construct was last recorded, if it ever was.
    ///
    /// This is what dates a library entry. A library holds no times of its
    /// own — it is a GenBank file, and GenBank has nowhere to put one — so
    /// the only way to ask "whose copy is newer?" is to find the revision
    /// that copy *is*. Everything `library_add`, `library_update` and
    /// `library_remove` touch gets recorded, so in practice a copy that has
    /// been through this browser can be dated and one that was imported in
    /// bulk cannot. [`crate::sync`] treats the undatable case as a tie and
    /// keeps both rather than guessing.
    pub fn when(&self, construct: &str, p: &Plasmid) -> Option<&str> {
        self.revisions
            .iter()
            .rev()
            .find(|r| r.construct == construct && !r.at.is_empty() && !r.verb.is_removal() && &r.snapshot == p)
            .map(|r| r.at.as_str())
    }

    /// When this construct was last taken out of a library, if it was.
    ///
    /// How a deletion reaches the other person. Without it a removal never
    /// propagates: their copy still has the construct, the merge sees it as
    /// something we lack, and puts it straight back — the oldest bug in
    /// file-based sync.
    pub fn removed_at(&self, construct: &str) -> Option<&str> {
        self.revisions
            .iter()
            .rev()
            .find(|r| r.construct == construct && r.verb.is_removal() && !r.at.is_empty())
            .map(|r| r.at.as_str())
    }

    /// Fill in the time on revisions recorded since `from` that have none.
    ///
    /// The browser's clock is only reachable asynchronously, and waiting for
    /// it before recording would let two quick changes land out of order.
    /// So a revision is recorded the moment it happens, with no time, and
    /// stamped a tick later. `from` is where the caller started, which is
    /// what keeps the stamp off revisions that are legitimately undated —
    /// a history file from elsewhere may say nothing about when, and
    /// stamping those with the time they were *read* would be a lie.
    pub fn stamp_from(&mut self, from: usize, at: &str) {
        for r in self.revisions.iter_mut().skip(from) {
            if r.at.is_empty() {
                r.at = field(at);
            }
        }
    }

    /// Keep at most `max` revisions, dropping the oldest first — but never
    /// the newest revision of any construct.
    ///
    /// That exception is the whole point. A history is kept so that the last
    /// known good copy of something exists; dropping it to stay under a size
    /// limit would throw away the one revision the feature was built for,
    /// and a construct removed long ago is exactly the one somebody comes
    /// looking for. Detail is expendable, the last copy is not.
    pub fn trim(&mut self, max: usize) {
        if self.revisions.len() <= max {
            return;
        }
        // Mark the newest revision of each construct, by index.
        let mut keep = vec![false; self.revisions.len()];
        let mut seen: Vec<&str> = Vec::new();
        for i in (0..self.revisions.len()).rev() {
            let name = self.revisions[i].construct.as_str();
            if !seen.contains(&name) {
                seen.push(name);
                keep[i] = true;
            }
        }
        let mut droppable = self.revisions.len() - seen.len();
        let mut to_drop = self.revisions.len().saturating_sub(max);
        let mut i = 0;
        self.revisions.retain(|_| {
            let k = keep[i];
            i += 1;
            if k || to_drop == 0 || droppable == 0 {
                return true;
            }
            droppable -= 1;
            to_drop -= 1;
            false
        });
    }

    /// The history as one multi-record GenBank file, oldest revision first.
    ///
    /// Each record's LOCUS name carries the revision number so the file reads
    /// sensibly in another tool; the authoritative construct name is the one
    /// in the tag, since LOCUS names cannot hold spaces and have a length
    /// most tools enforce.
    pub fn to_genbank(&self) -> String {
        let mut counts: Vec<(&str, usize)> = Vec::new();
        let mut out = String::new();
        for r in &self.revisions {
            let n = match counts.iter_mut().find(|(c, _)| *c == r.construct) {
                Some((_, k)) => {
                    *k += 1;
                    *k
                }
                None => {
                    counts.push((&r.construct, 1));
                    1
                }
            };
            let tagged = Plasmid {
                name: format!("{}_r{n}", safe_name(&r.construct)),
                description: format!(
                    "{TAG}|{}|{}|{}|{}|{}|{}",
                    field(&r.at),
                    field(&r.who),
                    r.verb.as_str(),
                    field(&r.construct),
                    field(&r.note.join("; ")),
                    r.snapshot.description.trim()
                ),
                ..r.snapshot.clone()
            };
            out.push_str(&genbank::to_genbank(&tagged));
        }
        out
    }

    /// Read a history back from such a file.
    ///
    /// A record without the tag is kept rather than refused — it is still
    /// somebody's construct, and losing it because it has no provenance would
    /// be the worst possible behaviour for a feature whose job is not losing
    /// things. It comes in as an import of unknown time and unknown hand.
    pub fn from_file(data: &[u8], fallback_name: &str) -> Result<History, LoadError> {
        let mut h = History::new();
        for p in Plasmid::parse_all(data, fallback_name)? {
            h.revisions.push(untag(p));
        }
        Ok(h)
    }

    /// Fold another history file into this one, dropping revisions it already
    /// holds, and return how many were new.
    ///
    /// Two people working from one drive will each have revisions the other
    /// does not, and neither copy is authoritative. Merging by union — rather
    /// than one side winning — is the only answer that loses nothing, and it
    /// is what makes passing the file around a workable substitute for a
    /// server.
    pub fn merge(&mut self, other: History) -> usize {
        let mut fresh = 0;
        for r in other.revisions {
            if !self.revisions.contains(&r) {
                self.revisions.push(r);
                fresh += 1;
            }
        }
        // Time order, with revisions of unknown time left where they fell:
        // a stable sort keeps the file's own order for anything that cannot
        // be placed by its timestamp.
        self.revisions.sort_by(|a, b| a.at.cmp(&b.at));
        fresh
    }
}

/// Whether this record is a revision rather than an ordinary construct.
///
/// What lets one file hold both: a team file is a pile of GenBank records,
/// and this is how the history in it is told from the library in it. See
/// [`crate::sync`].
pub fn is_revision_record(p: &Plasmid) -> bool {
    p.description.starts_with(TAG) && p.description[TAG.len()..].starts_with('|')
}

/// Pull a revision back out of a tagged record, or `None` if it is an
/// ordinary construct. See [`History::to_genbank`].
pub fn revision_from(p: Plasmid) -> Option<Revision> {
    is_revision_record(&p).then(|| untag(p))
}

/// Pull a revision back out of a tagged record. See [`History::to_genbank`].
fn untag(p: Plasmid) -> Revision {
    let unknown = |p: Plasmid| Revision {
        construct: p.name.clone(),
        at: String::new(),
        who: String::new(),
        verb: Verb::Imported,
        note: Vec::new(),
        snapshot: p,
    };
    let Some(rest) = p.description.strip_prefix(TAG).and_then(|s| s.strip_prefix('|')) else {
        return unknown(p);
    };
    let parts: Vec<&str> = rest.splitn(6, '|').collect();
    if parts.len() < 6 {
        return unknown(p);
    }
    let (at, who, verb, construct, note, description) = (parts[0], parts[1], parts[2], parts[3], parts[4], parts[5]);
    // The construct name in the tag wins over the LOCUS name, which carries a
    // revision suffix and cannot hold a space.
    let construct = if construct.trim().is_empty() { p.name.clone() } else { construct.trim().to_string() };
    Revision {
        construct: construct.clone(),
        at: at.trim().to_string(),
        who: who.trim().to_string(),
        verb: Verb::parse(verb),
        note: note.split("; ").map(str::trim).filter(|s| !s.is_empty()).map(str::to_string).collect(),
        snapshot: Plasmid { name: construct, description: description.trim().to_string(), ..p },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Strand;

    fn plasmid(name: &str, seq: &str) -> Plasmid {
        Plasmid {
            name: name.to_string(),
            description: String::new(),
            seq: seq.as_bytes().to_vec(),
            circular: true,
            features: vec![],
        }
    }

    fn feature(label: &str, start: usize, end: usize) -> Feature {
        Feature {
            kind: "misc_feature".to_string(),
            label: label.to_string(),
            start,
            end,
            strand: Strand::Forward,
            // `Feature::label` is derived from the qualifiers when a file is
            // read (`plasmid::feature_label`) and is not written out on its
            // own, so a feature built in code without this qualifier loses
            // its name the first time it is saved. The round-trip test below
            // is what caught that.
            qualifiers: vec![("label".to_string(), label.to_string())],
        }
    }

    #[test]
    fn a_change_is_described_the_way_a_person_would_say_it() {
        let a = plasmid("pUC19", "ACGTACGTACGT");
        let mut b = plasmid("pUC19", "ACGTACGT");
        b.circular = false;
        b.features.push(feature("AmpR", 0, 4));
        let said = describe(&a, &b);
        assert!(said.contains(&"made linear".to_string()), "{said:?}");
        assert!(said.iter().any(|s| s.contains("12") && s.contains('8') && s.contains("shorter")), "{said:?}");
        assert!(said.contains(&"AmpR added".to_string()), "{said:?}");
    }

    #[test]
    fn a_feature_that_moved_is_not_reported_as_two_separate_events() {
        let mut a = plasmid("p", "ACGTACGTACGT");
        a.features.push(feature("ori", 0, 4));
        let mut b = plasmid("p", "ACGTACGTACGT");
        b.features.push(feature("ori", 4, 8));
        let said = describe(&a, &b);
        assert_eq!(said.len(), 1, "{said:?}");
        assert_eq!(said[0], "ori moved: 1..4 \u{2192} 5..8");
    }

    #[test]
    fn a_shifted_sequence_is_not_reported_as_a_thousand_changed_bases() {
        // One base inserted at the front shifts everything after it. Counting
        // mismatched positions would call that a near-total rewrite.
        let a = plasmid("p", "ACGTACGTACGT");
        let b = plasmid("p", "TACGTACGTACGT");
        let said = describe(&a, &b);
        assert_eq!(said, vec!["12 \u{2192} 13 bp (1 longer)".to_string()]);
    }

    #[test]
    fn a_small_edit_to_a_real_plasmid_reads_in_a_few_lines_not_forty() {
        // Six bases out of pBR322 shifts forty-one downstream features. The
        // first version of this described every one of them, which is the
        // same as describing none: the one real change was invisible in the
        // noise. This test exists to keep that from coming back.
        let data = std::fs::read("../samples/pBR322.gb").expect("fixture");
        let before = Plasmid::parse(&data, "pBR322").expect("parse");
        let mut after = before.clone();
        after.delete(100, 106).expect("delete");

        let said = describe(&before, &after);
        assert!(said.len() <= 5, "{} lines is too many to read:\n{said:#?}", said.len());
        assert!(said.iter().any(|s| s.contains("4361 \u{2192} 4355")), "{said:?}");
        // The feature the deletion happened inside is the real news, and is
        // reported as a size change rather than as a move.
        assert!(said.iter().any(|s| s.contains("tet") && s.contains("6 bp shorter")), "{said:?}");
        // The rest are counted, not named, but they are not hidden either.
        assert!(said.iter().any(|s| s.contains("shifted with the edit")), "{said:?}");
    }

    #[test]
    fn a_feature_somebody_moved_is_still_named_when_the_length_changed_too() {
        // The suppression must not swallow a real move that happens to
        // coincide with an edit elsewhere.
        let mut a = plasmid("p", "ACGTACGTACGT");
        a.features.push(feature("rode along", 8, 12));
        a.features.push(feature("really moved", 0, 4));
        let mut b = plasmid("p", "ACGTACGTAC");
        b.features.push(feature("rode along", 6, 10));
        b.features.push(feature("really moved", 4, 8));
        let said = describe(&a, &b);
        assert!(said.iter().any(|s| s.starts_with("really moved moved:")), "{said:?}");
        assert!(said.iter().any(|s| s.contains("1 other feature(s) shifted")), "{said:?}");
        assert!(!said.iter().any(|s| s.starts_with("rode along moved")), "{said:?}");
    }

    #[test]
    fn saving_the_same_thing_twice_is_not_an_event() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        assert!(h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &p));
        assert!(!h.record("kim", "2026-11-17T09:01:00Z", Verb::Edited, &p));
        assert_eq!(h.len(), 1);
        assert!(h.revisions()[0].note.is_empty(), "the first revision has nothing to compare against");
    }

    #[test]
    fn a_revision_recorded_before_the_clock_answered_gets_stamped_afterwards() {
        let mut h = History::new();
        // Something read in from elsewhere, genuinely undated.
        h.record("", "", Verb::Imported, &plasmid("from_a_colleague", "ACGT"));
        let from = h.len();
        h.record("kim", "", Verb::Added, &plasmid("mine", "ACGT"));
        h.stamp_from(from, "2026-11-17T09:00:00Z");
        assert_eq!(h.latest("mine").unwrap().at, "2026-11-17T09:00:00Z");
        assert_eq!(h.latest("from_a_colleague").unwrap().at, "", "an undated revision is not given a time it never had");
    }

    #[test]
    fn what_was_removed_can_be_got_back() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &p);
        h.record_removal("sam", "2026-11-17T10:00:00Z", &p);
        let last = h.latest("pUC19").unwrap();
        assert_eq!(last.verb, Verb::Removed);
        assert_eq!(last.who_or_unknown(), "sam");
        assert_eq!(last.restore(), p, "the snapshot is what it was when it went");
    }

    #[test]
    fn coming_back_after_a_removal_is_recorded_even_though_nothing_differs() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &p);
        h.record_removal("sam", "2026-11-17T10:00:00Z", &p);
        assert!(h.record("kim", "2026-11-17T11:00:00Z", Verb::Restored, &p));
        assert_eq!(h.len(), 3);
        assert_eq!(h.latest("pUC19").unwrap().verb, Verb::Restored);
    }

    /// An edit that changes nothing is not an event, but a *check* that
    /// finds nothing changed is the most ordinary good news there is — and
    /// it has to be recorded, or a construct checked every month would have
    /// one entry for the first time anybody looked.
    #[test]
    fn a_check_is_recorded_even_though_the_molecule_did_not_change() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        h.record("kim", "2026-11-01T09:00:00Z", Verb::Added, &p);
        // An edit with nothing to say says nothing.
        assert!(!h.record("kim", "2026-11-02T09:00:00Z", Verb::Edited, &p));
        assert_eq!(h.len(), 1);
        // A check always speaks.
        h.record_check("sam", "2026-11-10T09:00:00Z", &p, vec!["confirmed".into()]);
        h.record_check("sam", "2026-12-10T09:00:00Z", &p, vec!["confirmed".into()]);
        assert_eq!(h.len(), 3, "two checks a month apart are two events");
        let last = h.latest("pUC19").unwrap();
        assert_eq!(last.verb, Verb::Checked);
        assert_eq!(last.at, "2026-12-10T09:00:00Z");
        // And the snapshot is the molecule as it stands, so Restore from a
        // check gives back exactly what was checked.
        assert_eq!(last.restore(), p);
    }

    /// The verb has to survive the file, or a history read back from a
    /// shared drive would turn every check into an edit — which would be
    /// claiming somebody changed a molecule they only looked at.
    #[test]
    fn a_check_survives_being_written_and_read_again() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        h.record("kim", "2026-11-01T09:00:00Z", Verb::Added, &p);
        h.record_check("sam", "2026-11-10T09:00:00Z", &p, vec!["confirmed: 6 reads".into()]);
        let text = h.to_genbank();
        let back = History::from_file(text.as_bytes(), "ori-history.gb").unwrap();
        assert_eq!(back.len(), 2);
        let last = back.latest("pUC19").unwrap();
        assert_eq!(last.verb, Verb::Checked);
        assert_eq!(last.who, "sam");
        assert!(last.note.iter().any(|n| n.contains("confirmed")), "{:?}", last.note);
    }

    /// A construct edited after a check has still been checked, and when
    /// matters. The reader can see both dates and judge for themselves
    /// whether the check still stands; Ori hiding it would be deciding that
    /// for them.
    #[test]
    fn the_last_check_is_found_even_after_a_later_edit() {
        let mut h = History::new();
        let p = plasmid("pUC19", "ACGTACGT");
        h.record("kim", "2026-11-01T09:00:00Z", Verb::Added, &p);
        assert!(h.last_check("pUC19").is_none(), "nothing has been checked yet");
        h.record_check("sam", "2026-11-10T09:00:00Z", &p, vec!["confirmed against its sequencing".into()]);
        let longer = plasmid("pUC19", "ACGTACGTAA");
        h.record("kim", "2026-11-20T09:00:00Z", Verb::Edited, &longer);
        let check = h.last_check("pUC19").expect("the check is still in the history");
        assert_eq!(check.at, "2026-11-10T09:00:00Z");
        assert_eq!(check.who, "sam");
        // A second check wins over the first.
        h.record_check("kim", "2026-12-01T09:00:00Z", &longer, vec!["differs from its design: 1".into()]);
        assert_eq!(h.last_check("pUC19").unwrap().at, "2026-12-01T09:00:00Z");
        // And a check on one construct says nothing about another.
        assert!(h.last_check("pBR322").is_none());
    }

    #[test]
    fn trimming_never_drops_the_last_copy_of_anything() {
        let mut h = History::new();
        for i in 0..6 {
            // Six revisions of one construct, each different.
            let p = plasmid("busy", &"A".repeat(10 + i));
            h.record("kim", &format!("2026-11-17T09:0{i}:00Z"), Verb::Edited, &p);
        }
        let gone = plasmid("quiet", "ACGT");
        h.record("sam", "2026-11-17T08:00:00Z", Verb::Added, &gone);
        h.record_removal("sam", "2026-11-17T08:30:00Z", &gone);
        h.trim(3);
        assert!(h.len() <= 3, "{}", h.len());
        // The newest of each survives, including the removal of something
        // nobody has touched since — that is the one somebody comes back for.
        assert_eq!(h.latest("busy").unwrap().snapshot.len(), 15);
        assert_eq!(h.latest("quiet").unwrap().verb, Verb::Removed);
    }

    #[test]
    fn trimming_a_history_of_nothing_but_last_copies_keeps_them_all() {
        let mut h = History::new();
        for i in 0..4 {
            h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &plasmid(&format!("p{i}"), "ACGT"));
        }
        h.trim(1);
        assert_eq!(h.len(), 4, "a limit cannot be met by throwing away the only copies");
    }

    #[test]
    fn a_history_survives_the_file_it_travels_in() {
        let mut h = History::new();
        let mut p = plasmid("pUC19", "ACGTACGTACGT");
        p.description = "a tired old workhorse".to_string();
        h.record("kim lee", "2026-11-17T09:00:00Z", Verb::Added, &p);
        p.features.push(feature("AmpR", 0, 4));
        h.record("sam", "2026-11-17T10:00:00Z", Verb::Edited, &p);
        h.record_removal("sam", "2026-11-17T11:00:00Z", &p);

        let text = h.to_genbank();
        assert_eq!(text.matches("\nLOCUS").count() + 1, 3, "one record per revision");
        assert!(text.contains("pUC19_r3"), "revisions are numbered in the file:\n{text}");

        let back = History::from_file(text.as_bytes(), "history").unwrap();
        assert_eq!(back, h, "every field survives the round trip");
        assert_eq!(back.latest("pUC19").unwrap().who, "sam");
        assert_eq!(back.of("pUC19").len(), 3);
        assert_eq!(back.revisions()[1].summary(), "AmpR added");
        assert_eq!(back.revisions()[0].snapshot.description, "a tired old workhorse");
    }

    #[test]
    fn a_record_with_no_tag_is_kept_rather_than_refused() {
        // A plain GenBank file, as though somebody pointed the history
        // importer at an ordinary construct.
        let plain = genbank::to_genbank(&plasmid("stranger", "ACGTACGT"));
        let h = History::from_file(plain.as_bytes(), "x").unwrap();
        assert_eq!(h.len(), 1);
        assert_eq!(h.revisions()[0].verb, Verb::Imported);
        assert_eq!(h.revisions()[0].construct, "stranger");
        assert_eq!(h.revisions()[0].who_or_unknown(), "somebody");
        assert_eq!(h.revisions()[0].day(), "");
    }

    #[test]
    fn merging_two_peoples_copies_loses_neither_side() {
        let p = plasmid("shared", "ACGTACGT");
        let mut mine = History::new();
        mine.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &p);
        let mut theirs = mine.clone();

        let mut q = p.clone();
        q.seq.extend_from_slice(b"AAAA");
        mine.record("kim", "2026-11-17T11:00:00Z", Verb::Edited, &q);

        let mut r = p.clone();
        r.circular = false;
        theirs.record("sam", "2026-11-17T10:00:00Z", Verb::Edited, &r);

        let fresh = mine.merge(theirs);
        assert_eq!(fresh, 1, "the revision we both have is not duplicated");
        assert_eq!(mine.len(), 3);
        let times: Vec<&str> = mine.revisions().iter().map(|r| r.at.as_str()).collect();
        assert_eq!(times, ["2026-11-17T09:00:00Z", "2026-11-17T10:00:00Z", "2026-11-17T11:00:00Z"], "time order");
    }

    #[test]
    fn the_newest_touched_construct_is_listed_first() {
        let mut h = History::new();
        h.record("kim", "2026-11-17T09:00:00Z", Verb::Added, &plasmid("first", "ACGT"));
        h.record("kim", "2026-11-17T10:00:00Z", Verb::Added, &plasmid("second", "ACGT"));
        h.record("kim", "2026-11-17T11:00:00Z", Verb::Edited, &plasmid("first", "ACGTACGT"));
        let rows: Vec<(&str, usize)> = h.constructs().into_iter().map(|(n, c, _)| (n, c)).collect();
        assert_eq!(rows, [("first", 2), ("second", 1)]);
    }
}
