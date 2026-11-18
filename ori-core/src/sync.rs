//! Two people, one library, no server.
//!
//! A team file is a library and its history in one GenBank file, put
//! wherever the team already keeps things — a network drive, a Dropbox
//! folder, a git repository. Everybody reads it, merges it with their own,
//! and writes it back. Nobody runs anything, nobody signs in, and no
//! sequence leaves the building. That is the whole mechanism.
//!
//! What makes it work rather than merely exist is **convergence**: merging
//! their copy into mine and mine into theirs has to reach the same answer,
//! or the two of us spend the afternoon overwriting each other. Everything
//! below is in service of that, and [`merge`] is a pure function of the two
//! sides, which is what lets the tests state the property directly.
//!
//! The three rules:
//!
//! 1. **Histories union.** A revision is a thing that happened, and neither
//!    side of a shared drive is authoritative about what happened. Union is
//!    the only answer that loses nothing, and it is order-independent.
//! 2. **The newer copy of a construct wins, and the history is what says
//!    which is newer.** A library entry carries no time — GenBank has
//!    nowhere to put one — so a copy is dated by finding the revision it
//!    *is* ([`History::when`]). This is last-writer-wins, but on a merged,
//!    auditable log, and the loser is still in the history and restorable.
//!    That is the difference between a sync you can trust and one you
//!    cannot: nothing is destroyed, only de-selected.
//! 3. **When the two disagree and neither can be dated, keep both.**
//!    Guessing would lose somebody's work, and an extra construct called
//!    `pUC19_2` is a nuisance where a silently discarded one is a disaster.
//!
//! Deletions are the part that file sync usually gets wrong. Their copy
//! still holds the construct I deleted, so a naive union puts it straight
//! back and it can never be got rid of. A removal is a dated event in the
//! merged history, so it is compared like any other: the construct goes if
//! the removal is newer than the copy, and stays if somebody has edited it
//! since. See [`History::removed_at`].
//!
//! What [`merge`] deliberately does **not** do is record anything. It is
//! tempting to log "imported from the team file", but each side would write
//! its own such revision, the two would union into near-duplicates, and the
//! history would grow a page every time anybody synced. Only things people
//! do are events.

use crate::genbank;
use crate::history::{self, History};
use crate::library::Library;
use crate::plasmid::{LoadError, Plasmid};

/// A library and its history, as one file.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TeamFile {
    pub library: Library,
    pub history: History,
}

impl TeamFile {
    pub fn new(library: Library, history: History) -> Self {
        TeamFile { library, history }
    }

    /// One GenBank file: every revision, then the library as it stands.
    ///
    /// The two are told apart on the way back in by the `ori-rev|` tag on a
    /// revision's DEFINITION line, so no index, manifest or second file is
    /// needed and a reader that knows nothing about Ori still sees a pile of
    /// perfectly ordinary plasmid records.
    pub fn to_genbank(&self) -> String {
        let mut out = self.history.to_genbank();
        out.push_str(&self.library.to_genbank());
        out
    }

    /// Read one back. Records without the tag are the library; records with
    /// it are the history.
    ///
    /// This also reads the two older shapes without being told which it has:
    /// a plain library export has no tagged records and comes back as a
    /// library with no history, and a history export is all tagged and comes
    /// back as a history with no library.
    pub fn from_file(data: &[u8], fallback_name: &str) -> Result<TeamFile, LoadError> {
        let mut file = TeamFile::default();
        for p in Plasmid::parse_all(data, fallback_name)? {
            if history::is_revision_record(&p) {
                if let Some(r) = history::revision_from(p) {
                    file.history.take(r);
                }
            } else {
                // `add` rather than a bare push: a team file should not hold
                // two constructs of one name, but if one somehow does, the
                // second goes in under a free name rather than being lost.
                file.library.add(p);
            }
        }
        Ok(file)
    }
}

/// What a sync did, in the words the user is shown.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SyncReport {
    /// Constructs that were only on their side.
    pub added: Vec<String>,
    /// Ours was older than theirs, so theirs is now the one in the library.
    /// The one it replaced is still in the history.
    pub updated: Vec<String>,
    /// Gone, because somebody removed them more recently than anybody
    /// changed them. Still in the history, still restorable.
    pub removed: Vec<String>,
    /// The two copies disagreed and nothing could say which came later, so
    /// both are here — the second under a free name.
    pub kept_both: Vec<(String, String)>,
    /// Constructs both sides already agreed about.
    pub unchanged: usize,
    /// Revisions they had that we did not.
    pub new_revisions: usize,
}

impl SyncReport {
    /// Whether anything at all changed on our side.
    pub fn is_quiet(&self) -> bool {
        self.added.is_empty()
            && self.updated.is_empty()
            && self.removed.is_empty()
            && self.kept_both.is_empty()
            && self.new_revisions == 0
    }

    /// One line for the notice bar.
    pub fn summary(&self) -> String {
        if self.is_quiet() {
            return "Already in step — nothing either of you has is new to the other".to_string();
        }
        let mut parts = Vec::new();
        if !self.added.is_empty() {
            parts.push(format!("{} new", self.added.len()));
        }
        if !self.updated.is_empty() {
            parts.push(format!("{} updated", self.updated.len()));
        }
        if !self.removed.is_empty() {
            parts.push(format!("{} removed", self.removed.len()));
        }
        if !self.kept_both.is_empty() {
            parts.push(format!("{} kept both ways", self.kept_both.len()));
        }
        if self.new_revisions > 0 {
            parts.push(format!("{} new revision(s)", self.new_revisions));
        }
        parts.join(", ")
    }
}

/// What should happen to one construct name.
#[derive(Debug, Clone, PartialEq)]
enum Pick {
    Mine,
    Theirs,
    Gone,
    Both,
}

/// Merge their team file into our library and history.
///
/// Converges: `merge(a, b)` and `merge(b, a)` leave the two sides holding
/// the same library and the same history, which is the property the tests
/// assert directly and the only reason this is safe to run unattended.
pub fn merge(library: &mut Library, our_history: &mut History, theirs: TeamFile) -> SyncReport {
    let mut report = SyncReport { new_revisions: our_history.merge(theirs.history), ..Default::default() };

    // Every name either side knows about, ours first so that the common
    // case walks the library in its own order.
    let mut names: Vec<String> = library.entries().iter().map(|p| p.name.clone()).collect();
    for p in theirs.library.entries() {
        if !names.contains(&p.name) {
            names.push(p.name.clone());
        }
    }

    for name in names {
        let mine = library.get(&name).cloned();
        let yours = theirs.library.get(&name).cloned();
        match decide(our_history, &name, mine.as_ref(), yours.as_ref()) {
            Pick::Mine => report.unchanged += 1,
            Pick::Theirs => {
                let fresh = yours.expect("Theirs means they have one");
                if mine.is_some() {
                    report.updated.push(name.clone());
                } else {
                    report.added.push(name.clone());
                }
                library.replace(&name, fresh);
            }
            Pick::Gone => {
                // Only a report of what *this* side lost. The other common
                // way here is that we had already removed it and the merge
                // simply declined to put theirs back, which is not news and
                // should not be announced as though something went.
                if library.remove(&name).is_some() {
                    report.removed.push(name.clone());
                }
            }
            Pick::Both => {
                // Both sides keep both copies, and both have to put them
                // under the same two names, or the next sync sees a
                // difference that is purely an artefact of who merged first.
                //
                // The keeper is the lesser record, an order both compute the
                // same way. The other is named after its *contents*
                // (`conflict_name`) and not by counting, which is the part
                // that took a generated test to get right: a counter asks
                // the library what is already in it, so each sync made a
                // fresh copy of the last copy and the two machines chased
                // each other through `pUC19_2_2_2`, `pUC19_2_2_3` for ever.
                // A content-derived name is the same on both machines and
                // the same again next time, so the second sync finds the
                // two sides already agreeing and says nothing.
                let (m, y) = (mine.expect("Both means two"), yours.expect("Both means two"));
                let (keep, spare) = if genbank::to_genbank(&m) <= genbank::to_genbank(&y) { (m, y) } else { (y, m) };
                let spare_name = conflict_name(&name, &spare);
                library.replace(&name, keep);
                library.replace(&spare_name, Plasmid { name: spare_name.clone(), ..spare });
                report.kept_both.push((name.clone(), spare_name));
            }
        }
    }

    // Both sides now hold the same constructs, but each kept its own first
    // and appended the other's, so the two files would differ by order
    // alone. That costs the one property worth having here: a team file
    // that is byte-identical on everybody's machine, so a diff on the
    // shared drive shows real work and "are we in step?" can be answered by
    // looking. A personal ordering is not worth that, the less so because
    // nothing in Ori lets a person arrange a library by hand anyway.
    library.sort_by_name();
    report
}

/// The name the losing copy of a conflict is parked under.
///
/// Derived from what the construct *is*, never from what the library already
/// holds, so that two machines that have never spoken choose the same name
/// and choose it again on every later sync. The name itself is left out of
/// the hash for exactly that reason: renaming the copy must not change the
/// name it would be renamed to, or the second sync renames it again.
fn conflict_name(base: &str, p: &Plasmid) -> String {
    // FNV-1a over the record with its LOCUS line dropped. Not a security
    // hash and not trying to be — it only has to be stable across machines
    // and versions, and 32 bits is plenty when the things being told apart
    // are two people's versions of one plasmid.
    let body = genbank::to_genbank(&Plasmid { name: String::new(), ..p.clone() });
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in body.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x1000_0000_01b3);
    }
    format!("{base}_{:08x}", h as u32)
}

/// Which copy of one construct survives. See the module docs for the rules.
fn decide(h: &History, name: &str, mine: Option<&Plasmid>, yours: Option<&Plasmid>) -> Pick {
    // Identical copies need no resolving, and this is the overwhelmingly
    // common case — most of a synced library is unchanged on both sides.
    if mine == yours {
        return Pick::Mine;
    }
    let (t_mine, t_yours) = (mine.and_then(|p| h.when(name, p)), yours.and_then(|p| h.when(name, p)));
    let removed = h.removed_at(name);

    // A removal only wins over a copy it can be shown to postdate. An
    // undatable copy is kept: the cost of a wrong keep is a construct
    // somebody has to delete again, and the cost of a wrong delete is work
    // nobody can see has gone.
    let outlived = |t: Option<&str>| match (t, removed) {
        (Some(t), Some(r)) => t > r,
        _ => true,
    };
    let (mine, yours) = (mine.filter(|_| outlived(t_mine)), yours.filter(|_| outlived(t_yours)));

    match (mine, yours) {
        (None, None) => Pick::Gone,
        (Some(_), None) => Pick::Mine,
        (None, Some(_)) => Pick::Theirs,
        (Some(_), Some(_)) => match (t_mine, t_yours) {
            (Some(a), Some(b)) if a > b => Pick::Mine,
            (Some(a), Some(b)) if b > a => Pick::Theirs,
            // Same instant, or one of them cannot be dated at all. Nothing
            // here can say which came later, so neither is thrown away.
            _ => Pick::Both,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::history::Verb;

    fn plasmid(name: &str, seq: &str) -> Plasmid {
        Plasmid {
            name: name.to_string(),
            description: String::new(),
            seq: seq.as_bytes().to_vec(),
            circular: true,
            features: vec![],
        }
    }

    /// One person's Ori: a library and the history of it.
    #[derive(Clone, Default)]
    struct Bench {
        library: Library,
        history: History,
    }

    impl Bench {
        /// Save a construct, the way the Library tab does.
        fn save(&mut self, who: &str, at: &str, p: Plasmid) {
            let verb = if self.library.get(&p.name).is_some() { Verb::Edited } else { Verb::Added };
            self.history.record(who, at, verb, &p);
            let name = p.name.clone();
            self.library.replace(&name, p);
        }

        fn delete(&mut self, who: &str, at: &str, name: &str) {
            if let Some(gone) = self.library.remove(name) {
                self.history.record_removal(who, at, &gone);
            }
        }

        fn file(&self) -> TeamFile {
            TeamFile::new(self.library.clone(), self.history.clone())
        }

        fn sync(&mut self, theirs: TeamFile) -> SyncReport {
            merge(&mut self.library, &mut self.history, theirs)
        }

        fn names(&self) -> Vec<&str> {
            self.library.entries().iter().map(|p| p.name.as_str()).collect()
        }
    }

    #[test]
    fn a_team_file_holds_both_and_knows_which_is_which() {
        let mut bench = Bench::default();
        bench.save("kim", "2026-11-18T09:00:00Z", plasmid("pUC19", "ACGTACGT"));
        bench.save("kim", "2026-11-18T10:00:00Z", plasmid("pUC19", "ACGTACGTAC"));
        bench.save("kim", "2026-11-18T11:00:00Z", plasmid("pBR322", "GGGGCCCC"));

        let text = bench.file().to_genbank();
        let back = TeamFile::from_file(text.as_bytes(), "team").unwrap();
        assert_eq!(back.library, bench.library, "the library came back");
        assert_eq!(back.history, bench.history, "and so did the history");
        assert_eq!(back.library.len(), 2);
        assert_eq!(back.history.len(), 3);
    }

    #[test]
    fn an_older_plain_library_file_still_reads() {
        // No tagged records at all: a library export from before any of this
        // existed. It must not be mistaken for an empty team file.
        let mut lib = Library::new();
        lib.add(plasmid("pUC19", "ACGTACGT"));
        let back = TeamFile::from_file(lib.to_genbank().as_bytes(), "x").unwrap();
        assert_eq!(back.library.len(), 1);
        assert!(back.history.is_empty());
    }

    #[test]
    fn each_of_us_gets_what_the_other_made() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("kims_plasmid", "ACGTACGT"));
        let mut sam = Bench::default();
        sam.save("sam", "2026-11-18T09:30:00Z", plasmid("sams_plasmid", "GGGGCCCC"));

        let (there, back) = (sam.file(), kim.file());
        let r = merge(&mut kim.library, &mut kim.history, there);
        merge(&mut sam.library, &mut sam.history, back);

        assert_eq!(r.added, ["sams_plasmid"]);
        assert_eq!(kim.names(), ["kims_plasmid", "sams_plasmid"]);
        assert_eq!(kim.file().to_genbank(), sam.file().to_genbank(), "the same file on both machines, byte for byte");
        assert_eq!(kim.library, sam.library, "both benches agree");
        assert_eq!(kim.history, sam.history);
    }

    #[test]
    fn the_newer_edit_is_the_one_that_stands_and_the_older_is_still_there() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("shared", "ACGTACGT"));
        let mut sam = kim.clone();

        kim.save("kim", "2026-11-18T10:00:00Z", plasmid("shared", "ACGTACGTAAAA"));
        sam.save("sam", "2026-11-18T11:00:00Z", plasmid("shared", "ACGTACGTTTTT"));

        let (there, back) = (sam.file(), kim.file());
        let r = merge(&mut kim.library, &mut kim.history, there);
        merge(&mut sam.library, &mut sam.history, back);

        assert_eq!(r.updated, ["shared"], "sam edited later");
        assert_eq!(kim.library.get("shared").unwrap().seq, b"ACGTACGTTTTT");
        assert_eq!(kim.library, sam.library);
        // Kim's work is not gone, only not the current one.
        assert!(
            kim.history.of("shared").iter().any(|r| r.snapshot.seq == b"ACGTACGTAAAA"),
            "the version that lost is still restorable"
        );
    }

    #[test]
    fn a_deletion_reaches_the_other_person_instead_of_coming_straight_back() {
        // The oldest bug in file-based sync: their copy still holds what I
        // deleted, so a union puts it back and it can never be got rid of.
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("doomed", "ACGTACGT"));
        kim.save("kim", "2026-11-18T09:01:00Z", plasmid("keeper", "GGGGCCCC"));
        let mut sam = kim.clone();

        kim.delete("kim", "2026-11-18T10:00:00Z", "doomed");
        assert_eq!(kim.names(), ["keeper"]);

        let (there, back) = (sam.file(), kim.file());
        let r = merge(&mut kim.library, &mut kim.history, there);
        merge(&mut sam.library, &mut sam.history, back);

        assert!(r.added.is_empty(), "it did not come back: {r:?}");
        assert_eq!(kim.names(), ["keeper"]);
        assert_eq!(sam.names(), ["keeper"], "and it went away on sam's bench too");
        assert_eq!(kim.library, sam.library);
    }

    #[test]
    fn editing_something_after_somebody_deleted_it_keeps_it() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("contested", "ACGTACGT"));
        let mut sam = kim.clone();

        kim.delete("kim", "2026-11-18T10:00:00Z", "contested");
        // Sam was still working on it, and did so after Kim threw it away.
        sam.save("sam", "2026-11-18T11:00:00Z", plasmid("contested", "ACGTACGTAAAA"));

        let (there, back) = (sam.file(), kim.file());
        merge(&mut kim.library, &mut kim.history, there);
        merge(&mut sam.library, &mut sam.history, back);

        assert_eq!(kim.names(), ["contested"], "the later edit wins over the deletion");
        assert_eq!(kim.library.get("contested").unwrap().seq, b"ACGTACGTAAAA");
        assert_eq!(kim.library, sam.library);
    }

    #[test]
    fn two_copies_that_cannot_be_dated_are_both_kept() {
        // Nothing in either history describes these, so neither can be shown
        // to be later. Keeping one would be a guess, and the wrong guess
        // silently loses somebody's work.
        let mut kim = Bench::default();
        kim.library.add(plasmid("mystery", "ACGTACGT"));
        let mut sam = Bench::default();
        sam.library.add(plasmid("mystery", "GGGGCCCC"));

        let (there, back) = (sam.file(), kim.file());
        let r = merge(&mut kim.library, &mut kim.history, there);
        merge(&mut sam.library, &mut sam.history, back);

        assert_eq!(r.kept_both.len(), 1, "{r:?}");
        assert_eq!(kim.library.len(), 2, "neither copy was thrown away");
        assert_eq!(kim.library, sam.library, "and under the same two names on both benches");
        // The parked copy is named after its contents, not by counting, so
        // it is the same name on a machine that has never seen this one.
        let parked = &r.kept_both[0].1;
        assert!(parked.starts_with("mystery_"), "{parked}");
        assert_eq!(parked.len(), "mystery_".len() + 8, "{parked}");

        // And syncing again settles rather than making a copy of the copy.
        let again = merge(&mut kim.library, &mut kim.history, sam.file());
        assert!(again.is_quiet(), "{again:?}");
        assert_eq!(kim.library.len(), 2);
    }

    #[test]
    fn syncing_twice_changes_nothing_the_second_time() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("a", "ACGTACGT"));
        let mut sam = Bench::default();
        sam.save("sam", "2026-11-18T09:30:00Z", plasmid("b", "GGGGCCCC"));

        merge(&mut kim.library, &mut kim.history, sam.file());
        let again = merge(&mut kim.library, &mut kim.history, sam.file());
        assert!(again.is_quiet(), "a second sync is a no-op: {again:?}");
        assert_eq!(again.summary(), "Already in step — nothing either of you has is new to the other");
    }

    #[test]
    fn three_people_round_a_drive_all_end_up_with_the_same_library() {
        // The property that matters, stated directly. Everybody edits, then
        // everybody syncs with everybody, in an order nobody agreed on.
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("shared", "ACGTACGT"));
        kim.save("kim", "2026-11-18T09:05:00Z", plasmid("old_thing", "TTTTTTTT"));
        let (mut sam, mut lee) = (kim.clone(), kim.clone());

        kim.save("kim", "2026-11-18T10:00:00Z", plasmid("shared", "ACGTACGTAAAA"));
        kim.save("kim", "2026-11-18T10:01:00Z", plasmid("kim_only", "AAAACCCC"));
        sam.save("sam", "2026-11-18T11:00:00Z", plasmid("shared", "ACGTACGTTTTT"));
        sam.delete("sam", "2026-11-18T11:30:00Z", "old_thing");
        lee.save("lee", "2026-11-18T09:30:00Z", plasmid("lee_only", "CCCCGGGG"));

        // A deliberately awkward order, and one of them syncs twice.
        let (fk, fs, fl) = (kim.file(), sam.file(), lee.file());
        merge(&mut lee.library, &mut lee.history, fs.clone());
        merge(&mut kim.library, &mut kim.history, fl.clone());
        merge(&mut sam.library, &mut sam.history, fk.clone());
        merge(&mut lee.library, &mut lee.history, fk);
        merge(&mut sam.library, &mut sam.history, fl);
        merge(&mut kim.library, &mut kim.history, fs);
        // And a last pass, which is what a shared drive gets anyway.
        let (fk, fs) = (kim.file(), sam.file());
        merge(&mut lee.library, &mut lee.history, fk.clone());
        merge(&mut sam.library, &mut sam.history, fk);
        merge(&mut kim.library, &mut kim.history, fs);

        // Name order, not the order anybody added things: see `merge`.
        assert_eq!(kim.names(), ["kim_only", "lee_only", "shared"], "old_thing stayed deleted");
        assert_eq!(kim.library.get("shared").unwrap().seq, b"ACGTACGTTTTT", "sam edited last");
        assert_eq!(kim.library, sam.library, "kim and sam agree");
        assert_eq!(kim.library, lee.library, "and so does lee");
        assert_eq!(kim.history, sam.history, "and on how it happened");
        assert_eq!(kim.history, lee.history);
    }

    #[test]
    fn a_sync_records_nothing_of_its_own() {
        // If each side logged "imported from the team file", the two logs
        // would union into near-duplicates and the history would grow a page
        // every time anybody synced. Only things people do are events.
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("a", "ACGTACGT"));
        let mut sam = Bench::default();
        sam.save("sam", "2026-11-18T09:30:00Z", plasmid("b", "GGGGCCCC"));

        merge(&mut kim.library, &mut kim.history, sam.file());
        assert_eq!(kim.history.len(), 2, "one revision each, and nothing about the sync itself");
    }

    #[test]
    fn what_a_sync_did_reads_as_a_sentence() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("shared", "ACGT"));
        kim.save("kim", "2026-11-18T09:01:00Z", plasmid("doomed", "TTTT"));
        let mut sam = kim.clone();
        sam.save("sam", "2026-11-18T10:00:00Z", plasmid("shared", "ACGTAAAA"));
        sam.save("sam", "2026-11-18T10:01:00Z", plasmid("sam_only", "GGGG"));
        sam.delete("sam", "2026-11-18T10:02:00Z", "doomed");

        let r = merge(&mut kim.library, &mut kim.history, sam.file());
        assert_eq!(r.summary(), "1 new, 1 updated, 1 removed, 3 new revision(s)");
    }

    /// A tiny deterministic generator, so this test is a fixed set of awkward
    /// histories rather than a different one on every run. A flaky test about
    /// convergence would be worse than no test: it would be a report that
    /// somebody's library is sometimes wrong, with no way to reproduce it.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            // xorshift64*, which is short enough to read and good enough to
            // interleave edits with.
            let mut x = self.0;
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            self.0 = x;
            x.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
    }

    #[test]
    fn however_the_work_and_the_syncing_interleave_everybody_ends_up_the_same() {
        // The property the whole module exists for, put under a generator
        // rather than under the three cases I happened to think of. Four
        // people, a shared drive, and no agreement about who does what when.
        const PEOPLE: usize = 4;
        const NAMES: [&str; 5] = ["pUC19", "pBR322", "pET28", "reporter", "backbone"];
        const WHO: [&str; PEOPLE] = ["kim", "sam", "lee", "ravi"];

        // A generated test that never reaches the hard branches is a test
        // that passes for no reason. These count what the seeds actually
        // provoked, and the assertions at the end refuse a vacuous run.
        let (mut saw_update, mut saw_removal, mut saw_both, mut saw_constructs) = (0, 0, 0, 0);

        for seed in 1..60u64 {
            let mut rng = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let mut benches = vec![Bench::default(); PEOPLE];
            // A clock everybody shares, which is what a real team has: two
            // machines' clocks agree to within far less than the gap between
            // two people touching the same construct.
            let mut minute = 0u32;

            for _ in 0..40 {
                minute += 1;
                let at = format!("2026-11-18T{:02}:{:02}:00Z", 9 + minute / 60, minute % 60);
                let i = rng.below(PEOPLE);
                match rng.below(10) {
                    // Somebody syncs with somebody else's file.
                    0..=3 => {
                        let j = rng.below(PEOPLE);
                        if i != j {
                            let theirs = benches[j].file();
                            let r = benches[i].sync(theirs);
                            saw_update += r.updated.len();
                            saw_removal += r.removed.len();
                            saw_both += r.kept_both.len();
                        }
                    }
                    // Somebody deletes something.
                    4..=5 => {
                        let name = NAMES[rng.below(NAMES.len())];
                        benches[i].delete(WHO[i], &at, name);
                    }
                    // Somebody reads in a folder of constructs with "Add a
                    // file…", which puts them in the library without
                    // recording anything. Those copies cannot be dated, and
                    // they are the ones the merge has to refuse to guess
                    // about — so the generator has to produce them.
                    6 => {
                        let name = NAMES[rng.below(NAMES.len())];
                        let seq = "GGCC".repeat(1 + rng.below(6));
                        benches[i].library.add(plasmid(name, &seq));
                    }
                    // Somebody saves or edits something.
                    _ => {
                        let name = NAMES[rng.below(NAMES.len())];
                        let seq = "ACGT".repeat(1 + rng.below(6));
                        benches[i].save(WHO[i], &at, plasmid(name, &seq));
                    }
                }
            }

            // Then everybody syncs with everybody, which is what a shared
            // drive amounts to once the day is over. Two passes, because one
            // person's merge can be news to somebody who has already synced.
            for _ in 0..2 {
                for i in 0..PEOPLE {
                    for j in 0..PEOPLE {
                        if i != j {
                            let theirs = benches[j].file();
                            benches[i].sync(theirs);
                        }
                    }
                }
            }

            saw_constructs += benches[0].library.len();
            let first = benches[0].file().to_genbank();
            for (i, b) in benches.iter().enumerate().skip(1) {
                assert_eq!(
                    b.file().to_genbank(),
                    first,
                    "seed {seed}: {}'s file differs from {}'s after everybody synced",
                    WHO[i],
                    WHO[0]
                );
            }
            // And having converged, one more sync must be a no-op — a sync
            // that keeps finding news in a library nobody has touched is a
            // loop, and on a watched folder it would be an endless one.
            let theirs = benches[1].file();
            let again = benches[0].sync(theirs);
            assert!(again.is_quiet(), "seed {seed}: settled libraries still had something to say: {again:?}");
        }

        assert!(saw_constructs > 100, "the runs barely built a library: {saw_constructs}");
        assert!(saw_update > 0, "no sync ever had to choose between two edits");
        assert!(saw_removal > 0, "no deletion ever had to propagate");
        assert!(saw_both > 0, "two undatable copies never had to be kept side by side");
    }

    #[test]
    fn a_revision_both_people_already_have_is_not_duplicated() {
        let mut kim = Bench::default();
        kim.save("kim", "2026-11-18T09:00:00Z", plasmid("shared", "ACGT"));
        let sam = kim.clone();
        let r = merge(&mut kim.library, &mut kim.history, sam.file());
        assert_eq!(r.new_revisions, 0);
        assert_eq!(kim.history.len(), 1);
    }
}
