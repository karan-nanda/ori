//! A library: the set of constructs a person or a team works from.
//!
//! The whole library is one multi-record GenBank file. That is a deliberate
//! choice over a database or a format of Ori's own:
//!
//! - Every tool in the field already reads it — SnapGene, Benchling,
//!   Biopython, ApE — so a team's library is not locked inside Ori, and a
//!   colleague who doesn't use Ori can still open it.
//! - It is one file, so the sharing is somebody else's solved problem: a
//!   network drive, a git repository, whatever the team already backs up.
//!   Ori needs no server and no account, which is what lets the sequences
//!   stay on the machine they started on.
//! - It diffs as text, so "who changed which construct" is answerable with
//!   tools the team already has, long before Ori grows an audit trail.
//!
//! The cost is that GenBank holds no free-standing primers — a primer is only
//! ever a feature on a molecule — so a library's primers travel as
//! `primer_bind` features on the construct they were designed against, which
//! is where they are useful anyway.
//!
//! A library is an ordered list, not a map: the order is the user's, and two
//! constructs may legitimately share a sequence (the same plasmid annotated
//! two ways). What may *not* happen is two entries under one name, since the
//! name is how a person refers to one — see [`Library::add`].

use crate::genbank;
use crate::plasmid::{LoadError, Plasmid};

/// The longest LOCUS name the strict GenBank spec allows.
///
/// A longer one is written in full rather than truncated — a renamed
/// construct is a lost construct — but it pushes the later fields of the
/// LOCUS line to the right, and a reader that indexes into those columns
/// instead of splitting them (Biopython does) then reads the topology from
/// the wrong characters and reports none. Ori reads such a record correctly;
/// not every tool will. [`Library::over_long_names`] is how the UI warns
/// about it instead of letting the user find out from a colleague.
pub const STRICT_LOCUS_NAME: usize = 16;

/// A name the library file can actually hold.
///
/// A GenBank LOCUS line is split on whitespace, so a name with a space in it
/// cannot survive the file — `to_genbank` joins it with underscores. If the
/// library kept the spaced name anyway, every construct would quietly change
/// name the first time the library was saved and reopened, and `add` would
/// then see a *different* name and make a second copy. Normalising on the way
/// in makes what the user sees and what the file holds the same thing.
pub fn safe_name(name: &str) -> String {
    let joined = name.split_whitespace().collect::<Vec<_>>().join("_");
    if joined.is_empty() { "untitled".to_string() } else { joined }
}

/// What adding a construct to a library did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Added {
    /// Added under the name it came with.
    New(String),
    /// A construct of this name was already there with these exact bases and
    /// annotations, so nothing changed. Saving the same thing twice is a
    /// no-op rather than a second copy.
    AlreadyThere(String),
    /// The name was taken by a *different* construct, so this one was added
    /// under a free name. Nothing is overwritten on the user's behalf: in a
    /// shared library the construct already there may be a colleague's, and
    /// silently replacing it would lose work that nobody asked to lose.
    /// Replacing is possible, but it has to be asked for ([`Library::replace`]).
    Renamed { asked: String, used: String },
}

impl Added {
    /// The name the construct actually went in under.
    pub fn name(&self) -> &str {
        match self {
            Added::New(n) | Added::AlreadyThere(n) => n,
            Added::Renamed { used, .. } => used,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Library {
    entries: Vec<Plasmid>,
}

impl Library {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn entries(&self) -> &[Plasmid] {
        &self.entries
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Total bases held, which is what says whether a library still fits
    /// wherever it is being kept.
    pub fn bases(&self) -> usize {
        self.entries.iter().map(|p| p.len()).sum()
    }

    pub fn get(&self, name: &str) -> Option<&Plasmid> {
        self.entries.iter().find(|p| p.name == name)
    }

    pub fn position(&self, name: &str) -> Option<usize> {
        self.entries.iter().position(|p| p.name == name)
    }

    /// Add a construct, never overwriting a different one. See [`Added`].
    ///
    /// The name is normalised to one the library file can hold ([`safe_name`]),
    /// so a construct never changes name later by being saved.
    pub fn add(&mut self, p: Plasmid) -> Added {
        let p = match safe_name(&p.name) {
            n if n == p.name => p,
            n => Plasmid { name: n, ..p },
        };
        match self.position(&p.name) {
            Some(i) if self.entries[i] == p => Added::AlreadyThere(p.name.clone()),
            Some(_) => {
                let asked = p.name.clone();
                let used = self.free_name(&asked);
                self.entries.push(Plasmid { name: used.clone(), ..p });
                Added::Renamed { asked, used }
            }
            None => {
                let name = p.name.clone();
                self.entries.push(p);
                Added::New(name)
            }
        }
    }

    /// Deliberately overwrite the construct of this name, or add it if there
    /// is none. Returns whether something was replaced.
    pub fn replace(&mut self, name: &str, p: Plasmid) -> bool {
        let p = Plasmid { name: safe_name(&p.name), ..p };
        match self.position(name) {
            Some(i) => {
                self.entries[i] = p;
                true
            }
            None => {
                self.entries.push(p);
                false
            }
        }
    }

    pub fn remove(&mut self, name: &str) -> Option<Plasmid> {
        self.position(name).map(|i| self.entries.remove(i))
    }

    /// `base`, or `base_2`, `base_3`, … — the first that nothing holds.
    fn free_name(&self, base: &str) -> String {
        // The suffix starts at 2 because the one already there is the first.
        (2..).map(|k| format!("{base}_{k}")).find(|n| self.position(n).is_none()).unwrap_or_else(|| base.to_string())
    }

    /// Put the entries in name order.
    ///
    /// The library is otherwise in the order things were added, which is the
    /// user's own. A synced library is not: see [`crate::sync::merge`], where
    /// a shared order is worth more than a personal one because it makes the
    /// file on the drive the same on everybody's machine.
    pub fn sort_by_name(&mut self) {
        self.entries.sort_by(|a, b| a.name.cmp(&b.name));
    }

    /// Names too long for the strict GenBank LOCUS field, in library order.
    /// Empty is the normal case. See [`STRICT_LOCUS_NAME`].
    pub fn over_long_names(&self) -> Vec<&str> {
        self.entries.iter().map(|p| p.name.as_str()).filter(|n| n.chars().count() > STRICT_LOCUS_NAME).collect()
    }

    /// Constructs whose name or description mentions `needle`, case-insensitively.
    pub fn search(&self, needle: &str) -> Vec<&Plasmid> {
        let needle = needle.trim().to_ascii_lowercase();
        if needle.is_empty() {
            return self.entries.iter().collect();
        }
        self.entries
            .iter()
            .filter(|p| p.name.to_ascii_lowercase().contains(&needle) || p.description.to_ascii_lowercase().contains(&needle))
            .collect()
    }

    /// The library as one multi-record GenBank file.
    pub fn to_genbank(&self) -> String {
        self.entries.iter().map(genbank::to_genbank).collect()
    }

    /// Read a library from one file. Every record becomes an entry, and the
    /// name rules of [`Library::add`] apply to each, so a file that somehow
    /// holds two records of one name opens as two distinguishable entries
    /// rather than as one.
    pub fn from_file(data: &[u8], fallback_name: &str) -> Result<(Library, Vec<Added>), LoadError> {
        let mut lib = Library::new();
        let outcomes = Plasmid::parse_all(data, fallback_name)?.into_iter().map(|p| lib.add(p)).collect();
        Ok((lib, outcomes))
    }

    /// Add every record of a file to this library, which is how one team
    /// library absorbs another.
    pub fn merge_file(&mut self, data: &[u8], fallback_name: &str) -> Result<Vec<Added>, LoadError> {
        Ok(Plasmid::parse_all(data, fallback_name)?.into_iter().map(|p| self.add(p)).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(name: &str, seq: &[u8]) -> Plasmid {
        Plasmid { name: name.into(), description: String::new(), seq: seq.to_vec(), circular: true, features: vec![] }
    }

    #[test]
    fn adding_never_overwrites_a_different_construct() {
        let mut lib = Library::new();
        assert_eq!(lib.add(p("pUC19", b"ACGT")), Added::New("pUC19".into()));
        // The identical thing again is not a second copy.
        assert_eq!(lib.add(p("pUC19", b"ACGT")), Added::AlreadyThere("pUC19".into()));
        assert_eq!(lib.len(), 1);

        // Same name, different molecule: both survive, under different names.
        assert_eq!(lib.add(p("pUC19", b"GGGG")), Added::Renamed { asked: "pUC19".into(), used: "pUC19_2".into() });
        assert_eq!(lib.add(p("pUC19", b"TTTT")), Added::Renamed { asked: "pUC19".into(), used: "pUC19_3".into() });
        assert_eq!(lib.len(), 3);
        assert_eq!(lib.get("pUC19").unwrap().seq, b"ACGT");
        assert_eq!(lib.get("pUC19_2").unwrap().seq, b"GGGG");
        assert_eq!(lib.get("pUC19_3").unwrap().seq, b"TTTT");

        // Replacing is possible, but only when it's asked for.
        assert!(lib.replace("pUC19", p("pUC19", b"AAAA")));
        assert_eq!(lib.get("pUC19").unwrap().seq, b"AAAA");
        assert_eq!(lib.len(), 3);
        assert!(!lib.replace("new one", p("new one", b"CCCC")));
        assert_eq!(lib.len(), 4);

        assert_eq!(lib.remove("pUC19_2").unwrap().seq, b"GGGG");
        assert!(lib.remove("pUC19_2").is_none());
        assert_eq!(lib.len(), 3);
    }

    #[test]
    fn a_library_is_one_genbank_file_that_every_tool_reads() {
        let mut lib = Library::new();
        let real = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        lib.add(real.clone());
        lib.add(Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "y").unwrap());
        lib.add(p("linear thing", b"ACGTACGTACGT"));
        lib.entries[2].circular = false;

        let text = lib.to_genbank();
        // One record per construct, each properly terminated.
        assert_eq!(text.matches("\nLOCUS ").count() + text.starts_with("LOCUS ") as usize, 3);
        assert_eq!(text.matches("\n//\n").count(), 3);

        let (back, outcomes) = Library::from_file(text.as_bytes(), "lib").unwrap();
        assert_eq!(back.len(), 3);
        assert!(outcomes.iter().all(|o| matches!(o, Added::New(_))), "{outcomes:?}");
        assert_eq!(back.entries()[0].name, real.name);
        assert_eq!(back.entries()[0].seq, real.seq);
        assert_eq!(back.entries()[0].features.len(), real.features.len());
        assert!(back.entries()[0].circular);
        assert!(!back.entries()[2].circular);
        assert_eq!(back.entries()[2].seq, b"ACGTACGTACGT");
    }

    #[test]
    fn merging_one_library_into_another_keeps_everything() {
        let mut mine = Library::new();
        mine.add(p("shared", b"ACGT"));
        // A name with a space in it is normalised on the way in, not on the
        // way out, so it reads the same before and after a save.
        assert_eq!(mine.add(p("only mine", b"AAAA")), Added::New("only_mine".into()));

        let mut theirs = Library::new();
        theirs.add(p("shared", b"ACGT")); // the same construct
        theirs.add(p("shared but different", b"GGGG"));
        theirs.add(p("only theirs", b"TTTT"));
        // Everything in a library survives being written and read back,
        // names included — that is the whole point of the file.
        let (reread, _) = Library::from_file(theirs.to_genbank().as_bytes(), "t").unwrap();
        assert_eq!(reread, theirs);

        let outcomes = mine.merge_file(theirs.to_genbank().as_bytes(), "theirs").unwrap();
        // The one we both had is recognised as the same, not duplicated.
        assert_eq!(outcomes[0], Added::AlreadyThere("shared".into()));
        assert_eq!(mine.len(), 4);
        assert!(mine.get("only_mine").is_some());
        assert!(mine.get("only_theirs").is_some());
    }

    #[test]
    fn search_covers_the_name_and_the_description() {
        let mut lib = Library::new();
        lib.add(Plasmid { description: "high-copy cloning vector".into(), ..p("pUC19", b"ACGT") });
        lib.add(Plasmid { description: "tetracycline resistance".into(), ..p("pBR322", b"GGGG") });
        assert_eq!(lib.search("puc").len(), 1);
        assert_eq!(lib.search("RESISTANCE")[0].name, "pBR322");
        assert_eq!(lib.search("  ").len(), 2);
        assert!(lib.search("nothing here").is_empty());
    }

    #[test]
    fn a_long_name_survives_the_file() {
        // The strict GenBank LOCUS field is 16 characters. Truncating here
        // would rename the construct, and a renamed construct in a library is
        // a lost one.
        let long = "pSB1C3_GFP_reporter_v4_final_really";
        assert!(long.len() > 16);
        let mut lib = Library::new();
        lib.add(Plasmid { description: "a name nobody shortened".into(), ..p(long, b"ACGTACGT") });
        let (back, _) = Library::from_file(lib.to_genbank().as_bytes(), "x").unwrap();
        assert_eq!(back.entries()[0].name, long);
        assert_eq!(back.entries()[0].description, "a name nobody shortened");
        assert_eq!(back, lib);
    }

    #[test]
    fn an_empty_description_stays_empty() {
        // "." is what GenBank writes for "no definition", so reading it back
        // as the description would grow a dot on every save.
        let mut lib = Library::new();
        lib.add(p("plain", b"ACGT"));
        let (back, _) = Library::from_file(lib.to_genbank().as_bytes(), "x").unwrap();
        assert_eq!(back.entries()[0].description, "");
        assert_eq!(back, lib);
    }

    #[test]
    fn an_over_long_name_is_kept_and_flagged() {
        let mut lib = Library::new();
        lib.add(p("fits", b"ACGT"));
        let long = "pSB1C3_GFP_reporter_v4_final";
        assert!(long.chars().count() > STRICT_LOCUS_NAME);
        lib.add(p(long, b"GGGG"));
        // Kept in full, through the file, because truncating renames it.
        let (back, _) = Library::from_file(lib.to_genbank().as_bytes(), "x").unwrap();
        assert_eq!(back.entries()[1].name, long);
        assert!(back.entries()[1].circular);
        // And flagged, because a column-indexing reader elsewhere may not
        // make the same sense of that record.
        assert_eq!(lib.over_long_names(), vec![long]);
        assert!(Library::from_file(b">fits\nACGT\n", "x").unwrap().0.over_long_names().is_empty());
    }

    #[test]
    fn totals_are_what_a_library_is_judged_by() {
        let mut lib = Library::new();
        assert!(lib.is_empty());
        lib.add(p("a", b"ACGTACGT"));
        lib.add(p("b", b"ACGT"));
        assert_eq!((lib.len(), lib.bases()), (2, 12));
    }
}
