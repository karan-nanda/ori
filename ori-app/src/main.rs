//! Ori: a free, local-first plasmid map viewer and cloning toolkit.
//!
//! All analysis lives in `ori-core`; this crate is only UI. Files never
//! leave the browser: parsing and analysis run in WebAssembly.

use std::rc::Rc;

use dioxus::html::HasFileData;
use dioxus::prelude::*;
use ori_core::assembly::Fragment;
use ori_core::colonies;
use ori_core::contig;
use ori_core::dna::Host;
use ori_core::edit::{EditError, EditReport};
use ori_core::enzymes::{self, CutSite, Enzyme};
use ori_core::find::{self, Match};
use ori_core::history::{History, Verb};
use ori_core::library::{Added, Library};
use ori_core::sync::{self, TeamFile};
use ori_core::orf::{self, Orf};
use ori_core::plasmid::{Format, Plasmid, Strand};
use ori_core::primer::{self, BindingSite};
use ori_core::snapgene::{self, SavedPrimer};

mod assembly_panel;
mod compare_panel;
mod details;
mod gel;
#[cfg(feature = "desktop")]
mod closing;
mod kept;
mod menu;
mod save;
mod library_panel;
mod map;
mod panels;
mod protein;
mod seqview;
mod tabs;
mod verify_panel;

const CSS: Asset = asset!("/assets/main.css");
const PUC19: &[u8] = include_bytes!("../../samples/pUC19.gb");
const PBR322: &[u8] = include_bytes!("../../samples/pBR322.gb");

/// The constructs Ori can open without a file: name, bytes, and one line
/// saying what somebody would use it for.
///
/// Five rather than two, and deliberately five *different jobs* — a cloning
/// vector, a classic with two resistances, bacterial protein expression, a
/// mammalian fluorescent tag, a lentiviral knockdown. Somebody trying Ori
/// for the first time should be able to open something shaped like their own
/// work without going to find a file, and a tool that only ever demonstrates
/// itself on pUC19 looks like a tool for teaching.
///
/// They are real records from NCBI, by accession, not files written here:
/// the same reason `tools/refs` exists. The Gateway vectors in that folder
/// are *not* here, because they are a supplier's product records kept to
/// test a reader against, and shipping them to users is a different act.
const SAMPLES: &[(&str, &[u8], &str)] = &[
    // Its record (L09137) carries no annotations at all, which is said here
    // rather than discovered: somebody clicking the most famous plasmid in
    // biology and getting a bare ring would reasonably think Ori had failed
    // to read the file. It is kept as it was deposited — the numbering
    // everybody quotes pUC19 positions in — and it is the one sample that
    // shows what Ori looks like with nothing to go on.
    ("pUC19", PUC19, "the standard cloning vector \u{2014} its NCBI record is unannotated, so the map opens bare"),
    ("pBR322", PBR322, "the classic: two resistances, and the backbone most vectors came from"),
    (
        "pGEX-4T-1",
        include_bytes!("../../samples/pGEX-4T-1.gb"),
        "bacterial expression as a GST fusion, with a thrombin site to cut the tag off",
    ),
    (
        // pEGFP-N1 was the obvious mammalian choice and was dropped after
        // looking at it: its record carries three annotations, so the map
        // is nearly as bare as pUC19's. This one carries fourteen, and a
        // sample is there to be looked at.
        "pTS2-mCherry",
        include_bytes!("../../samples/pTS2-mCherry.gb"),
        "mammalian expression: CMV promoter, the mCherry red fluorescent protein, polyA",
    ),
    (
        "pLKO.1-puro",
        include_bytes!("../../samples/pLKO.1-puro.gb"),
        "lentiviral shRNA knockdown, puromycin selection",
    ),
    (
        // The one sample that is here for what it can sit *beside*. Its
        // p15A origin does not compete with the ColE1 origin every other
        // sample on this list carries, which is the whole point of it and
        // is not visible from any single map — you need two constructs
        // open to see it, which Ori can now do.
        "pACYC184",
        include_bytes!("../../samples/pACYC184.gb"),
        "a second plasmid for the same cell: p15A origin, so it coexists with a ColE1 vector",
    ),
    (
        "p316-IRES-GFP",
        include_bytes!("../../samples/p316-IRES-GFP.gb"),
        "yeast: URA3 to select on, a TDH3 promoter, and GFP behind an IRES",
    ),
    (
        // The one CRISPR vector that could be shipped at all: see NOTES for
        // what is missing and why. It is a plant binary vector rather than
        // the mammalian one most people picture, because that is what a
        // database with no restrictions on reuse actually holds — and the
        // parts of the job are all on it and all labelled.
        "pCamH-UC9v3",
        include_bytes!("../../samples/pCamH-UC9v3.gb"),
        "CRISPR genome editing: SpCas9, a U6-driven guide, hygromycin, and T-DNA borders",
    ),
    (
        // Not a plasmid: a phage that happens to be kept like one. Worth
        // the row because the map is the densest of the eight — ten phage
        // genes end to end — and because it is what a phage display
        // campaign actually puts in the flask.
        "M13KO7",
        include_bytes!("../../samples/M13KO7.gb"),
        "the helper phage behind phage display: ten phage genes, kanamycin, and an f1 origin",
    ),
];

/// A sample by the name in a `?sample=` link, matched without case.
fn sample_named(slug: &str) -> Option<&'static (&'static str, &'static [u8], &'static str)> {
    SAMPLES.iter().find(|(name, _, _)| name.eq_ignore_ascii_case(slug))
}

fn main() {
    #[cfg(feature = "desktop")]
    {
        dioxus::LaunchBuilder::desktop().with_cfg(desktop_config()).launch(App);
    }
    #[cfg(not(feature = "desktop"))]
    dioxus::launch(App);
}

/// The desktop window: Ori's own title and icon, and a size that holds the
/// map and the side pane side by side (the layout stacks them below 1100 px
/// of width, see `main.css`). On a screen smaller than that, `fit_window`
/// maximises it instead of letting it hang off the edge.
#[cfg(feature = "desktop")]
fn desktop_config() -> dioxus::desktop::Config {
    use dioxus::desktop::{Config, LogicalSize, WindowBuilder, icon_from_memory};
    let icon = icon_from_memory(include_bytes!("../icons/ori.png")).ok();
    let window = WindowBuilder::new()
        .with_title("Ori · plasmid editor")
        .with_inner_size(LogicalSize::new(WINDOW_W, WINDOW_H))
        .with_min_inner_size(LogicalSize::new(960.0, 640.0))
        .with_window_icon(icon.clone());
    let cfg = Config::new().with_window(window);
    // Dioxus's default menu is macOS-shaped ("Hide Others", "Show All"), and
    // its Edit → Undo undoes inside a text field, not Ori's own undo — a
    // second, different Undo beside the toolbar's. Windows apps with their own
    // toolbar don't have one. macOS keeps it: there the Edit menu is what makes
    // ⌘C and ⌘V work in the page at all.
    #[cfg(not(target_os = "macos"))]
    let cfg = cfg.with_menu(None);
    match icon {
        Some(i) => cfg.with_icon(i),
        None => cfg,
    }
}

#[cfg(feature = "desktop")]
const WINDOW_W: f64 = 1440.0;
#[cfg(feature = "desktop")]
const WINDOW_H: f64 = 900.0;

/// Maximise the window if the screen can't hold the size it opened at.
#[cfg(feature = "desktop")]
fn fit_window() {
    let win = dioxus::desktop::window();
    let Some(monitor) = win.current_monitor() else { return };
    let screen = monitor.size().to_logical::<f64>(monitor.scale_factor());
    if !screen_holds_window(screen.width, screen.height) {
        win.set_maximized(true);
    }
}

/// Whether a screen of this logical size holds the opening window, with a
/// little room for the taskbar and the window's own frame.
#[cfg(feature = "desktop")]
fn screen_holds_window(width: f64, height: f64) -> bool {
    width >= WINDOW_W + 40.0 && height >= WINDOW_H + 80.0
}

#[cfg(all(test, feature = "desktop"))]
mod window_tests {
    use super::screen_holds_window;

    /// The screens people actually have, in logical pixels (after Windows'
    /// display scaling): a 1080p laptop at 125% is 1536 × 864 — too short for
    /// 900 px of window, so it opens maximised rather than hanging off the
    /// bottom; a 1440p monitor at 100% has room to spare.
    #[test]
    fn small_screens_maximise_and_large_ones_dont() {
        assert!(!screen_holds_window(1366.0, 768.0));
        assert!(!screen_holds_window(1536.0, 864.0));
        assert!(!screen_holds_window(1920.0, 1080.0 / 1.5));
        assert!(screen_holds_window(1920.0, 1080.0));
        assert!(screen_holds_window(2560.0, 1440.0));
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tab {
    Features,
    Find,
    Enzymes,
    Primers,
    Digest,
    Assembly,
    Library,
}

/// Fragments staged for assembly, plus the method settings. Lives in context
/// so switching tabs doesn't throw the user's work away.
#[derive(Clone, PartialEq)]
pub struct AssemblyState {
    pub parts: Vec<Fragment>,
    /// Gibson when true, Golden Gate when false.
    pub gibson: bool,
    pub homology: usize,
    pub enzyme: &'static str,
    pub target_tm: f64,
}

impl Default for AssemblyState {
    fn default() -> Self {
        Self {
            parts: vec![],
            gibson: true,
            homology: 25,
            enzyme: "BsaI",
            target_tm: 60.0,
        }
    }
}

/// Which restriction sites to draw on the map (SnapGene defaults to unique cutters).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EnzymeFilter {
    Unique,
    UpToTwo,
    None,
}

impl EnzymeFilter {
    /// Show enzymes cutting at most this many times.
    pub fn max_cuts(self) -> usize {
        match self {
            EnzymeFilter::Unique => 1,
            EnzymeFilter::UpToTwo => 2,
            EnzymeFilter::None => 0,
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub enum Sel {
    Feature(usize),
    Orf(Orf),
    Site { enzyme: &'static str, site_start: usize },
    Region { start: usize, end: usize, label: String },
    /// A point between bases: just before base `at` (0-based), so `at == len`
    /// is the end of a linear molecule. It covers no bases, so it resolves to
    /// no [`Region`] and there is nothing to copy; it is somewhere to insert.
    Cursor(usize),
}

impl Sel {
    /// The insertion point, if this is a cursor.
    pub fn cursor(&self) -> Option<usize> {
        match self {
            Sel::Cursor(at) => Some(*at),
            _ => None,
        }
    }
}

/// Where a cursor sits once an edit has left it at `at`. On a circle the
/// end and the start are one place, and base 1 is the one to name.
pub fn cursor_after_edit(at: usize, len: usize, circular: bool) -> usize {
    if circular && at >= len { 0 } else { at.min(len) }
}

pub type SiteTable = Vec<(&'static Enzyme, Vec<CutSite>)>;

/// What the pointer is over (map shape, label or list row).
#[derive(Clone, PartialEq, Debug, Default)]
pub struct Hover {
    /// `data-key` of the hovered item; drives CSS highlighting everywhere.
    pub key: String,
    pub title: String,
    pub detail: String,
}

/// Stable DOM key for a selectable item, shared by map shapes and list rows.
pub fn sel_key(s: &Sel) -> String {
    match s {
        Sel::Feature(i) => format!("f{i}"),
        Sel::Orf(o) => format!("o{}-{}-{}", o.start, o.end, if o.strand == Strand::Reverse { "r" } else { "f" }),
        Sel::Site { enzyme, site_start } => format!("s{enzyme}-{site_start}"),
        Sel::Region { start, end, .. } => format!("r{start}-{end}"),
        Sel::Cursor(at) => format!("c{at}"),
    }
}

/// Global app state, shared through context. Signals and memos are Copy.
#[derive(Clone, Copy)]
pub struct Ori {
    pub plasmid: Signal<Option<Rc<Plasmid>>>,
    pub selection: Signal<Option<Sel>>,
    pub hover: Signal<Option<Hover>>,
    pub tab: Signal<Tab>,
    pub enzyme_filter: Signal<EnzymeFilter>,
    pub show_orfs: Signal<bool>,
    pub min_orf_aa: Signal<usize>,
    pub show_small: Signal<bool>,
    /// Draw the sequence as a line rather than a ring. Set from the file's
    /// topology on load, then the map's toggle takes over.
    pub linear_view: Signal<bool>,
    pub digest_set: Signal<Vec<&'static str>>,
    /// Whose codon preferences to rank synonyms by, by `dna::Host` name.
    ///
    /// App-wide rather than per-panel: domestication breaks its ties with it
    /// and codon optimisation is decided outright by it, and two controls that
    /// could disagree about which organism you are expressing in would be a
    /// way to get a quietly wrong answer.
    pub host: Signal<&'static str>,
    pub assembly: Signal<AssemblyState>,
    pub primer_query: Signal<String>,
    /// The motif the Find tab is looking for: bases, or residues when
    /// `find_protein` is set.
    pub find_query: Signal<String>,
    pub find_protein: Signal<bool>,
    pub find_mismatches: Signal<usize>,
    /// Primers stored in the file we loaded (SnapGene keeps them there).
    pub saved_primers: Signal<Vec<SavedPrimer>>,
    /// The file on disk the construct on screen was opened from, when Ori
    /// knows it — only the desktop Open dialog tells it. Saving then offers
    /// that file's own name, in that file's folder. Anything else that puts a
    /// construct on screen (a drop, a sample, a paste, an assembly) clears it.
    pub source: Signal<Option<std::path::PathBuf>>,
    /// The constructs this browser keeps. Deliberately *not* cleared by
    /// `open` or `close`: a library outlives the file on screen, the way the
    /// staged assembly fragments do.
    pub library: Signal<Library>,
    /// False until the stored library has been read back, so an empty library
    /// on the first frame is never written over a full one on disk.
    pub library_ready: Signal<bool>,
    /// What happened to the constructs in the library, and who says they did
    /// it. Kept beside the library rather than inside it because the library
    /// is a file other tools read and the history is a separate one.
    pub history: Signal<History>,
    /// The same guard as `library_ready`, for the same reason, and separate
    /// because the two files are stored and can fail independently.
    pub history_ready: Signal<bool>,
    /// The name that goes on a revision. Typed by the user and verified by
    /// nobody — with no server there is nobody to verify it against. It is a
    /// label that tells a colleague who to go and ask.
    pub author: Signal<String>,
    pub error: Signal<Option<String>>,
    /// Bumped on every load (not on edits): keys the map so edits keep zoom.
    pub doc: Signal<u64>,
    /// Bumped to ask the map to go back to the whole molecule. A counter
    /// rather than a flag: two resets in a row are two events, and the map
    /// clears nothing afterwards.
    pub reset_view: Signal<u64>,
    pub undo: Signal<Vec<Rc<Plasmid>>>,
    pub redo: Signal<Vec<Rc<Plasmid>>>,
    /// Edited since load/export.
    pub dirty: Signal<bool>,
    /// What the molecule looked like when it was last loaded or saved, as a
    /// fingerprint. `None` means nothing on disk matches it at all (an
    /// assembly we built).
    ///
    /// This used to be the undo *depth*, which is wrong in a way that loses
    /// work: undo once and make some different edit, and the depth matches
    /// again while the molecule does not, so Ori calls it saved and the close
    /// guard lets it go without a word. Comparing the molecule itself cannot
    /// drift like that, and still lets undoing back to the loaded state stop
    /// calling itself edited.
    pub clean_mark: Signal<Option<u64>>,
    /// One-line message after an edit ("Inserted 6 bp · trimmed: tet").
    pub notice: Signal<Option<String>>,
    /// Every open construct, in tab order. `docs[current]` is the one on
    /// screen, and its entry is a snapshot from the last time it was
    /// switched away from — written, never read, while it is live. See
    /// `tabs.rs`.
    pub docs: Signal<Vec<tabs::Shelved>>,
    pub current: Signal<usize>,
    pub sites: Memo<Rc<SiteTable>>,
    pub orfs: Memo<Rc<Vec<Orf>>>,
    pub primer_hits: Memo<Rc<Vec<BindingSite>>>,
    pub find_hits: Memo<Rc<Vec<Match>>>,
}

/// Shortest motif worth searching for: below this nearly every sequence
/// matches, so the hit list says nothing. Protein is lower because three
/// residues already pin nine bases.
/// Whether these bytes are a team file rather than a plain set of
/// constructs — that is, whether any record in them is a revision.
///
/// Sniffed from the text rather than from the file's name, because the name
/// is whatever the person who put it on the drive called it, and getting
/// this wrong resurrects everything a colleague deleted.
fn data_is_a_team_file(data: &[u8]) -> bool {
    // The tag only ever appears at the start of a DEFINITION value, and a
    // substring search over a few hundred kilobytes is nothing next to
    // parsing the file twice to find out.
    data.windows(TEAM_MARK.len()).any(|w| w == TEAM_MARK)
}

const TEAM_MARK: &[u8] = b"DEFINITION  ori-rev|";

/// How many revisions this browser keeps.
///
/// A whole plasmid per revision is a few kilobytes, and browser storage is
/// a handful of megabytes shared with everything else, so this cannot grow
/// without end. `History::trim` drops the oldest detail first and never the
/// last copy of a construct, so the limit costs resolution rather than
/// safety — and the history file a team keeps on their drive has no limit
/// at all.
pub const HISTORY_LIMIT: usize = 200;

pub const MIN_FIND_DNA: usize = 4;
pub const MIN_FIND_AA: usize = 3;

/// The query as the searcher will read it: bases, or residues.
pub fn find_needle(query: &str, protein: bool) -> Vec<u8> {
    if protein {
        query.bytes().filter(|b| b.is_ascii_alphabetic() || *b == b'*').map(|b| b.to_ascii_uppercase()).collect()
    } else {
        ori_core::dna::clean(query.as_bytes())
    }
}

impl Ori {
    /// The chosen host, falling back to the default rather than failing: a
    /// name that no longer resolves is a bug, not something to make the user
    /// deal with.
    pub fn host(&self) -> &'static Host {
        Host::by_name(*self.host.read()).unwrap_or_else(Host::ecoli)
    }

    pub fn load(self, data: &[u8], name: &str) {
        self.load_from(data, name, None, false, None);
    }

    /// Open one of the bundled samples under the name on the button that
    /// opened it.
    ///
    /// The records are shipped verbatim — accession, references and all — so
    /// their LOCUS is the database's name for the molecule (`XXU13853`) and
    /// not the one anybody asked for. That was a curiosity while one
    /// construct was open and the button was still on screen; with a tab
    /// strip it is the whole label, and picking between `XXU13853` and
    /// `SYNPUC19CV` is picking between two things you did not click on.
    ///
    /// Only the display name changes. The file on disk is untouched, the
    /// DEFINITION and ACCESSION lines still say which record this is, and a
    /// file somebody opens themselves is still called what their file calls
    /// it — Ori renames nothing it was not the one to name.
    pub fn load_sample(self, name: &str, data: &[u8]) {
        self.load_from(data, &format!("{name}.gb"), None, false, Some(name));
    }

    /// `load`, into a tab of its own. Nothing on screen is replaced, so
    /// nothing is asked.
    pub fn load_beside(self, data: &[u8], name: &str) {
        self.load_from(data, name, None, true, None);
    }

    /// `load`, remembering the file on disk it came from (`source`) when
    /// there is one. The file is read and parsed *before* anything is asked,
    /// so a file that can't be opened never costs a question — let alone the
    /// edits on screen.
    fn load_from(
        mut self,
        data: &[u8],
        name: &str,
        from: Option<std::path::PathBuf>,
        beside: bool,
        call_it: Option<&str>,
    ) {
        match Plasmid::parse(data, name) {
            Ok(mut p) => {
                if let Some(n) = call_it {
                    p.name = n.to_string();
                }
                // A SnapGene file also carries the primers the author saved,
                // which `open` would otherwise clear.
                let primers = snapgene::saved_primers(data);
                let notice = match Format::of(data) {
                    Format::SnapGene => {
                        let mut s =
                            format!("Imported {name} from SnapGene · {} feature(s)", p.features.len());
                        if !primers.is_empty() {
                            s += &format!(" · {} saved primer(s)", primers.len());
                        }
                        Some(s)
                    }
                    // Bare bases state no topology, so say which one was assumed
                    // rather than letting it decide the reading frames in silence.
                    Format::Bases => Some(format!(
                        "Loaded {} bases as a linear sequence · if it's a plasmid, click “linear” above to close it",
                        p.len()
                    )),
                    _ => None,
                };
                let what = p.name.clone();
                let place = move |mut ori: Ori| {
                    // Said with the path when Ori knows it, so the person can
                    // see which copy of a construct they are looking at.
                    let notice = match (&from, notice) {
                        (Some(f), Some(n)) => Some(format!("{n} · {}", f.display())),
                        (Some(f), None) => Some(format!("Opened {}", f.display())),
                        (None, n) => n,
                    };
                    if beside {
                        ori.open_beside(p, false, notice);
                    } else {
                        ori.open(p, false, notice);
                    }
                    ori.saved_primers.set(primers);
                    ori.source.set(from);
                    // The primers and the path arrived after `open`, so the
                    // shelf copy is written again with them on it.
                    ori.remember();
                };
                // A new tab replaces nothing, so there is nothing to ask.
                if beside {
                    place(self);
                } else {
                    self.replace_then(&what, place);
                }
            }
            Err(e) => self.error.set(Some(format!("Couldn't open {name}: {e}"))),
        }
    }

    /// Open a file through the desktop Open dialog. Unlike a drop or the web's
    /// file picker, this knows where the file lives, so Ori says so and the
    /// next Save starts there, under the same name.
    #[cfg(feature = "desktop")]
    pub fn open_dialog(self) {
        self.open_dialog_into(false);
    }

    /// The same dialog, into a tab of its own.
    #[cfg(feature = "desktop")]
    pub fn open_dialog_beside(self) {
        self.open_dialog_into(true);
    }

    #[cfg(feature = "desktop")]
    fn open_dialog_into(mut self, beside: bool) {
        spawn(async move {
            match save::pick_file().await {
                // `load_from` reports its own failures, asks before replacing
                // unsaved edits, and only a file that actually opens becomes
                // the source.
                Ok(Some(f)) => self.load_from(&f.bytes, &f.name, Some(f.path), beside, None),
                Ok(None) => {}
                Err(e) => self.error.set(Some(format!("Couldn't open the file ({e})."))),
            }
        });
    }

    /// Show a plasmid we built ourselves (an assembly), which has never been
    /// saved, so it starts dirty. Staged assembly fragments are kept: that's
    /// how a fragment from one file gets combined with another.
    pub fn open(mut self, p: Plasmid, dirty: bool, notice: Option<String>) {
        self.linear_view.set(!p.circular);
        self.plasmid.set(Some(Rc::new(p)));
        self.selection.set(None);
        self.hover.set(None);
        self.digest_set.set(vec![]);
        self.primer_query.set(String::new());
        self.find_query.set(String::new());
        self.saved_primers.set(vec![]);
        self.source.set(None);
        self.error.set(None);
        self.undo.set(vec![]);
        self.redo.set(vec![]);
        self.notice.set(notice);
        // A file we parsed is on disk as it stands; one we built never was.
        let mark = (!dirty).then(|| fingerprint(self.plasmid.peek().as_deref().unwrap()));
        self.clean_mark.set(mark);
        self.set_dirty(dirty);
        let d = *self.doc.peek();
        self.doc.set(d + 1);
        // The shelf always holds an entry for what is on screen, so a first
        // open has a tab and the tab strip can count honestly.
        self.remember();
    }

    /// Back to the start screen.
    ///
    /// Unsaved edits are confirmed first, for the same reason closing the tab
    /// is (see [`Ori::set_dirty`]): going home drops the edited sequence and
    /// the undo history with it, and a misplaced click on the wordmark
    /// shouldn't be able to throw away an afternoon's work.
    ///
    /// Staged assembly fragments are deliberately kept. They already survive
    /// opening another file — that's how a fragment from one plasmid gets
    /// combined with the next — and coming back to the start screen to open
    /// the other half of an assembly is exactly that journey.
    pub fn home(self) {
        // Every tab, not only the one on screen: Home means the start
        // screen, and leaving an edited construct open behind it would be a
        // window that says nothing is open while something unsaved is.
        self.close_all();
    }

    /// Do `then` — something that takes the construct on screen away — but if
    /// it has unsaved edits, ask first, and do nothing unless the answer is
    /// yes. With nothing unsaved it runs at once, exactly as if unguarded.
    ///
    /// Every way a construct leaves the screen goes through here: opening a
    /// file (the Open button, a drop, a sample), opening one from the library,
    /// restoring a revision, the assembled plasmid, and Home. Closing the
    /// window has its own guard (`onbeforeunload` on the web, `closing.rs` on
    /// the desktop). `next` names what would replace it, for the question;
    /// empty means nothing does.
    pub fn replace_then(self, next: &str, then: impl FnOnce(Ori) + 'static) {
        if !*self.dirty.peek() {
            then(self);
            return;
        }
        let here = self.plasmid.peek().as_ref().map(|p| p.name.clone()).unwrap_or_default();
        let question = if next.is_empty() {
            format!("Leave {here}? Its unsaved edits will be lost.")
        } else if next == here {
            // Another copy under the same name — a file opened again, the
            // library's copy, an older revision.
            format!("Replace {here} with the other copy? The unsaved edits on screen will be lost.")
        } else {
            format!("Open {next} in place of {here}? The unsaved edits to {here} will be lost.")
        };
        self.ask(question, then);
    }

    /// Ask a yes/no question and do `then` only on yes.
    ///
    /// Shared with closing a tab (`tabs.rs`), which is the same promise in a
    /// different place: nothing that can lose an edit happens without being
    /// asked, and one answer means one thing everywhere.
    pub fn ask(self, question: String, then: impl FnOnce(Ori) + 'static) {
        spawn(async move {
            // The question goes down the channel, not into the script, so a
            // name with a quote in it can't break the script.
            let ev = document::eval(
                r#"
                const q = await dioxus.recv();
                return window.confirm(q);
                "#,
            );
            let _ = ev.send(question);
            if ev.join::<bool>().await.unwrap_or(false) {
                then(self);
            }
        });
    }

    fn close(mut self) {
        self.plasmid.set(None);
        self.selection.set(None);
        self.hover.set(None);
        self.digest_set.set(vec![]);
        self.primer_query.set(String::new());
        self.find_query.set(String::new());
        self.saved_primers.set(vec![]);
        self.error.set(None);
        self.notice.set(None);
        self.undo.set(vec![]);
        self.redo.set(vec![]);
        self.clean_mark.set(None);
        // Clears the beforeunload guard too: there is nothing left to lose.
        self.set_dirty(false);
        let d = *self.doc.peek();
        self.doc.set(d + 1);
    }

    pub fn select(mut self, s: Sel) {
        self.selection.set(Some(s));
    }

    /// Drop the highlight. A click on empty map, or Escape.
    pub fn clear_selection(mut self) {
        self.selection.set(None);
    }

    /// Ctrl+F: show the Find panel and put the cursor in its box.
    ///
    /// The focus is done from JS a frame later, because the input does not
    /// exist until the panel this just switched to has rendered.
    pub fn open_find(mut self) {
        self.tab.set(Tab::Find);
        document::eval(
            r##"requestAnimationFrame(() => {
                 const i = document.querySelector("#find-query");
                 if (i) { i.focus(); i.select(); }
               });"##,
        );
    }

    /// Ctrl+A: the whole molecule as a selection.
    ///
    /// A region rather than a cursor, so Copy, the details card and
    /// "add as a fragment" all work on it the way they do for anything
    /// else that was selected by hand.
    pub fn select_everything(self) {
        let Some(p) = self.plasmid.peek().clone() else { return };
        if p.is_empty() {
            return;
        }
        self.select(Sel::Region { start: 0, end: p.len(), label: "whole molecule".into() });
    }

    /// Ctrl+C with nothing highlighted in the page: the selected bases,
    /// read 5′→3′ on their own strand, which is what the details card's
    /// Copy DNA button gives.
    pub fn copy_selection(self) {
        let Some(p) = self.plasmid.peek().clone() else { return };
        let Some(sel) = self.selection.peek().clone() else { return };
        let Some(r) = resolve(&p, &sel) else { return };
        let top = p.subseq(r.start, r.end);
        let seq = if r.strand == Strand::Reverse { ori_core::dna::revcomp(&top) } else { top };
        if seq.is_empty() {
            return;
        }
        copy_to_clipboard(&String::from_utf8_lossy(&seq));
    }

    /// Recompute "edited" by comparing the molecule with the one that was
    /// loaded or saved, rather than from the fact that something happened.
    /// Undoing back to that molecule leaves nothing to save, and saying
    /// "edited" there means warning about work that doesn't exist.
    fn refresh_dirty(self) {
        let now = self.plasmid.peek().as_deref().map(fingerprint);
        let clean = *self.clean_mark.peek();
        self.set_dirty(match (now, clean) {
            (Some(now), Some(clean)) => now != clean,
            // Nothing open is nothing to lose; a molecule with no saved
            // counterpart always counts as unsaved.
            (None, _) => false,
            (Some(_), None) => true,
        });
    }

    fn set_dirty(mut self, d: bool) {
        self.dirty.set(d);
        // Warn before closing the browser tab with unsaved edits — in *any*
        // open construct, not only the one on screen. A window closing over
        // an edited tab nobody was looking at loses exactly as much work.
        let d = d || self.any_dirty();
        document::eval(if d {
            "window.onbeforeunload = e => { e.preventDefault(); return ''; }"
        } else {
            "window.onbeforeunload = null"
        });
    }

    /// Apply a sequence edit as one undoable step. The inserted bases (if any)
    /// become the new selection.
    pub fn edit(mut self, what: &str, f: impl FnOnce(&mut Plasmid) -> Result<EditReport, EditError>) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        let mut p = (*old).clone();
        match f(&mut p) {
            Ok(r) => {
                let mut msg = what.to_string();
                if !r.removed.is_empty() {
                    msg += &format!(" · removed: {}", r.removed.join(", "));
                }
                if !r.trimmed.is_empty() {
                    msg += &format!(" · trimmed: {}", r.trimmed.join(", "));
                }
                let (len, circular) = (p.len(), p.circular);
                self.commit(old, p);
                let (s, e) = r.inserted;
                // Inserted bases stay selected; a deletion leaves a cursor
                // where the bases were, so the next insert goes there.
                self.selection.set(Some(if e > s {
                    Sel::Region { start: s, end: e, label: "Inserted".into() }
                } else {
                    Sel::Cursor(cursor_after_edit(s, len, circular))
                }));
                self.notice.set(Some(msg));
            }
            Err(e) => self.notice.set(Some(format!("Couldn't edit: {e}"))),
        }
    }

    /// Apply a substitution-only edit as one undoable step.
    ///
    /// The sequence keeps its length, so every coordinate in sight — the
    /// selection's included — is still valid afterwards. That is why, unlike
    /// [`Ori::edit`], this leaves the selection alone: what was selected still
    /// is, and a codon rewrite shouldn't throw away the CDS you were looking at.
    pub fn mutate(mut self, what: &str, f: impl FnOnce(&mut Plasmid) -> Result<EditReport, EditError>) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        let mut p = (*old).clone();
        match f(&mut p) {
            Ok(_) => {
                self.commit(old, p);
                self.notice.set(Some(what.to_string()));
            }
            Err(e) => self.notice.set(Some(format!("Couldn't edit: {e}"))),
        }
    }

    /// Turn a circular plasmid so that `at` becomes base 1.
    ///
    /// Not an edit — the same molecule comes out — but it moves every
    /// coordinate in it, so it goes through the undo history like one. The
    /// selection is dropped rather than moved: it was a range of numbers, and
    /// those numbers now mean other bases.
    pub fn rotate_to(mut self, at: usize) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        match ori_core::orient::rotate(&old, at) {
            Ok(p) => {
                let name = p.name.clone();
                self.commit(old, p);
                self.selection.set(None);
                self.notice.set(Some(format!("{name} now starts at what was base {}", at + 1)));
            }
            Err(e) => self.error.set(Some(format!("Couldn't turn it: {e}"))),
        }
    }

    /// Read the other strand as the top one.
    pub fn flip_strands(mut self) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        let p = ori_core::orient::flip(&old);
        let (name, n) = (p.name.clone(), p.len());
        self.commit(old, p);
        self.selection.set(None);
        self.notice.set(Some(format!(
            "{name} reverse-complemented · {n} bp, features and strands with it"
        )));
    }

    /// Switch the molecule between circular and linear.
    ///
    /// This is not the map's ◯/— toggle, which only decides how the same
    /// molecule is *drawn*. Topology decides what can run through the origin,
    /// and so which enzyme sites, ORFs and reading frames exist at all — which
    /// is why a pasted sequence, whose topology nobody stated, needs a way to
    /// say so rather than a view that merely looks right.
    ///
    /// Going linear, a feature that ran through the origin has nowhere to go:
    /// it is clipped at the end of the sequence and the notice names it, the
    /// way an edit reports what it trimmed.
    pub fn set_topology(mut self, circular: bool) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        if old.circular == circular {
            return;
        }
        let mut msg = format!("Now {}", if circular { "circular" } else { "linear" });
        if !circular {
            let mut clipped: Vec<&str> = old
                .features
                .iter()
                .filter(|f| f.end <= f.start)
                .map(|f| f.label.as_str())
                .collect();
            clipped.dedup();
            if !clipped.is_empty() {
                msg += &format!(" · clipped at the end: {}", clipped.join(", "));
            }
        }
        self.annotate(&msg, move |p| {
            p.circular = circular;
            if !circular {
                let n = p.len();
                for f in &mut p.features {
                    if f.end <= f.start {
                        f.end = n;
                    }
                }
            }
            None
        });
        // The drawing follows the molecule; the map's toggle can still override.
        self.linear_view.set(!circular);
    }

    /// Change annotations only (sequence untouched), as one undoable step.
    pub fn annotate(mut self, what: &str, f: impl FnOnce(&mut Plasmid) -> Option<Sel>) {
        let Some(old) = self.plasmid.peek().clone() else { return };
        let mut p = (*old).clone();
        let sel = f(&mut p);
        self.commit(old, p);
        self.selection.set(sel);
        self.notice.set(Some(what.to_string()));
    }

    fn commit(mut self, old: Rc<Plasmid>, new: Plasmid) {
        self.undo.write().push(old);
        self.redo.write().clear();
        self.plasmid.set(Some(Rc::new(new)));
        self.hover.set(None);
        self.refresh_dirty();
    }

    /// Keep the drawing honest across an undo or redo.
    ///
    /// [`Ori::set_topology`] changes `linear_view` as well as the molecule,
    /// and that half used to survive an undo: undoing circular→linear put the
    /// molecule back and left the map drawn as a line, so the title bar said
    /// "circular" over a straight map and the undo looked like it had done
    /// nothing.
    ///
    /// The view follows only when the step being undone actually changed the
    /// topology. The map's ◯/— toggle is a deliberate override — unrolling a
    /// circular plasmid to read it shouldn't be thrown away by an undo of some
    /// unrelated edit — so every other step leaves the drawing alone.
    fn follow_topology(mut self, from: &Plasmid, to: &Plasmid) {
        if from.circular != to.circular {
            self.linear_view.set(!to.circular);
        }
    }

    pub fn undo(mut self) {
        let Some(prev) = self.undo.write().pop() else { return };
        if let Some(cur) = self.plasmid.peek().clone() {
            self.follow_topology(&cur, &prev);
            self.redo.write().push(cur);
        }
        self.plasmid.set(Some(prev));
        self.selection.set(None);
        self.notice.set(Some("Undone".into()));
        self.refresh_dirty();
    }

    pub fn redo(mut self) {
        let Some(next) = self.redo.write().pop() else { return };
        if let Some(cur) = self.plasmid.peek().clone() {
            self.follow_topology(&cur, &next);
            self.undo.write().push(cur);
        }
        self.plasmid.set(Some(next));
        self.selection.set(None);
        self.notice.set(Some("Redone".into()));
        self.refresh_dirty();
    }

    /// Save the construct on screen: a download on the web, a Save dialog on
    /// the desktop.
    pub fn export(self, format: SaveAs) {
        self.export_then(format, |_| {});
    }

    /// `export`, then `after` — but only once a file has really been written.
    /// A cancelled Save dialog or a failed write never runs it, which is what
    /// lets "save, then close" (`closing.rs`) close only when nothing is lost.
    #[cfg_attr(not(feature = "desktop"), allow(dead_code))]
    pub fn export_then(self, format: SaveAs, after: impl FnOnce(Ori) + 'static) {
        let Some(p) = self.plasmid.peek().clone() else { return };
        // A construct opened from a file is saved under that file's own name
        // by default ("my construct v2.gb", not its LOCUS name); otherwise the
        // name comes from the sequence.
        let opened = self.source.peek().as_ref().and_then(|f| f.file_stem()).map(|s| s.to_string_lossy().to_string());
        let stem = opened.unwrap_or_else(|| file_stem(&p.name));
        let ext = match format {
            SaveAs::GenBank => "gb",
            SaveAs::Fasta => "fasta",
            SaveAs::SnapGene => "dna",
        };
        let file = format!("{stem}.{ext}");
        let payload = match format {
            SaveAs::GenBank => save::Payload::Text(ori_core::genbank::to_genbank(&p)),
            SaveAs::Fasta => save::Payload::Text(ori_core::genbank::to_fasta(&p)),
            // The primers a SnapGene file came with go back into it, so opening
            // a .dna and saving it again doesn't quietly drop them.
            SaveAs::SnapGene => save::Payload::Bytes(snapgene::to_snapgene(
                &p,
                &self.saved_primers.peek(),
                &|kind: &str| feature_color(kind).to_string(),
            )),
        };
        // The file holds the molecule as it was at the click, so that is what
        // counts as saved — even if the person goes on editing while a Save
        // dialog is open, in which case the edits made meanwhile stay unsaved.
        let saved_mark = fingerprint(&p);
        self.offer(file, payload, String::new(), move |mut ori| {
            if format != SaveAs::Fasta {
                // This history position is now the one on disk, so undoing
                // away from it and back again is tracked from here. FASTA
                // deliberately doesn't count: it carries no annotations, so
                // saving one doesn't mean the edits are safe. GenBank and
                // SnapGene both carry them. A cancelled dialog never gets
                // here, so the edits are never marked safe without a file.
                ori.clean_mark.set(Some(saved_mark));
                ori.refresh_dirty();
            }
            after(ori);
        });
    }

    /// Save a file the person asked for, then say where it went. `on_saved`
    /// runs only if it was saved: not on a cancelled dialog, not on a failed
    /// write. `detail` is appended to the notice (" · 3 construct(s)").
    pub fn offer(mut self, name: String, payload: save::Payload, detail: String, on_saved: impl FnOnce(Ori) + 'static) {
        spawn(async move {
            match save::save(name.clone(), payload).await {
                Ok(Some(saved)) => {
                    on_saved(self);
                    self.notice.set(Some(format!("{}{detail}", saved.describe())));
                }
                Ok(None) => {}
                Err(e) => self.error.set(Some(format!("Couldn't save {name} ({e})."))),
            }
        });
    }

    /// Put the construct on screen into the library.
    pub fn library_add(mut self) {
        let Some(p) = self.plasmid.peek().clone() else { return };
        let outcome = self.library.write().add((*p).clone());
        let msg = match &outcome {
            Added::New(n) => format!("Saved {n} to the library"),
            Added::AlreadyThere(n) => format!("{n} is in the library already, exactly as it is here"),
            // Said in full, because the alternative — overwriting a
            // colleague's construct — is the thing this refused to do.
            Added::Renamed { asked, used } => {
                format!("The library already has a different {asked}, so this went in as {used}")
            }
        };
        // The snapshot is taken from the library rather than from the screen:
        // `add` may have given it a different name, and the history has to
        // record what the library actually holds.
        let stored = self.library.peek().get(outcome.name()).cloned();
        if let Some(stored) = stored {
            let verb = if matches!(outcome, Added::AlreadyThere(_)) { Verb::Edited } else { Verb::Added };
            self.record_revision(|h, who| h.record(who, "", verb, &stored));
        }
        self.persist_library();
        self.notice.set(Some(msg));
    }

    /// Save the construct on screen *over* the one of that name in the
    /// library.
    ///
    /// `library_add` deliberately never overwrites, because in a shared
    /// library the thing already there may be a colleague's. But a person
    /// editing their own construct has to be able to save it, and without
    /// this the only route was to remove and re-add, which reads as a
    /// deletion in the history and loses the thread. So overwriting is a
    /// separate, explicitly-asked-for action — and what makes it safe to
    /// offer at all is that the version it replaces is kept as a revision.
    pub fn library_update(mut self) {
        let Some(p) = self.plasmid.peek().clone() else { return };
        let p = (*p).clone();
        let name = p.name.clone();
        let replaced = self.library.write().replace(&name, p.clone());
        self.record_revision(move |h, who| h.record(who, "", Verb::Edited, &p));
        self.persist_library();
        let msg = if replaced {
            format!("Updated {name} in the library · the version before this is in History")
        } else {
            format!("Saved {name} to the library")
        };
        self.notice.set(Some(msg));
    }

    /// Open a construct from the library. It came from a file once, but this
    /// copy hasn't been saved anywhere the user chose, so it opens clean:
    /// the library *is* where it lives.
    pub fn library_open(self, name: &str) {
        let Some(p) = self.library.peek().get(name).cloned() else { return };
        let n = p.len();
        let name = name.to_string();
        self.replace_then(&name.clone(), move |ori| {
            ori.open(p, false, Some(format!("Opened {name} from the library · {n} bp")));
        });
    }

    /// Take a construct out of the library. Nothing else is touched: if it is
    /// the one on screen, it stays on screen.
    pub fn library_remove(mut self, name: &str) {
        let gone = self.library.write().remove(name);
        if let Some(gone) = gone {
            // Recorded with what it was, which is the whole reason a removal
            // is survivable: `history_restore` hands this snapshot back.
            self.record_revision(move |h, who| {
                h.record_removal(who, "", &gone);
                true
            });
            self.persist_library();
            self.notice.set(Some(format!("Removed {name} from the library · you can put it back from History")));
        }
    }

    /// Put a construct back as it was at some earlier revision.
    ///
    /// It goes back into the library *and* onto the screen, because somebody
    /// restoring something wants to look at it, and because leaving the
    /// edited version on screen over a restored library entry is the kind of
    /// quiet disagreement that gets one of them saved over the other.
    pub fn history_restore(self, index: usize) {
        let Some(rev) = self.history.peek().revisions().get(index).cloned() else { return };
        // Asked before anything changes: refusing must leave the library
        // as it was too, or the restored entry and the edited construct on
        // screen would disagree — the quiet kind that gets one saved over
        // the other.
        let what = rev.restore().name.clone();
        self.replace_then(&what, move |ori| ori.history_restore_now(rev));
    }

    fn history_restore_now(mut self, rev: ori_core::history::Revision) {
        let p = rev.restore();
        let (name, n) = (p.name.clone(), p.len());
        let replaced = self.library.write().replace(&name, p.clone());
        let snapshot = p.clone();
        self.record_revision(move |h, who| h.record(who, "", Verb::Restored, &snapshot));
        self.persist_library();
        self.open(p, false, None);
        let what = if replaced { "over the one in the library" } else { "into the library" };
        self.notice.set(Some(format!("Restored {name} {what} · {n} bp, as it was {}", rev.day())));
    }

    /// Record a revision, then stamp it with the browser's clock and save.
    ///
    /// The closure runs now and returns whether it wrote anything; the time
    /// is filled in a tick later, because the clock is only reachable through
    /// an `eval` and waiting for it would let two quick changes be recorded
    /// out of order. See `History::stamp_from`.
    fn record_revision(mut self, f: impl FnOnce(&mut History, &str) -> bool) {
        let who = self.author.peek().clone();
        let from = self.history.peek().len();
        if !f(&mut self.history.write(), &who) {
            return;
        }
        spawn(async move {
            let at = document::eval("return new Date().toISOString()").join::<String>().await.unwrap_or_default();
            {
                let mut h = self.history.write();
                h.stamp_from(from, &at);
                // Bounded so that a browser's storage cannot be filled by a
                // long afternoon's work. `trim` drops detail, never the last
                // copy of anything — see its doc comment.
                h.trim(HISTORY_LIMIT);
            }
            self.persist_history();
        });
    }

    /// Keep the history (see `kept`). The same contract as `persist_library`,
    /// and deliberately a separate slot and a separate readiness flag: one of
    /// the two failing must not silence the other.
    pub fn persist_history(mut self) {
        if !*self.history_ready.peek() {
            return;
        }
        let text = self.history.peek().to_genbank();
        spawn(async move {
            if let Err(err) = kept::write(kept::Slot::History, text).await {
                // Said once and plainly: in a browser the usual cause is a
                // full quota, and the answer either way is to export rather
                // than to keep working and hope.
                self.error.set(Some(format!(
                    "The history couldn't be saved {} ({err}). Export it from the Library tab before closing Ori.",
                    kept::WHERE
                )));
            }
        });
    }

    /// Remember who is working, for the revisions from here on.
    pub fn set_author(mut self, who: &str) {
        self.author.set(who.trim().to_string());
        let who = who.trim().to_string();
        // A name that isn't kept costs a retype next time, nothing more, so a
        // failure here is not worth interrupting anybody for.
        spawn(async move {
            let _ = kept::write(kept::Slot::Author, who).await;
        });
    }

    /// Merge a team file — somebody else's library *and* their history —
    /// into this browser's.
    ///
    /// This is the whole of "two people, one library": they put the file
    /// where the team already keeps things, everybody syncs with it, and
    /// `sync::merge` converges. Nothing is uploaded and no server is
    /// involved; the sharing is the drive's job, which the team already
    /// solved.
    pub fn team_sync(mut self, data: &[u8], name: &str) {
        let theirs = match TeamFile::from_file(data, name) {
            Ok(t) => t,
            Err(e) => {
                self.error.set(Some(format!("Couldn't read {name}: {e}")));
                return;
            }
        };
        // Cloned out and put back rather than held open: `merge` needs both
        // at once, and a panic between two live signal borrows would leave
        // the library and the history disagreeing about what happened.
        let (mut library, mut history) = (self.library.peek().clone(), self.history.peek().clone());
        let report = sync::merge(&mut library, &mut history, theirs);
        history.trim(HISTORY_LIMIT);
        self.library.set(library);
        self.history.set(history);
        self.persist_library();
        self.persist_history();

        let mut msg = format!("{name}: {}", report.summary());
        // The one outcome the user has to do something about: two copies
        // nothing could choose between, both kept. Named, because "1 kept
        // both ways" leaves them hunting for which.
        for (name, parked) in &report.kept_both {
            msg += &format!(" · {name} and theirs disagreed, so theirs is here as {parked}");
        }
        self.notice.set(Some(msg));
    }

    /// Save the library and its history as one team file.
    pub fn team_export(self) {
        let file = TeamFile::new(self.library.peek().clone(), self.history.peek().clone());
        let (constructs, revisions) = (file.library.len(), file.history.len());
        if constructs == 0 && revisions == 0 {
            return;
        }
        self.offer(
            "ori-team.gb".into(),
            save::Payload::Text(file.to_genbank()),
            format!(" · {constructs} construct(s), {revisions} revision(s)"),
            |_| {},
        );
    }

    /// Add every construct in a file to the library, which is how a team
    /// library made elsewhere gets picked up.
    pub fn library_merge(mut self, data: &[u8], name: &str) {
        // A team file dropped on "Add a file…" is not a folder of constructs
        // and must not be treated as one: adding its records would ignore
        // the history that says which copy is newer, and would quietly
        // resurrect everything the other person had deleted. The file says
        // which it is, so the user does not have to.
        if data_is_a_team_file(data) {
            self.team_sync(data, name);
            return;
        }
        // Bound rather than matched in place: the arms need to read the
        // library back to snapshot what went in, and a `match` on
        // `self.library.write()` holds the borrow for the whole statement.
        let merged = self.library.write().merge_file(data, name);
        match merged {
            Ok(outcomes) => {
                let new = outcomes.iter().filter(|o| matches!(o, Added::New(_))).count();
                let known = outcomes.iter().filter(|o| matches!(o, Added::AlreadyThere(_))).count();
                let renamed = outcomes.iter().filter(|o| matches!(o, Added::Renamed { .. })).count();
                let mut msg = format!("Read {} construct(s) from {name}: {new} new", outcomes.len());
                if known > 0 {
                    msg += &format!(", {known} already here");
                }
                if renamed > 0 {
                    msg += &format!(", {renamed} renamed to avoid overwriting");
                }
                // Every construct that actually went in gets a revision, so
                // that "where did this come from?" has an answer later. The
                // ones already here unchanged do not: `record` ignores them
                // anyway, and a file re-read twice should not grow the
                // history by a page.
                let names: Vec<String> = outcomes.iter().map(|o| o.name().to_string()).collect();
                let added: Vec<Plasmid> = names.iter().filter_map(|n| self.library.peek().get(n).cloned()).collect();
                self.record_revision(move |h, who| {
                    let mut any = false;
                    for p in &added {
                        any |= h.record(who, "", Verb::Imported, p);
                    }
                    any
                });
                self.notice.set(Some(msg));
            }
            Err(e) => {
                self.error.set(Some(format!("Couldn't read {name}: {e}")));
                return;
            }
        }
        self.persist_library();
    }

    /// Save the whole library as one multi-record GenBank file — the thing a
    /// team puts on a shared drive.
    pub fn library_export(self) {
        let lib = self.library.peek();
        if lib.is_empty() {
            return;
        }
        let (n, text) = (lib.len(), lib.to_genbank());
        drop(lib);
        self.offer("ori-library.gb".into(), save::Payload::Text(text), format!(" · {n} construct(s)"), |_| {});
    }

    /// Keep the library (see `kept`).
    ///
    /// A failure here means the user's library is only in memory and would be
    /// lost on closing — that is an error to put in front of them, not a line
    /// in the console.
    pub fn persist_library(mut self) {
        // Until the stored library has been read back, writing would save an
        // empty one over it.
        if !*self.library_ready.peek() {
            return;
        }
        // The text is taken now, not when the task runs, so each save writes
        // the library as it was at the change that asked for it.
        let text = self.library.peek().to_genbank();
        spawn(async move {
            if let Err(err) = kept::write(kept::Slot::Library, text).await {
                self.error.set(Some(format!(
                    "The library couldn't be saved {} ({err}). It is still open here — export it to a file before closing Ori.",
                    kept::WHERE
                )));
            }
        });
    }
}

/// What the toolbar saves as.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SaveAs {
    GenBank,
    Fasta,
    SnapGene,
}

/// A molecule's identity, for telling "this is what was saved" from "this is
/// something else". Everything a file would carry goes in; the selection and
/// the view do not, because saving and reopening would not bring them back.
fn fingerprint(p: &Plasmid) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    p.name.hash(&mut h);
    p.description.hash(&mut h);
    p.circular.hash(&mut h);
    p.seq.hash(&mut h);
    for f in &p.features {
        f.kind.hash(&mut h);
        f.label.hash(&mut h);
        f.start.hash(&mut h);
        f.end.hash(&mut h);
        match f.strand {
            Strand::Forward => 0u8,
            Strand::Reverse => 1,
            Strand::None => 2,
        }
        .hash(&mut h);
        f.qualifiers.hash(&mut h);
    }
    h.finish()
}

pub fn use_ori() -> Ori {
    use_context::<Ori>()
}

/// A resolved selection: what to highlight and show in the details panel.
pub struct Region {
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    pub label: String,
    pub kind: String,
    /// Translate in the details panel (CDS / ORF).
    pub coding: bool,
}

pub fn resolve(p: &Plasmid, sel: &Sel) -> Option<Region> {
    match sel {
        Sel::Feature(i) => p.features.get(*i).map(|f| Region {
            start: f.start,
            end: f.end,
            strand: f.strand,
            label: f.label.clone(),
            kind: f.kind.clone(),
            coding: f.kind == "CDS",
        }),
        Sel::Orf(o) => Some(Region {
            start: o.start,
            end: o.end,
            strand: o.strand,
            label: format!("ORF ({} aa)", o.aa_len),
            kind: "ORF".into(),
            coding: true,
        }),
        Sel::Site { enzyme, site_start } => {
            let e = Enzyme::by_name(enzyme)?;
            Some(Region {
                start: *site_start,
                end: (site_start + e.site.len()) % p.len().max(1),
                strand: Strand::None,
                label: format!("{} site", e.name),
                kind: "restriction site".into(),
                coding: false,
            })
        }
        Sel::Region { start, end, label } => Some(Region {
            start: *start,
            end: *end,
            strand: Strand::None,
            label: label.clone(),
            kind: "region".into(),
            coding: false,
        }),
        // No bases. `region_len` would read start == end as the whole circle.
        Sel::Cursor(_) => None,
    }
}

/// Fill colour by feature kind. One hue per role, held to a narrow band of
/// lightness and saturation so no single feature shouts on the map and white
/// label text stays readable on all of them. Deliberately muted, like an
/// annotated figure in a paper rather than a set of UI accent colours.
pub fn feature_color(kind: &str) -> &'static str {
    match kind {
        "CDS" | "gene" | "mRNA" => "#4878a6",                        // dusty blue
        "promoter" | "regulatory" | "enhancer" => "#4f8a5b",         // sage
        "terminator" | "polyA_signal" => "#a8503c",                  // brick
        "rep_origin" | "oriT" => "#b4842c",                          // ochre
        "primer_bind" => "#6f5b45",                                   // taupe
        "protein_bind" | "misc_binding" | "RBS" => "#3f8481",        // teal
        "repeat_region" | "LTR" | "mobile_element" => "#86568f",     // plum
        "sig_peptide" | "mat_peptide" => "#6a6fa0",                  // slate violet
        _ => "#8d887c",                                               // warm grey
    }
}

/// 1-based, inclusive coordinates for display (what biologists expect).
pub fn fmt_range(start: usize, end: usize) -> String {
    format!("{}..{}", start + 1, if end == 0 { 0 } else { end })
}

pub fn strand_symbol(s: Strand) -> &'static str {
    match s {
        Strand::Forward => "→",
        Strand::Reverse => "←",
        Strand::None => "·",
    }
}

/// Indices of features worth drawing: drop tiny ones unless asked, and drop
/// `gene` features duplicated by a CDS over the same span (common in NCBI files).
pub fn visible_features(p: &Plasmid, show_small: bool) -> Vec<usize> {
    p.features
        .iter()
        .enumerate()
        .filter(|(_, f)| show_small || p.region_len(f.start, f.end) >= 20)
        .filter(|(_, f)| {
            !(f.kind == "gene"
                && p.features.iter().any(|g| g.kind == "CDS" && g.start == f.start && g.end == f.end))
        })
        .map(|(i, _)| i)
        .collect()
}

/// Copy text to the clipboard.
///
/// The text goes down the eval channel rather than into the script, so there
/// is nothing to escape and nothing to strip. The previous version filtered
/// everything but letters and digits out — fine for bare sequence, but it
/// would quietly mangle anything with punctuation in it, a FASTA record
/// included.
pub fn copy_to_clipboard(text: &str) {
    let ev = document::eval(
        r#"
        const text = await dioxus.recv();
        await navigator.clipboard.writeText(text);
        "#,
    );
    let _ = ev.send(text.to_string());
}

/// A filename stem from a sequence name: safe on every filesystem.
pub fn file_stem(name: &str) -> String {
    let stem: String =
        name.chars().map(|c| if c.is_alphanumeric() || "-_.".contains(c) { c } else { '_' }).collect();
    if stem.is_empty() { "sequence".into() } else { stem }
}

#[component]
fn App() -> Element {
    let plasmid = use_signal(|| None::<Rc<Plasmid>>);
    // Start where inference does, so a frame the Assembly tab talks about is
    // never missing from the ORF list (ori_core::domesticate::MIN_INFERRED_AA).
    let min_orf_aa = use_signal(|| ori_core::domesticate::MIN_INFERRED_AA);
    let primer_query = use_signal(String::new);
    let find_query = use_signal(String::new);
    let find_protein = use_signal(|| false);
    let find_mismatches = use_signal(|| 0usize);

    let sites = use_memo(move || {
        Rc::new(match &*plasmid.read() {
            Some(p) => enzymes::find_all(&p.seq, p.circular),
            None => vec![],
        })
    });
    let orfs = use_memo(move || {
        let min = min_orf_aa();
        Rc::new(match &*plasmid.read() {
            Some(p) => orf::find_orfs(&p.seq, p.circular, min),
            None => vec![],
        })
    });
    let primer_hits = use_memo(move || {
        let q = ori_core::dna::clean(primer_query.read().as_bytes());
        Rc::new(match &*plasmid.read() {
            Some(p) if q.len() >= 10 => primer::find_binding_sites(p, &q, q.len().min(15), q.len()),
            _ => vec![],
        })
    });

    let find_hits = use_memo(move || {
        let needle = find_needle(&find_query.read(), find_protein());
        let mm = find_mismatches();
        Rc::new(match &*plasmid.read() {
            Some(p) if find_protein() && needle.len() >= MIN_FIND_AA => {
                find::find_protein(&p.seq, p.circular, &needle)
            }
            Some(p) if !find_protein() && needle.len() >= MIN_FIND_DNA => {
                find::find_dna(&p.seq, p.circular, &needle, mm)
            }
            _ => vec![],
        })
    });

    let ori = use_context_provider(|| Ori {
        plasmid,
        selection: Signal::new(None),
        hover: Signal::new(None),
        tab: Signal::new(Tab::Features),
        enzyme_filter: Signal::new(EnzymeFilter::Unique),
        show_orfs: Signal::new(false),
        min_orf_aa,
        show_small: Signal::new(false),
        digest_set: Signal::new(vec![]),
        host: Signal::new(Host::ecoli().name),
        assembly: Signal::new(AssemblyState::default()),
        primer_query,
        find_query,
        find_protein,
        find_mismatches,
        saved_primers: Signal::new(vec![]),
        source: Signal::new(None),
        library: Signal::new(Library::new()),
        library_ready: Signal::new(false),
        history: Signal::new(History::new()),
        history_ready: Signal::new(false),
        author: Signal::new(String::new()),
        linear_view: Signal::new(false),
        error: Signal::new(None),
        doc: Signal::new(0),
        reset_view: Signal::new(0),
        undo: Signal::new(vec![]),
        redo: Signal::new(vec![]),
        dirty: Signal::new(false),
        clean_mark: Signal::new(None),
        notice: Signal::new(None),
        docs: Signal::new(vec![]),
        current: Signal::new(0),
        sites,
        orfs,
        primer_hits,
        find_hits,
    });
    use_context_provider(protein::ProteinModel::new);

    // The library kept from last time (see `kept`). Reading it is the only
    // thing that may set `library_ready`, and nothing is written back before
    // that flag is up — otherwise the first render would save an empty
    // library over a full one.
    use_future(move || async move {
        let mut ori = ori;
        let text = match kept::read(kept::Slot::Library).await {
            Ok(text) => text,
            // Unreadable (blocked storage, private mode, a file that isn't
            // text or can't be opened). `library_ready` stays down, so
            // nothing will be written over whatever is actually in there.
            Err(why) => {
                ori.error.set(Some(format!(
                    "The library kept {} couldn't be read ({why}). The library here starts empty and won't be saved; export it to a file to keep it.",
                    kept::WHERE
                )));
                return;
            }
        };

        if !text.trim().is_empty() {
            match Library::from_file(text.as_bytes(), "library") {
                // Anything added in the moment before this landed is kept:
                // the stored library is the base and what is already in
                // memory goes into it, rather than being replaced by it.
                // `add` never overwrites, so neither side can lose an entry.
                Ok((mut lib, _)) => {
                    let pending: Vec<_> = ori.library.peek().entries().to_vec();
                    let raced = !pending.is_empty();
                    for p in pending {
                        lib.add(p);
                    }
                    ori.library.set(lib);
                    if raced {
                        ori.library_ready.set(true);
                        ori.persist_library();
                        return;
                    }
                }
                // Keep the unreadable text where it is rather than replacing
                // it with an empty library: it is the only copy, and a person
                // can still get it out. That means not raising
                // `library_ready` either, or the next change would overwrite
                // the very thing being preserved.
                Err(e) => {
                    ori.error.set(Some(format!(
                        "The library kept {} couldn't be read ({e}), so it has been left exactly as it is and nothing here will overwrite it.",
                        kept::WHERE
                    )));
                    return;
                }
            }
        }
        ori.library_ready.set(true);
    });

    // The history, read on the same terms as the library: the flag that
    // permits writing goes up only when the stored copy has been read back,
    // and a failed read leaves it down for good rather than letting an empty
    // history be saved over the only record of what happened.
    use_future(move || async move {
        let mut ori = ori;
        // The name first, and on its own: a name that can't be read costs a
        // retype, and must not stop the history from loading.
        if let Ok(who) = kept::read(kept::Slot::Author).await {
            let who = who.trim();
            if !who.is_empty() {
                ori.author.set(who.to_string());
            }
        }
        let text = match kept::read(kept::Slot::History).await {
            Ok(text) => text,
            Err(why) => {
                ori.error.set(Some(format!(
                    "The history kept {} couldn't be read ({why}). Changes from here on won't be recorded; the library itself is unaffected.",
                    kept::WHERE
                )));
                return;
            }
        };

        if !text.trim().is_empty() {
            match History::from_file(text.as_bytes(), "history") {
                Ok(stored) => {
                    // Anything recorded in the moment before this landed is
                    // merged in rather than replaced, the same race the
                    // library has. `merge` is a union, so neither side loses.
                    let pending = ori.history.peek().clone();
                    let raced = !pending.is_empty();
                    let mut h = stored;
                    h.merge(pending);
                    ori.history.set(h);
                    if raced {
                        ori.history_ready.set(true);
                        ori.persist_history();
                        return;
                    }
                }
                Err(e) => {
                    ori.error.set(Some(format!(
                        "The history kept {} couldn't be read ({e}), so it has been left exactly as it is and nothing here will overwrite it.",
                        kept::WHERE
                    )));
                    return;
                }
            }
        }
        ori.history_ready.set(true);
    });

    // Shareable demo links: ?sample=puc19, ?sample=pLKO.1-puro, and so on
    // for anything in SAMPLES. Matched against the table rather than against
    // a second list of names, which is how `?sample=` would otherwise come
    // to know about fewer samples than the start screen offers.
    use_future(move || async move {
        let search = document::eval("return window.location.search").join::<String>().await.unwrap_or_default();
        let Some(asked) = search.split("sample=").nth(1) else { return };
        let asked: String = asked.chars().take_while(|c| *c != '&' && *c != '#').collect();
        if let Some((name, bytes, _)) = sample_named(asked.trim()) {
            ori.load_sample(name, bytes);
        }
    });

    // The shortcuts people arrive with. Escape and Ctrl+F are let through
    // while typing — Escape to get out of the field, Ctrl+F because the
    // thing it focuses may already have focus — and everything else is
    // ignored there, so Ctrl+A in the paste box still selects the text in
    // the box rather than the whole molecule.
    //
    // Deliberately not bound: Ctrl+W and Ctrl+Tab. A browser takes both
    // before the page sees them and `preventDefault` does not stop it, so
    // binding them would work in the desktop window and quietly close the
    // browser tab on the web. Alt+1…9 is the tab switch instead, which no
    // browser claims on Windows or Linux.
    use_future(move || async move {
        let mut keys = document::eval(
            r#"
            document.addEventListener("keydown", e => {
                const t = e.target;
                const typing = t && (t.tagName === "INPUT" || t.tagName === "TEXTAREA" || t.tagName === "SELECT");
                if (e.key === "Escape") { if (typing) { t.blur(); } dioxus.send("clear"); return; }
                const k = e.key.toLowerCase();
                if (e.altKey && !e.ctrlKey && !e.metaKey && k >= "1" && k <= "9") {
                    e.preventDefault();
                    dioxus.send("tab" + k);
                    return;
                }
                if (!(e.ctrlKey || e.metaKey)) return;
                if (k === "f") { e.preventDefault(); dioxus.send("find"); return; }
                if (typing) return;
                if (k === "z" && !e.shiftKey) { e.preventDefault(); dioxus.send("undo"); }
                else if (k === "y" || (k === "z" && e.shiftKey)) { e.preventDefault(); dioxus.send("redo"); }
                else if (k === "s") { e.preventDefault(); dioxus.send("save"); }
                else if (k === "o") { e.preventDefault(); dioxus.send("open"); }
                else if (k === "a") { e.preventDefault(); dioxus.send("all"); }
                else if (k === "c") {
                    // Only when nothing is selected in the page itself:
                    // a copy of highlighted text is what the key is for.
                    const sel = window.getSelection();
                    if (sel && String(sel).length > 0) return;
                    e.preventDefault();
                    dioxus.send("copy");
                }
            });
            await new Promise(() => {});
            "#,
        );
        while let Ok(k) = keys.recv::<String>().await {
            match k.as_str() {
                "undo" => ori.undo(),
                "redo" => ori.redo(),
                "save" => ori.export(SaveAs::GenBank),
                "open" => pick_a_file(ori),
                "clear" => ori.clear_selection(),
                "find" => ori.open_find(),
                "all" => ori.select_everything(),
                "copy" => ori.copy_selection(),
                rest => {
                    if let Some(n) = rest.strip_prefix("tab").and_then(|d| d.parse::<usize>().ok()) {
                        ori.switch_to(n - 1);
                    }
                }
            }
        }
    });

    let mut dragging = use_signal(|| false);
    #[cfg(feature = "desktop")]
    use_hook(fit_window);
    let csp = use_hook(ori_core::privacy::content_security_policy);

    rsx! {
        document::Title { "Ori · plasmid editor" }
        // Where the page may send anything: its own origin and the hosts in
        // `ori_core::privacy::OUTSIDE_HOSTS`, enforced by the browser. A policy
        // can only tighten once in place, so this goes in first and stays.
        document::Meta { http_equiv: "Content-Security-Policy", content: csp }
        document::Stylesheet { href: CSS }
        div {
            class: if dragging() { "app dragging" } else { "app" },
            ondragover: move |e| {
                e.prevent_default();
                dragging.set(true);
            },
            ondragleave: move |_| dragging.set(false),
            ondrop: move |e| {
                e.prevent_default();
                dragging.set(false);
                let files = e.files();
                spawn(async move {
                    if let Some(f) = files.into_iter().next() {
                        match f.read_bytes().await {
                            Ok(b) => ori.load(&b, &f.name()),
                            Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                        }
                    }
                });
            },
            Header {}
            menu::MenuBar {}
            tabs::TabStrip {}
            // Renders nothing visible once a construct is open: it is there
            // so File ▸ Join sequencing reads has an input to click, the
            // same one the start screen offers.
            if ori.plasmid.read().is_some() {
                JoinReads {}
            }
            CloseGuardIfDesktop {}
            if let Some(msg) = ori.error.read().clone() {
                div { class: "error", "{msg}" }
            }
            if ori.plasmid.read().is_some() {
                main { class: "workspace",
                    section { class: "map-pane",
                        map::PlasmidMap {}
                        Notice {}
                        seqview::SeqView {}
                        details::Details {}
                    }
                    aside { class: "side-pane", panels::Panels {} }
                }
            } else {
                Welcome {}
            }
        }
    }
}

/// Asks before the desktop window closes over unsaved edits (`closing.rs`).
/// The browser does the same with `onbeforeunload`, so on the web it's nothing.
#[component]
fn CloseGuardIfDesktop() -> Element {
    #[cfg(feature = "desktop")]
    return rsx! { closing::CloseGuard {} };
    #[cfg(not(feature = "desktop"))]
    return rsx! {};
}

#[component]
fn Header() -> Element {
    let ori = use_ori();
    let info = ori.plasmid.read().as_ref().map(|p| {
        let gc = ori_core::dna::gc_fraction(&p.seq) * 100.0;
        (p.name.clone(), p.len(), p.circular, gc)
    });
    let loaded = info.is_some();
    let (can_undo, can_redo, dirty) = (!ori.undo.read().is_empty(), !ori.redo.read().is_empty(), *ori.dirty.read());
    rsx! {
        header { class: "topbar",
            // The wordmark is the way home, the way it is on most sites. On the
            // start screen it is already home, so it stays a plain heading
            // rather than a button that does nothing.
            if loaded {
                button {
                    class: "brand",
                    title: "Home — back to the start screen",
                    onclick: move |_| ori.home(),
                    span { class: "logo", "◯" }
                    span { "Ori" }
                }
            } else {
                div { class: "brand",
                    span { class: "logo", "◯" }
                    span { "Ori" }
                }
            }
            if let Some((name, len, circular, gc)) = info {
                div { class: "seqinfo",
                    strong { "{name}" }
                    if dirty {
                        span { class: "dirty", title: "Unsaved edits (Ctrl+S saves GenBank)", "● edited" }
                    }
                    span { "{len} bp" }
                    // Not decoration: topology decides what can run through the
                    // origin, so a pasted sequence needs this to be settable.
                    button {
                        class: "link topology",
                        title: if circular {
                            "Circular — click to make it linear. This is the molecule, not just how it's drawn: it decides what can run through the origin."
                        } else {
                            "Linear — click to make it circular. This is the molecule, not just how it's drawn: it decides what can run through the origin."
                        },
                        onclick: move |_| ori.set_topology(!circular),
                        if circular { "circular" } else { "linear" }
                    }
                    span { "GC {gc:.1}%" }
                }
            }
            div { class: "actions",
                if loaded {
                    button {
                        class: "ghost icon",
                        title: "Home — back to the start screen",
                        "aria-label": "Home",
                        onclick: move |_| ori.home(),
                        "⌂"
                    }
                    div { class: "btn-group",
                        button {
                            class: "ghost icon",
                            title: "Undo (Ctrl+Z)",
                            disabled: !can_undo,
                            onclick: move |_| ori.undo(),
                            "↶"
                        }
                        button {
                            class: "ghost icon",
                            title: "Redo (Ctrl+Shift+Z)",
                            disabled: !can_redo,
                            onclick: move |_| ori.redo(),
                            "↷"
                        }
                    }
                    div { class: "btn-group",
                        button {
                            class: if dirty { "primary" } else { "ghost" },
                            title: "{save::VERB} as GenBank (Ctrl+S)",
                            onclick: move |_| ori.export(SaveAs::GenBank),
                            "Save .gb"
                        }
                        button {
                            class: "ghost",
                            title: "{save::VERB} as FASTA",
                            onclick: move |_| ori.export(SaveAs::Fasta),
                            "FASTA"
                        }
                        button {
                            class: "ghost",
                            title: "{save::VERB} as a SnapGene file",
                            onclick: move |_| ori.export(SaveAs::SnapGene),
                            ".dna"
                        }
                    }
                }
                OpenButton {}
                if loaded {
                    OpenBesideButton {}
                }
                button { class: "ghost", onclick: move |_| ori.load_sample("pUC19", PUC19), "pUC19" }
                button { class: "ghost", onclick: move |_| ori.load_sample("pBR322", PBR322), "pBR322" }
            }
        }
    }
}

/// Open another construct without putting this one away.
///
/// It lives beside Open rather than on the tab strip, because the strip
/// only appears once there are two constructs and the way to get a second
/// one cannot be behind having one. It appears only with something already
/// open: on the start screen, "open a file" is the same act.
#[component]
fn OpenBesideButton() -> Element {
    let ori = use_ori();
    #[cfg(feature = "desktop")]
    return rsx! {
        button {
            class: "ghost icon",
            title: "Open another construct in a new tab, keeping this one",
            "aria-label": "Open another construct in a new tab",
            onclick: move |_| ori.open_dialog_beside(),
            "+"
        }
    };
    #[cfg(not(feature = "desktop"))]
    rsx! {
        label {
            class: "button ghost icon open-beside",
            title: "Open another construct in a new tab, keeping this one",
            "+"
            input {
                r#type: "file",
                accept: ".dna,.gb,.gbk,.genbank,.gbff,.ape,.fa,.fasta,.fna,.fas,.txt,.seq",
                multiple: true,
                style: "display:none",
                onchange: move |e| {
                    let files = e.files();
                    spawn(async move {
                        // Several files chosen at once become several tabs,
                        // which is the whole point of the button.
                        for f in files.into_iter() {
                            match f.read_bytes().await {
                                Ok(b) => ori.load_beside(&b, &f.name()),
                                Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                            }
                        }
                    });
                },
            }
        }
    }
}

/// Ask for a file to open, from wherever the asking happened.
///
/// The desktop app has a dialog of its own (`open_dialog`, which learns the
/// file's path). A browser can only open its picker in answer to a click on an
/// `<input type=file>`, so the one the Open button already carries is clicked
/// for it — a second, hidden input would be a second thing to keep in step.
pub fn pick_a_file(ori: Ori) {
    #[cfg(feature = "desktop")]
    {
        let _ = &ori;
        ori.open_dialog();
    }
    #[cfg(not(feature = "desktop"))]
    {
        let _ = &ori;
        document::eval(
            r#"
            const el = document.querySelector(".open-file input[type=file]");
            if (el) { el.click(); }
            "#,
        );
    }
}

/// Put the map back to the whole molecule, drawn as it really is. The map owns
/// the zoom and pan, so it listens for this rather than being reached into.
pub fn reset_the_view(ori: Ori) {
    let circular = ori.plasmid.peek().as_ref().is_some_and(|p| p.circular);
    ori.linear_view.clone().set(!circular);
    // Bound first: the peek's borrow lives to the end of the statement, so
    // reading and writing one signal in a single line aborts the process.
    let next = *ori.reset_view.peek() + 1;
    ori.reset_view.clone().set(next);
}

#[component]
fn OpenButton() -> Element {
    let ori = use_ori();
    // The desktop app asks with a native Open dialog, which knows the file's
    // path; a browser's file picker only ever hands over the name.
    #[cfg(feature = "desktop")]
    return rsx! {
        button { class: "primary", onclick: move |_| ori.open_dialog(), "Open file…" }
    };
    #[cfg(not(feature = "desktop"))]
    rsx! {
        label { class: "button primary open-file",
            "Open file…"
            input {
                r#type: "file",
                accept: ".dna,.gb,.gbk,.genbank,.gbff,.ape,.fa,.fasta,.fna,.fas,.txt,.seq",
                style: "display:none",
                onchange: move |e| {
                    let files = e.files();
                    spawn(async move {
                        if let Some(f) = files.into_iter().next() {
                            match f.read_bytes().await {
                                Ok(b) => ori.load(&b, &f.name()),
                                Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                            }
                        }
                    });
                },
            }
        }
    }
}

/// The welcome screen's promise, in the words that are true where Ori runs.
#[cfg(not(feature = "desktop"))]
const WELCOME_LEDE: &str = "Drop a SnapGene (.dna), GenBank or FASTA file anywhere on this page. Everything runs in your browser: your sequences never leave your computer.";
#[cfg(feature = "desktop")]
const WELCOME_LEDE: &str = "Open or drop a SnapGene (.dna), GenBank or FASTA file. Everything runs on this computer: your sequences never leave it.";

#[component]
fn Welcome() -> Element {
    let ori = use_ori();
    let mut pasted = use_signal(String::new);
    rsx! {
        div { class: "welcome",
            h1 { "Plasmid maps, digests and primers." }
            p { class: "lede",
                "{WELCOME_LEDE}"
            }
            div { class: "welcome-actions",
                OpenButton {}
                span { class: "muted", "or try" }
                // Each one says what it is for on hover, because "pLKO.1-puro"
                // means nothing to somebody who has not used it and a row of
                // five such names is a row of five dead ends.
                for (name , bytes , what) in SAMPLES.iter() {
                    button {
                        key: "{name}",
                        class: "ghost",
                        title: "{what}",
                        onclick: move |_| ori.load_sample(name, bytes),
                        "{name}"
                    }
                }
            }
            div { class: "paste",
                textarea {
                    placeholder: "…or paste a raw DNA sequence",
                    rows: "5",
                    value: "{pasted}",
                    oninput: move |e| pasted.set(e.value()),
                }
                button {
                    class: "primary",
                    disabled: pasted.read().trim().is_empty(),
                    onclick: move |_| ori.load(pasted.read().as_bytes(), "pasted_sequence"),
                    "Load sequence"
                }
            }
            JoinReads {}
            div { class: "welcome-features",
                for (title , body) in [
                    (
                        "Files",
                        "SnapGene .dna, GenBank and FASTA, including features that run through the origin, saved primers and topology.",
                    ),
                    (
                        "Map and bases",
                        "A circular or linear map above the sequence itself: both strands, cut sites and translations, kept in step.",
                    ),
                    (
                        "Cloning",
                        "Enzymes, ORFs, primer Tm, digests, and Gibson or Golden Gate assembly with the junctions checked.",
                    ),
                ]
                {
                    div { class: "wf-card", key: "{title}",
                        strong { "{title}" }
                        p { class: "muted small-text", "{body}" }
                    }
                }
            }
        }
    }
}

/// "I have the traces, and no file to check them against."
///
/// Every other way Ori reads sequencing back needs the construct on screen,
/// because the question is whether the tube matches the design. This is the
/// case where there is no design: a plasmid somebody sent, a stock with no
/// file, an insert whose paperwork is lost. So it belongs on the start
/// screen, beside opening a file and pasting a sequence — those are the three
/// ways a molecule gets into Ori, and until now the third one was missing.
///
/// What comes out is an ordinary construct with the evidence annotated on
/// it: where each read sat, the stretches one read reached, and every base
/// the reads disagreed about. That is deliberate. A contig looks exactly
/// like a deposited sequence — same map, same translations, same digest —
/// and the single thing that makes it different is that nothing has checked
/// it, so that difference is put on the molecule where it cannot be missed
/// and where it survives being saved.
#[component]
fn JoinReads() -> Element {
    let ori = use_ori();
    // With a construct open this renders only the input, hidden, so
    // File ▸ Join sequencing reads can click it. The words below are an
    // introduction, and somebody who already has a molecule open has had it.
    let welcoming = ori.plasmid.read().is_none();
    rsx! {
        div { class: if welcoming { "join-reads" } else { "join-reads tucked-away" },
            label { class: "linklike",
                if welcoming {
                    "…or join sequencing reads into the sequence they came from"
                }
                input {
                    r#type: "file",
                    accept: ".ab1,.abi,.fasta,.fa,.seq,.txt",
                    multiple: true,
                    style: "display:none",
                    onchange: move |e| {
                        let files = e.files();
                        spawn(async move {
                            let mut reads = Vec::new();
                            let mut refused = Vec::new();
                            for f in files.into_iter() {
                                let name = f.name();
                                match f.read_bytes().await {
                                    Err(err) => refused.push(format!("{name} ({err})")),
                                    Ok(bytes) => match verify_panel::read_one(&bytes, &name) {
                                        Ok((r, _)) => reads.push(r),
                                        Err(why) => refused.push(format!("{name} ({why})")),
                                    },
                                }
                            }
                            join_reads(ori, reads, refused);
                        });
                    },
                }
            }
            if welcoming {
                p { class: "muted small-text",
                    "For a tube with no file: Ori joins the reads where they overlap and marks what only one "
                    "read reached. A contig is not a verified sequence — nothing independent has checked it."
                }
            }
        }
    }
}

/// Join a pile of reads and open the result.
///
/// Kept out of the component so the decisions are in one readable place:
/// which contig is opened, what the person is told, and what is *not* hidden
/// from them — the reads that joined nothing and the files that could not be
/// read are in the same sentence as the answer.
fn join_reads(mut ori: Ori, reads: Vec<ori_core::verify::Read>, refused: Vec<String>) {
    let mut said = Vec::new();
    if !refused.is_empty() {
        said.push(format!("Couldn't read {}.", refused.join(", ")));
    }
    if reads.is_empty() {
        ori.error.set(Some(
            said.first().cloned().unwrap_or_else(|| "No reads in those files.".into()),
        ));
        return;
    }
    let assembled = contig::assemble(&reads);
    said.insert(0, assembled.summary());
    let Some(c) = assembled.contigs.first() else {
        ori.error.set(Some(said.join(" ")));
        return;
    };
    if assembled.contigs.len() > 1 {
        // Say which one is on screen. The others are not opened, and
        // pretending the longest is the whole answer is how a contig gets
        // mistaken for a molecule.
        said.push("The longest is open; the rest are not.".into());
    }
    // The grouping the plate view already uses, so a pile of `A1_T7.ab1`
    // files names the contig after the colony rather than after one trace.
    //
    // Grouped over *this contig's* reads and not the whole pile, which the
    // browser check caught: a stray file in the folder joined nothing and
    // still named the construct after itself, because its own name sorted
    // first. A sequence must be named after what it was made of.
    let mine: Vec<ori_core::verify::Read> = c
        .reads
        .iter()
        .filter_map(|p| reads.iter().find(|r| r.name == p.name))
        .cloned()
        .collect();
    let name = colonies::group(&mine)
        .first()
        .map(|g| g.name.clone())
        .filter(|n| !n.is_empty())
        .unwrap_or_else(|| "contig".to_string());
    let p = c.to_plasmid(&name);
    // A disagreement is one base, and the feature list hides features under
    // 20 bp by default — so the one thing somebody must see here would be
    // behind a checkbox they had no reason to tick.
    if !c.disagreements.is_empty() {
        ori.show_small.set(true);
    }
    let notice = said.join(" ");
    // Beside whatever is open, not over it. Joining reads used to be
    // reachable only from the start screen, and getting back there closed
    // every construct you had — which cost one molecule before tabs and
    // could cost five after. A contig is a molecule arriving, same as a
    // file arriving, so it arrives the same way and asks nothing.
    ori.open_beside(p, true, Some(notice));
}

/// Ask for the trace files, from wherever the person is.
///
/// The same hidden input the start screen uses: one place that reads
/// traces, so the menu and the start screen cannot come to disagree about
/// what a trace file is.
pub fn pick_reads(_ori: Ori) {
    document::eval(
        r#"
        const el = document.querySelector(".join-reads input[type=file]");
        if (el) { el.click(); }
        "#,
    );
}

/// How long a notice nobody needs to act on stays up.
const NOTICE_SECONDS: u32 = 9;

/// Does this notice have to be read rather than merely seen?
///
/// Most say what just happened, which the map already shows — they are a
/// receipt, and a receipt that sits there forever is litter. Two kinds are
/// not: one reporting that annotations were removed or trimmed, because that
/// is a consequence you cannot see by looking at what is left, and one
/// reporting a refusal, because nothing happened and the reason is the whole
/// message. Those wait to be dismissed.
fn notice_sticks(msg: &str) -> bool {
    msg.contains("removed:") || msg.contains("trimmed:") || msg.starts_with("Couldn't")
}

/// Result of the last edit, e.g. "Deleted 1..50 (50 bp) · trimmed: bla".
#[component]
fn Notice() -> Element {
    let mut ori = use_ori();

    // A notice goes by itself unless it is one of the two that mustn't.
    // The counter is what keeps a finished timer from clearing a *newer*
    // notice that arrived while it was still running.
    let mut shown = use_signal(|| 0u64);
    use_effect(move || {
        let Some(msg) = ori.notice.read().clone() else { return };
        let this = *shown.peek() + 1;
        shown.set(this);
        if notice_sticks(&msg) {
            return;
        }
        spawn(async move {
            let _ = document::eval(&format!(
                "await new Promise(r => setTimeout(r, {})); return 1;",
                NOTICE_SECONDS * 1000
            ))
            .join::<i32>()
            .await;
            if *shown.peek() == this {
                ori.notice.set(None);
            }
        });
    });

    let Some(msg) = ori.notice.read().clone() else { return rsx! {} };
    let can_undo = !ori.undo.read().is_empty();
    rsx! {
        div { class: "notice", key: "{msg}",
            span { "{msg}" }
            if can_undo && msg != "Undone" {
                button { class: "link", onclick: move |_| ori.undo(), "Undo" }
            }
            button { class: "link", title: "Dismiss", onclick: move |_| ori.notice.set(None), "✕" }
        }
    }
}


#[cfg(test)]
mod tests {
    use super::*;

    /// Every sample on the start screen has to open, be the molecule it
    /// claims to be, and have something on it worth looking at.
    ///
    /// A bundled file is the one input Ori cannot blame on the user: if a
    /// sample fails to parse, the first thing a new user clicks is an error
    /// message. And a sample with no annotations is a blank map, which is a
    /// worse first impression than no sample at all — so the features are
    /// counted, not just the bases.
    #[test]
    fn every_sample_opens_and_has_something_on_it() {
        for (name, bytes, what) in SAMPLES {
            let p = Plasmid::parse(bytes, name)
                .unwrap_or_else(|e| panic!("{name} does not open: {e}"));
            assert!(p.len() > 1000, "{name} is {} bases", p.len());
            assert!(p.circular, "{name} is not circular");
            assert!(!what.is_empty(), "{name} does not say what it is for");
            // And the link somebody shares resolves to it.
            assert!(sample_named(&name.to_ascii_lowercase()).is_some(), "{name} is not findable");
        }
        assert!(sample_named("nothing-like-this").is_none());

        // Exactly which samples open with a bare map, pinned rather than
        // described. pUC19's record (L09137) is deposited with nothing but
        // a `source` line, so the most famous plasmid in biology is the one
        // that shows least — found by this test, and now said on the button
        // instead of being discovered by whoever clicks it. If another
        // sample ever turns out bare, or pUC19 stops being, this fails and
        // the text on the button is wrong until somebody fixes it.
        let bare: Vec<&str> = SAMPLES
            .iter()
            .filter(|(_, bytes, _)| {
                let p = Plasmid::parse(bytes, "x").unwrap();
                p.features.iter().filter(|f| !f.label.is_empty()).count() < 3
            })
            .map(|(name, _, _)| *name)
            .collect();
        assert_eq!(bare, ["pUC19"], "which samples open bare has changed");
        assert!(
            SAMPLES.iter().find(|(n, _, _)| *n == "pUC19").unwrap().2.contains("unannotated"),
            "the bare one has to say so on the button"
        );
    }

    /// Deleting the tail of a circle leaves the cursor at base 1, not at a
    /// position one past the end: on a circle those are the same place, and
    /// only one of them is a position the molecule has.
    #[test]
    fn a_cursor_past_the_end_of_a_circle_comes_round_to_the_start() {
        assert_eq!(cursor_after_edit(100, 100, true), 0);
        assert_eq!(cursor_after_edit(250, 100, true), 0);
        // Not past the end: left where it is, on either topology.
        assert_eq!(cursor_after_edit(40, 100, true), 40);
        assert_eq!(cursor_after_edit(40, 100, false), 40);
    }

    /// A linear molecule genuinely has an end, and deleting its last bases
    /// leaves the cursor there — clamped to the length, which is "after the
    /// last base", never beyond it.
    #[test]
    fn a_cursor_at_the_end_of_a_linear_molecule_stays_at_the_end() {
        assert_eq!(cursor_after_edit(100, 100, false), 100);
        assert_eq!(cursor_after_edit(250, 100, false), 100);
    }

    /// A cursor covers no bases, so it has no region. Everything that reads a
    /// selection as DNA — copy, translate, compose, the map's wedge — goes
    /// through `resolve`, and this is the one place that has to say no.
    #[test]
    fn a_cursor_resolves_to_no_region_at_all() {
        let p = Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: b"ACGTACGTAC".to_vec(),
            circular: true,
            features: vec![],
        };
        assert!(resolve(&p, &Sel::Cursor(4)).is_none());
        assert!(resolve(&p, &Sel::Cursor(0)).is_none());
        // A region of the same width as a cursor would be nothing too, but a
        // real one still resolves, which is what keeps the two apart.
        assert!(resolve(&p, &Sel::Region { start: 2, end: 5, label: "r".into() }).is_some());
    }

    /// The rule a notice lives or dies by, stated against the messages Ori
    /// actually writes rather than against invented ones.
    #[test]
    fn a_notice_that_reports_a_consequence_waits_to_be_read() {
        // Lost or shortened annotations: not visible in what is left.
        assert!(notice_sticks("Deleted 600..700 (101 bp) · removed: tet"));
        assert!(notice_sticks("Inserted 6 bp before base 601 · trimmed: bla"));
        // Nothing happened and the reason is the message.
        assert!(notice_sticks("Couldn't edit: can't delete the entire sequence"));
        // Receipts for something the map already shows.
        assert!(!notice_sticks("Deleted 600..700 (101 bp)"));
        assert!(!notice_sticks("Inserted 6 bp before base 601"));
        assert!(!notice_sticks("Undone"));
        assert!(!notice_sticks("Copied 100 bp"));
    }

    #[test]
    fn a_cursor_knows_it_is_one_and_nothing_else_does() {
        assert_eq!(Sel::Cursor(7).cursor(), Some(7));
        assert_eq!(Sel::Feature(0).cursor(), None);
        assert_eq!(Sel::Region { start: 0, end: 3, label: "r".into() }.cursor(), None);
    }
}
