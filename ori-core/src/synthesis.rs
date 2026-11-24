//! Will a gene synthesis vendor make this as written?
//!
//! The step after codon optimisation, and the one that costs a week. You
//! design a construct, paste it into an ordering form, and three days later
//! it comes back as "complex sequence — requires review", or quietly as a
//! quote for twice the price and twice the time. What tripped it is almost
//! always one of a handful of things, every one of them visible in the
//! sequence before it was ever sent:
//!
//! - **A window of extreme GC.** The whole sequence can sit at a comfortable
//!   50% while a hundred bases inside it are at 80%, and it is the window
//!   that fails, not the average. The same hundred bases are what a
//!   polymerase will fight later, so this is worth knowing whoever makes it.
//! - **A long homopolymer.** Ten As in a row is a slippery template for every
//!   polymerase in the process, and the limit for G and C is lower still.
//! - **A long direct repeat.** Two identical stretches are where an assembly
//!   recombines, and a vendor that assembles from oligos cares more about
//!   this than anyone.
//! - **A base that is not a base.** An `N` or an `R` cannot be synthesised at
//!   all: somebody has to decide what it is first.
//!
//! **What this does not do is tell you a vendor will accept it.** It cannot:
//! the limits differ between vendors, move between their service tiers, and
//! change without notice. So the limits are *inputs* with typical defaults
//! ([`Limits`]), the same shape as the annealing temperature in
//! [`crate::pcr`] — a control you set from the quote in front of you, not a
//! number Ori pretends to know. What it does is find the things that commonly
//! block synthesis, say where they are, and let you look at each one.
//!
//! It also does not rewrite anything. Changing a codon to flatten a GC window
//! is [`crate::optimize`]'s and [`crate::silent`]'s business, and doing it
//! silently here would be editing somebody's gene because a threshold they
//! did not choose said so.

use crate::dna;

/// What a vendor will usually make without asking questions.
///
/// Defaults are the middle of what the common suppliers publish for standard
/// (non-"complex") synthesis. They are a starting point to be overridden from
/// whatever the quote in front of you says, not a specification: no vendor is
/// named here, because a named vendor's limits would be out of date by the
/// time anybody read them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Bases per window for the local GC scan.
    pub window: usize,
    /// Acceptable GC over the whole sequence.
    pub gc: (f64, f64),
    /// Acceptable GC in any one window. Wider than the whole-sequence range,
    /// because a short stretch is allowed to be more extreme than an average.
    pub window_gc: (f64, f64),
    /// Longest run of the same base, for A and T.
    pub run_at: usize,
    /// Longest run of the same base, for G and C. Lower: a G run can fold
    /// into a quadruplex, which is a different problem from slipping.
    pub run_gc: usize,
    /// Longest direct repeat allowed, in bases.
    pub repeat: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            window: 50,
            gc: (0.25, 0.70),
            window_gc: (0.20, 0.80),
            run_at: 10,
            run_gc: 6,
            repeat: 20,
        }
    }
}

/// One thing that will give a vendor pause, and where it is.
#[derive(Debug, Clone, PartialEq)]
pub enum Trouble {
    /// A base that is not A, C, G or T. Nobody can make it.
    NotABase { at: usize, base: u8 },
    /// The whole sequence is outside the acceptable GC range.
    WholeGc(f64),
    /// A stretch whose windows are all too rich or all too poor, merged into
    /// one span rather than reported window by window.
    Window { start: usize, end: usize, gc: f64, high: bool },
    /// A run of one base.
    Run { base: u8, start: usize, len: usize },
    /// Two identical stretches, the longer the worse.
    Repeat { first: usize, second: usize, len: usize },
}

impl Trouble {
    /// The bases this is about, as `[start, end)`, for selecting it.
    ///
    /// For a repeat that is the *second* copy: the first is where the
    /// sequence has been before, and the second is the one somebody will
    /// usually change.
    pub fn at(&self) -> (usize, usize) {
        match *self {
            Trouble::NotABase { at, .. } => (at, at + 1),
            Trouble::WholeGc(_) => (0, 0),
            Trouble::Window { start, end, .. } => (start, end),
            Trouble::Run { start, len, .. } => (start, start + len),
            Trouble::Repeat { second, len, .. } => (second, second + len),
        }
    }

    /// How much this matters, highest first: a base that cannot be made at
    /// all, then the sequence-wide verdict, then the local ones by size.
    ///
    /// Size rather than kind, among the local ones, because a 300-base GC
    /// window is a harder problem than a seven-base run of G and nothing
    /// about their categories says so.
    pub fn rank(&self) -> (u8, usize) {
        match *self {
            Trouble::NotABase { .. } => (0, 0),
            Trouble::WholeGc(_) => (1, 0),
            Trouble::Window { start, end, .. } => (2, usize::MAX - end.saturating_sub(start)),
            Trouble::Repeat { len, .. } => (2, usize::MAX - len),
            Trouble::Run { len, .. } => (2, usize::MAX - len),
        }
    }

    /// The sentence a person reads, 1-based as the app counts.
    pub fn line(&self) -> String {
        match *self {
            Trouble::NotABase { at, base } => format!(
                "{} at {} is not a base: a vendor cannot make it until somebody decides what it is.",
                base as char,
                at + 1
            ),
            Trouble::WholeGc(gc) => {
                format!("The whole sequence is {:.0}% GC.", gc * 100.0)
            }
            Trouble::Window { start, end, gc, high } => format!(
                "{} to {} is {:.0}% GC over {} bases — {} for standard synthesis.",
                start + 1,
                end,
                gc * 100.0,
                end - start,
                if high { "too rich" } else { "too poor" }
            ),
            Trouble::Run { base, start, len } => format!(
                "{len} {}s in a row at {} — polymerases slip on runs like that.",
                base as char,
                start + 1
            ),
            Trouble::Repeat { first, second, len } => format!(
                "{len} bases at {} are repeated exactly at {} — an assembly can recombine between them.",
                first + 1,
                second + 1
            ),
        }
    }
}

/// The answer about one sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Check {
    pub len: usize,
    pub gc: f64,
    /// Worst first.
    pub troubles: Vec<Trouble>,
    pub limits: Limits,
}

impl Check {
    /// Nothing here would hold the order up.
    pub fn clean(&self) -> bool {
        self.troubles.is_empty()
    }

    /// Something in here cannot be synthesised at all, whatever the vendor.
    pub fn impossible(&self) -> bool {
        self.troubles.iter().any(|t| matches!(t, Trouble::NotABase { .. }))
    }

    /// The verdict, then a line per trouble.
    ///
    /// The verdict names the limits it used, because the whole point is that
    /// they are a setting: an answer that did not say which numbers it
    /// applied would be the kind of authority this module has no right to.
    pub fn lines(&self) -> Vec<String> {
        let mut out = vec![self.verdict()];
        out.extend(self.troubles.iter().map(Trouble::line));
        out
    }

    /// The first sentence on its own.
    pub fn verdict(&self) -> String {
        if self.len == 0 {
            return "Nothing selected to check.".into();
        }
        if self.impossible() {
            return "This cannot be synthesised as written: part of it is not a sequence yet.".into();
        }
        if self.clean() {
            return format!(
                "{} bases at {:.0}% GC, and nothing here that usually holds up an order.",
                self.len,
                self.gc * 100.0
            );
        }
        format!(
            "{} thing{} here would be reviewed by a vendor working to {:.0}–{:.0}% GC, runs of {}/{} and repeats under {} bases.",
            self.troubles.len(),
            if self.troubles.len() == 1 { "" } else { "s" },
            self.limits.window_gc.0 * 100.0,
            self.limits.window_gc.1 * 100.0,
            self.limits.run_at,
            self.limits.run_gc,
            self.limits.repeat
        )
    }
}

/// Every run of one base at least `min` long.
fn runs(seq: &[u8], limits: &Limits) -> Vec<Trouble> {
    let mut out = vec![];
    let mut i = 0;
    while i < seq.len() {
        let b = seq[i].to_ascii_uppercase();
        let mut j = i + 1;
        while j < seq.len() && seq[j].to_ascii_uppercase() == b {
            j += 1;
        }
        let limit = match b {
            b'G' | b'C' => limits.run_gc,
            _ => limits.run_at,
        };
        if j - i > limit && matches!(b, b'A' | b'C' | b'G' | b'T') {
            out.push(Trouble::Run { base: b, start: i, len: j - i });
        }
        i = j;
    }
    out
}

/// Spans whose every window is too rich, or too poor, merged.
///
/// Merged rather than reported window by window because a 300-base GC-rich
/// stretch is 250 overlapping windows, and 250 lines saying the same thing is
/// not an answer. A merged span's GC is that of the whole span, which is the
/// number somebody would measure if they selected it.
fn windows(seq: &[u8], limits: &Limits) -> Vec<Trouble> {
    let (n, w) = (seq.len(), limits.window);
    if w == 0 || n < w {
        return vec![];
    }
    let is_gc = |b: u8| matches!(b.to_ascii_uppercase(), b'G' | b'C');
    let mut gc = (0..w).filter(|&i| is_gc(seq[i])).count();
    let mut out: Vec<Trouble> = vec![];
    for start in 0..=(n - w) {
        if start > 0 {
            if is_gc(seq[start - 1]) {
                gc -= 1;
            }
            if is_gc(seq[start + w - 1]) {
                gc += 1;
            }
        }
        let f = gc as f64 / w as f64;
        let high = f > limits.window_gc.1;
        let low = f < limits.window_gc.0;
        if !high && !low {
            continue;
        }
        let end = start + w;
        match out.last_mut() {
            // Only merge into a span of the same kind: a sequence can fall
            // from too rich to too poor with no good window between, and
            // calling that one span would describe neither.
            Some(Trouble::Window { end: e, high: h, .. }) if *h == high && *e >= start => {
                *e = end;
            }
            // A new span of the other kind starts where the last one left
            // off, rather than where its window begins. Windows overlap, so
            // without this a rich stretch with a poor dip in it comes back as
            // 6–663 rich, 625–675 poor and 650–1191 rich: three spans
            // covering some of the same bases twice and reading like three
            // separate problems. Each base belongs to the first window that
            // complained about it, and the spans tile.
            Some(Trouble::Window { end: e, .. }) if *e > start => {
                let from = *e;
                if end > from {
                    out.push(Trouble::Window { start: from, end, gc: 0.0, high });
                }
            }
            _ => out.push(Trouble::Window { start, end, gc: 0.0, high }),
        }
    }
    // A tiled span shorter than one window is not a finding: the smallest
    // thing that can be too rich or too poor *is* a window, so a 12-base span
    // is the remainder left when a dip's window was clipped against the
    // region it sits inside. Reporting "664 to 675 is 42% GC over 12 bases"
    // claims something about twelve bases that was never measured about them.
    // Dropped, and the region either side closes over it — which is the
    // truthful summary: the region is rich, dip and all.
    let mut kept: Vec<Trouble> = vec![];
    for t in out {
        let Trouble::Window { start, end, high, .. } = t else { continue };
        if end - start < w {
            continue;
        }
        match kept.last_mut() {
            Some(Trouble::Window { end: e, high: h, .. }) if *h == high && *e >= start => *e = end,
            _ => kept.push(Trouble::Window { start, end, gc: 0.0, high }),
        }
    }
    // Each span's own GC, now that its extent is known.
    for t in &mut kept {
        if let Trouble::Window { start, end, gc, .. } = t {
            *gc = dna::gc_fraction(&seq[*start..*end]);
        }
    }
    kept
}

/// Direct repeats of at least `limits.repeat` bases, longest first.
///
/// Found by hashing every k-mer and extending the first collision, then
/// skipping past what was reported: a 60-base repeat contains forty 20-base
/// repeats, and listing all of them would bury the one fact.
fn repeats(seq: &[u8], limits: &Limits) -> Vec<Trouble> {
    let k = limits.repeat;
    let n = seq.len();
    if k == 0 || n <= k {
        return vec![];
    }
    let mut seen: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    let mut out: Vec<Trouble> = vec![];
    let mut i = 0;
    while i + k <= n {
        let key = &seq[i..i + k];
        match seen.get(key) {
            Some(&first) => {
                // Extend while the two copies agree, which turns the k-mer
                // that collided into the whole repeat.
                let mut len = k;
                while first + len < i && i + len < n && seq[first + len] == seq[i + len] {
                    len += 1;
                }
                out.push(Trouble::Repeat { first, second: i, len });
                i += len; // past the copy just reported
                continue;
            }
            None => {
                seen.insert(key, i);
            }
        }
        i += 1;
    }
    out.sort_by_key(|t| match t {
        Trouble::Repeat { len, .. } => usize::MAX - len,
        _ => 0,
    });
    out
}

/// Check a sequence against the limits a vendor usually works to.
///
/// The sequence is taken as given — not cleaned, not upper-cased away — so
/// that a base which is not a base is *reported* rather than quietly dropped.
/// Everything else is case-insensitive.
pub fn check(seq: &[u8], limits: Limits) -> Check {
    let mut troubles: Vec<Trouble> = seq
        .iter()
        .enumerate()
        .filter(|(_, b)| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        .map(|(at, &base)| Trouble::NotABase { at, base: base.to_ascii_uppercase() })
        .collect();

    let gc = dna::gc_fraction(seq);
    if !seq.is_empty() && (gc < limits.gc.0 || gc > limits.gc.1) {
        troubles.push(Trouble::WholeGc(gc));
    }
    troubles.extend(windows(seq, &limits));
    troubles.extend(runs(seq, &limits));
    troubles.extend(repeats(seq, &limits));
    troubles.sort_by_key(Trouble::rank);

    Check { len: seq.len(), gc, troubles, limits }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sequence with nothing to say about it: about half GC, no long runs,
    /// and — the part that matters here — **no repeats**.
    ///
    /// Generated rather than cycled from a motif. The first version of this
    /// repeated a 50-base string, which is a direct repeat every fifty bases:
    /// the fixture was the very thing the module exists to find, and four
    /// tests failed on their own filler. The same trap caught `screen`'s
    /// fixtures, which is why this is an LCG now.
    fn plain(n: usize) -> Vec<u8> {
        let mut x: u64 = 0x2545_F491_4F6C_DD1D;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[((x >> 33) % 4) as usize]
            })
            .collect()
    }

    /// GC-rich filler, about 83%, and again generated rather than cycled:
    /// `GCGCGC…` is a direct repeat of itself, so a test that planted it to
    /// make a rich window got a rich window *and* five repeats, and the one
    /// it was asking about was no longer the first answer.
    fn rich(n: usize) -> Vec<u8> {
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                b"GGCCGCGCCGAT"[((x >> 33) % 12) as usize]
            })
            .collect()
    }

    /// Put `what` at `at`, and make sure the bases either side do not join in.
    ///
    /// A planted run of nine Gs that happens to land next to a tenth is a run
    /// of ten, and the module is right to say so — but a test asserting the
    /// sentence verbatim then fails for a reason that has nothing to do with
    /// what it is checking. The flanks are forced to A.
    fn plant(seq: &mut Vec<u8>, at: usize, what: &[u8]) {
        seq.splice(at..at + what.len(), what.iter().copied());
        if at > 0 {
            seq[at - 1] = b'A';
        }
        if at + what.len() < seq.len() {
            seq[at + what.len()] = b'A';
        }
    }

    #[test]
    fn an_ordinary_sequence_has_nothing_to_say() {
        let c = check(&plain(400), Limits::default());
        assert!(c.clean(), "{:?}", c.troubles);
        assert!(c.verdict().contains("nothing here that usually holds up an order"), "{}", c.verdict());
    }

    /// The case this module exists for: an average that looks fine over a
    /// window that does not. A vendor reads the window.
    #[test]
    fn a_gc_window_is_found_inside_a_comfortable_average() {
        let mut seq = plain(500);
        let patch = rich(80);
        seq.splice(80..160, patch.iter().copied());
        let c = check(&seq, Limits::default());
        let whole = c.gc;
        assert!((0.45..0.70).contains(&whole), "the average should look fine: {whole:.2}");
        assert!(!c.troubles.iter().any(|t| matches!(t, Trouble::WholeGc(_))), "{:?}", c.troubles);

        let w = c
            .troubles
            .iter()
            .find_map(|t| match t {
                Trouble::Window { start, end, gc, high } => Some((*start, *end, *gc, *high)),
                _ => None,
            })
            .expect("the window should be found");
        assert!(w.3, "it is too rich, not too poor");
        assert!(w.2 > 0.7, "the span's own GC is the span's: {:.2}", w.2);
        // It covers the planted stretch — the window slides, so the span
        // starts before it and ends after it.
        assert!(w.0 <= 80 && w.1 >= 160, "the span is {}..{}", w.0, w.1);
    }

    /// Overlapping windows are one span, not two hundred lines.
    #[test]
    fn a_long_stretch_is_one_span() {
        let seq: Vec<u8> = b"GC".iter().cycle().take(400).copied().collect();
        let c = check(&seq, Limits::default());
        let spans = c.troubles.iter().filter(|t| matches!(t, Trouble::Window { .. })).count();
        assert_eq!(spans, 1, "{:?}", c.troubles);
    }

    /// Rich and poor next to each other are two spans: calling the pair one
    /// span would describe neither, and the fix for each is different.
    #[test]
    fn rich_and_poor_are_not_merged_into_each_other() {
        let mut seq: Vec<u8> = b"GC".iter().cycle().take(150).copied().collect();
        seq.extend(b"AT".iter().cycle().take(150));
        let c = check(&seq, Limits::default());
        let kinds: Vec<bool> = c
            .troubles
            .iter()
            .filter_map(|t| match t {
                Trouble::Window { high, .. } => Some(*high),
                _ => None,
            })
            .collect();
        assert_eq!(kinds.len(), 2, "{:?}", c.troubles);
        assert!(kinds.contains(&true) && kinds.contains(&false));
    }

    #[test]
    fn runs_are_measured_against_their_own_base() {
        let mut seq = plain(300);
        plant(&mut seq, 50, b"GGGGGGGG"); // 8 Gs: over the 6 for G/C
        plant(&mut seq, 150, b"TTTTTTTT"); // 8 Ts: under the 10 for A/T
        let c = check(&seq, Limits::default());
        let found: Vec<(u8, usize)> = c
            .troubles
            .iter()
            .filter_map(|t| match t {
                Trouble::Run { base, len, .. } => Some((*base, *len)),
                _ => None,
            })
            .collect();
        assert!(found.contains(&(b'G', 8)), "{found:?}");
        assert!(!found.iter().any(|(b, _)| *b == b'T'), "eight Ts is within the A/T limit: {found:?}");
    }

    #[test]
    fn a_repeat_is_reported_once_at_its_full_length() {
        let mut seq = plain(400);
        let chunk = b"TTGACCATGCATTGCAGGACCTTAGCAT"; // 28 bases, over the 20 limit
        plant(&mut seq, 40, chunk);
        plant(&mut seq, 300, chunk);
        let c = check(&seq, Limits::default());
        let reps: Vec<(usize, usize, usize)> = c
            .troubles
            .iter()
            .filter_map(|t| match t {
                Trouble::Repeat { first, second, len } => Some((*first, *second, *len)),
                _ => None,
            })
            .collect();
        assert_eq!(reps.len(), 1, "one repeat, not one per k-mer inside it: {reps:?}");
        let (first, second, len) = reps[0];
        // It covers what was planted, and may be a base or two longer at the
        // left end: the planter writes an A either side, so both copies also
        // share that A. Being longer than planted is the detector being
        // right, not drifting.
        assert!(first <= 40 && first + len >= 68, "the first copy is {first}..{}", first + len);
        assert!(second <= 300 && second + len >= 328, "the second copy is {second}..{}", second + len);
        assert_eq!(second - first, 260, "the two copies are where they were put");
        assert!(len >= 28, "reported at its full length: {len}");
    }

    /// An N cannot be made, whatever anybody's limits are, and that outranks
    /// every other complaint.
    #[test]
    fn a_base_that_is_not_a_base_comes_first() {
        let mut seq = plain(100);
        seq[42] = b'N';
        let c = check(&seq, Limits::default());
        assert!(c.impossible());
        assert_eq!(c.troubles[0].at(), (42, 43));
        assert!(c.verdict().contains("not a sequence yet"), "{}", c.verdict());
        assert!(c.troubles[0].line().contains("N at 43"), "{}", c.troubles[0].line());
    }

    /// The limits are the user's, not ours. The same sequence passes or fails
    /// depending on the quote in front of them, and the verdict says which
    /// numbers it used so nobody mistakes it for a law.
    #[test]
    fn the_limits_are_a_setting() {
        let seq: Vec<u8> = b"GCGCGCGCGG".iter().cycle().take(200).copied().collect();
        let strict = check(&seq, Limits::default());
        assert!(!strict.clean());

        let lax = Limits { window_gc: (0.0, 1.0), gc: (0.0, 1.0), run_gc: 20, ..Limits::default() };
        let c = check(&seq, lax);
        // Only the repeat is left, which no GC limit forgives.
        assert!(c.troubles.iter().all(|t| matches!(t, Trouble::Repeat { .. })), "{:?}", c.troubles);

        assert!(strict.verdict().contains("20–80% GC"), "{}", strict.verdict());
        assert!(strict.verdict().contains("runs of 10/6"), "{}", strict.verdict());
    }

    #[test]
    fn nothing_selected_says_so_rather_than_passing() {
        let c = check(b"", Limits::default());
        assert!(c.clean(), "there is nothing wrong with it");
        assert_eq!(c.verdict(), "Nothing selected to check.");
    }

    /// Worst first, so the first line of the answer is the thing to fix.
    #[test]
    fn the_biggest_problem_is_at_the_top() {
        let mut seq = plain(800);
        plant(&mut seq, 10, b"GGGGGGG"); // a 7-base run
        let patch = rich(200);
        plant(&mut seq, 100, &patch); // a 200-base rich window
        let c = check(&seq, Limits::default());
        let first = &c.troubles[0];
        assert!(matches!(first, Trouble::Window { .. }), "{:?}", c.troubles);
        let (s, e) = first.at();
        assert!(e - s > 100, "the span, not the run, is the thing to fix first");
    }

    /// The sentences, read rather than counted.
    #[test]
    fn it_reads_as_english() {
        let mut seq = plain(300);
        plant(&mut seq, 30, b"GGGGGGGGG");
        let c = check(&seq, Limits::default());
        let run = c.troubles.iter().find(|t| matches!(t, Trouble::Run { .. })).unwrap();
        assert_eq!(run.line(), "9 Gs in a row at 31 — polymerases slip on runs like that.");

        let mut two = plain(400);
        let chunk = b"TTGACCATGCATTGCAGGACCTTAGCAT";
        plant(&mut two, 40, chunk);
        plant(&mut two, 300, chunk);
        let r = check(&two, Limits::default());
        let rep = r.troubles.iter().find(|t| matches!(t, Trouble::Repeat { .. })).unwrap();
        assert_eq!(
            rep.line(),
            "33 bases at 39 are repeated exactly at 299 — an assembly can recombine between them."
        );
    }

    /// Real molecules, and the answer is one line each rather than a list.
    ///
    /// pBR322 and pUC19 both carry the pMB1 origin, and the one thing in
    /// either of them a vendor would query is the same 63 bases: the AT-rich
    /// unwinding element the replication machinery needs to melt, at 21% GC.
    /// The two spans are **byte-for-byte identical**, which is the evidence
    /// that what is being found is that element rather than noise — a
    /// threshold that fired on a different stretch in each would be measuring
    /// nothing in particular.
    ///
    /// And `tet`, a real 1,191-base gene, comes back with nothing to say,
    /// which is the other half of the claim: a check that complains about
    /// ordinary sequence is a check nobody will read twice.
    #[test]
    fn a_real_plasmid_flags_its_origin_and_leaves_its_genes_alone() {
        let load = |name: &str| {
            let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
            crate::plasmid::Plasmid::parse(&std::fs::read(path).unwrap(), name).unwrap()
        };
        let (pbr, puc) = (load("pBR322.gb"), load("pUC19.gb"));

        let spans = |p: &crate::plasmid::Plasmid| -> Vec<(usize, usize)> {
            check(&p.seq, Limits::default())
                .troubles
                .iter()
                .map(|t| {
                    assert!(matches!(t, Trouble::Window { high: false, .. }), "{}", t.line());
                    t.at()
                })
                .collect()
        };
        let (a, b) = (spans(&pbr), spans(&puc));
        assert_eq!(a.len(), 1, "one thing to say about pBR322, not a list");
        assert_eq!(b.len(), 1, "and one about pUC19");
        assert_eq!(a[0].1 - a[0].0, 63);
        assert_eq!(
            &pbr.seq[a[0].0..a[0].1],
            &puc.seq[b[0].0..b[0].1],
            "the two plasmids share an origin, so they should be flagged on the same bases"
        );

        let tet = pbr.features.iter().find(|f| f.label == "tet").unwrap();
        let gene = check(&pbr.feature_seq(tet), Limits::default());
        assert!(gene.clean(), "an ordinary gene should pass: {:?}", gene.troubles);
        assert!(gene.verdict().contains("1191 bases at 62% GC"), "{}", gene.verdict());
    }

    /// Spans tile rather than overlap.
    ///
    /// Windows overlap by their nature, so a GC-rich gene with one poorer dip
    /// in it came back as three spans two of which covered the same bases —
    /// 6–663 rich, 625–675 poor, 650–1191 rich — which reads like three
    /// problems in a row when it is one region, one dip, and the rest of the
    /// region. Found by reading the real output for `tet` in a browser, not
    /// by a count going wrong.
    #[test]
    fn spans_never_cover_the_same_base_twice() {
        let load = |name: &str| {
            let path = format!("{}/../samples/{name}", env!("CARGO_MANIFEST_DIR"));
            crate::plasmid::Plasmid::parse(&std::fs::read(path).unwrap(), name).unwrap()
        };
        let p = load("pBR322.gb");
        let tet = p.features.iter().find(|f| f.label == "tet").unwrap();
        // The narrow limits somebody would set from a strict quote, which is
        // what makes a real gene produce several spans at all.
        let limits = Limits { window_gc: (0.45, 0.55), ..Limits::default() };
        let c = check(&p.feature_seq(tet), limits);

        let spans: Vec<(usize, usize, bool)> = c
            .troubles
            .iter()
            .filter_map(|t| match t {
                Trouble::Window { start, end, high, .. } => Some((*start, *end, *high)),
                _ => None,
            })
            .collect();
        assert!(spans.len() >= 2, "this gene should give more than one span: {spans:?}");

        let mut sorted = spans.clone();
        sorted.sort();
        for pair in sorted.windows(2) {
            assert!(
                pair[1].0 >= pair[0].1,
                "{:?} and {:?} describe some of the same bases",
                pair[0],
                pair[1]
            );
        }
        // And none of them is shorter than a window, because nothing shorter
        // than a window was ever measured.
        for &(start, end, _) in &sorted {
            assert!(end - start >= 50, "a {}-base span is a tiling remainder", end - start);
        }
        // Neighbouring spans are of different kinds, or they would have been
        // merged into one.
        for pair in sorted.windows(2) {
            if pair[1].0 == pair[0].1 {
                assert_ne!(pair[0].2, pair[1].2, "two spans of one kind, touching: {sorted:?}");
            }
        }
    }
}
