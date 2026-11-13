//! Domestication: removing an enzyme's recognition sites from a sequence
//! without changing what it codes for.
//!
//! Golden Gate cuts every copy of its enzyme's site, so a site *inside* a
//! fragment gets cut as well and the assembly falls apart. The fix is to
//! mutate the site away before ordering the DNA — one base is enough, as long
//! as the protein is untouched.
//!
//! A candidate base change is accepted only if, over the whole sequence, the
//! number of target sites strictly drops: that both kills the site in hand and
//! rules out a change that quietly creates another one somewhere else. Among
//! the survivors the ranking is:
//!
//! 1. a base outside every annotated feature — nothing known is at stake;
//! 2. a silent change inside a CDS, preferring the synonym *E. coli* actually
//!    uses (see [`dna::codon_usage`]) and the third base of the codon;
//! 3. a base in some non-coding feature (a promoter, an RBS), which is a real
//!    risk, so it comes last and is reported as such.
//!
//! Anything that would change an amino acid is never *applied*. If a site has
//! no acceptable change at all it is left alone and reported in
//! [`Plan::unfixable`] with the reason, rather than silently mangled.
//!
//! ## Rescuing a site nothing silent can fix
//!
//! Sometimes the codons simply don't cooperate and the site has to stay —
//! which, for a Golden Gate design, is a dead end. [`plan_with`] can turn it
//! into a decision instead: given per-residue numbers from a protein language
//! model (brought in by the caller; see [`Tolerance`]), each unfixable site
//! also carries [`Unfixable::rescues`], the substitutions that *would* clear it
//! ranked by how little the protein should mind. "No silent fix, but G239A
//! removes the site, and that position is variable" is something a person can
//! act on.
//!
//! These are offers, never edits. A rescue changes the protein, so it is kept
//! out of [`Plan::seq`] and out of [`Plan::changes`] — applying one is a
//! separate, deliberate call to [`Plan::with`]. That is a product decision as
//! much as a technical one: nothing that alters a protein should ever happen
//! as part of a "fix everything" button.
//!
//! Reading frames come from the CDS features themselves (honouring
//! `codon_start`), or, for a sequence with no CDS annotated at all — a pasted
//! gene, say — from its own open reading frames; see [`reading_frames`], which
//! is what keeps a bare sequence from being treated as non-coding. A CDS whose
//! length isn't a multiple of three has been
//! clipped — by [`crate::assembly::Fragment::from_region`], say — so its frame
//! is unknowable and its bases are refused instead of guessed at.

use std::collections::HashSet;

use crate::dna::{self, Host};
use crate::enzymes::{self, Enzyme};
use crate::plasmid::{Feature, Strand, region_len};

/// What justifies changing a base.
#[derive(Debug, Clone, PartialEq)]
pub enum Reason {
    /// Inside one or more CDSs, every one of which keeps its amino acid.
    Silent {
        /// The CDS the codon belongs to (the first, if several overlap).
        cds: String,
        /// 0-based codon number within that CDS.
        codon: usize,
        /// The amino acid, which is the same before and after.
        aa: u8,
        from: Vec<u8>,
        to: Vec<u8>,
    },
    /// Not in any CDS. `inside` names the other features it falls in, which is
    /// empty for a base nothing is annotated over.
    Neutral { inside: Vec<String> },
    /// Inside a CDS and it *changes the protein*. Only ever offered as a
    /// rescue, with the model's numbers attached so the choice can be made on
    /// the evidence rather than on a word.
    Coding {
        cds: String,
        /// 0-based codon number within that CDS.
        codon: usize,
        /// The amino acid before and after.
        was: u8,
        now: u8,
        from: Vec<u8>,
        to: Vec<u8>,
        /// How strongly the model holds this position, 0 to 1.
        constraint: f32,
        /// The model's probability for the residue that's there...
        p_was: f32,
        /// ...and for the one this change puts in its place.
        p_now: f32,
        /// Whether those two were measured with the position hidden, which is
        /// the reading that can be taken at face value. False means the
        /// cheaper, wild-type-visible pass, which understates `p_now`.
        masked: bool,
    },
}

impl Reason {
    /// Is anything annotated over this base?
    pub fn is_bare(&self) -> bool {
        matches!(self, Reason::Neutral { inside } if inside.is_empty())
    }

    /// Does this change the protein? Such a change is never applied on its own.
    pub fn changes_protein(&self) -> bool {
        matches!(self, Reason::Coding { .. })
    }
}

/// What a protein language model says about one residue of one protein.
///
/// `ori-core` runs no model and makes no network request. The caller measures
/// this (in Ori's case `ori-app/src/protein.rs`, which runs ESM-2 in the tab)
/// and the planner only reads it, which is what keeps the biology testable
/// with numbers written by hand.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residue {
    /// How concentrated the distribution is: 0 (anything goes) to 1 (one
    /// residue). Reported, not gated on — see the note on [`MIN_PROBABILITY`].
    pub constraint: f32,
    /// Probability of each amino acid here, in [`dna::AMINO_ACIDS`] order.
    pub p: [f32; 20],
    /// Whether this was measured with the residue that's actually there hidden
    /// from the model.
    ///
    /// It matters enough to carry around. Left visible, a good model mostly
    /// predicts the wild type straight back, which inflates `p` for it and
    /// makes every substitution look worse than it is. Hidden, the numbers
    /// answer the question a substitution actually asks.
    pub masked: bool,
}

impl Residue {
    /// The model's probability for one amino acid, or 0 for a stop or an X.
    pub fn p_of(&self, aa: u8) -> f32 {
        dna::aa_index(aa).map_or(0.0, |i| self.p[i])
    }

    /// The amino acids the model likes best here, most likely first.
    pub fn ranked(&self) -> Vec<(u8, f32)> {
        let mut out: Vec<(u8, f32)> = dna::AMINO_ACIDS.iter().copied().zip(self.p).collect();
        out.sort_by(|a, b| b.1.total_cmp(&a.1));
        out
    }
}

/// Per-residue model output, looked up by the protein and the residue index.
///
/// The protein is the CDS's translation with any trailing stop dropped, which
/// is both what gets scored and what the scores are cached under. A lookup that
/// returns None simply means "unscored", and then no rescue is offered — the
/// planner never guesses in the model's place.
pub trait Tolerance {
    fn residue(&self, protein: &str, index: usize) -> Option<Residue>;
}

/// So a test (or a caller with a map in hand) can pass a closure.
impl<F: Fn(&str, usize) -> Option<Residue>> Tolerance for F {
    fn residue(&self, protein: &str, index: usize) -> Option<Residue> {
        self(protein, index)
    }
}

/// A replacement has to be a residue the model finds genuinely plausible at
/// that position — not merely less bad than a wild type it also dislikes.
///
/// This replaces what started out as a cap on the position's `constraint`, and
/// the reason is worth keeping: measured with the residue hidden, a *high*
/// constraint can mean the model is confident the position should hold
/// something other than what's there. pBR322's own BsaI site is that case —
/// with bla's G239 masked, the model wants A at 66% against G at 1% — and a
/// constraint cap would have thrown away the single most useful thing the
/// model had to say. So the gate is about the residues, and the concentration
/// is reported for the person to weigh.
pub const MIN_PROBABILITY: f32 = 0.05;

/// ...and it must not be much less likely than the residue already there, as a
/// fraction of its probability.
pub const MIN_ODDS: f32 = 0.5;

/// How many rescues to offer for one site. A ranked shortlist is a decision;
/// twenty near-identical options are a chore.
const MAX_RESCUES: usize = 3;

/// One base substitution.
#[derive(Debug, Clone, PartialEq)]
pub struct Change {
    pub pos: usize,
    pub from: u8,
    pub to: u8,
    /// The enzyme whose site this change destroys.
    pub enzyme: &'static str,
    /// Where that site started.
    pub site_start: usize,
    pub reason: Reason,
}

/// A site that was left in place, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Unfixable {
    pub enzyme: &'static str,
    pub site_start: usize,
    /// Which strand the site was read on, so the site can be found again.
    pub reverse: bool,
    pub reason: String,
    /// Substitutions that would clear this site at the cost of changing a
    /// protein, best first. Empty unless [`plan_with`] was given a
    /// [`Tolerance`], and empty too when the model backs none of them.
    ///
    /// These are proposals: they are *not* in [`Plan::seq`]. Apply one with
    /// [`Plan::with`].
    pub rescues: Vec<Change>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    /// The domesticated sequence. Substitutions only, so it is the same length
    /// as the input and every feature keeps its coordinates.
    pub seq: Vec<u8>,
    pub changes: Vec<Change>,
    pub unfixable: Vec<Unfixable>,
}

impl Plan {
    /// No target sites left.
    pub fn is_clean(&self) -> bool {
        self.unfixable.is_empty()
    }

    pub fn is_empty(&self) -> bool {
        self.changes.is_empty() && self.unfixable.is_empty()
    }

    /// Changes that keep an annotated protein identical.
    pub fn silent(&self) -> usize {
        self.changes.iter().filter(|c| matches!(c.reason, Reason::Silent { .. })).count()
    }

    /// Changes landing in a non-coding feature, which are the ones worth a look.
    pub fn risky(&self) -> usize {
        self.changes.iter().filter(|c| matches!(&c.reason, Reason::Neutral { inside } if !inside.is_empty())).count()
    }

    /// Substitutions offered for sites nothing silent could fix. Each one
    /// changes a protein, so none of them is in [`Plan::seq`].
    pub fn offered(&self) -> usize {
        self.unfixable.iter().map(|u| u.rescues.len()).sum()
    }

    /// Sites with no way out at all, not even an offered one.
    pub fn stuck(&self) -> usize {
        self.unfixable.iter().filter(|u| u.rescues.is_empty()).count()
    }

    /// [`Plan::seq`] with one offered substitution applied as well.
    ///
    /// This is the only way a protein-changing change ever reaches a sequence,
    /// and it takes one change at a time on purpose.
    pub fn with(&self, c: &Change) -> Vec<u8> {
        let mut seq = self.seq.clone();
        if let Some(b) = seq.get_mut(c.pos) {
            *b = c.to;
        }
        seq
    }

    /// One line per change, for a primer order sheet or a log.
    pub fn summary(&self) -> String {
        let mut out = String::new();
        for c in &self.changes {
            let what = match &c.reason {
                Reason::Silent { cds, codon, aa, from, to } => format!(
                    "silent in {cds} ({}{} {}→{})",
                    *aa as char,
                    codon + 1,
                    show(from),
                    show(to)
                ),
                Reason::Neutral { inside } if inside.is_empty() => "outside every feature".to_string(),
                Reason::Neutral { inside } => format!("in {}", inside.join(", ")),
                Reason::Coding { cds, codon, was, now, constraint, .. } => format!(
                    "CHANGES {cds} — {}{}{} (constraint {constraint:.2})",
                    *was as char,
                    codon + 1,
                    *now as char
                ),
            };
            out += &format!("{} {}→{}\t{}\t{}\n", c.pos + 1, c.from as char, c.to as char, c.enzyme, what);
        }
        for u in &self.unfixable {
            out += &format!("{}\t{}\tLEFT IN PLACE: {}\n", u.site_start + 1, u.enzyme, u.reason);
            for r in &u.rescues {
                let Reason::Coding { cds, codon, was, now, constraint, p_was, p_now, masked, .. } = &r.reason else {
                    continue;
                };
                out += &format!(
                    "\t\tOFFERED (changes the protein): {} {}→{} gives {}{}{} in {cds}; model {}: {}={:.0}%, {}={:.0}%, concentration {constraint:.2}\n",
                    r.pos + 1,
                    r.from as char,
                    r.to as char,
                    *was as char,
                    codon + 1,
                    *now as char,
                    if *masked { "with the position hidden" } else { "wild type visible, so conservative" },
                    *was as char,
                    p_was * 100.0,
                    *now as char,
                    p_now * 100.0
                );
            }
        }
        out
    }
}

/// Plan the changes that clear every `targets` site out of `seq`.
///
/// `frozen` lists half-open ranges that must not be touched — an assembly
/// fragment's junction overhangs, for instance, which the rest of the design
/// depends on. Nothing is mutated here: the result carries the new sequence.
pub fn plan(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    targets: &[&'static Enzyme],
    frozen: &[(usize, usize)],
) -> Plan {
    plan_with(seq, circular, features, targets, frozen, Advice::default())
}

/// What the planner knows besides the DNA itself.
///
/// Both fields are about *choosing* between changes, not about what counts as
/// a change, and both default to the quiet option — which is why they live in
/// one struct rather than growing [`plan_with`]'s argument list each time
/// another source of judgement turns up.
#[derive(Clone, Copy, Default)]
pub struct Advice<'a> {
    /// Whose codon preferences to rank synonyms by. `None` is *E. coli*.
    ///
    /// Every synonymous change is silent in the protein, so this never decides
    /// *whether* a site can be cleared — only which of the equally silent
    /// codons gets picked. Getting it wrong is therefore quiet, which is the
    /// argument for making it visible in the UI.
    pub host: Option<&'static Host>,
    /// A protein model's per-residue numbers, if there are any. See
    /// [`Tolerance`].
    pub tolerance: Option<&'a dyn Tolerance>,
}

impl Advice<'_> {
    pub fn host(&self) -> &'static Host {
        self.host.unwrap_or_else(Host::ecoli)
    }
}

/// [`plan`], plus an offer for the sites it has to leave behind.
///
/// A [`Advice::tolerance`] changes nothing about what gets applied: the
/// sequence, the changes and the refusals come out exactly as they do from
/// [`plan`]. What it adds is [`Unfixable::rescues`] — for each site nothing
/// silent could clear, the protein-changing substitutions that would, ranked
/// best first and carrying the numbers behind the ranking.
pub fn plan_with(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    targets: &[&'static Enzyme],
    frozen: &[(usize, usize)],
    advice: Advice,
) -> Plan {
    let mut cur = seq.to_vec();
    let mut changes = Vec::new();
    let mut unfixable = Vec::new();
    let frames = reading_frames(seq, circular, features);
    let cdss: Vec<Cds> = frames.iter().map(|f| Cds::new(f, seq, circular)).collect();
    let cx = Ctx { circular, features, cdss: &cdss, targets, frozen, host: advice.host() };
    let mut given_up: HashSet<(&str, usize, bool)> = HashSet::new();
    let mut stranded: Vec<enzymes::CutSite> = Vec::new();

    // One site per pass, rescanning in between: a single change can clear two
    // overlapping sites at once, and the rescan is what notices.
    let budget = 2 * sites(&cur, circular, targets).len() + 8;
    for _ in 0..budget {
        let Some(site) = sites(&cur, circular, targets)
            .into_iter()
            .find(|s| !given_up.contains(&(s.enzyme.name, s.site_start, s.reverse)))
        else {
            break;
        };
        match best_change(&cur, &cx, &site) {
            Ok(c) => {
                cur[c.pos] = c.to;
                changes.push(c);
            }
            Err(reason) => {
                given_up.insert((site.enzyme.name, site.site_start, site.reverse));
                unfixable.push(Unfixable {
                    enzyme: site.enzyme.name,
                    site_start: site.site_start,
                    reverse: site.reverse,
                    reason,
                    rescues: Vec::new(),
                });
                stranded.push(site);
            }
        }
    }

    // Rescues are worked out against the *finished* sequence, not against the
    // one in hand when the site was given up: by then the silent changes
    // elsewhere have all landed, and a rescue has to be a valid change to what
    // the user will actually order.
    if let Some(tol) = advice.tolerance {
        for (u, site) in unfixable.iter_mut().zip(&stranded) {
            let (rescues, refusals) = rescues_for(&cur, &cx, site, tol);
            let why = refusals.model_notes(&u.reason);
            // When the model backs nothing, say what it found. Otherwise the
            // site reads as "nothing silent works" and the real answer — what
            // the model made of the alternatives — is lost. Only the first few,
            // since the list grows with the site's length and they rhyme.
            if rescues.is_empty() && !why.is_empty() {
                let shown = why.iter().take(3).cloned().collect::<Vec<_>>().join("; ");
                let rest = why.len().saturating_sub(3);
                u.reason = match rest {
                    0 => format!("{}; {shown}", u.reason),
                    1 => format!("{}; {shown}; and one more like it", u.reason),
                    n => format!("{}; {shown}; and {n} more like them", u.reason),
                };
            }
            u.rescues = rescues;
        }
    }

    Plan { seq: cur, changes, unfixable }
}

/// How long, in codons, an unannotated open reading frame has to be before it
/// is read as coding.
///
/// Short enough to cover the small things people paste — ubiquitin is 76
/// residues, and plenty of pasted inserts are a single domain — which is the
/// direction to err in. The two mistakes are not the same size: a real gene
/// missed is a protein quietly broken by a "fix everything" button, while an
/// open reading frame that is there by chance only makes Ori cautious about
/// bases it could have changed freely.
///
/// Chance ones are *not* rare at this length. A few hundred bases of random
/// DNA throw up a 60-codon frame often enough to see: `drive8.py`'s insert is
/// 500 random bases and carries a 99-codon one on the reverse strand. So the
/// inference is announced in the UI rather than assumed, and it is the reason
/// those frames are labelled `ORF 185-481` instead of being given a name.
pub const MIN_INFERRED_AA: usize = 60;

/// Is there an annotated reading frame here at all?
pub fn has_cds(features: &[Feature]) -> bool {
    features.iter().any(|f| f.kind == "CDS")
}

/// The reading frames to plan against: the annotated CDSs, or, for a sequence
/// that has none, the open reading frames long enough to be genes.
///
/// A pasted sequence is the case this exists for. It arrives as bare bases
/// with no file around it, and yet what people paste into an assembly is
/// usually a gene they have just had synthesised. Reading frames off the
/// annotation alone leaves such a sequence looking like a non-coding stretch
/// where any base may be changed freely — so the planner would happily mutate
/// a type IIS site away through the middle of a codon and call it "outside
/// every feature", which is true of the annotation and false of the DNA.
///
/// Inference runs only when nothing is annotated: one real CDS is a statement
/// about the sequence, and guessing alongside it would be second-guessing the
/// author. Both strands are considered, because a pasted fragment can perfectly
/// well be the reverse complement of the gene.
///
/// The frames come back as [`Feature`]s so they travel through the planner the
/// way annotated ones do, and they are labelled `ORF 124-480` rather than given
/// a gene name: these are inferred, and everything the planner says about them
/// repeats the label, so the reader can see which they are.
pub fn reading_frames(seq: &[u8], circular: bool, features: &[Feature]) -> Vec<Feature> {
    if has_cds(features) {
        return features.iter().filter(|f| f.kind == "CDS").cloned().collect();
    }
    crate::orf::find_orfs(seq, circular, MIN_INFERRED_AA)
        .into_iter()
        .map(|o| Feature {
            kind: "CDS".into(),
            label: format!(
                "ORF {}-{}{}",
                o.start + 1,
                o.end,
                if o.strand == Strand::Reverse { " (reverse)" } else { "" }
            ),
            start: o.start,
            end: o.end,
            strand: o.strand,
            qualifiers: vec![("note".into(), "open reading frame, not annotated".into())],
        })
        .collect()
}

/// The distinct proteins of the CDSs in `features`, as [`Tolerance`] keys.
///
/// This is what a caller scores: ask for these, and a lookup built from the
/// answers will line up with what the planner asks about. A CDS whose frame
/// can't be trusted — a clipped one — contributes nothing, since nothing will
/// ever be offered inside it.
///
/// Unannotated sequences are covered too, via [`reading_frames`], so a pasted
/// gene is scored like any other.
pub fn proteins(seq: &[u8], circular: bool, features: &[Feature]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for f in reading_frames(seq, circular, features).iter() {
        let p = Cds::new(f, seq, circular).protein;
        if !p.is_empty() && !out.contains(&p) {
            out.push(p);
        }
    }
    out
}

/// The `(protein, residue index)` pairs that the bases of the site at
/// `[start, start + len)` fall in.
///
/// Exactly the residues a rescue at that site could be about, so a caller that
/// pays per position — a masked forward pass, say — knows which ones to measure
/// and no more.
pub fn residues_at(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    start: usize,
    len: usize,
) -> Vec<(String, usize)> {
    let n = seq.len();
    if n == 0 {
        return vec![];
    }
    let frames = reading_frames(seq, circular, features);
    let cdss: Vec<Cds> = frames.iter().map(|f| Cds::new(f, seq, circular)).collect();
    let mut out: Vec<(String, usize)> = Vec::new();
    for off in 0..len {
        let pos = (start + off) % n;
        for c in cdss.iter().filter(|c| !c.protein.is_empty()) {
            if let Some((codon, _)) = c.codon_at(pos, n) {
                let key = (c.protein.clone(), codon);
                if !out.contains(&key) {
                    out.push(key);
                }
            }
        }
    }
    out
}

/// Every target site, in sequence order.
pub fn sites(seq: &[u8], circular: bool, targets: &[&'static Enzyme]) -> Vec<enzymes::CutSite> {
    let mut out: Vec<_> = targets.iter().flat_map(|&e| enzymes::find_sites(seq, circular, e)).collect();
    out.sort_by_key(|s| (s.site_start, s.reverse));
    out
}

/// Everything the search for one site's fix needs besides the sequence it is
/// working on, which changes under it as the plan is applied.
struct Ctx<'a> {
    circular: bool,
    features: &'a [Feature],
    cdss: &'a [Cds],
    targets: &'a [&'static Enzyme],
    frozen: &'a [(usize, usize)],
    /// Whose codon preferences rank the synonyms. Only ever changes which of
    /// several equally silent changes wins, never whether one is allowed.
    host: &'static Host,
}

/// Why one candidate change was turned down.
///
/// Kept apart rather than pre-phrased, because the two kinds read very
/// differently once there are a dozen of them: the residues an option would
/// change collapse into a single sentence, while the model's findings are each
/// worth their own clause.
enum No {
    /// It would change these residues — ["G239 of bla"], or one entry per gene
    /// where the base falls in two frames at once. Kept as a list rather than a
    /// phrase so [`Refusals`] can dedupe residue by residue: with two reading
    /// frames over the same bases, phrases would repeat the same residue in
    /// every combination it appears in.
    Residue(Vec<String>),
    /// A residue the model hasn't scored — carried as a bare name for the same
    /// reason as [`No::Residue`]: one note per residue is the same sentence
    /// stuttering, so [`Refusals`] collapses them into one clause.
    Unscored(String),
    /// Anything else, already a phrase.
    Other(String),
}

/// The distinct refusals for one site, as one readable sentence.
#[derive(Default)]
struct Refusals {
    residues: Vec<String>,
    unscored: Vec<String>,
    other: Vec<String>,
}

impl Refusals {
    fn add(&mut self, no: No) {
        match no {
            No::Residue(names) => {
                for t in names {
                    if !self.residues.contains(&t) {
                        self.residues.push(t);
                    }
                }
            }
            No::Unscored(t) => {
                if !self.unscored.contains(&t) {
                    self.unscored.push(t);
                }
            }
            No::Other(t) => {
                if !self.other.contains(&t) {
                    self.other.push(t);
                }
            }
        }
    }

    fn is_empty(&self) -> bool {
        self.residues.is_empty() && self.unscored.is_empty() && self.other.is_empty()
    }

    /// What the *model* found, as phrases, given what has already been said
    /// about this site in `said` — so nothing is said twice.
    ///
    /// The site's own reason has usually just listed the residues an option
    /// would change. When those are exactly the ones the model hasn't scored,
    /// which is the common case, naming them again is the sentence stuttering;
    /// it refers back to them instead.
    fn model_notes(&self, said: &str) -> Vec<String> {
        let mut out = Vec::new();
        let named = |n: &String| !said.is_empty() && said.contains(n.as_str());
        match self.unscored.as_slice() {
            [] => {}
            [one] if named(one) => out.push("it has not been scored".into()),
            [one] => out.push(format!("{one} has not been scored")),
            many if many.iter().all(named) => out.push("none of them has been scored".into()),
            many => out.push(format!("{} have not been scored", join_and(many))),
        }
        out.extend(self.other.iter().filter(|w| !named(w)).cloned());
        out
    }

    /// The residues first, in one clause, then the rest.
    fn message(&self) -> String {
        let mut parts = Vec::new();
        if !self.residues.is_empty() {
            parts.push(format!("every option would change {}", join_or(&self.residues)));
        }
        parts.extend(self.model_notes(""));
        parts.join("; ")
    }
}

/// "a", "a or b", "a, b or c".
fn join_or(items: &[String]) -> String {
    join_with(items, "or")
}

/// "a", "a and b", "a, b and c" — for a list that shares one property, where
/// "or" would read as a choice between them.
fn join_and(items: &[String]) -> String {
    join_with(items, "and")
}

fn join_with(items: &[String], conj: &str) -> String {
    match items {
        [] => String::new(),
        [one] => one.clone(),
        [rest @ .., last] => format!("{} {conj} {last}", rest.join(", ")),
    }
}

/// Pick the best single base change that clears `site`, or say why there isn't one.
///
/// Silent and non-coding changes only: with no [`Tolerance`] in hand nothing
/// that touches a protein is ever classifiable, so none can be picked.
fn best_change(seq: &[u8], cx: &Ctx, site: &enzymes::CutSite) -> Result<Change, String> {
    let (mut found, refusals) = candidates(seq, cx, site, None);
    found.retain(|(k, _)| k.0 != CLASS_CODING);
    match found.into_iter().min_by_key(|(k, _)| *k) {
        Some((_, c)) => Ok(c),
        None if refusals.is_empty() => Err("no base in the site can be changed".into()),
        None => Err(refusals.message()),
    }
}

/// The protein-changing substitutions that would clear `site`, best first.
///
/// Nothing here is applied. Each one is a question for the person designing the
/// assembly, which is why they come with their numbers rather than a verdict.
fn rescues_for(
    seq: &[u8],
    cx: &Ctx,
    site: &enzymes::CutSite,
    tol: &dyn Tolerance,
) -> (Vec<Change>, Refusals) {
    let (mut found, refusals) = candidates(seq, cx, site, Some(tol));
    found.retain(|(k, _)| k.0 == CLASS_CODING);
    found.sort_by_key(|(k, _)| *k);
    let out: Vec<Change> = found.into_iter().map(|(_, c)| c).take(MAX_RESCUES).collect();
    // Only what the model found. Which residues an option would change is
    // already in the site's own reason, and saying it twice is noise.
    (out, refusals)
}

/// Every single-base change that clears `site` without leaving the sequence
/// with as many target sites as it started with, each with its rank; plus the
/// distinct reasons the rejected ones were rejected.
fn candidates(
    seq: &[u8],
    cx: &Ctx,
    site: &enzymes::CutSite,
    tol: Option<&dyn Tolerance>,
) -> (Vec<(Key, Change)>, Refusals) {
    let n = seq.len();
    let before = sites(seq, cx.circular, cx.targets).len();
    let mut found: Vec<(Key, Change)> = Vec::new();
    let mut refusals = Refusals::default();

    for off in 0..site.enzyme.site.len() {
        let pos = (site.site_start + off) % n;
        if cx.frozen.iter().any(|&(s, e)| (s..e).contains(&pos)) {
            refusals.add(No::Other("part of it must stay as it is".into()));
            continue;
        }
        let from = seq[pos];
        for &to in b"ACGT" {
            if to == from {
                continue;
            }
            let mut trial = seq.to_vec();
            trial[pos] = to;
            // The site in hand has to go, and the sequence as a whole has to
            // end up with fewer sites than it started with.
            let still_there = enzymes::find_sites(&trial, cx.circular, site.enzyme)
                .iter()
                .any(|s| s.site_start == site.site_start && s.reverse == site.reverse);
            if still_there {
                continue;
            }
            if sites(&trial, cx.circular, cx.targets).len() >= before {
                refusals.add(No::Other("the alternatives all create another site".into()));
                continue;
            }
            match classify(seq, pos, to, n, cx.features, cx.cdss, tol) {
                Ok(reason) => {
                    let key = rank(&reason, pos, to, cx.cdss, n, cx.host);
                    found.push((
                        key,
                        Change {
                            pos,
                            from,
                            to,
                            enzyme: site.enzyme.name,
                            site_start: site.site_start,
                            reason,
                        },
                    ));
                }
                Err(no) => refusals.add(no),
            }
        }
    }

    (found, refusals)
}

/// Sort key: lower is better. Bare DNA first, then silent changes, then a base
/// inside a non-coding feature, and last — only ever as an offer — one that
/// changes a protein. Silent changes are ordered by how good the new codon is
/// for its own amino acid, then by how much that improves on the old one —
/// which is deliberately strand-symmetric, so a CDS and its reverse complement
/// get the same answer. Protein changes are ordered by how much the model
/// expects the new residue at that position, then by how opinionated it is
/// there at all. `pos` and `to` make the plan deterministic.
type Key = (u8, i64, i64, u8, usize, u8);

/// The rank class that changes a protein. Filtered on by name, because the
/// whole design rests on it never being applied by accident.
const CLASS_CODING: u8 = 3;

fn rank(reason: &Reason, pos: usize, to: u8, cdss: &[Cds], n: usize, host: &Host) -> Key {
    // Usage keys are negated and scaled to integers: the key sorts ascending,
    // and a better codon should come first.
    let scaled = |x: f64| -(x * 1000.0) as i64;
    let (class, best, gain, wobble) = match reason {
        Reason::Neutral { inside } if inside.is_empty() => (0, 0, 0, 0),
        // Best first means the residue the model most expects to see there:
        // the substitution most likely to leave a protein that works, by the
        // only measure available. Ties go to the less opinionated position.
        Reason::Coding { constraint, p_now, .. } => (
            CLASS_CODING,
            scaled(*p_now as f64),
            (*constraint as f64 * 1000.0) as i64,
            0,
        ),
        Reason::Silent { cds, from: old, to: new, .. } => {
            let off = cdss
                .iter()
                .filter(|c| c.label == *cds)
                .find_map(|c| c.codon_at(pos, n))
                .map_or(0, |(_, off)| off);
            (
                1,
                scaled(host.relative_codon_usage(new)),
                scaled(host.codon_usage(new) - host.codon_usage(old)),
                2 - off as u8,
            )
        }
        Reason::Neutral { .. } => (2, 0, 0, 0),
    };
    (class, best, gain, wobble, pos, to)
}

/// Decide whether changing `seq[pos]` to `to` is allowed, and what to call it.
///
/// With no `tol`, a change that alters an amino acid is simply refused. With
/// one, it may come back as a [`Reason::Coding`] offer instead — but only where
/// the model finds the position loose and the replacement plausible.
fn classify(
    seq: &[u8],
    pos: usize,
    to: u8,
    n: usize,
    features: &[Feature],
    cdss: &[Cds],
    tol: Option<&dyn Tolerance>,
) -> Result<Reason, No> {
    let mut coding: Option<Reason> = None;
    // CDSs this change would alter the protein of. More than one and we stop:
    // a substitution that rewrites two overlapping genes at once is not a
    // trade-off anyone should be offered in a list.
    let mut altered: Vec<Altered> = Vec::new();
    for c in cdss {
        let Some((codon, _)) = c.codon_at(pos, n) else { continue };
        if !c.frame_known {
            return Err(No::Other(format!("{} is clipped, so its reading frame is unknown", c.label)));
        }
        let ps = c.codon_positions(codon, n);
        let old: Vec<u8> = ps.iter().map(|&p| c.read(seq, p)).collect();
        let new: Vec<u8> = ps.iter().map(|&p| c.read(seq, p)).enumerate()
            .map(|(j, b)| if ps[j] == pos { c.orient(to) } else { b })
            .collect();
        let (was, now) = (dna::translate_codon(&old), dna::translate_codon(&new));
        if was != now {
            altered.push(Altered { cds: c, codon, was, now, from: old, to: new });
            continue;
        }
        coding.get_or_insert(Reason::Silent {
            cds: c.label.clone(),
            codon,
            aa: was,
            from: old,
            to: new,
        });
    }

    match &altered[..] {
        [] => {}
        [one] => return offer(one, tol),
        // Two overlapping genes rewritten by one base is not a trade-off to
        // put in a list, so each residue is simply recorded as out of reach.
        many => return Err(No::Residue(many.iter().map(Altered::describe).collect())),
    }

    Ok(coding.unwrap_or_else(|| Reason::Neutral {
        inside: features
            .iter()
            .filter(|f| covers(f, pos, n))
            .map(|f| f.label.clone())
            .collect(),
    }))
}

/// A substitution that changes one CDS's protein: which residue, and the codon
/// either side of it.
struct Altered<'a> {
    cds: &'a Cds,
    codon: usize,
    was: u8,
    now: u8,
    from: Vec<u8>,
    to: Vec<u8>,
}

impl Altered<'_> {
    fn describe(&self) -> String {
        format!("{}{} of {}", self.was as char, self.codon + 1, self.cds.label)
    }
}

/// Decide whether a protein-changing substitution is worth putting in front of
/// someone, given what the model says about the position.
///
/// The refusals are worded as what the model found, not as a prediction about
/// the experiment: "conserved" and "unlikely", never "unsafe" or "won't work".
fn offer(a: &Altered, tol: Option<&dyn Tolerance>) -> Result<Reason, No> {
    let Altered { cds: c, codon, was, now, from: old, to: new } = a;
    let (codon, was, now) = (*codon, *was, *now);
    // Without a model this is simply off limits, and the refusal is the one
    // that reaches the user as the site's reason for staying.
    let at = format!("{}{} of {}", was as char, codon + 1, c.label);
    let Some(tol) = tol else { return Err(No::Residue(vec![at])) };

    // Inside the rescue pass the refusals are the model's own findings, so they
    // stand on their own and are reported alongside the site's reason rather
    // than folded into it. The wording stays what was observed.

    // A stop codon is not a residue a protein model has an opinion about, and
    // truncating a protein is not a point mutation's business.
    if !was.is_ascii_alphabetic() || now == b'*' || now == b'X' {
        return Err(No::Other(format!("changing {at} would cut the protein short")));
    }
    let Some(r) = tol.residue(&c.protein, codon) else {
        return Err(No::Unscored(at));
    };
    let (p_was, p_now) = (r.p_of(was), r.p_of(now));
    if p_now < MIN_PROBABILITY {
        return Err(No::Other(format!("{at} → {} is a residue the model finds unlikely there", now as char)));
    }
    if p_now < MIN_ODDS * p_was {
        return Err(No::Other(format!(
            "{at} → {} is one the model likes much less than the {} already there",
            now as char, was as char
        )));
    }
    Ok(Reason::Coding {
        cds: c.label.clone(),
        codon,
        was,
        now,
        from: old.clone(),
        to: new.clone(),
        constraint: r.constraint,
        p_was,
        p_now,
        masked: r.masked,
    })
}

fn covers(f: &Feature, pos: usize, n: usize) -> bool {
    if f.end > f.start {
        (f.start..f.end).contains(&pos)
    } else {
        // Wraps the origin (or is empty, which covers nothing).
        f.end != f.start && (pos >= f.start || pos < f.end) && n > 0
    }
}

/// A CDS and the codon grid it imposes on the top strand.
struct Cds {
    label: String,
    strand: Strand,
    start: usize,
    end: usize,
    /// Bases in the feature.
    len: usize,
    /// `codon_start - 1`: bases skipped before the first whole codon.
    offset: usize,
    /// False if the coding length isn't a multiple of three, i.e. the feature
    /// has been clipped and we can't tell where its codons begin.
    frame_known: bool,
    /// The translation, trailing stop dropped — which is both what a protein
    /// model is given and the key its scores come back under. Empty when the
    /// frame is unknown, in which case nothing is ever offered here anyway.
    ///
    /// Taken from the sequence as it arrived, so the key stays the one the
    /// scores were cached under even after earlier silent changes have landed.
    protein: String,
}

impl Cds {
    fn new(f: &Feature, seq: &[u8], circular: bool) -> Cds {
        let n = seq.len();
        let offset = f.codon_offset();
        let len = region_len(n, circular, f.start, f.end);
        let mut cds = Cds {
            label: f.label.clone(),
            strand: f.strand,
            start: f.start,
            end: f.end,
            len,
            offset,
            frame_known: len.saturating_sub(offset).is_multiple_of(3),
            protein: String::new(),
        };
        if cds.frame_known && n > 0 {
            let codons = (len - cds.offset) / 3;
            let aas: Vec<u8> = (0..codons)
                .map(|k| {
                    let ps = cds.codon_positions(k, n);
                    dna::translate_codon(&ps.map(|p| cds.read(seq, p)))
                })
                .collect();
            cds.protein = String::from_utf8_lossy(&aas).trim_end_matches('*').to_string();
        }
        cds
    }

    /// Reading-frame index of a top-strand base: how far into the coding
    /// sequence it sits, counting from the CDS's own 5' end.
    fn reading_index(&self, pos: usize, n: usize) -> Option<usize> {
        let i = match self.strand {
            // The last top-strand base of a reverse CDS is the first it reads.
            Strand::Reverse => (self.end + n - 1 - pos) % n,
            _ => (pos + n - self.start) % n,
        };
        (i < self.len).then_some(i)
    }

    /// `(codon number, base within the codon)`, or None outside the whole codons.
    fn codon_at(&self, pos: usize, n: usize) -> Option<(usize, usize)> {
        let r = self.reading_index(pos, n)?.checked_sub(self.offset)?;
        // A trailing partial codon isn't translated, so it isn't constrained.
        (r / 3 < (self.len - self.offset) / 3).then_some((r / 3, r % 3))
    }

    /// Top-strand positions of codon `k`, in the order the CDS reads them.
    fn codon_positions(&self, k: usize, n: usize) -> [usize; 3] {
        std::array::from_fn(|j| {
            let i = self.offset + 3 * k + j;
            match self.strand {
                Strand::Reverse => (self.end + n - 1 - i) % n,
                _ => (self.start + i) % n,
            }
        })
    }

    /// The base at a top-strand position as this CDS reads it.
    fn read(&self, seq: &[u8], pos: usize) -> u8 {
        self.orient(seq[pos])
    }

    fn orient(&self, base: u8) -> u8 {
        if self.strand == Strand::Reverse { dna::complement(base) } else { base }
    }
}

fn show(seq: &[u8]) -> String {
    String::from_utf8_lossy(seq).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn bsai() -> &'static Enzyme {
        Enzyme::by_name("BsaI").unwrap()
    }

    fn cds(label: &str, start: usize, end: usize, strand: Strand) -> Feature {
        Feature {
            kind: "CDS".into(),
            label: label.into(),
            start,
            end,
            strand,
            qualifiers: vec![],
        }
    }

    /// Deterministic pseudo-random DNA.
    fn dna_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// A coding sequence of `codons`, built so it has no BsaI site of its own.
    fn coding(codons: &[&[u8]]) -> Vec<u8> {
        codons.concat()
    }

    #[test]
    fn clears_a_site_in_bare_dna() {
        let mut seq = dna_seq(300, 11);
        seq.splice(100..106, *b"GGTCTC");
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean() && p.changes.len() == 1, "{:?}", p);
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        // Substitution only: same length, one base different, inside the site.
        assert_eq!(p.seq.len(), seq.len());
        let c = &p.changes[0];
        assert!((100..106).contains(&c.pos));
        assert_eq!((c.from, p.seq[c.pos]), (seq[c.pos], c.to));
        assert_eq!(p.seq.iter().zip(&seq).filter(|(a, b)| a != b).count(), 1);
        // Nothing is annotated there, so it's the free choice.
        assert!(c.reason.is_bare(), "{:?}", c.reason);
    }

    #[test]
    fn a_site_in_a_cds_is_mutated_silently() {
        // GGT CTC = Gly Leu, in frame from 0. Both have synonyms, so this is fixable.
        let seq = coding(&[b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TTT", b"TAA"]);
        let f = vec![cds("gfp", 0, seq.len(), Strand::Forward)];
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);

        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(p.changes.len(), 1);
        // The protein is identical, which is the whole point.
        assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
        assert_eq!(dna::translate(&p.seq), "MKGLEF*");

        let Reason::Silent { cds, codon, aa, from, to } = &p.changes[0].reason else {
            panic!("expected a silent change, got {:?}", p.changes[0].reason);
        };
        // The site spans Gly and Leu. Either wobble base can go, and both land
        // on their amino acid's preferred codon, so the tie falls to the bigger
        // gain in codon usage: Leu's CTC → CTG.
        assert_eq!((cds.as_str(), *aa as char, *codon), ("gfp", 'L', 3));
        assert_eq!((show(from), show(to)), ("CTC".to_string(), "CTG".to_string()));
        assert_eq!(p.silent(), 1);
    }

    #[test]
    fn prefers_the_codon_e_coli_uses() {
        // CGT CTC is a BsmBI site spanning Arg and Leu. Arg's wobble can go to
        // CGA, CGC or CGG, all silent and all killing the site; only CGC is a
        // codon E. coli actually uses, and a domesticated gene that picked CGA
        // would express worse than the one ordered.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let seq = coding(&[b"ATG", b"CGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];
        assert_eq!(sites(&seq, false, &[bsmbi]).len(), 1);

        let p = plan(&seq, false, &f, &[bsmbi], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
        let Reason::Silent { from, to, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        assert_eq!(Host::ecoli().relative_codon_usage(to), 1.0, "{} → {} isn't the preferred synonym", show(from), show(to));
        assert!(matches!(show(to).as_str(), "CGC" | "CTG"), "picked {}", show(to));
    }

    #[test]
    fn a_different_host_picks_a_different_synonym() {
        // The same site as above. Which synonyms are silent is fixed by the
        // genetic code, so every host clears it — but which one is *worth*
        // picking is not: E. coli reads Arg as CGC and Leu as CTG, while yeast
        // reads neither, so telling Ori the wrong host produces a gene that is
        // correct and slow.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let seq = coding(&[b"ATG", b"CGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];

        let pick = |host: &'static Host| {
            let advice = Advice { host: Some(host), ..Default::default() };
            let p = plan_with(&seq, false, &f, &[bsmbi], &[], advice);
            assert!(p.is_clean(), "{host:?} {p:?}");
            // Whoever the host is, the protein is untouched and the site gone.
            assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
            assert!(sites(&p.seq, false, &[bsmbi]).is_empty());
            let Reason::Silent { to, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
            show(to)
        };

        let (ec, yeast) = (Host::ecoli(), Host::by_name("Yeast").unwrap());
        let (a, b) = (pick(ec), pick(yeast));
        assert_ne!(a, b, "the host made no difference");
        // Each one's pick beats the other's *by its own table*. Not "is that
        // host's favourite codon" — the wobble only reaches three of the
        // synonyms, and yeast's favourite Leu codon (TTG) isn't among them.
        assert!(ec.codon_usage(a.as_bytes()) > ec.codon_usage(b.as_bytes()));
        assert!(yeast.codon_usage(b.as_bytes()) > yeast.codon_usage(a.as_bytes()));
        // No host named is E. coli, so the old behaviour is exactly preserved.
        let Reason::Silent { to, .. } = &plan(&seq, false, &f, &[bsmbi], &[]).changes[0].reason
        else {
            panic!()
        };
        assert_eq!(show(to), pick(ec));
    }

    #[test]
    fn handles_a_site_on_the_reverse_strand_of_a_reverse_cds() {
        // The CDS reads the bottom strand; on the top strand the site shows as
        // GAGACC, which find_sites reports as a reverse-strand BsaI site.
        let coding_seq = coding(&[b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TTT", b"TAA"]);
        let seq = dna::revcomp(&coding_seq);
        let f = vec![cds("rev", 0, seq.len(), Strand::Reverse)];
        let found = sites(&seq, false, &[bsai()]);
        assert_eq!(found.len(), 1);
        assert!(found[0].reverse);

        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        // The protein the CDS codes for is unchanged.
        assert_eq!(dna::translate(&dna::revcomp(&p.seq)), dna::translate(&coding_seq));
        // The same choice as on the forward strand: the ranking is symmetric.
        let Reason::Silent { cds, aa, codon, from, to } = &p.changes[0].reason else {
            panic!("{:?}", p.changes[0])
        };
        assert_eq!((cds.as_str(), *aa as char, *codon), ("rev", 'L', 3));
        assert_eq!((show(from), show(to)), ("CTC".to_string(), "CTG".to_string()));
    }

    #[test]
    fn honours_codon_start() {
        // Two extra bases in front, so the frame begins at the third base.
        let seq = coding(&[b"CC", b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TAA"]);
        let mut f = cds("shifted", 0, seq.len(), Strand::Forward);
        f.qualifiers.push(("codon_start".into(), "3".into()));
        let p = plan(&seq, false, &[f], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(dna::translate(&p.seq[2..]), dna::translate(&seq[2..]));
        let Reason::Silent { codon, aa, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        // Leu is the 4th codon once the two extra bases are skipped. Read in
        // the wrong frame the same base would look like a Gly wobble, and the
        // change would not have been silent.
        assert_eq!((*codon, *aa as char), (3, 'L'));
    }

    #[test]
    fn refuses_to_change_an_amino_acid() {
        // GGT CTC = Gly Leu. Both have synonyms, but only through their third
        // bases; freezing those two leaves nothing silent to do, and changing
        // any of the other four would change the protein.
        let seq = coding(&[b"ATG", b"GGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[(5, 6), (8, 9)]);
        assert!(!p.is_clean());
        assert!(p.changes.is_empty());
        assert_eq!(p.seq, seq, "an unfixable site must leave the sequence alone");
        assert_eq!(p.unfixable.len(), 1);
        let why = &p.unfixable[0].reason;
        assert!(why.contains("would change G2") && why.contains("must stay"), "{why}");

        // Unfreeze the wobble bases and the same site becomes fixable.
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean() && p.silent() == 1, "{:?}", p);
    }

    #[test]
    fn refuses_a_clipped_cds_whose_frame_is_unknown() {
        let seq = coding(&[b"ATG", b"GGT", b"CTC", b"AAA", b"TA"]);
        // 14 bases: not a multiple of three, so the frame can't be trusted.
        let f = vec![cds("clipped", 0, seq.len(), Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(!p.is_clean(), "{:?}", p);
        assert_eq!(p.seq, seq);
        assert!(p.unfixable[0].reason.contains("reading frame is unknown"), "{:?}", p.unfixable);
    }

    #[test]
    fn a_change_in_a_non_coding_feature_is_reported_as_risky() {
        let mut seq = dna_seq(200, 3);
        seq.splice(50..56, *b"GGTCTC");
        let f = vec![Feature {
            kind: "promoter".into(),
            label: "lac promoter".into(),
            start: 40,
            end: 70,
            strand: Strand::None,
            qualifiers: vec![],
        }];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(p.risky(), 1);
        let Reason::Neutral { inside } = &p.changes[0].reason else { panic!() };
        assert_eq!(inside, &vec!["lac promoter".to_string()]);
    }

    #[test]
    fn bare_dna_beats_a_feature_and_a_cds() {
        // The site straddles the end of a CDS: three bases coding, three not.
        let mut seq = coding(&[b"ATG", b"AAA", b"GGT"]);
        seq.extend_from_slice(b"CTC");
        seq.extend_from_slice(&dna_seq(100, 5));
        let f = vec![cds("short", 0, 9, Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        // Bases 9..12 (CTC) are outside the CDS, so that's where it cuts.
        assert!((9..12).contains(&p.changes[0].pos), "{:?}", p.changes[0]);
        assert!(p.changes[0].reason.is_bare());
    }

    #[test]
    fn clears_several_sites_including_overlapping_ones() {
        let mut seq = dna_seq(400, 7);
        seq.splice(50..56, *b"GGTCTC");
        seq.splice(200..206, *b"GGTCTC");
        // GGTCTCTCTC... no: overlap BsaI with its own reverse complement so one
        // stretch holds two sites that share bases.
        seq.splice(300..312, *b"GGTCTCGAGACC");
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 4);

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        // One change per site at worst, and never more changes than sites.
        assert!(p.changes.len() <= 4, "{} changes", p.changes.len());
        assert_eq!(p.seq.len(), seq.len());
    }

    #[test]
    fn never_creates_a_new_site_for_another_target() {
        // Domesticating for two enzymes at once must not trade one for the other.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let mut seq = dna_seq(300, 9);
        // GGTCTC with a C in front: changing the first G to C gives CGTCTC = BsmBI.
        seq.splice(100..107, *b"CGGTCTC");
        let targets = [bsai(), bsmbi];
        let p = plan(&seq, false, &[], &targets, &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, false, &targets).is_empty());
    }

    #[test]
    fn works_through_the_origin_of_a_circular_plasmid() {
        let mut seq = dna_seq(300, 13);
        // GGTCTC written across the origin: CTC at the start, GGT at the end.
        seq[..3].copy_from_slice(b"CTC");
        let n = seq.len();
        seq[n - 3..].copy_from_slice(b"GGT");
        let found = sites(&seq, true, &[bsai()]);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].site_start, n - 3);

        let p = plan(&seq, true, &[], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, true, &[bsai()]).is_empty());
        assert_eq!(p.seq.len(), n);
    }

    #[test]
    fn a_real_cds_keeps_its_protein() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        // BsmBI cuts pBR322; domesticating the whole plasmid must leave both
        // resistance proteins exactly as they were.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let bsai = bsai();
        let targets = [bsai, bsmbi];
        let before = sites(&p.seq, true, &targets).len();
        assert!(before > 0, "pBR322 should have a type IIS site to clean up");

        let dom = plan(&p.seq, true, &p.features, &targets, &[]);
        assert!(dom.is_clean(), "{:?}", dom.unfixable);
        assert!(sites(&dom.seq, true, &targets).is_empty());
        assert_eq!(dom.seq.len(), p.len());

        let after = Plasmid { seq: dom.seq.clone(), ..p.clone() };
        for f in p.features.iter().filter(|f| f.kind == "CDS") {
            assert_eq!(
                dna::translate(&p.feature_seq(f)),
                dna::translate(&after.feature_seq(f)),
                "{} changed",
                f.label
            );
        }
        // And the changes are all accounted for.
        assert_eq!(
            dom.seq.iter().zip(&p.seq).filter(|(a, b)| a != b).count(),
            dom.changes.len()
        );
    }

    /// A residue the way a model would report it: how held the position is, and
    /// the probability of each amino acid it has any time for.
    fn residue(constraint: f32, ps: &[(u8, f32)]) -> Residue {
        let mut p = [0.0; 20];
        for &(aa, v) in ps {
            p[dna::aa_index(aa).unwrap()] = v;
        }
        Residue { constraint, p, masked: true }
    }

    /// The fixture every rescue test is built on: `ATG GGT CTC AAA TAA`, one
    /// CDS, one BsaI site across Gly2 and Leu3, and both wobble bases frozen so
    /// there is no silent way out. Codon indices are 0-based, so Gly is 1.
    fn stuck_fixture() -> (Vec<u8>, Vec<Feature>, Vec<(usize, usize)>) {
        let seq = coding(&[b"ATG", b"GGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];
        (seq, f, vec![(5, 6), (8, 9)])
    }

    #[test]
    fn offers_a_protein_change_when_nothing_silent_will_do() {
        let (seq, f, frozen) = stuck_fixture();
        // Gly2 is loose and the model is happy with Ser or Ala there; Leu3 is
        // one of the positions evolution has been holding.
        let tol = |p: &str, i: usize| {
            assert_eq!(p, "MGLK", "the lookup key must be the translation");
            match i {
                1 => Some(residue(0.2, &[(b'G', 0.4), (b'S', 0.35), (b'A', 0.2)])),
                _ => Some(residue(0.95, &[(b'L', 0.95)])),
            }
        };

        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        // Nothing is applied: that is the whole contract.
        assert_eq!(p.seq, seq, "a rescue must never be applied by the planner");
        assert!(p.changes.is_empty());
        assert_eq!(p.unfixable.len(), 1);

        let rescues = &p.unfixable[0].rescues;
        assert!(!rescues.is_empty() && rescues.len() <= 3, "{rescues:?}");
        assert_eq!(p.offered(), rescues.len());
        assert_eq!(p.stuck(), 0, "a site with an offer isn't stuck");

        // Ser beats Ala: same position, but the model likes it better.
        let best = &rescues[0];
        assert_eq!((best.pos, best.from, best.to), (3, b'G', b'A'));
        let Reason::Coding { cds, codon, was, now, constraint, p_was, p_now, masked, .. } = &best.reason else {
            panic!("{:?}", best.reason)
        };
        assert_eq!((cds.as_str(), *codon, *was as char, *now as char), ("x", 1, 'G', 'S'));
        assert_eq!((*constraint, *p_was, *p_now, *masked), (0.2, 0.4, 0.35, true));
        assert!(best.reason.changes_protein() && !best.reason.is_bare());
        // Every offer is in the loose codon, never in the conserved one.
        for r in rescues {
            let Reason::Coding { codon, .. } = &r.reason else { panic!("{:?}", r.reason) };
            assert_eq!(*codon, 1, "offered a change in a conserved codon: {r:?}");
        }

        // Applying one clears the site and changes exactly that residue.
        let fixed = p.with(best);
        assert!(sites(&fixed, false, &[bsai()]).is_empty());
        assert_eq!(dna::translate(&fixed), "MSLK*");
        assert_eq!(fixed.iter().zip(&seq).filter(|(a, b)| a != b).count(), 1);
        assert_eq!(p.seq, seq, "with() must not touch the plan");
    }

    #[test]
    fn names_the_proteins_and_the_residues_a_site_sits_in() {
        let (seq, f, _) = stuck_fixture();
        assert_eq!(proteins(&seq, false, &f), vec!["MGLK".to_string()]);
        // The BsaI site at 3..9 covers Gly2's last two bases and all of Leu3.
        let at = residues_at(&seq, false, &f, 3, 6);
        assert_eq!(at, vec![("MGLK".to_string(), 1), ("MGLK".to_string(), 2)]);
        // A clipped CDS has no trustworthy frame, so it names nothing: there is
        // no residue index a caller could sensibly go and measure.
        let clipped = vec![cds("short", 0, 14, Strand::Forward)];
        assert!(proteins(&seq, false, &clipped).is_empty());
        assert!(residues_at(&seq, false, &clipped, 3, 6).is_empty());
    }

    #[test]
    fn a_position_the_model_holds_to_its_own_residue_is_left_alone() {
        let (seq, f, frozen) = stuck_fixture();
        // The model expects what's already there and gives the alternatives
        // almost nothing. That is the catalytic-residue case.
        let tol = |_: &str, _: usize| {
            Some(residue(0.9, &[(b'G', 0.93), (b'S', 0.02), (b'A', 0.01), (b'L', 0.95)]))
        };
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        assert_eq!(p.seq, seq);
        assert!(p.unfixable[0].rescues.is_empty(), "{:?}", p.unfixable[0].rescues);
        assert_eq!((p.offered(), p.stuck()), (0, 1));
        assert!(p.unfixable[0].reason.contains("unlikely"), "{}", p.unfixable[0].reason);

        // The reason has to stay readable: one clause for the residues out of
        // reach, however many options were tried, and only a few of the
        // model's findings. Before this it ran to a dozen near-identical
        // clauses and nobody would have read any of them.
        let why = &p.unfixable[0].reason;
        assert_eq!(why.matches("every option would change").count(), 1, "{why}");
        assert!(why.len() < 300, "{} chars: {why}", why.len());
    }

    #[test]
    fn a_replacement_the_model_merely_dislikes_less_is_left_alone() {
        let (seq, f, frozen) = stuck_fixture();
        // Everything on offer clears the absolute floor, but each is far less
        // likely than the residue already there, so none is worth proposing.
        let tol = |_: &str, _: usize| {
            Some(residue(0.4, &[(b'G', 0.8), (b'S', 0.08), (b'A', 0.06), (b'C', 0.06), (b'L', 0.9)]))
        };
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        assert!(p.unfixable[0].rescues.is_empty(), "{:?}", p.unfixable[0].rescues);
        assert!(p.unfixable[0].reason.contains("much less than the G"), "{}", p.unfixable[0].reason);
    }

    #[test]
    fn a_confident_model_that_wants_a_different_residue_still_gets_to_say_so() {
        // The numbers here are the real ones: ESM-2 reading pBR322's bla with
        // G239 hidden wants alanine at 66% and the glycine that's there at 1%.
        // An earlier cut of this gated on the distribution being *flat*, which
        // threw this case away — and it is the most useful thing the model has
        // to say about the only BsaI site in pBR322.
        let (seq, f, frozen) = stuck_fixture();
        let tol = |_: &str, i: usize| {
            (i == 1).then(|| {
                residue(0.612, &[(b'A', 0.66), (b'T', 0.14), (b'V', 0.10), (b'S', 0.06), (b'G', 0.012)])
            })
        };
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        let rescues = &p.unfixable[0].rescues;
        assert!(!rescues.is_empty(), "a confident model was silenced: {:?}", p.unfixable[0].reason);

        // Alanine first: it is what the model most expects there.
        let Reason::Coding { was, now, p_now, .. } = &rescues[0].reason else { panic!() };
        assert_eq!((*was as char, *now as char), ('G', 'A'));
        assert_eq!(*p_now, 0.66);
        // And the protein really does change to what was offered.
        assert_eq!(dna::translate(&p.with(&rescues[0])), "MALK*");
    }

    #[test]
    fn the_refusal_says_each_thing_once() {
        // Two frames over the same bases, and a model with nothing to say about
        // either. This used to read "...; G2 of x has not been scored; L3 of x
        // has not been scored; ..." — one note per residue — and to repeat the
        // frozen-stretch note the site's own reason already carried. Both are
        // the same sentence stuttering, which 1dc737b fixed one layer up.
        let (seq, f, frozen) = stuck_fixture();
        let tol = |_: &str, _: usize| None;
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        let reason = &p.unfixable[0].reason;
        // The property, rather than the phrasing: every residue is named once
        // in the whole sentence, and so is every other finding.
        for name in ["G2 of x", "L3 of x"] {
            assert_eq!(reason.matches(name).count(), 1, "{name} repeats: {reason}");
        }
        assert_eq!(reason.matches("been scored").count(), 1, "{reason}");
        assert_eq!(reason.matches("must stay as it is").count(), 1, "{reason}");
        // Having just listed them, it refers back rather than listing again.
        assert!(reason.ends_with("none of them has been scored"), "{reason}");
    }

    #[test]
    fn an_unscored_protein_gets_no_offer() {
        let (seq, f, frozen) = stuck_fixture();
        let tol = |_: &str, _: usize| None;
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        assert!(p.unfixable[0].rescues.is_empty());
        assert!(p.unfixable[0].reason.contains("none of them has been scored"), "{}", p.unfixable[0].reason);
        // And with no model at all the plan is exactly the old one.
        let plain = plan(&seq, false, &f, &[bsai()], &frozen);
        assert!(plain.unfixable[0].rescues.is_empty());
        assert_eq!(plain.offered(), 0);
    }

    #[test]
    fn a_rescue_on_a_reverse_cds_is_the_mirror_image() {
        // The same gene written on the bottom strand. The protein key has to
        // come out identical, or the scores are looked up under the wrong name.
        let (fwd, _, _) = stuck_fixture();
        let seq = dna::revcomp(&fwd);
        let n = seq.len();
        let f = vec![cds("x", 0, n, Strand::Reverse)];
        // The frozen wobbles, mirrored.
        let frozen = vec![(n - 1 - 5, n - 5), (n - 1 - 8, n - 8)];
        let tol = |p: &str, i: usize| {
            assert_eq!(p, "MGLK");
            match i {
                1 => Some(residue(0.2, &[(b'G', 0.4), (b'S', 0.35)])),
                _ => Some(residue(0.95, &[(b'L', 0.95)])),
            }
        };

        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        assert_eq!(p.seq, seq);
        let best = &p.unfixable[0].rescues[0];
        // Forward it was position 3, G→A. Here it is the complement, mirrored.
        assert_eq!((best.pos, best.from, best.to), (n - 1 - 3, b'C', b'T'));
        let Reason::Coding { codon, was, now, .. } = &best.reason else { panic!() };
        assert_eq!((*codon, *was as char, *now as char), (1, 'G', 'S'));
        let fixed = p.with(best);
        assert!(sites(&fixed, false, &[bsai()]).is_empty());
        assert_eq!(dna::translate(&dna::revcomp(&fixed)), "MSLK*");
    }

    #[test]
    fn the_summary_separates_an_offer_from_a_change() {
        let (seq, f, frozen) = stuck_fixture();
        let tol = |_: &str, i: usize| {
            (i == 1).then(|| residue(0.2, &[(b'G', 0.4), (b'S', 0.35)]))
        };
        let p = plan_with(&seq, false, &f, &[bsai()], &frozen, Advice { tolerance: Some(&tol), ..Default::default() });
        let s = p.summary();
        assert!(s.contains("LEFT IN PLACE"), "{s}");
        assert!(s.contains("OFFERED (changes the protein)"), "{s}");
        assert!(s.contains("G2S"), "{s}");
        // An offer must never appear in the list of changes made.
        assert!(!s.contains("4 G→A\tBsaI"), "{s}");
    }

    /// What someone pastes: a synthetic gene, bare bases, no annotation.
    /// ATG, ordinary codons, one BsaI site in frame on a Gly-Leu pair, a stop.
    /// Mirrored by `tools/e2e/mkorf.py`, which pastes the same thing into the
    /// browser.
    fn pasted_gene() -> Vec<u8> {
        const FILLER: [&[u8]; 12] = [
            b"GCT", b"AAG", b"ACC", b"GTT", b"CAT", b"TCT", b"GAA", b"ATC", b"CCA", b"TTG", b"AAC",
            b"CAA",
        ];
        let mut codons: Vec<&[u8]> = (0..150).map(|i| FILLER[i % FILLER.len()]).collect();
        codons[40] = b"GGT";
        codons[41] = b"CTC";
        let mut seq = b"ATG".to_vec();
        seq.extend(codons.concat());
        seq.extend(b"TAA");
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);
        seq
    }

    /// A pasteable gene whose BsaI site has *no* silent way out, found by
    /// search (the second reading frame over the same bases is what does it —
    /// a wobble in one frame is a first or second position in the other).
    ///
    /// Read by `tools/e2e/mkorf.py`, which pastes this very string into the
    /// browser, so the fixture has one home.
    const STUCK_PASTE: &str = "ATGGACCAGGTGGAGCGCTTACTGATGATACGTGGCGCCGATCCAATCCACAATGGTGGCCTTATGTATCCCTATGTGTCAAAAGCACTGGGCACCGTTGCAAACGGTTACCCATCAGTCTCTGGTGACAGACATATCACATCACACCGACCGAAAAAGGGCCTTACAATCCGGGAAACTCTGTTGGCAGGCACAGGCTTTTCCGTCGATCGTGGTCTCGCCAGCAAGTTTAAAATAGCGGAACATCTAGTCCCGGTTGAATCTTGGGGCACGCTCCTAGCATACGCAACCCGGTCCTCCCCGGAGATGGGAATATCACCAACACCCGTTTCGACACATGCGGGAACCCTTGCAAACACAAATCCCCGGTCCAACGCACAGCCGACGCTACCCTGCTGGGCGTGCTTAAAAAGCCTGATCTCTTCCAGAGTGTATGAGTACGGATTAGATTCCTAA";

    #[test]
    fn the_stuck_paste_is_a_dead_end_whichever_topology_it_is_read_as() {
        // A pasted sequence has no topology of its own. Ori reads bare bases
        // as linear and the topology control can make them circular, so the
        // dead end has to hold both ways round — otherwise the browser test
        // and the unit test below would be describing different sequences
        // while appearing to agree.
        let seq = STUCK_PASTE.as_bytes().to_vec();
        for circular in [false, true] {
            assert_eq!(sites(&seq, circular, &[bsai()]).len(), 1, "circular={circular}");
            assert!(reading_frames(&seq, circular, &[]).len() >= 2, "circular={circular}");
            let p = plan(&seq, circular, &[], &[bsai()], &[]);
            assert!(p.changes.is_empty(), "circular={circular}: {:?}", p.changes);
            assert_eq!(p.unfixable.len(), 1, "circular={circular}");
            assert!(p.unfixable[0].reason.contains("ORF"), "circular={circular}");
        }
    }

    #[test]
    fn a_pasted_gene_with_no_silent_fix_is_a_dead_end_not_a_mangling() {
        // Two inferred frames over the same bases, so every silent change in
        // one alters the protein in the other. Before frames were inferred at
        // all, this site was "cleared" by a change through a codon.
        let seq = STUCK_PASTE.as_bytes().to_vec();
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);
        assert!(reading_frames(&seq, false, &[]).len() >= 2);

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.changes.is_empty(), "{:?}", p.changes);
        assert_eq!(p.seq, seq, "a dead end must leave the sequence alone");
        assert_eq!(p.unfixable.len(), 1);
        assert!(p.unfixable[0].reason.contains("ORF"), "{}", p.unfixable[0].reason);
        // Each residue once. Two frames over the same bases is where the
        // refusal sentence used to repeat itself, because the refusals were
        // deduped as whole phrases: "G72 of ORF 1-456, G72 of ORF 1-456 and
        // V55 of ORF 53-238, V55 of ORF 53-238, …".
        let why = &p.unfixable[0].reason;
        for r in ["G72", "L73", "V55", "S56"] {
            assert_eq!(why.matches(r).count(), 1, "{r} repeats in: {why}");
        }

        // And with a model to ask, the dead end becomes a choice — the same
        // path drive10 walks for an annotated plasmid.
        // A model with no strong view: every residue it is asked about is one
        // it finds several things plausible at, which is when a substitution
        // is worth offering at all.
        let tol = |_: &str, _: usize| {
            Some(residue(0.2, &[(b'A', 0.2), (b'G', 0.2), (b'S', 0.2), (b'V', 0.2), (b'R', 0.2)]))
        };
        let p = plan_with(&seq, false, &[], &[bsai()], &[], Advice { tolerance: Some(&tol), ..Default::default() });
        let offers = &p.unfixable[0].rescues;
        assert!(!offers.is_empty(), "nothing offered for a pasted gene: {:?}", p.unfixable[0].reason);
        assert!(offers.iter().all(|c| c.reason.changes_protein()));
        // An offer is never applied on its own, pasted or not.
        assert!(p.changes.is_empty() && p.seq == seq);
        let fixed = p.with(&offers[0]);
        assert!(sites(&fixed, false, &[bsai()]).is_empty());
    }

    #[test]
    fn a_pasted_gene_keeps_its_protein() {
        // The bug this exists for: with frames read off the annotation alone,
        // a bare gene looks like a non-coding stretch, and the fix for its
        // BsaI site went through the first base of a codon — Gly to Ser, in a
        // change the "Domesticate" button applied and labelled "outside every
        // feature".
        let seq = pasted_gene();
        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean() && p.changes.len() == 1, "{p:?}");
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        assert_eq!(dna::translate(&p.seq), dna::translate(&seq));

        // And it says which frame it reasoned about, by a name that can't be
        // mistaken for an annotation.
        let Reason::Silent { cds, aa, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        assert!(cds.starts_with("ORF "), "{cds}");
        assert!(*aa == b'G' || *aa == b'L', "{}", *aa as char);
    }

    #[test]
    fn a_pasted_gene_reads_on_either_strand() {
        // A fragment can perfectly well arrive as the reverse complement of
        // the gene, and nothing about that makes its codons safe to break.
        let seq = dna::revcomp(&pasted_gene());
        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean() && p.changes.len() == 1, "{p:?}");
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        assert_eq!(dna::translate(&dna::revcomp(&p.seq)), dna::translate(&dna::revcomp(&seq)));
        let Reason::Silent { cds, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        assert!(cds.contains("(reverse)"), "{cds}");
    }

    #[test]
    fn the_host_reaches_a_pasted_gene_too() {
        // Inferring the frame is what makes the host picker mean anything for
        // a pasted sequence: before, every host got the same answer, because
        // no change was being ranked as a synonym of anything.
        let seq = pasted_gene();
        let pick = |host: &'static Host| {
            let advice = Advice { host: Some(host), ..Default::default() };
            let p = plan_with(&seq, false, &[], &[bsai()], &[], advice);
            assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
            let Reason::Silent { to, .. } = &p.changes[0].reason else { panic!() };
            show(to)
        };
        let (ec, at) = (Host::ecoli(), Host::by_name("Arabidopsis").unwrap());
        let (a, b) = (pick(ec), pick(at));
        assert_ne!(a, b, "the host made no difference to a pasted gene");
        assert!(ec.codon_usage(a.as_bytes()) > ec.codon_usage(b.as_bytes()));
        assert!(at.codon_usage(b.as_bytes()) > at.codon_usage(a.as_bytes()));
    }

    #[test]
    fn the_model_is_offered_a_pasted_gene_to_score() {
        // The rescue path needs two things from an unannotated sequence: a
        // protein to score, and the residues one site turns on. Both came back
        // empty before, so a pasted gene could never be rescued.
        let seq = pasted_gene();
        let ps = proteins(&seq, false, &[]);
        assert_eq!(ps.len(), 1, "{ps:?}");
        assert!(ps[0].starts_with("MAKTVHSEIPLNQ"), "{}", ps[0]);
        assert!(!ps[0].contains('*'), "the stop is not part of the protein");

        let site = sites(&seq, false, &[bsai()])[0].site_start;
        let at = residues_at(&seq, false, &[], site, 6);
        assert!(!at.is_empty());
        assert!(at.iter().all(|(p, _)| *p == ps[0]));
        // The ATG is residue 0, so the fixture's 41st filler codon is 41.
        let mut idx: Vec<usize> = at.iter().map(|(_, i)| *i).collect();
        idx.sort();
        assert_eq!(idx, vec![41, 42]);
    }

    #[test]
    fn an_annotated_sequence_is_never_second_guessed() {
        // One real CDS is a statement about the sequence. Ori reads frames off
        // it and does not go looking for others, even where an ORF plainly
        // runs through the same bases on the other strand.
        let seq = pasted_gene();
        let f = vec![cds("mine", 0, 60, Strand::Forward)];
        let frames = reading_frames(&seq, false, &f);
        assert_eq!(frames, f);
        // And with nothing annotated, the inferred frames say what they are.
        let inferred = reading_frames(&seq, false, &[]);
        assert!(!inferred.is_empty());
        assert!(inferred.iter().all(|x| x.kind == "CDS" && x.label.starts_with("ORF ")));
        assert!(inferred.iter().all(|x| x.qualifiers.iter().any(|(k, v)| k == "note" && v.contains("not annotated"))));
        assert!(has_cds(&f) && !has_cds(&[]));
    }

    #[test]
    fn a_short_open_reading_frame_is_not_a_gene() {
        // Bare DNA has to keep behaving like bare DNA: a stretch of junk with
        // an ATG in it is not a coding sequence, and treating every chance ORF
        // as one would refuse changes that are perfectly free to make.
        let mut seq = dna_seq(400, 7);
        // A real but short frame — 20 codons — right over the site.
        let orf: Vec<u8> = [&b"ATG"[..], &b"GCT".repeat(19)[..], &b"TAA"[..]].concat();
        seq.splice(80..80 + orf.len(), orf);
        seq.splice(100..106, *b"GGTCTC");
        assert!(reading_frames(&seq, false, &[]).iter().all(|f| region_len(seq.len(), false, f.start, f.end) >= 3 * MIN_INFERRED_AA));

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean() && p.changes.len() == 1, "{p:?}");
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
    }

    #[test]
    fn nothing_to_do_is_an_empty_plan() {
        let seq = dna_seq(200, 21);
        assert!(sites(&seq, false, &[bsai()]).is_empty());
        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_empty() && p.is_clean());
        assert_eq!(p.seq, seq);
        assert_eq!(p.summary(), "");
    }
}
