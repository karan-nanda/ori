//! Protein-level scoring: which residues of a CDS are safe to change.
//!
//! The model (ESM-2, 35M parameters) has read tens of millions of natural
//! proteins. Shown one of ours, it reports for each position how strongly it
//! expects the residue that's there. A position it is sure about is one
//! evolution has held fixed — the catalytic residues, the folding core — and
//! changing it is likely to break the protein. A position it is unsure about
//! tolerates substitution.
//!
//! That is a *prior*, not a prediction: it says what is normal across natural
//! proteins, not what will work in a particular experiment. The UI wording has
//! to stay on the right side of that line.
//!
//! Everything runs in the tab (see `assets/esm.js`), and everything it needs
//! ships with Ori in `assets/protein/` — served from Ori's own origin, so
//! scoring works offline and nothing is fetched from anywhere else. The
//! user's sequence is never sent anywhere. It stays opt-in because loading
//! 59 MB into memory is not free.

use std::collections::HashMap;

use dioxus::prelude::*;
use ori_core::domesticate::{Residue, Tolerance};
use serde::Deserialize;

const ESM_JS: Asset = asset!("/assets/esm.js");

/// transformers.js, the ONNX runtime and the ESM-2 weights, shipped as one
/// folder with its file names kept (the library looks for them by name).
/// Fetched by `tools/fetch_protein_model.py`; see its README.
const PROTEIN_DIR: Asset = asset!("/assets/protein", AssetOptions::folder());

/// What turning scoring on loads: 35 MB of weights, a 23 MB ONNX runtime and
/// under 1 MB of library. From Ori's own files, not the network.
pub const MODEL_MB: u32 = 59;

#[derive(Clone, PartialEq, Debug)]
pub enum Status {
    Off,
    Loading(u8),
    Ready,
    Failed(String),
}

/// Per-residue scores for one protein.
#[derive(Clone, PartialEq, Debug, Default, Deserialize)]
pub struct Scores {
    /// How constrained each position is, 0 (anything goes) to 1 (fixed).
    pub c: Vec<f32>,
    /// Per position, the probability of each amino acid, in
    /// [`dna::AMINO_ACIDS`] order. `assets/esm.js` emits that order.
    #[serde(default)]
    pub p: Vec<Vec<f32>>,
}

impl Scores {
    /// Position `i` as the planner wants it, or None if it wasn't scored.
    pub fn residue(&self, i: usize) -> Option<Residue> {
        let (&c, p) = (self.c.get(i)?, self.p.get(i)?);
        let mut arr = [0.0f32; 20];
        if p.len() != arr.len() {
            return None;
        }
        arr.copy_from_slice(p);
        // The cheap pass: the wild-type residue was in plain sight.
        Some(Residue { constraint: c, p: arr, masked: false })
    }

    /// The residues the model likes best at position `i`, as "G 41%  A 33%",
    /// for a tooltip. Formatting lives here rather than in the JS so the
    /// numbers cross the boundary once, as numbers.
    pub fn top(&self, i: usize, n: usize) -> String {
        let Some(r) = self.residue(i) else { return String::new() };
        r.ranked()
            .into_iter()
            .take(n)
            .filter(|&(_, p)| p >= 0.01)
            .map(|(aa, p)| format!("{} {:.0}%", aa as char, p * 100.0))
            .collect::<Vec<_>>()
            .join("  ")
    }
}

/// Scores keyed by the protein's own sequence, so they survive edits
/// elsewhere in the plasmid and are shared by identical CDSs.
pub type ScoreMap = HashMap<String, Scores>;

/// Masked marginals, by protein and residue index. A stored `None` means the
/// pass was tried and came back with nothing, so it isn't asked for again.
pub type MaskedMap = HashMap<(String, usize), Option<Residue>>;

#[derive(Clone, Copy)]
pub struct ProteinModel {
    pub status: Signal<Status>,
    pub scores: Signal<ScoreMap>,
    /// Positions re-scored with the residue hidden. Dearer and sharper than
    /// `scores`, and only ever filled for the few positions a decision turns
    /// on — see [`ProteinModel::ensure_masked`].
    pub masked: Signal<MaskedMap>,
    /// A scoring pass is running; they're queued one at a time.
    busy: Signal<bool>,
}

/// The two caches as [`Tolerance`], which is how `ori-core`'s planner reads
/// them: the masked marginal for a position if we have one, the cheap
/// single-pass numbers otherwise.
///
/// Returning None simply means unscored, and the planner then offers nothing —
/// which is the right default for a question about someone's protein.
pub struct Lookup<'a> {
    pub scores: &'a ScoreMap,
    pub masked: &'a MaskedMap,
}

impl Tolerance for Lookup<'_> {
    fn residue(&self, protein: &str, index: usize) -> Option<Residue> {
        // `flatten` is deliberate: a remembered failure falls through to the
        // cheap scores rather than hiding the position altogether.
        if let Some(r) = self.masked.get(&(protein.to_string(), index)).copied().flatten() {
            return Some(r);
        }
        self.scores.get(protein)?.residue(index)
    }
}

#[derive(Deserialize)]
struct Msg {
    #[serde(default)]
    p: Option<u8>,
    #[serde(default)]
    ok: Option<bool>,
    #[serde(default)]
    err: Option<String>,
}

impl ProteinModel {
    pub fn new() -> Self {
        Self {
            status: Signal::new(Status::Off),
            scores: Signal::new(HashMap::new()),
            masked: Signal::new(HashMap::new()),
            busy: Signal::new(false),
        }
    }

    pub fn is_ready(&self) -> bool {
        *self.status.read() == Status::Ready
    }

    /// Load and start the model. A no-op once it's loading or loaded.
    pub fn enable(&self) {
        if !matches!(*self.status.peek(), Status::Off | Status::Failed(_)) {
            return;
        }
        let mut status = self.status;
        status.set(Status::Loading(0));
        spawn(async move {
            let code = format!(
                r#"return (async () => {{
                     try {{
                       const m = await import("{ESM_JS}");
                       await m.ensure(p => dioxus.send({{ p }}), "{PROTEIN_DIR}");
                       dioxus.send({{ ok: true }});
                     }} catch (e) {{
                       dioxus.send({{ err: String((e && e.message) || e) }});
                     }}
                   }})();"#
            );
            let mut ev = document::eval(&code);
            loop {
                match ev.recv::<Msg>().await {
                    Ok(Msg { p: Some(p), .. }) => status.set(Status::Loading(p)),
                    Ok(Msg { ok: Some(true), .. }) => {
                        status.set(Status::Ready);
                        break;
                    }
                    Ok(Msg { err: Some(e), .. }) => {
                        status.set(Status::Failed(e));
                        break;
                    }
                    _ => {
                        status.set(Status::Failed("the model could not be loaded".into()));
                        break;
                    }
                }
            }
        });
    }

    /// Score the first of `proteins` we don't have yet. Called from an effect:
    /// finishing one writes to `scores`, which re-runs the effect and picks up
    /// the next, so a plasmid's CDSs are scored one at a time without blocking
    /// the UI or starting several passes at once.
    pub fn ensure_scored(&self, proteins: &[String]) {
        if !self.is_ready() || *self.busy.peek() {
            return;
        }
        let have = self.scores.peek();
        let Some(next) = proteins.iter().find(|p| !p.is_empty() && !have.contains_key(*p)) else {
            return;
        };
        let next = next.clone();
        drop(have);

        let (mut busy, mut scores) = (self.busy, self.scores);
        busy.set(true);
        spawn(async move {
            // Proteins are plain letters, so they're safe to inline as a literal.
            let code = format!(
                r#"return (async () => {{
                     const m = await import("{ESM_JS}");
                     return await m.score("{next}");
                   }})();"#
            );
            let got = document::eval(&code).join::<Scores>().await;
            // On failure store an empty result rather than retrying for ever;
            // the strip simply doesn't appear for that protein.
            scores.write().insert(next, got.unwrap_or_default());
            busy.set(false);
        });
    }

    /// Re-score `positions` of `protein` with the residue hidden, for the
    /// positions a decision actually turns on.
    ///
    /// [`ProteinModel::ensure_scored`] leaves the wild-type residue visible,
    /// and the model mostly predicts it straight back — fine for "is this
    /// position conserved", too kind to the wild type for "what else would fit
    /// here". That second question is the one a substitution asks, so the
    /// honest answer costs one forward pass per position. Affordable only
    /// because a dead-ended site involves a handful of them.
    ///
    /// Queued behind the same `busy` flag as the cheap pass, and called from an
    /// effect: each batch that lands re-runs it, which picks up the next.
    pub fn ensure_masked(&self, protein: &str, positions: &[usize]) {
        if !self.is_ready() || *self.busy.peek() || protein.is_empty() {
            return;
        }
        let have = self.masked.peek();
        let want: Vec<usize> = positions
            .iter()
            .copied()
            .filter(|&i| !have.contains_key(&(protein.to_string(), i)))
            .collect();
        drop(have);
        if want.is_empty() {
            return;
        }

        let (mut busy, mut masked) = (self.busy, self.masked);
        let protein = protein.to_string();
        busy.set(true);
        spawn(async move {
            // Proteins are plain letters and the positions are numbers, so
            // both are safe to inline as literals.
            let list = want.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(",");
            let code = format!(
                r#"return (async () => {{
                     const m = await import("{ESM_JS}");
                     return await m.masked("{protein}", [{list}]);
                   }})();"#
            );
            let got = document::eval(&code).join::<Vec<Masked>>().await.unwrap_or_default();

            let mut cache = masked.write();
            // Record every position asked about, so one that comes back empty
            // is remembered as a miss instead of asked for again for ever.
            for i in &want {
                cache.entry((protein.clone(), *i)).or_insert(None);
            }
            for m in got {
                if let Some(r) = m.residue() {
                    cache.insert((protein.clone(), m.i), Some(r));
                }
            }
            drop(cache);
            busy.set(false);
        });
    }
}

/// One masked position as `esm.js` reports it.
#[derive(Deserialize)]
struct Masked {
    i: usize,
    c: f32,
    p: Vec<f32>,
}

impl Masked {
    fn residue(&self) -> Option<Residue> {
        let mut arr = [0.0f32; 20];
        if self.p.len() != arr.len() {
            return None;
        }
        arr.copy_from_slice(&self.p);
        Some(Residue { constraint: self.c, p: arr, masked: true })
    }
}

impl Default for ProteinModel {
    fn default() -> Self {
        Self::new()
    }
}

pub fn use_protein() -> ProteinModel {
    use_context::<ProteinModel>()
}

/// Colour for a constraint score: the more constrained the position, the
/// stronger the ink. Returns a CSS colour.
pub fn constraint_color(c: f32) -> String {
    // Below ~0.25 the model has no real opinion; drawing those as faint ink
    // would imply more than it means, so they stay blank.
    let a = ((c - 0.25) / 0.75).clamp(0.0, 1.0);
    format!("color-mix(in srgb, var(--constraint) {}%, transparent)", (a * 100.0).round())
}

/// Plain-English reading of a constraint score.
pub fn constraint_word(c: f32) -> &'static str {
    match c {
        c if c >= 0.85 => "conserved — changing this is likely to break the protein",
        c if c >= 0.6 => "fairly conserved",
        c if c >= 0.35 => "mixed",
        _ => "variable — substitutions here are common in nature",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constrained_positions_are_inked_and_loose_ones_are_not() {
        assert_eq!(constraint_color(0.0), constraint_color(0.25));
        assert!(constraint_color(1.0).contains("100%"));
        assert!(constraint_color(0.25).contains("0%"));
    }

    #[test]
    fn the_wording_never_promises_an_outcome() {
        for c in [0.0, 0.3, 0.5, 0.7, 0.9, 1.0] {
            let w = constraint_word(c);
            assert!(!w.contains("will work"), "{w}");
            assert!(!w.contains("safe"), "{w}");
        }
    }
}
