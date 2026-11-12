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
//! Everything runs in the tab (see `assets/esm.js`). The model weights are
//! fetched once from a CDN and cached by the browser; the user's sequence is
//! never sent anywhere, so it stays opt-in but keeps Ori's promise intact.

use std::collections::HashMap;

use dioxus::prelude::*;
use serde::Deserialize;

const ESM_JS: Asset = asset!("/assets/esm.js");

/// What the first use costs: 33 MB of weights, 3 MB of runtime, 1 MB of glue.
pub const MODEL_MB: u32 = 37;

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
    /// The three residues the model finds most likely there, e.g. "G .41  A .33".
    pub alt: Vec<String>,
}

/// Scores keyed by the protein's own sequence, so they survive edits
/// elsewhere in the plasmid and are shared by identical CDSs.
pub type ScoreMap = HashMap<String, Scores>;

#[derive(Clone, Copy)]
pub struct ProteinModel {
    pub status: Signal<Status>,
    pub scores: Signal<ScoreMap>,
    /// A scoring pass is running; they're queued one at a time.
    busy: Signal<bool>,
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
            busy: Signal::new(false),
        }
    }

    pub fn is_ready(&self) -> bool {
        *self.status.read() == Status::Ready
    }

    /// Download and start the model. A no-op once it's loading or loaded.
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
                       await m.ensure(p => dioxus.send({{ p }}));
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
