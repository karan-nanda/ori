//! Several constructs open at once.
//!
//! A cloning job is rarely one molecule. You have the vector, the donor the
//! insert comes out of, and the thing you are building; Ori held one at a
//! time and asked before replacing it, which made the ordinary case a
//! journey through the start screen and back.
//!
//! **The shape of this is deliberately not a refactor.** A document in Ori
//! is not one value — it is the molecule, the selection, the undo and redo
//! stacks, what counts as saved, the file it came from, the primers that
//! came with it, and the searches in the side panel. Threading a document
//! handle through the map, the sequence view, the panels, the details card
//! and the menu would touch nearly every file in the app and change what
//! every one of them reads, for no behaviour anybody asked for.
//!
//! So the signals those files already read stay exactly as they are and go
//! on meaning *the document on screen*. What is new is a **shelf**: the
//! other open documents, suspended. Switching tabs copies the live signals
//! into the shelf and the chosen entry back out. Every component carries on
//! reading `ori.plasmid`, knowing nothing about tabs.
//!
//! The invariant that makes it safe: **`docs[current]` is written, never
//! read, while that tab is the live one.** It holds a snapshot from when the
//! tab was last switched away from, which is stale the moment an edit lands,
//! so the tab strip takes the current tab's name and its edited mark from
//! the live signals and never from its shelved copy. Every switch stashes
//! before it restores, so the stale copy is overwritten before it could be
//! read.
//!
//! What is **not** per-document, and deliberately: the library, the history,
//! the staged assembly fragments, the chosen host, and the view preferences.
//! A library that changed when you switched tabs would not be a library, and
//! fragments surviving a change of molecule is the whole point of staging
//! them.

use std::path::PathBuf;
use std::rc::Rc;

use dioxus::prelude::*;
use ori_core::plasmid::Plasmid;
use ori_core::snapgene::SavedPrimer;

use crate::{Ori, Sel, use_ori};

/// One open construct, with everything that belongs to it rather than to the
/// window.
#[derive(Clone, PartialEq)]
pub struct Shelved {
    pub plasmid: Rc<Plasmid>,
    pub selection: Option<Sel>,
    pub linear_view: bool,
    pub digest_set: Vec<&'static str>,
    pub primer_query: String,
    pub find_query: String,
    pub find_protein: bool,
    pub find_mismatches: usize,
    pub saved_primers: Vec<SavedPrimer>,
    pub source: Option<PathBuf>,
    pub undo: Vec<Rc<Plasmid>>,
    pub redo: Vec<Rc<Plasmid>>,
    pub dirty: bool,
    pub clean_mark: Option<u64>,
}

impl Shelved {
    pub fn name(&self) -> String {
        self.plasmid.name.clone()
    }
}

impl Ori {
    /// The document on screen, as a shelf entry. `None` with nothing open.
    pub fn stash(self) -> Option<Shelved> {
        let plasmid = self.plasmid.peek().clone()?;
        Some(Shelved {
            plasmid,
            selection: self.selection.peek().clone(),
            linear_view: *self.linear_view.peek(),
            digest_set: self.digest_set.peek().clone(),
            primer_query: self.primer_query.peek().clone(),
            find_query: self.find_query.peek().clone(),
            find_protein: *self.find_protein.peek(),
            find_mismatches: *self.find_mismatches.peek(),
            saved_primers: self.saved_primers.peek().clone(),
            source: self.source.peek().clone(),
            undo: self.undo.peek().clone(),
            redo: self.redo.peek().clone(),
            dirty: *self.dirty.peek(),
            clean_mark: *self.clean_mark.peek(),
        })
    }

    /// Put a shelved document on screen. The opposite of [`Ori::stash`], and
    /// it must stay the opposite: a field added to one and forgotten in the
    /// other is work that disappears when somebody changes tab.
    fn adopt(mut self, s: Shelved) {
        self.plasmid.set(Some(s.plasmid));
        self.selection.set(s.selection);
        self.linear_view.set(s.linear_view);
        self.digest_set.set(s.digest_set);
        self.primer_query.set(s.primer_query);
        self.find_query.set(s.find_query);
        self.find_protein.set(s.find_protein);
        self.find_mismatches.set(s.find_mismatches);
        self.saved_primers.set(s.saved_primers);
        self.source.set(s.source);
        self.undo.set(s.undo);
        self.redo.set(s.redo);
        self.clean_mark.set(s.clean_mark);
        self.hover.set(None);
        self.error.set(None);
        self.notice.set(None);
        self.set_dirty(s.dirty);
        // A different molecule, so the map starts again rather than keeping
        // the zoom and pan of the one before it.
        let d = *self.doc.peek();
        self.doc.set(d + 1);
    }

    /// Record the live document into its own slot, so switching away from it
    /// does not lose the last edit.
    pub(crate) fn remember(mut self) {
        let Some(live) = self.stash() else { return };
        let at = *self.current.peek();
        let mut docs = self.docs.write();
        if at < docs.len() {
            docs[at] = live;
        } else {
            docs.push(live);
        }
    }

    /// Show the tab at `i`.
    pub fn switch_to(mut self, i: usize) {
        if i == *self.current.peek() || i >= self.docs.peek().len() {
            return;
        }
        self.remember();
        let next = self.docs.peek()[i].clone();
        self.current.set(i);
        self.adopt(next);
    }

    /// Open a construct in a tab of its own, beside what is already there.
    ///
    /// Unlike [`Ori::open`], this replaces nothing, so there is nothing to
    /// ask about: the construct on screen stays open, one tab over.
    /// The tab already holding this exact construct, if there is one.
    ///
    /// Same name and same bases — not the same file, which Ori does not
    /// always know: the browser hands over a name and bytes and no path.
    /// A construct that has been edited since it was opened no longer
    /// matches, which is right: the file on disk and the thing on screen
    /// have become two different molecules and both are worth having.
    fn already_open(self, p: &Plasmid) -> Option<usize> {
        let at = *self.current.peek();
        if let Some(live) = self.plasmid.peek().as_ref()
            && live.name == p.name
            && live.seq == p.seq
        {
            return Some(at);
        }
        self.docs
            .peek()
            .iter()
            .position(|d| d.plasmid.name == p.name && d.plasmid.seq == p.seq)
            .filter(|i| *i != at)
    }

    pub fn open_beside(mut self, p: Plasmid, dirty: bool, notice: Option<String>) {
        // Opening the same file twice is a slip, not a request for two
        // constructs: the two tabs are indistinguishable — same label, same
        // molecule, same suggested filename — and on the desktop they
        // remember the same path, so saving both means one silently
        // overwrites the other's work. Found by opening pUC19 twice while
        // looking for something else.
        if let Some(i) = self.already_open(&p) {
            let name = p.name.clone();
            self.switch_to(i);
            self.notice.set(Some(format!("{name} is already open — this is that tab")));
            return;
        }
        if self.plasmid.peek().is_none() {
            // Nothing open: a "new tab" is just the first one.
            self.open(p, dirty, notice);
            self.docs.write().clear();
            self.current.set(0);
            self.remember();
            return;
        }
        self.remember();
        let at = self.docs.peek().len();
        self.current.set(at);
        self.open(p, dirty, notice);
        self.remember();
    }

    /// Close one tab, asking first if it has unsaved edits.
    ///
    /// The question names the construct rather than the tab, because "tab 2"
    /// is not what somebody is about to lose.
    pub fn close_tab(self, i: usize) {
        let Some(doc) = self.docs.peek().get(i).cloned() else { return };
        let live = i == *self.current.peek();
        let dirty = if live { *self.dirty.peek() } else { doc.dirty };
        if !dirty {
            self.drop_tab(i);
            return;
        }
        let name = if live {
            self.plasmid.peek().as_ref().map(|p| p.name.clone()).unwrap_or_default()
        } else {
            doc.name()
        };
        self.ask(format!("Close {name}? Its unsaved edits will be lost."), move |ori| {
            ori.drop_tab(i)
        });
    }

    /// Take a tab out, and put the neighbour on screen if it was the live
    /// one. Closing the last tab leaves the start screen.
    fn drop_tab(mut self, i: usize) {
        let at = *self.current.peek();
        {
            let mut docs = self.docs.write();
            if i >= docs.len() {
                return;
            }
            docs.remove(i);
        }
        // The window guard is worked out from every open document, and
        // nothing else recomputes it on this path: closing an edited tab
        // that was *not* the one on screen left the browser still warning
        // about work that no longer existed. Found by drive63.
        //
        // Read into a binding first: `set_dirty(*self.dirty.peek())` keeps
        // the read borrow alive across the call that writes the same
        // signal, which is a panic in the browser and nothing at all in a
        // unit test.
        let still = *self.dirty.peek();
        self.set_dirty(still);
        let left = self.docs.peek().len();
        if left == 0 {
            self.current.set(0);
            self.close();
            return;
        }
        if i == at {
            // The one that was on screen: show the one that took its place,
            // or the last if it was the last.
            let next = i.min(left - 1);
            self.current.set(next);
            let doc = self.docs.peek()[next].clone();
            self.adopt(doc);
        } else if i < at {
            // Everything after it shifted down by one; the live document is
            // untouched, only its index moved.
            self.current.set(at - 1);
        }
    }

    /// Is anything open unsaved — on screen or in another tab?
    ///
    /// The close guards ask this rather than `dirty`, which is only about
    /// the document on screen. A window closing over an edited tab nobody
    /// was looking at loses exactly as much work as one closing over the
    /// visible one.
    pub fn any_dirty(self) -> bool {
        if *self.dirty.peek() {
            return true;
        }
        let at = *self.current.peek();
        self.docs.peek().iter().enumerate().any(|(i, d)| i != at && d.dirty)
    }

    /// The first tab with unsaved edits that is not the one on screen.
    pub fn next_dirty_tab(self) -> Option<usize> {
        let at = *self.current.peek();
        self.docs.peek().iter().enumerate().position(|(i, d)| i != at && d.dirty)
    }

    /// Close every tab and go back to the start screen, asking once if any
    /// of them is unsaved.
    pub fn close_all(self) {
        let unsaved = {
            let at = *self.current.peek();
            let others = self.docs.peek().iter().enumerate().filter(|(i, d)| *i != at && d.dirty).count();
            others + usize::from(*self.dirty.peek())
        };
        let finish = move |mut ori: Ori| {
            ori.docs.write().clear();
            ori.current.set(0);
            ori.close();
        };
        if unsaved == 0 {
            finish(self);
            return;
        }
        let question = if unsaved == 1 && *self.dirty.peek() {
            let here = self.plasmid.peek().as_ref().map(|p| p.name.clone()).unwrap_or_default();
            format!("Leave {here}? Its unsaved edits will be lost.")
        } else {
            format!("Close everything? {unsaved} construct(s) have unsaved edits, which will be lost.")
        };
        self.ask(question, finish);
    }
}

/// The strip of open constructs. Renders nothing until there is more than
/// one, so the app a single-molecule user sees is the app they had.
#[component]
pub fn TabStrip() -> Element {
    let ori = use_ori();
    let docs = ori.docs.read().clone();
    if docs.len() < 2 {
        return rsx! {};
    }
    let at = *ori.current.read();
    // The live tab's name and edited mark come from the signals, not from
    // its shelved copy, which is a snapshot from the last switch — see the
    // invariant at the top of this file.
    let live_name = ori.plasmid.read().as_ref().map(|p| p.name.clone()).unwrap_or_default();
    let live_dirty = *ori.dirty.read();
    rsx! {
        nav { class: "tabstrip", "aria-label": "Open constructs",
            for (i , doc) in docs.iter().enumerate() {
                {
                    let here = i == at;
                    let name = if here { live_name.clone() } else { doc.name() };
                    let dirty = if here { live_dirty } else { doc.dirty };
                    let len = doc.plasmid.len();
                    rsx! {
                        div {
                            key: "{i}-{name}",
                            class: if here { "tab here" } else { "tab" },
                            button {
                                class: "tab-name",
                                title: "{name} · {len} bp",
                                "aria-current": if here { "true" } else { "false" },
                                onclick: move |_| ori.switch_to(i),
                                "{name}"
                                if dirty {
                                    span { class: "dirty", title: "Unsaved edits", "●" }
                                }
                            }
                            button {
                                class: "tab-close",
                                title: "Close {name}",
                                "aria-label": "Close {name}",
                                onclick: move |_| ori.close_tab(i),
                                "✕"
                            }
                        }
                    }
                }
            }
        }
    }
}

