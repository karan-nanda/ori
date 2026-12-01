//! The menu bar: File, Edit, View, Help.
//!
//! Written in the page rather than as the operating system's own menu, so the
//! web version and the desktop app have the same one. Dioxus's built-in
//! desktop menu was the other way round — macOS-shaped, and its Edit → Undo
//! undid inside a text field rather than undoing an edit to the molecule,
//! which is a second, different Undo sitting beside the toolbar's.
//!
//! Every item here does something Ori can already do. A menu whose entries are
//! greyed out for reasons nobody can see is worse than no menu, so an item is
//! disabled only when it genuinely cannot run (no molecule open, nothing to
//! undo, nothing selected), and the shortcut shown beside it is one that
//! really works.

use dioxus::prelude::*;

use crate::{Ori, SaveAs, Sel, Tab, copy_to_clipboard, resolve, use_ori};

/// Which menu is open, if any.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Open {
    File,
    Edit,
    View,
    Help,
}

/// Which explaining dialog is up, if any.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Sheet {
    Shortcuts,
    About,
}

#[component]
pub fn MenuBar() -> Element {
    let ori = use_ori();
    let mut open = use_signal(|| None::<Open>);
    let mut sheet = use_signal(|| None::<Sheet>);

    let loaded = ori.plasmid.read().is_some();
    let circular = ori.plasmid.read().as_ref().is_some_and(|p| p.circular);
    let (can_undo, can_redo) = (!ori.undo.read().is_empty(), !ori.redo.read().is_empty());
    let has_selection = ori.selection.read().is_some();
    // Copying needs bases. A cursor is a selection for the purpose of
    // clearing it and nothing else: there is no DNA at a point.
    let has_bases = ori
        .selection
        .read()
        .as_ref()
        .is_some_and(|s| s.cursor().is_none() && ori.plasmid.peek().as_ref().is_some_and(|p| resolve(p, s).is_some()));
    // Where "start the plasmid here" would start it: the selection's first
    // base. Turning needs somewhere to turn to, and a circle to turn.
    let turn_to = ori
        .selection
        .read()
        .clone()
        .and_then(|s| ori.plasmid.peek().as_ref().and_then(|p| resolve(p, &s)))
        .map(|r| r.start);
    let linear_view = *ori.linear_view.read();

    // Escape puts away whatever is open, which is what Escape is for. Its own
    // listener rather than the app's: the state it closes lives here.
    use_future(move || async move {
        let mut keys = document::eval(
            r#"
            document.addEventListener("keydown", e => { if (e.key === "Escape") { dioxus.send("esc"); } });
            await new Promise(() => {});
            "#,
        );
        while keys.recv::<String>().await.is_ok() {
            open.set(None);
            sheet.set(None);
        }
    });

    // Clicking a menu's own button closes it again; moving across the bar with
    // one open switches to the next, the way a menu bar is expected to behave.
    //
    // The two have to know about each other. A pointer always enters a button
    // before it clicks it, so with one menu open, clicking the next one used
    // to open it on the way in and then shut it again on the click — which is
    // why half the menus appeared empty when clicked in a row.
    let mut by_hover = use_signal(|| false);
    let mut toggle = move |which: Open| {
        let already = *open.peek() == Some(which) && !*by_hover.peek();
        open.set(if already { None } else { Some(which) });
        by_hover.set(false);
    };
    let mut hover = move |which: Open| {
        if open.peek().is_some() && *open.peek() != Some(which) {
            open.set(Some(which));
            by_hover.set(true);
        }
    };
    let mut run = move |f: &dyn Fn()| {
        f();
        open.set(None);
    };

    rsx! {
        div { class: "menubar",
            for (which , label) in [(Open::File, "File"), (Open::Edit, "Edit"), (Open::View, "View"), (Open::Help, "Help")] {
                div { class: "menu", key: "{label}",
                    button {
                        class: if open() == Some(which) { "menu-title on" } else { "menu-title" },
                        onclick: move |_| toggle(which),
                        onmouseenter: move |_| hover(which),
                        "{label}"
                    }
                    if open() == Some(which) {
                        div { class: "menu-list",
                            match which {
                                Open::File => rsx! {
                                    MenuItem {
                                        label: "Open file…",
                                        keys: "Ctrl+O",
                                        on_pick: move |_| run(&move || crate::pick_a_file(ori)),
                                    }
                                    MenuItem {
                                        label: "Join sequencing reads…",
                                        on_pick: move |_| run(&move || crate::pick_reads(ori)),
                                    }
                                    MenuSep {}
                                    MenuItem {
                                        label: "Save as GenBank",
                                        keys: "Ctrl+S",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.export(SaveAs::GenBank)),
                                    }
                                    MenuItem {
                                        label: "Save as FASTA",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.export(SaveAs::Fasta)),
                                    }
                                    MenuItem {
                                        label: "Save as SnapGene (.dna)",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.export(SaveAs::SnapGene)),
                                    }
                                    MenuSep {}
                                    MenuItem {
                                        label: "Add to library",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.library_add()),
                                    }
                                    MenuItem {
                                        label: "Export library…",
                                        disabled: ori.library.read().is_empty(),
                                        on_pick: move |_| run(&move || ori.library_export()),
                                    }
                                    MenuSep {}
                                    MenuItem {
                                        label: "Close this molecule",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.home()),
                                    }
                                },
                                Open::Edit => rsx! {
                                    MenuItem {
                                        label: "Undo",
                                        keys: "Ctrl+Z",
                                        disabled: !can_undo,
                                        on_pick: move |_| run(&move || ori.undo()),
                                    }
                                    MenuItem {
                                        label: "Redo",
                                        keys: "Ctrl+Shift+Z",
                                        disabled: !can_redo,
                                        on_pick: move |_| run(&move || ori.redo()),
                                    }
                                    MenuSep {}
                                    MenuItem {
                                        label: "Copy the selected bases",
                                        disabled: !has_bases,
                                        on_pick: move |_| run(&move || copy_selection(ori, false)),
                                    }
                                    MenuItem {
                                        label: "Copy them reverse-complemented",
                                        disabled: !has_bases,
                                        on_pick: move |_| run(&move || copy_selection(ori, true)),
                                    }
                                    MenuItem {
                                        label: "Select the whole molecule",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || select_all(ori)),
                                    }
                                    MenuItem {
                                        label: "Clear the selection",
                                        keys: "Esc",
                                        disabled: !has_selection,
                                        on_pick: move |_| run(&move || ori.clear_selection()),
                                    }
                                    MenuSep {}
                                    MenuItem {
                                        label: if circular { "Make it linear" } else { "Make it circular" },
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.set_topology(!circular)),
                                    }
                                    MenuItem {
                                        label: match turn_to {
                                            Some(at) => format!("Start the plasmid at base {}", at + 1),
                                            None => "Start the plasmid at the selection".to_string(),
                                        },
                                        disabled: !circular || turn_to.is_none(),
                                        on_pick: move |_| {
                                            run(&move || {
                                                if let Some(at) = turn_to {
                                                    ori.rotate_to(at);
                                                }
                                            })
                                        },
                                    }
                                    MenuItem {
                                        label: "Reverse-complement the whole molecule",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || ori.flip_strands()),
                                    }
                                },
                                Open::View => rsx! {
                                    MenuItem {
                                        label: if linear_view { "Draw it as a circle" } else { "Draw it as a line" },
                                        disabled: !loaded,
                                        on_pick: move |_| {
                                            run(&move || {
                                                let v = *ori.linear_view.peek();
                                                ori.linear_view.clone().set(!v);
                                            })
                                        },
                                    }
                                    MenuItem {
                                        label: "Back to the whole plasmid",
                                        disabled: !loaded,
                                        on_pick: move |_| run(&move || crate::reset_the_view(ori)),
                                    }
                                    MenuSep {}
                                    for (tab , name) in [
                                        (Tab::Features, "Features"),
                                        (Tab::Find, "Find"),
                                        (Tab::Enzymes, "Enzymes"),
                                        (Tab::Primers, "Primers"),
                                        (Tab::Digest, "Digest"),
                                        (Tab::Assembly, "Assembly"),
                                        (Tab::Library, "Library"),
                                    ] {
                                        MenuItem {
                                            key: "{name}",
                                            label: "{name}",
                                            disabled: !loaded,
                                            on_pick: move |_| run(&move || ori.tab.clone().set(tab)),
                                        }
                                    }
                                },
                                Open::Help => rsx! {
                                    MenuItem {
                                        label: "Keyboard shortcuts",
                                        on_pick: move |_| run(&move || sheet.clone().set(Some(Sheet::Shortcuts))),
                                    }
                                    MenuItem {
                                        label: "About Ori",
                                        on_pick: move |_| run(&move || sheet.clone().set(Some(Sheet::About))),
                                    }
                                },
                            }
                        }
                    }
                }
            }
        }
        // A click anywhere else puts the menu away.
        if open().is_some() {
            div { class: "menu-shade", onclick: move |_| open.set(None) }
        }
        if let Some(which) = sheet() {
            HelpSheet { which, on_close: move |_| sheet.set(None) }
        }
    }
}

#[component]
fn MenuItem(label: String, keys: Option<String>, disabled: Option<bool>, on_pick: EventHandler<()>) -> Element {
    let off = disabled.unwrap_or(false);
    rsx! {
        button {
            class: "menu-item",
            disabled: off,
            onclick: move |_| on_pick.call(()),
            span { "{label}" }
            if let Some(k) = keys.clone() {
                span { class: "menu-keys", "{k}" }
            }
        }
    }
}

#[component]
fn MenuSep() -> Element {
    rsx! {
        div { class: "menu-sep" }
    }
}

/// The two Help sheets. Short, and only things that are true.
#[component]
fn HelpSheet(which: Sheet, on_close: EventHandler<()>) -> Element {
    rsx! {
        div { class: "sheet-shade", onclick: move |_| on_close.call(()) }
        div { class: "sheet", role: "dialog", "aria-modal": "true",
            match which {
                Sheet::Shortcuts => rsx! {
                    h2 { "Keyboard and mouse" }
                    table { class: "list",
                        tbody {
                            for (k , what) in [
                                ("Ctrl+O", "Open a file"),
                                ("Ctrl+S", "Save as GenBank"),
                                ("Ctrl+Z", "Undo"),
                                ("Ctrl+Shift+Z, Ctrl+Y", "Redo"),
                                ("Ctrl+F", "Find a sequence"),
                                ("Ctrl+A", "Select the whole molecule"),
                                ("Ctrl+C", "Copy the selected bases"),
                                ("Alt+1 … Alt+9", "Show that construct"),
                                ("Esc", "Clear the selection, or leave the field"),
                                ("Drag on the DNA", "Select a region"),
                                ("Drag elsewhere", "Move the map"),
                                ("Alt-drag, middle-drag", "Move the map from anywhere"),
                                ("Scroll", "Zoom"),
                                ("Double-click", "Zoom in"),
                            ] {
                                tr { key: "{k}",
                                    td { class: "mono", "{k}" }
                                    td { "{what}" }
                                }
                            }
                        }
                    }
                },
                Sheet::About => rsx! {
                    h2 { "Ori" }
                    p { "A plasmid editor: maps, digests, primers and cloning." }
                    p { class: "muted small-text",
                        "Version {env!(\"CARGO_PKG_VERSION\")} · MIT licence · "
                        "Nothing you open leaves this computer: there is no server, no account and no telemetry, and the page is allowed to contact no host but its own."
                    }
                    p { class: "muted small-text",
                        "Protein scoring runs ESM-2 (Meta AI, MIT) through transformers.js (Apache-2.0), both installed with Ori."
                    }
                },
            }
            div { class: "sheet-actions",
                button { class: "primary", onclick: move |_| on_close.call(()), "Close" }
            }
        }
    }
}

/// Copy what is selected, as it reads on its own strand or the other one.
fn copy_selection(ori: Ori, revcomp: bool) {
    let Some(p) = ori.plasmid.peek().clone() else { return };
    let Some(sel) = ori.selection.peek().clone() else { return };
    let Some(r) = resolve(&p, &sel) else { return };
    let seq = p.subseq(r.start, r.end);
    let out = if revcomp { ori_core::dna::revcomp(&seq) } else { seq };
    copy_to_clipboard(&String::from_utf8_lossy(&out));
    ori.notice.clone().set(Some(format!(
        "Copied {} bp{}",
        out.len(),
        if revcomp { ", reverse-complemented" } else { "" }
    )));
}

/// Select every base, which is what "the whole molecule" means here.
fn select_all(ori: Ori) {
    let Some(p) = ori.plasmid.peek().clone() else { return };
    if p.is_empty() {
        return;
    }
    ori.select(Sel::Region { start: 0, end: p.len(), label: p.name.clone() });
}
