//! The Library tab: the constructs this browser keeps, and the one file they
//! travel in.
//!
//! The library lives in `ori.library` rather than in a signal here, so it
//! survives switching tabs and opening files — see the panel-state gotcha in
//! NOTES.md. What *is* local is the search box, which is about looking rather
//! than about the library.
//!
//! Sharing is deliberately a file and not an account: "Export" writes the
//! whole library as one multi-record GenBank file for the team's own drive,
//! and "Add a file" reads one back. That keeps the sequences on the machine
//! they started on, which is the thing Ori can offer that a hosted editor
//! cannot.

use dioxus::prelude::*;
use ori_core::library::STRICT_LOCUS_NAME;
use ori_core::screen;
use ori_core::verify;

use crate::use_ori;

/// Which half of the tab is showing: what the library holds, or how it got
/// that way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum View {
    Constructs,
    History,
    /// Which digest tells two constructs apart — a question about several
    /// of them at once, which is why it lives with the library rather than
    /// in the Enzymes tab.
    TellApart,
}

#[component]
pub fn LibraryPanel() -> Element {
    // Every hook first: this panel renders with no plasmid open, so an early
    // return above a hook would change the hook order (see NOTES.md).
    let ori = use_ori();
    let mut query = use_signal(String::new);
    // Local, like the search box: which of the two lists you are looking at
    // is about looking, not about the library, so it is not worth keeping
    // across a tab switch.
    let mut view = use_signal(|| View::Constructs);

    let revisions = ori.history.read().len();

    let lib = ori.library.read();
    let q = query.read().clone();
    let shown: Vec<_> = lib.search(&q).into_iter().cloned().collect();
    let (total, bases) = (lib.len(), lib.bases());
    let long: Vec<String> = lib.over_long_names().into_iter().map(str::to_string).collect();
    drop(lib);

    let open_name = ori.plasmid.read().as_ref().map(|p| p.name.clone());
    let here = open_name.clone();
    // Whether the construct on screen is a changed version of one the
    // library already holds — which is what decides between offering to add
    // it and offering to update it.
    let differs = match (ori.plasmid.read().as_ref(), open_name.as_deref()) {
        (Some(p), Some(name)) => ori.library.read().get(name).is_some_and(|stored| stored != &**p),
        _ => false,
    };

    // Revisions newest first, which is the order somebody reads a history
    // in, paired with the index `history_restore` wants. The search box
    // filters both lists, since a person looking for one construct wants
    // the same word to work in either.
    let hist = ori.history.read();
    let needle = q.trim().to_ascii_lowercase();
    let timeline: Vec<(usize, ori_core::history::Revision)> = hist
        .revisions()
        .iter()
        .enumerate()
        .rev()
        .filter(|(_, r)| needle.is_empty() || r.construct.to_ascii_lowercase().contains(&needle))
        .map(|(i, r)| (i, r.clone()))
        .collect();
    drop(hist);
    let author = ori.author.read().clone();
    // Every construct that could be compared: the library, plus the one on
    // screen when it is not in there yet — which is the usual case when
    // somebody is asking "is this the one I think it is".
    let mut comparable: Vec<String> = ori.library.read().search("").into_iter().map(|p| p.name.clone()).collect();
    if let Some(n) = open_name.clone().filter(|n| !comparable.contains(n)) {
        comparable.push(n);
    }

    rsx! {
        div { class: "library",
            // Two lists behind one tab, rather than an eighth tab: the tab
            // bar already only just fits the pane (see NOTES.md), and what
            // the library holds and how it got that way belong together.
            div { class: "view-switch",
                button {
                    class: if view() == View::Constructs { "active" } else { "" },
                    onclick: move |_| view.set(View::Constructs),
                    "Constructs ({total})"
                }
                button {
                    class: if view() == View::History { "active" } else { "" },
                    onclick: move |_| view.set(View::History),
                    "History ({revisions})"
                }
                button {
                    class: if view() == View::TellApart { "active" } else { "" },
                    onclick: move |_| view.set(View::TellApart),
                    "Tell apart"
                }
            }

            if view() == View::History {
                HistoryView { timeline, author, revisions, constructs: total }
            } else if view() == View::TellApart {
                TellApartView { names: comparable }
            } else {

            if total == 0 {
                p { class: "lede",
                    "Nothing here yet. The library is this browser's own set of constructs — "
                    "add the one on screen, or read in a library file somebody else exported."
                }
            } else {
                div { class: "stats",
                    span { "{total} construct(s)" }
                    span { "{bases} bp in all" }
                }
            }

            div { class: "panel-controls",
                if here.is_some() {
                    // When the library already holds a *different* construct
                    // under this name, "add" would put it in beside the old
                    // one rather than over it. That is the right default —
                    // the one already there may be a colleague's — but a
                    // person editing their own construct needs to say
                    // "update", and the history is what makes saying it safe.
                    if differs {
                        button {
                            class: "primary",
                            title: "Replace the one in the library. The version it replaces stays in History.",
                            onclick: move |_| ori.library_update(),
                            "Update it in the library"
                        }
                        button {
                            class: "ghost",
                            title: "Keep both: this goes in under a free name",
                            onclick: move |_| ori.library_add(),
                            "Add as a copy"
                        }
                    } else {
                        button {
                            class: "primary",
                            onclick: move |_| ori.library_add(),
                            "Add the one on screen"
                        }
                    }
                }
                label { class: "button library-import",
                    "Add a file…"
                    input {
                        r#type: "file",
                        accept: ".dna,.gb,.gbk,.genbank,.gbff,.ape,.fa,.fasta,.fna,.fas,.txt,.seq",
                        multiple: true,
                        style: "display:none",
                        onchange: move |e| {
                            let files = e.files();
                            spawn(async move {
                                // Several at once: a library is often built
                                // out of a folder of single constructs, not
                                // only out of another library.
                                for f in files {
                                    match f.read_bytes().await {
                                        Ok(b) => ori.library_merge(&b, &f.name()),
                                        Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                                    }
                                }
                            });
                        },
                    }
                }
                button {
                    class: "ghost",
                    disabled: total == 0,
                    title: "One GenBank file holding every construct — put it where the team keeps things",
                    onclick: move |_| ori.library_export(),
                    "Export library"
                }
                if total > 0 {
                    input {
                        class: "small library-search",
                        r#type: "search",
                        placeholder: "Search name or description",
                        value: "{q}",
                        oninput: move |e| query.set(e.value()),
                    }
                }
            }

            if !long.is_empty() {
                p { class: "warn small-text",
                    "Longer than {STRICT_LOCUS_NAME} characters, so some tools may read the rest of "
                    "that record's header wrongly (Ori won't): "
                    b { "{long.join(\", \")}" }
                }
            }

            if total > 0 && shown.is_empty() {
                p { class: "muted", "No construct matches “{q}”." }
            }

            if !shown.is_empty() {
                table { class: "list library-list",
                    thead {
                        tr {
                            th { "Construct" }
                            th { class: "num", "Length" }
                            th { "Shape" }
                            th { class: "num", "Features" }
                            th { class: "remove" }
                        }
                    }
                    tbody {
                        for p in shown {
                            {
                                let name = p.name.clone();
                                let (open_n, remove_n) = (name.clone(), name.clone());
                                let is_here = here.as_deref() == Some(name.as_str());
                                // Whether anybody has checked this construct
                                // against its sequencing: the first thing
                                // somebody scanning a library wants to know,
                                // and until now the last thing they could
                                // tell.
                                let checked = ori.history.read().last_check(&name).map(|r| {
                                    let passed = r.note.first().is_some_and(|n| verify::note_confirms(n));
                                    let when = if r.at.is_empty() {
                                        "an unknown date".to_string()
                                    } else {
                                        r.at[..10.min(r.at.len())].to_string()
                                    };
                                    let who = if r.who.is_empty() { String::new() } else { format!(" by {}", r.who) };
                                    (passed, format!("Checked {when}{who} · {}", r.note.join(" · ")))
                                });
                                rsx! {
                                    // The row opens the construct, the way a row
                                    // acts in every other panel here. An "Open"
                                    // button as well pushed the table past the
                                    // 450px side pane, and that pane clips rather
                                    // than scrolls, so the leftmost column simply
                                    // vanished off the edge.
                                    tr {
                                        key: "{name}",
                                        class: if is_here { "active" } else { "" },
                                        title: if is_here { "This is the construct on screen" } else { "Open {name}" },
                                        onclick: move |_| ori.library_open(&open_n),
                                        td { class: "name", title: "{name}",
                                            "{name}"
                                            // A tick, or a mark that it was
                                            // looked at and did not pass. Not
                                            // a column of its own: the table
                                            // already fills the side pane,
                                            // which clips rather than scrolls.
                                            if let Some((passed, tip)) = checked {
                                                span {
                                                    class: if passed { "checkmark ok" } else { "checkmark bad" },
                                                    title: "{tip}",
                                                    {if passed { " ✓" } else { " !" }}
                                                }
                                            }
                                        }
                                        td { class: "num", "{p.len()} bp" }
                                        td { class: "muted", {if p.circular { "circular" } else { "linear" }} }
                                        td { class: "num", "{p.features.len()}" }
                                        td { class: "remove",
                                            button {
                                                class: "ghost danger",
                                                title: "Take {name} out of the library (whatever is on screen is untouched)",
                                                onclick: move |e: Event<MouseData>| {
                                                    // Without this the row's own
                                                    // handler opens what was just
                                                    // removed.
                                                    e.stop_propagation();
                                                    ori.library_remove(&remove_n);
                                                },
                                                "✕"
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            }

            if let Some(dir) = crate::kept::folder() {
                // The desktop app: say where the files are, and let the
                // person look. Seeing library.gb in a folder is what makes
                // "your data is files you own" believable.
                p { class: "footnote kept-folder",
                    "The library and its history are files on this computer, in "
                    code { "{dir.display()}" }
                    " — nothing is uploaded. "
                    button { class: "link", onclick: move |_| crate::kept::reveal(), "Show the folder" }
                }
            } else {
                p { class: "footnote",
                    "The library is kept in this browser, on this machine — nothing is uploaded. "
                    "Export it to share it, or to keep a copy somewhere that gets backed up."
                }
            }
        }
    }
}

/// What happened to the library, newest first.
///
/// A list of blocks rather than a table. A table wants a column for the
/// change, and the change is a sentence; in a pane that is 450px wide and
/// clips rather than scrolls, that column either wraps into nonsense or
/// pushes the leftmost one off the edge — which is exactly how the first
/// version of the construct table went wrong.
#[component]
fn HistoryView(timeline: Vec<(usize, ori_core::history::Revision)>, author: String, revisions: usize, constructs: usize) -> Element {
    let ori = use_ori();

    rsx! {
        div { class: "history",
            div { class: "panel-controls",
                label { class: "who",
                    "You are"
                    input {
                        class: "small",
                        r#type: "text",
                        placeholder: "your name",
                        value: "{author}",
                        // Typing updates the name that goes on the next
                        // revision; leaving the field is when it is written
                        // to storage, so a name is not saved letter by
                        // letter as it is typed.
                        oninput: move |e| ori.author.clone().set(e.value()),
                        onchange: move |e| ori.set_author(&e.value()),
                    }
                }
                label { class: "button history-import",
                    "Sync with a team file…"
                    input {
                        r#type: "file",
                        accept: ".gb,.gbk,.genbank,.gbff",
                        style: "display:none",
                        onchange: move |e| {
                            let files = e.files();
                            spawn(async move {
                                for f in files {
                                    match f.read_bytes().await {
                                        Ok(b) => ori.team_sync(&b, &f.name()),
                                        Err(err) => ori.error.clone().set(Some(format!("{err}"))),
                                    }
                                }
                            });
                        },
                    }
                }
                button {
                    class: "ghost",
                    disabled: revisions == 0 && constructs == 0,
                    title: "The library and its history in one file. Put it where the team keeps things; whoever syncs with it keeps what you both have.",
                    onclick: move |_| ori.team_export(),
                    "Export for the team"
                }
            }

            if revisions == 0 {
                p { class: "lede",
                    "Nothing recorded yet. Adding a construct to the library, updating it after "
                    "an edit, or taking one out, each leaves a revision here — with whatever "
                    "changed written out, and a way to put it back."
                }
            } else if timeline.is_empty() {
                p { class: "muted", "No revision touches a construct by that name." }
            }

            div { class: "history-list",
                for (index , r) in timeline {
                    {
                    // A revision read from a file may say nothing about
                    // when it happened, and "undated" is the honest word
                    // for that — better than a blank cell or a made-up time.
                    let when = if r.day().is_empty() { "undated".to_string() } else { r.day().to_string() };
                    rsx! {
                    div {
                        key: "{index}",
                        class: if r.verb.is_removal() { "rev gone" } else { "rev" },
                        div { class: "rev-head",
                            span { class: "rev-name", title: "{r.construct}", "{r.construct}" }
                            span { class: "rev-when", "{when}" }
                            button {
                                class: "ghost",
                                title: "Put {r.construct} back exactly as it was at this revision, in the library and on screen",
                                onclick: move |_| ori.history_restore(index),
                                "Restore"
                            }
                        }
                        p { class: "rev-what",
                            span { class: "verb", "{r.verb.as_str()}" }
                            " by {r.who_or_unknown()}"
                            // Empty for a first revision, which has nothing
                            // to compare against, and for a removal, which
                            // the verb already explains.
                            if !r.note.is_empty() {
                                " · {r.summary()}"
                            }
                        }
                    }
                    }
                    }
                }
            }

            p { class: "footnote",
                "A revision is recorded when the library changes, not as you edit — update a "
                "construct in the library to record what you have done to it. The name above "
                "is a label, not a login: Ori has no server to check it against."
                br {}
                br {}
                "To work with somebody else, put the team file where you already keep things — "
                "a shared drive, a repository — and both sync with it. Whoever edited a "
                "construct last is the one you both end up with, and the version it replaced "
                "stays here. Nothing is uploaded anywhere."
            }
        }
    }
}

/// Which digest tells these constructs apart.
///
/// In the Library tab because that is where the constructs are: the question
/// is about several of them at once, and every other panel in Ori is about
/// the one on screen. The construct on screen is offered here too, since the
/// usual shape of the question is "is this the one I think it is, or the
/// other one on the bench".
///
/// Computed on a button rather than on every render: 249 enzyme behaviours
/// against each construct is a few hundred digests, plus a comparison per
/// pair to find the constructs no gel could separate.
#[component]
fn TellApartView(names: Vec<String>) -> Element {
    let mut ori = use_ori();
    let mut picked = use_signal(Vec::<String>::new);
    // The answer carries **the names it was computed for**, not just the
    // result. Reading the names out of the tick list instead would label the
    // lanes wrongly the moment the two could disagree — a picked construct
    // removed from the library in another tab leaves a name ticked with no
    // plasmid behind it, so the set is shorter than the list and every lane
    // after the gap is attributed to the wrong construct.
    //
    // It is also dropped whenever a tick changes, for the same reason the
    // walk in the Primers tab is: an answer about a set nobody asked about
    // is worse than no answer. See the panel-state gotcha in NOTES.md.
    let mut answer = use_signal(|| None::<(Vec<String>, screen::Screen)>);
    // The same question asked of a PCR instead of a digest: the primers are
    // already decided — a stock pair out of the freezer — so there is
    // nothing to choose and the answer is one set of lanes.
    let mut by_pcr = use_signal(|| None::<(Vec<String>, screen::PcrScreen)>);
    let mut one = use_signal(String::new);
    let mut two = use_signal(String::new);
    let chosen = picked.read().clone();
    let open_now = ori.plasmid.read().as_ref().map(|p| p.name.clone());

    let all: Vec<String> = names.clone();
    let enough = chosen.len() >= 2;

    rsx! {
        p { class: "lede",
            "Pick two or more. Ori works out which single enzyme gives them different gels — "
            "judged as a gel rather than as a list of sizes, so 4.0 kb against 4.3 kb is one band and not two."
        }
        if all.len() < 2 {
            p { class: "muted",
                "There is one construct to compare. Add another to the library, or open one and add it."
            }
        }
        table { class: "list",
            tbody {
                for name in all.iter().cloned() {
                    {
                        let on = chosen.contains(&name);
                        let here = open_now.as_deref() == Some(name.as_str());
                        let toggle = name.clone();
                        rsx! {
                            tr {
                                key: "{name}",
                                class: if on { "active" } else { "" },
                                onclick: move |_| {
                                    let mut v = picked.write();
                                    match v.iter().position(|x| x == &toggle) {
                                        Some(i) => {
                                            v.remove(i);
                                        }
                                        None => v.push(toggle.clone()),
                                    }
                                    drop(v);
                                    // Both answers belong to the set that was ticked.
                                    answer.set(None);
                                    by_pcr.set(None);
                                },
                                td { class: "tick", {if on { "☑" } else { "☐" }} }
                                td { class: "name", "{name}" }
                                td { class: "muted small-text",
                                    {if here { "on screen" } else { "" }}
                                }
                            }
                        }
                    }
                }
            }
        }
        div { class: "panel-controls",
            button {
                class: "primary",
                disabled: !enough,
                onclick: move |_| {
                    by_pcr.set(None);
                    let want = picked.read().clone();
                    let lib = ori.library.read();
                    let here = ori.plasmid.read().clone();
                    // Name and plasmid are kept together, so a name with
                    // nothing behind it drops out of both.
                    let found: Vec<(String, ori_core::plasmid::Plasmid)> = want
                        .iter()
                        .filter_map(|n| {
                            lib.get(n)
                                .cloned()
                                .or_else(|| {
                                    here.as_ref().filter(|p| &p.name == n).map(|p| (**p).clone())
                                })
                                .map(|p| (n.clone(), p))
                        })
                        .collect();
                    drop(lib);
                    let set: Vec<ori_core::plasmid::Plasmid> =
                        found.iter().map(|(_, p)| p.clone()).collect();
                    let names: Vec<String> = found.into_iter().map(|(n, _)| n).collect();
                    answer.set(Some((names, screen::tell_apart(&set))));
                },
                {if enough { "Which digest tells them apart?".to_string() } else {
                    format!("Pick {} more", 2 - chosen.len().min(2))
                }}
            }
        }
        // Or ask it of a PCR. Below the digest button rather than beside it:
        // choosing an enzyme is the answer Ori can work out on its own, and
        // this one needs the primers somebody already has.
        details { class: "pcr-screen",
            summary { "…or with a PCR I already have primers for" }
            p { class: "muted small-text",
                "A colony screen: one pair of primers, every candidate. Ori says what band each would give — and whether a gel could tell them apart, which is the thing worth knowing before the plate goes in."
            }
            div { class: "form-row",
                label {
                    "Primer 1 "
                    input {
                        class: "mono",
                        placeholder: "5′→3′",
                        value: "{one}",
                        oninput: move |e| one.set(e.value()),
                    }
                }
                label {
                    "Primer 2 "
                    input {
                        class: "mono",
                        placeholder: "5′→3′",
                        value: "{two}",
                        oninput: move |e| two.set(e.value()),
                    }
                }
            }
            button {
                class: "primary",
                disabled: !enough || one.read().trim().is_empty(),
                onclick: move |_| {
                    answer.set(None);
                    let want = picked.read().clone();
                    let lib = ori.library.read();
                    let here = ori.plasmid.read().clone();
                    let found: Vec<(String, ori_core::plasmid::Plasmid)> = want
                        .iter()
                        .filter_map(|n| {
                            lib.get(n)
                                .cloned()
                                .or_else(|| {
                                    here.as_ref().filter(|p| &p.name == n).map(|p| (**p).clone())
                                })
                                .map(|p| (n.clone(), p))
                        })
                        .collect();
                    drop(lib);
                    let set: Vec<ori_core::plasmid::Plasmid> =
                        found.iter().map(|(_, p)| p.clone()).collect();
                    let names: Vec<String> = found.into_iter().map(|(n, _)| n).collect();
                    let primers: Vec<Vec<u8>> = [one.read().clone(), two.read().clone()]
                        .iter()
                        .map(|s| ori_core::dna::clean(s.as_bytes()))
                        .collect();
                    let cond = ori_core::primer::TmConditions::default();
                    let at = ori_core::pcr::usual_anneal(&primers, cond);
                    by_pcr.set(Some((names, screen::by_pcr(&set, &primers, cond, at))));
                },
                "What would this PCR show?"
            }
        }
        if let Some((names, out)) = by_pcr.read().clone() {
            {
                let lines = out.lines(&names);
                let (head, rest) = lines
                    .split_first()
                    .map(|(h, r)| (h.clone(), r.to_vec()))
                    .unwrap_or_default();
                // Amber rather than red when the screen cannot separate
                // them: nothing is wrong, the screen just will not answer
                // the question — and the lanes below say what would.
                let class = if out.separates_all() { "ok" } else { "unsure" };
                rsx! {
                    div { class: "verdict {class}", strong { "{head}" } }
                    for (i , line) in rest.iter().enumerate() {
                        p { key: "{i}", class: "screen-line", "{line}" }
                    }
                }
            }
        }
        if let Some((names, out)) = answer.read().clone() {
            {
                let lines = out.lines(&names);
                let (head, rest) = lines
                    .split_first()
                    .map(|(h, r)| (h.clone(), r.to_vec()))
                    .unwrap_or_default();
                let class = if out.best().is_some() { "ok" } else { "bad" };
                // A few alternatives, not 178 of them: past the first
                // handful the ranking is saying the same thing again, and a
                // list that long is read as "Ori has no opinion".
                let also: Vec<screen::Choice> = out
                    .choices
                    .iter()
                    .chain(if out.choices.is_empty() { out.partial.as_slice() } else { &[] })
                    .skip(1)
                    .take(4)
                    .cloned()
                    .collect();
                rsx! {
                    div { class: "verdict {class}", strong { "{head}" } }
                    for (i , line) in rest.iter().enumerate() {
                        p { key: "{i}", class: "screen-line", "{line}" }
                    }
                    if let Some(best) = out.best() {
                        div { class: "panel-controls",
                            button {
                                class: "chip",
                                title: "Load this digest and show the gel",
                                onclick: {
                                    let e = best.enzyme.name;
                                    move |_| {
                                        ori.digest_set.set(vec![e]);
                                        ori.tab.set(crate::Tab::Digest);
                                    }
                                },
                                "Show {best.enzyme.name} on the gel"
                            }
                        }
                    }
                    if !also.is_empty() {
                        h4 { "Or" }
                        table { class: "list",
                            tbody {
                                for c in also.iter() {
                                    {
                                        let e = c.enzyme.name;
                                        let lanes = c.expect(&names).join(" ");
                                        let left = c.together.len();
                                        rsx! {
                                            tr { key: "{e}",
                                                td { class: "name", "{e}" }
                                                td { class: "small-text", "{lanes}" }
                                                td { class: "num",
                                                    if left > 0 {
                                                        span { class: "warn", "{left} pair(s) left together" }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    p { class: "footnote",
                        "One enzyme at a time: 249 distinct behaviours make some 31,000 pairs, and a single enzyme nearly always exists. Band sizes are what the digest gives, not what a gel will measure."
                    }
                }
            }
        }
    }
}
