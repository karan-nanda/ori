//! Gibson / Golden Gate assembly panel.
//!
//! Fragments are staged in `ori.assembly` and survive opening another file, so
//! a fragment from one plasmid can be combined with a fragment from the next.

use dioxus::prelude::*;
use ori_core::assembly::{self, Assembly, AssemblyPrimer, Fragment, HOMOLOGY_RANGE, Method};
use ori_core::domesticate::{Plan, Reason};
use ori_core::enzymes::Enzyme;
use ori_core::primer::TmConditions;

use crate::{copy_to_clipboard, download, resolve, use_ori};

/// Keep names usable as primer names and GenBank labels.
fn clean_name(s: &str) -> String {
    let out: String = s
        .trim()
        .chars()
        .map(|c| if c.is_alphanumeric() || "-_.".contains(c) { c } else { '_' })
        .collect();
    let out = out.trim_matches('_').to_string();
    if out.is_empty() { "fragment".into() } else { out }
}

/// Make `name` unique among the parts already staged.
fn unique_name(parts: &[Fragment], name: &str) -> String {
    let base = clean_name(name);
    if !parts.iter().any(|p| p.name == base) {
        return base;
    }
    (2..).map(|i| format!("{base}_{i}")).find(|n| !parts.iter().any(|p| p.name == *n)).unwrap_or(base)
}

fn show(seq: &[u8]) -> String {
    String::from_utf8_lossy(seq).into_owned()
}

#[component]
pub fn AssemblyPanel() -> Element {
    let mut ori = use_ori();
    let state = ori.assembly.read().clone();
    let plasmid = ori.plasmid.read().clone();
    let mut pasted = use_signal(String::new);
    let mut paste_name = use_signal(String::new);

    let selection = plasmid.as_ref().and_then(|p| {
        ori.selection.read().as_ref().and_then(|s| resolve(p, s)).map(|r| (r.start, r.end, r.label))
    });

    let enzyme = Enzyme::by_name(state.enzyme);
    let method = if state.gibson {
        Method::Gibson { homology: state.homology }
    } else {
        Method::GoldenGate { enzyme: enzyme.unwrap_or_else(|| Enzyme::by_name("BsaI").unwrap()) }
    };
    let product_name = plasmid.as_ref().map(|p| format!("{}_assembly", clean_name(&p.name))).unwrap_or_default();
    let result: Option<Result<Assembly, _>> = (!state.parts.is_empty())
        .then(|| assembly::design(&state.parts, method, &product_name, state.target_tm, TmConditions::default()));

    let mut add = move |f: Fragment| {
        let mut s = ori.assembly.write();
        let name = unique_name(&s.parts, &f.name);
        s.parts.push(Fragment { name, ..f });
    };

    rsx! {
        p { class: "muted small-text",
            "Join fragments end to end into a new circular plasmid. Ori designs the primers and checks the junctions. Staged fragments survive opening another file, so you can combine pieces from several plasmids."
        }

        h3 { "Fragments" }
        div { class: "panel-controls",
            if let Some((start, end, label)) = selection.clone() {
                button {
                    onclick: {
                        let (p, label) = (plasmid.clone(), label.clone());
                        move |_| {
                            if let Some(p) = p.clone() {
                                add(Fragment::from_region(&p, start, end, &label));
                            }
                        }
                    },
                    "+ Selection ({label})"
                }
                button {
                    title: "The whole plasmid, cut open at the start of the selection, as the backbone",
                    onclick: {
                        let p = plasmid.clone();
                        move |_| {
                            if let Some(p) = p.clone() {
                                let name = format!("{}_backbone", p.name);
                                add(Fragment::opened_at(&p, start, &name));
                            }
                        }
                    },
                    "+ Vector opened here"
                }
            } else {
                span { class: "muted small-text",
                    "Select a region or cut site on the map to add it as a fragment."
                }
            }
        }

        if state.parts.is_empty() {
            p { class: "muted", "No fragments yet." }
        }
        table { class: "list",
            tbody {
                for (i , f) in state.parts.iter().cloned().enumerate() {
                    {
                        let last = i + 1 == state.parts.len();
                        let len = f.seq.len();
                        let nfeat = f.features.len();
                        let seq = show(&f.seq);
                        rsx! {
                            tr { key: "{i}-{f.name}",
                                td { class: "num muted", "{i + 1}" }
                                td { class: "name", title: "{f.name}", "{f.name}" }
                                td { class: "num", "{len} bp" }
                                td { class: "muted small-text nowrap",
                                    if nfeat > 0 {
                                        "{nfeat} feat."
                                    }
                                }
                                td {
                                    div { class: "row-actions",
                                        button {
                                            class: "ghost icon",
                                            title: "Move up",
                                            disabled: i == 0,
                                            onclick: move |_| ori.assembly.write().parts.swap(i, i.saturating_sub(1)),
                                            "↑"
                                        }
                                        button {
                                            class: "ghost icon",
                                            title: "Move down",
                                            disabled: last,
                                            onclick: move |_| {
                                                let mut s = ori.assembly.write();
                                                if i + 1 < s.parts.len() {
                                                    s.parts.swap(i, i + 1);
                                                }
                                            },
                                            "↓"
                                        }
                                        button {
                                            class: "ghost",
                                            title: "Copy this fragment's sequence",
                                            onclick: move |_| copy_to_clipboard(&seq),
                                            "Copy"
                                        }
                                        button {
                                            class: "ghost danger",
                                            title: "Remove",
                                            onclick: move |_| {
                                                ori.assembly.write().parts.remove(i);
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

        details { class: "paste-fragment",
            summary { class: "muted small-text", "Paste a fragment (e.g. a synthetic gene)" }
            input {
                r#type: "text",
                class: "wide",
                placeholder: "Name",
                value: "{paste_name}",
                oninput: move |e| paste_name.set(e.value()),
            }
            textarea {
                class: "mono wide",
                rows: "3",
                spellcheck: "false",
                placeholder: "ACGT…",
                value: "{pasted}",
                oninput: move |e| pasted.set(e.value()),
            }
            button {
                class: "primary",
                disabled: ori_core::dna::clean(pasted.read().as_bytes()).len() < assembly::MIN_FRAGMENT,
                onclick: move |_| {
                    let name = paste_name.peek().clone();
                    let name = if name.trim().is_empty() { "insert".to_string() } else { name };
                    add(Fragment::linear(&name, pasted.peek().as_bytes()));
                    pasted.set(String::new());
                    paste_name.set(String::new());
                },
                "Add fragment"
            }
        }

        h3 { "Method" }
        div { class: "panel-controls",
            for (gibson , name) in [(true, "Gibson"), (false, "Golden Gate")] {
                label { class: "check",
                    input {
                        r#type: "radio",
                        name: "asmmethod",
                        checked: gibson == state.gibson,
                        onchange: move |_| ori.assembly.write().gibson = gibson,
                    }
                    "{name}"
                }
            }
        }
        div { class: "form-row",
            if state.gibson {
                label {
                    "Homology arm "
                    input {
                        r#type: "number",
                        class: "small",
                        min: "{HOMOLOGY_RANGE.start()}",
                        max: "{HOMOLOGY_RANGE.end()}",
                        value: "{state.homology}",
                        oninput: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                ori.assembly.write().homology = v.clamp(*HOMOLOGY_RANGE.start(), *HOMOLOGY_RANGE.end());
                            }
                        },
                    }
                    " bp"
                }
            } else {
                label {
                    "Enzyme "
                    select {
                        value: "{state.enzyme}",
                        onchange: move |e| {
                            if let Some(enz) = Enzyme::by_name(&e.value()) {
                                ori.assembly.write().enzyme = enz.name;
                            }
                        },
                        // `selected` is what actually picks the option; setting
                        // only `value` on the <select> leaves the first one showing.
                        for e in assembly::type_iis() {
                            option {
                                value: "{e.name}",
                                selected: e.name == state.enzyme,
                                "{e.name} ({e.site})"
                            }
                        }
                    }
                }
            }
            label {
                "Target Tm "
                input {
                    r#type: "number",
                    class: "small",
                    step: "0.5",
                    value: "{state.target_tm}",
                    oninput: move |e| {
                        if let Ok(v) = e.value().parse::<f64>() {
                            ori.assembly.write().target_tm = v;
                        }
                    },
                }
                " °C"
            }
        }

        if let Method::GoldenGate { enzyme } = method {
            Domestication { enzyme }
        }

        match result {
            None => rsx! {
                p { class: "muted small-text",
                    "Add at least one fragment. One fragment on its own is circularised; the first fragment is usually the backbone."
                }
            },
            Some(Err(e)) => rsx! {
                p { class: "warn", "{e}" }
            },
            Some(Ok(a)) => rsx! {
                AssemblyResult { assembly: a }
            },
        }
    }
}

/// What a change did, and whether it's one to look at twice.
fn describe(reason: &Reason) -> (String, bool) {
    match reason {
        Reason::Silent { cds, codon, aa, from, to } => (
            format!("silent in {cds} — {}{} {}→{}", *aa as char, codon + 1, show(from), show(to)),
            false,
        ),
        Reason::Neutral { inside } if inside.is_empty() => ("outside every feature".into(), false),
        Reason::Neutral { inside } => (format!("inside {}", inside.join(", ")), true),
        Reason::Coding { cds, codon, was, now, .. } => (
            format!("changes {cds} — {}{}{}", *was as char, codon + 1, *now as char),
            true,
        ),
    }
}

/// Offers to mutate away the type IIS sites sitting inside the staged
/// fragments, which Golden Gate would otherwise cut the assembly apart at.
#[component]
fn Domestication(enzyme: &'static Enzyme) -> Element {
    let mut ori = use_ori();
    let parts = ori.assembly.read().parts.clone();
    // Only fragments with a site to fix; planning is skipped for the rest.
    let jobs: Vec<(usize, Fragment, usize, Plan)> = parts
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            let found = f.internal_sites(enzyme).len();
            (found > 0).then(|| {
                let (clean, plan) = f.domesticated(enzyme);
                (i, clean, found, plan)
            })
        })
        .collect();
    if jobs.is_empty() {
        return rsx! {};
    }
    let fixable: Vec<(usize, Fragment)> =
        jobs.iter().filter(|(.., p)| !p.changes.is_empty()).map(|(i, c, ..)| (*i, c.clone())).collect();

    rsx! {
        h3 { "Domestication" }
        p { class: "muted small-text",
            "{enzyme.name} cuts every copy of its site, including the ones inside a fragment, so the assembly would come apart. These point mutations remove them: inside a CDS only where the protein is untouched, choosing the synonymous codon "
            i { "E. coli" }
            " prefers. The fragment ends are left alone, since the junctions are built on them."
        }
        if fixable.len() > 1 {
            div { class: "panel-controls",
                button {
                    class: "primary",
                    onclick: {
                        let all = fixable.clone();
                        move |_| {
                            let mut s = ori.assembly.write();
                            for (i, clean) in &all {
                                s.parts[*i] = clean.clone();
                            }
                        }
                    },
                    "Domesticate all {fixable.len()} fragments"
                }
            }
        }

        for (i , clean , found , plan) in jobs {
            div { class: "primer-card dom-card", key: "dom-{i}-{clean.name}",
                div { class: "primer-title",
                    "{clean.name} · {found} internal {enzyme.name} site" {if found == 1 { "" } else { "s" }}
                    if plan.changes.is_empty() {
                        span { class: "muted small-text", "nothing safe to change" }
                    } else {
                        button {
                            class: "primary",
                            title: "Replace the staged fragment with the domesticated sequence",
                            onclick: {
                                let clean = clean.clone();
                                move |_| ori.assembly.write().parts[i] = clean.clone()
                            },
                            "Domesticate ({plan.changes.len()} change"
                            {if plan.changes.len() == 1 { ")" } else { "s)" }}
                        }
                    }
                }
                ul { class: "warnings",
                    for c in plan.changes.iter() {
                        {
                            let (why, risky) = describe(&c.reason);
                            rsx! {
                                li { class: if risky { "warn" } else { "muted" },
                                    span { class: "mono", "{c.pos + 1} {c.from as char}→{c.to as char}" }
                                    " · {why}"
                                }
                            }
                        }
                    }
                    for u in plan.unfixable.iter() {
                        li { class: "warn",
                            "the site at {u.site_start + 1} has to stay: {u.reason}. Redesign that stretch by hand, or cut the fragment somewhere else."
                        }
                    }
                }
            }
        }
    }
}

#[component]
fn AssemblyResult(assembly: Assembly) -> Element {
    let ori = use_ori();
    let a = assembly;
    let len = a.plasmid.len();
    let gibson = a.junctions.first().is_some_and(|j| j.tm.is_some());
    let built = a.plasmid.clone();
    let built_notice = format!("Assembled {len} bp from {} fragments", a.junctions.len());

    // One text block with every primer, for ordering.
    let order_sheet: String = a
        .primers
        .iter()
        .map(|p| format!("{}\t{}\t{} nt\tTm {:.1} C (anneal)\n", p.name, show(&p.seq()), p.len(), p.tm))
        .collect();

    rsx! {
        h3 { "Product" }
        div { class: "stats",
            span { "{len} bp circular" }
            span { "{a.junctions.len()} junction(s)" }
            span { "{a.primers.len()} primers" }
        }
        div { class: "panel-controls",
            button {
                class: "primary",
                title: "Replace the current view with the assembled plasmid (it isn't saved until you export it)",
                onclick: move |_| ori.open(built.clone(), true, Some(built_notice.clone())),
                "Open assembled plasmid"
            }
            button {
                class: "ghost",
                onclick: {
                    let sheet = order_sheet.clone();
                    move |_| download("primers.tsv", &sheet)
                },
                "Download primers"
            }
        }

        if !a.warnings.is_empty() {
            h3 { "Check before you order" }
            ul { class: "warnings",
                for w in a.warnings.iter().cloned() {
                    li { class: "warn", "{w}" }
                }
            }
        }

        h3 { "Junctions" }
        table { class: "list",
            thead {
                tr {
                    th { "From" }
                    th { "To" }
                    th { if gibson { "Overlap" } else { "Overhang" } }
                    th { class: "num", "At" }
                }
            }
            tbody {
                for j in a.junctions.iter().cloned() {
                    tr {
                        td { class: "name", title: "{j.upstream}", "{j.upstream}" }
                        td { class: "name", title: "{j.downstream}", "{j.downstream}" }
                        td { class: "mono small-text",
                            "{show(&j.bases)}"
                            if let Some(t) = j.tm {
                                span { class: "muted", " · Tm {t:.0} °C" }
                            }
                        }
                        td { class: "num", "{j.at + 1}" }
                    }
                }
            }
        }

        h3 { "Primers" }
        p { class: "muted small-text",
            if gibson {
                "The highlighted 5′ tail is the homology arm; the rest anneals to the template."
            } else {
                "The highlighted 5′ tail carries the enzyme site and overhang; the rest anneals to the template."
            }
        }
        for p in a.primers.iter().cloned() {
            PrimerCard { primer: p }
        }
    }
}

#[component]
fn PrimerCard(primer: AssemblyPrimer) -> Element {
    let whole = show(&primer.seq());
    let (tail, anneal) = (show(&primer.tail), show(&primer.anneal));
    rsx! {
        div { class: "primer-card",
            div { class: "primer-title",
                "{primer.name}"
                button {
                    class: "ghost",
                    onclick: move |_| copy_to_clipboard(&whole),
                    "Copy"
                }
            }
            code {
                "5′-"
                if !tail.is_empty() {
                    span { class: "tail", "{tail}" }
                }
                "{anneal}-3′"
            }
            div { class: "stats",
                span { "{primer.len()} nt" }
                span { "Tm {primer.tm:.1} °C" }
                span { "GC {primer.gc * 100.0:.0}%" }
                if !primer.tail.is_empty() {
                    span { class: "muted", "{primer.tail.len()} nt tail" }
                }
            }
        }
    }
}
