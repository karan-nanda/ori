//! Right-hand tool panels.

use dioxus::prelude::*;
use ori_core::annotate;
use ori_core::digest;
use ori_core::excise;
use ori_core::fold;
use ori_core::fusion;
use ori_core::enzymes::{Enzyme, Overhang};
use ori_core::pcr;
use ori_core::plasmid::Plasmid;
use ori_core::primer::{self, TmConditions};
use ori_core::sequencing;

use crate::{
    EnzymeFilter, Hover, MIN_FIND_AA, MIN_FIND_DNA, Sel, Tab, sel_key, copy_to_clipboard, feature_color, find_needle,
    fmt_range, gel, resolve, strand_symbol, use_ori, visible_features,
};

#[component]
pub fn Panels() -> Element {
    let mut ori = use_ori();
    let tab = *ori.tab.read();
    rsx! {
        nav { class: "tabs",
            for (t , name) in [
                (Tab::Features, "Features"),
                (Tab::Find, "Find"),
                (Tab::Enzymes, "Enzymes"),
                (Tab::Primers, "Primers"),
                (Tab::Digest, "Digest"),
                (Tab::Assembly, "Assembly"),
                (Tab::Library, "Library"),
            ]
            {
                button {
                    class: if t == tab { "tab active" } else { "tab" },
                    onclick: move |_| ori.tab.set(t),
                    "{name}"
                }
            }
        }
        div { class: "panel",
            match tab {
                Tab::Features => rsx! { FeaturesPanel {} },
                Tab::Find => rsx! { FindPanel {} },
                Tab::Enzymes => rsx! { EnzymesPanel {} },
                Tab::Primers => rsx! { PrimersPanel {} },
                Tab::Digest => rsx! { DigestPanel {} },
                Tab::Assembly => rsx! { crate::assembly_panel::AssemblyPanel {} },
                Tab::Library => rsx! { crate::library_panel::LibraryPanel {} },
            }
        }
    }
}

/// Naming the parts of a molecule out of the ones you already have.
///
/// Lives in the Features tab because that is where somebody notices the
/// problem: they open a file and the list is empty. It offers rather than
/// acts — every row is a measurement with its source, and nothing reaches
/// the molecule until Add is pressed.
#[component]
fn Recognise() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let mut asked = use_signal(|| false);

    let library = ori.library.read();
    let refs: Vec<&Plasmid> = library.entries().iter().collect();
    let have = refs.len();

    rsx! {
        div { class: "recognise",
            if !asked() {
                button {
                    class: "chip",
                    disabled: have == 0,
                    onclick: move |_| asked.set(true),
                    "Recognise parts from my library"
                }
                if have == 0 {
                    p { class: "muted small-text",
                        "Nothing to recognise from yet. Ori names parts by matching against constructs in your own library — add some in the Library tab, and an unannotated file can be read against them. It has no built-in catalogue of parts, deliberately: see SECURITY.md and NOTES.md."
                    }
                } else {
                    p { class: "muted small-text",
                        "Matches this sequence against the {have} construct(s) in your library and offers the parts it finds. Each is a measurement, not an identification."
                    }
                }
            } else {
                {
                    let found = annotate::suggest(&p, &refs, annotate::USUAL_IDENTITY);
                    let fresh: Vec<annotate::Hit> = found.fresh().cloned().collect();
                    let verdict = found.verdict(&p);
                    rsx! {
                        p { class: "verdict anno-verdict", "{verdict}" }
                        if !fresh.is_empty() {
                            table { class: "list anno-list",
                                tbody {
                                    for h in fresh.iter().cloned() {
                                        {
                                            let len = h.len(p.len(), p.circular);
                                            let line = h.line();
                                            let also = h.also_line();
                                            rsx! {
                                                tr {
                                                    td { class: "num", "{len} bp" }
                                                    td {
                                                        div { class: "name", "{line}" }
                                                        if let Some(a) = also {
                                                            div { class: "muted small-text", "{a}" }
                                                        }
                                                    }
                                                    td {
                                                        button {
                                                            class: "chip",
                                                            onclick: {
                                                                let h = h.clone();
                                                                move |_| {
                                                                    let next = annotate::apply(
                                                                        &ori.plasmid.read().clone().unwrap(),
                                                                        std::slice::from_ref(&h),
                                                                    );
                                                                    ori.open(next, true, None);
                                                                }
                                                            },
                                                            "Add"
                                                        }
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
                                    onclick: {
                                        let all = fresh.clone();
                                        move |_| {
                                            let next = annotate::apply(
                                                &ori.plasmid.read().clone().unwrap(),
                                                &all,
                                            );
                                            let n = all.len();
                                            ori.open(next, true, Some(format!("{n} part(s) added, each named from your library")));
                                        }
                                    },
                                    "Add all {fresh.len()}"
                                }
                                button { class: "ghost", onclick: move |_| asked.set(false), "Done" }
                            }
                        } else {
                            div { class: "panel-controls",
                                button { class: "ghost", onclick: move |_| asked.set(false), "Done" }
                            }
                        }
                    }
                }
            }
        }
    }
}

#[component]
fn FeaturesPanel() -> Element {
    let mut ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let show_small = *ori.show_small.read();
    let vis = visible_features(&p, show_small);
    let hidden = p.features.len() - vis.len();
    let orfs = ori.orfs.read().clone();
    let show_orfs = *ori.show_orfs.read();
    let min_aa = *ori.min_orf_aa.read();

    rsx! {
        div { class: "panel-controls",
            label { class: "check",
                input {
                    r#type: "checkbox",
                    checked: show_small,
                    onchange: move |e| ori.show_small.set(e.checked()),
                }
                "Show features under 20 bp"
                if hidden > 0 && !show_small {
                    span { class: "muted", " ({hidden} hidden)" }
                }
            }
        }
        if p.features.is_empty() {
            p { class: "muted",
                "This file has no annotations. Turn on ORFs below to find the protein-coding regions."
            }
        }
        Recognise {}
        table { class: "list",
            tbody {
                for i in vis {
                    {
                        let f = &p.features[i];
                        let color = feature_color(&f.kind);
                        let range = fmt_range(f.start, f.end);
                        let len = p.region_len(f.start, f.end);
                        let sym = strand_symbol(f.strand);
                        let (label, kind) = (f.label.clone(), f.kind.clone());
                        let key = sel_key(&Sel::Feature(i));
                        let tip = Hover { key: key.clone(), title: label.clone(), detail: format!("{kind} · {range} · {len} bp") };
                        rsx! {
                            tr {
                                "data-key": "{key}",
                                onmouseenter: move |_| ori.hover.set(Some(tip.clone())),
                                onmouseleave: move |_| ori.hover.set(None),
                                onclick: move |_| ori.select(Sel::Feature(i)),
                                td {
                                    span { class: "swatch", style: "background:{color}" }
                                }
                                td { class: "name", title: "{label}", "{label}" }
                                td { class: "muted", "{kind}" }
                                td { class: "num", "{range}" }
                                td { class: "num", "{len} bp" }
                                td { "{sym}" }
                            }
                        }
                    }
                }
            }
        }
        Fusions {}
        h3 { "Open reading frames" }
        div { class: "panel-controls",
            label { class: "check",
                input {
                    r#type: "checkbox",
                    checked: show_orfs,
                    onchange: move |e| ori.show_orfs.set(e.checked()),
                }
                "Show on map"
            }
            label {
                "min length "
                input {
                    r#type: "number",
                    class: "small",
                    min: "10",
                    step: "10",
                    value: "{min_aa}",
                    onchange: move |e| {
                        if let Ok(v) = e.value().parse::<usize>() {
                            ori.min_orf_aa.set(v.max(10));
                        }
                    },
                }
                " aa"
            }
        }
        table { class: "list",
            tbody {
                for o in orfs.iter().copied() {
                    {
                        let range = fmt_range(o.start, o.end);
                        let sym = strand_symbol(o.strand);
                        let key = sel_key(&Sel::Orf(o));
                        let tip = Hover { key: key.clone(), title: format!("ORF · {} aa", o.aa_len), detail: range.clone() };
                        rsx! {
                            tr {
                                "data-key": "{key}",
                                onmouseenter: move |_| ori.hover.set(Some(tip.clone())),
                                onmouseleave: move |_| ori.hover.set(None),
                                onclick: move |_| {
                                    ori.show_orfs.set(true);
                                    ori.select(Sel::Orf(o));
                                },
                                td {
                                    span { class: "swatch", style: "background:#8b8fb0" }
                                }
                                td { class: "name", "ORF" }
                                td { class: "num", "{range}" }
                                td { class: "num", "{o.aa_len} aa" }
                                td { "{sym}" }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Longest hit list worth rendering. A short motif in a plasmid can match
/// hundreds of times, and a thousand rows is a scroll, not an answer.
const MAX_HITS: usize = 200;

/// Motif search: bases, with IUPAC codes and a mismatch budget, or residues
/// read across all six frames.
#[component]
fn FindPanel() -> Element {
    let mut ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let query = ori.find_query.read().clone();
    let protein = *ori.find_protein.read();
    let budget = *ori.find_mismatches.read();
    let hits = ori.find_hits.read().clone();
    let needle = find_needle(&query, protein);
    let needle_str = String::from_utf8_lossy(&needle).into_owned();
    let min = if protein { MIN_FIND_AA } else { MIN_FIND_DNA };
    let typed = !query.trim().is_empty();
    let n_hits = hits.len();
    let (unit, unit_short) = if protein { ("residues", "aa") } else { ("bases", "nt") };
    let needle_len = needle.len();

    rsx! {
        div { class: "panel-controls",
            span { "Search:" }
            for (is_protein , name) in [(false, "DNA"), (true, "protein")] {
                label { class: "check",
                    input {
                        r#type: "radio",
                        name: "findmode",
                        checked: is_protein == protein,
                        onchange: move |_| ori.find_protein.set(is_protein),
                    }
                    "{name}"
                }
            }
            if !protein {
                label {
                    "mismatches "
                    select {
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                ori.find_mismatches.set(v);
                            }
                        },
                        for k in 0..=ori_core::find::MAX_MISMATCHES {
                            option { value: "{k}", selected: k == budget, "{k}" }
                        }
                    }
                }
            }
        }
        input {
            // Named so Ctrl+F can put the cursor here; see `Ori::open_find`.
            id: "find-query",
            class: "mono wide",
            placeholder: if protein { "e.g. HHHHHH, or GXGXXG (X matches anything)" } else { "e.g. GAATTC, or TATAWAW (IUPAC codes allowed)" },
            value: "{query}",
            oninput: move |e| ori.find_query.set(e.value()),
        }
        p { class: "muted small-text",
            if protein {
                "Residues, searched in all six reading frames whether or not anything is annotated. X matches any residue, * a stop codon."
            } else {
                "Bases, searched on both strands and through the origin. Ambiguity codes (N, R, W, …) match as they should."
            }
        }

        if typed && needle.len() < min {
            p { class: "muted", "Type at least {min} {unit}." }
        } else if typed {
            div { class: "stats",
                span { class: if n_hits == 0 { "warn" } else { "" },
                    "{n_hits} match(es)"
                }
                span { "{needle_len} {unit_short}" }
                if !protein && budget > 0 {
                    span { class: "muted", "up to {budget} mismatch(es)" }
                }
            }
            for h in hits.iter().take(MAX_HITS).copied() {
                {
                    // What the motif reads as on the strand it was found on.
                    let top = p.subseq(h.start, h.end);
                    let hit_seq = if h.strand == ori_core::plasmid::Strand::Reverse {
                        ori_core::dna::revcomp(&top)
                    } else {
                        top
                    };
                    let hit_seq = String::from_utf8_lossy(&hit_seq).into_owned();
                    let len = p.region_len(h.start, h.end);
                    // Name the hit by what was searched for, not by where it is:
                    // the coordinates are already in the row.
                    let label = format!("{needle_str} match");
                    rsx! {
                        div {
                            class: "hit",
                            onclick: move |_| ori.select(Sel::Region {
                                start: h.start,
                                end: h.end,
                                label: label.clone(),
                            }),
                            "{strand_symbol(h.strand)} {fmt_range(h.start, h.end)}"
                            span { class: "muted", " · {len} bp" }
                            if h.mismatches > 0 {
                                span { class: "muted", " · {h.mismatches} mismatch(es)" }
                            }
                            span { class: "mono small-text", " {hit_seq}" }
                        }
                    }
                }
            }
            if n_hits > MAX_HITS {
                p { class: "muted small-text",
                    "Showing the first {MAX_HITS}. Lengthen the motif, or lower the mismatch budget, to narrow it down."
                }
            }
        }
    }
}

fn overhang_text(e: &Enzyme) -> String {
    match e.overhang() {
        Overhang::Blunt => "blunt".into(),
        Overhang::FivePrime(k) => format!("5′ +{k}"),
        Overhang::ThreePrime(k) => format!("3′ +{k}"),
    }
}

/// Longest list of excision digests worth offering.
const SHOWN_EXCISIONS: usize = 6;

/// "How do I cut this out?" — shown in the Enzymes tab whenever something is
/// selected, because it is an enzyme question about that selection.
#[component]
fn Excisions() -> Element {
    let mut ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let Some(sel) = ori.selection.read().clone() else { return rsx! {} };
    let Some(r) = resolve(&p, &sel) else { return rsx! {} };
    let sites = ori.sites.read().clone();
    let found = excise::excisions(&p, &sites, r.start, r.end);
    let region_len = p.region_len(r.start, r.end);
    let label = r.label.clone();

    rsx! {
        h3 { "Cut out the selection" }
        p { class: "muted small-text",
            "Digests that release {label} ({region_len} bp) on one fragment, with nothing cutting inside it. Where a digest gives more than two bands, the one you want is still far enough from the rest to cut out of the gel."
        }
        if found.is_empty() {
            p { class: "muted small-text",
                "No digest releases this region on a band you could pick out — every candidate enzyme either cuts inside it, cuts the plasmid too often, or would leave your fragment running beside another of nearly the same size. A silent site can be added to a gene from its details card."
            }
        } else {
            table { class: "list",
                thead {
                    tr {
                        th { "Digest" }
                        th { class: "num", "Fragment" }
                        th { class: "num", "Extra" }
                        th { "Cuts at" }
                        th { "" }
                    }
                }
                tbody {
                    for x in found.iter().take(SHOWN_EXCISIONS).cloned() {
                        {
                            let names = x.enzymes();
                            let digest_with = names.clone();
                            let title = names.join(" + ");
                            let (lp, rp) = (x.left_pad, x.right_pad);
                            let cuts = format!("{} / {}", x.left_cut + 1, x.right_cut + 1);
                            let (len, single) = (x.len, x.single_enzyme());
                            // How crowded the gel is, and what the band is
                            // nearest to — the thing that decides whether
                            // "take that band" is really instructions.
                            let bands = x.fragments;
                            let band_note = match x.nearest_other {
                                Some(o) if bands > 2 => format!("{bands} bands; the nearest other is {o} bp"),
                                Some(o) => format!("Two bands: {len} bp and {o} bp"),
                                None => "One band".to_string(),
                            };
                            rsx! {
                                tr {
                                    td { class: "name", title: if single { "One enzyme, cutting twice" } else { "Double digest" }, "{title}" }
                                    // The band count rides in this cell when
                                    // it is worth saying. A column of its own
                                    // pushed the table past the side pane,
                                    // which clips rather than scrolls.
                                    td { class: "num", title: "{band_note}",
                                        "{len} bp"
                                        if bands > 2 {
                                            span { class: "muted", " · {bands} bands" }
                                        }
                                    }
                                    td {
                                        class: if lp + rp == 0 { "num unique" } else { "num muted" },
                                        title: "Bases carried along either side of the selection",
                                        "+{lp} / +{rp}"
                                    }
                                    td { class: "num muted", "{cuts}" }
                                    td {
                                        button {
                                            class: "chip",
                                            title: "Load this digest and show the gel",
                                            onclick: move |_| {
                                                ori.digest_set.set(digest_with.clone());
                                                ori.tab.set(Tab::Digest);
                                            },
                                            "Digest"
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
}

#[component]
fn EnzymesPanel() -> Element {
    let mut ori = use_ori();
    let mut search = use_signal(String::new);
    let sites = ori.sites.read().clone();
    let filter = *ori.enzyme_filter.read();
    let digest_set = ori.digest_set.read().clone();
    // 603 enzymes cover 241 distinct cuts, so listing every name would be
    // listing the same row eight times over for GATC. Prototypes are shown,
    // each saying what it stands in for; a search looks through every name,
    // because somebody who owns DpnII types "DpnII".
    let needle = search().trim().to_ascii_uppercase();
    let searching = !needle.is_empty();
    let matches = |e: &Enzyme| {
        e.name.to_ascii_uppercase().contains(&needle) || e.site.contains(&needle)
    };
    // An enzyme that cuts pBR322 sixty-seven times is not an answer to
    // "which enzyme should I use", and there is a long tail of them: 180
    // prototypes cut it, of which 75 cut it three times or fewer. So the
    // list stops where an enzyme stops being useful, and says how many it
    // left. A search ignores the limit, because then the user has named the
    // enzyme and wants its sites however many there are.
    const USABLE_CUTS: usize = 3;
    let mut cutters: Vec<_> = sites
        .iter()
        .filter(|(_, c)| !c.is_empty())
        .filter(|(e, c)| {
            if searching { matches(e) } else { e.prototype && c.len() <= USABLE_CUTS }
        })
        .collect();
    cutters.sort_by_key(|(e, c)| (c.len(), e.name));
    let often = sites
        .iter()
        .filter(|(e, c)| e.prototype && c.len() > USABLE_CUTS)
        .count();

    // What a search did not find is worth saying precisely: "no sites" and
    // "no such enzyme" send somebody to different places.
    let no_sites_named = searching
        && ori_core::enzymes::ENZYMES.iter().any(&matches)
        && cutters.is_empty();
    let unknown_name = searching && !ori_core::enzymes::ENZYMES.iter().any(matches);
    let quiet = sites.iter().filter(|(e, c)| c.is_empty() && e.prototype).count();

    rsx! {
        Excisions {}
        div { class: "panel-controls",
            span { "Show on map:" }
            for (f , name) in [
                (EnzymeFilter::Unique, "unique cutters"),
                (EnzymeFilter::UpToTwo, "1–2 cutters"),
                (EnzymeFilter::None, "none"),
            ]
            {
                label { class: "check",
                    input {
                        r#type: "radio",
                        name: "enzfilter",
                        checked: f == filter,
                        onchange: move |_| ori.enzyme_filter.set(f),
                    }
                    "{name}"
                }
            }
            input {
                r#type: "search",
                class: "enzyme-search",
                placeholder: "Find an enzyme or site…",
                value: "{search}",
                oninput: move |ev| search.set(ev.value()),
            }
        }
        if searching {
            p { class: "muted small-text",
                "Searching all {ori_core::enzymes::ENZYMES.len()} enzymes, including the ones that stand in for each other."
            }
        }
        if unknown_name {
            p { class: "muted",
                "No enzyme here is called that. Ori knows the {ori_core::enzymes::ENZYMES.len()} that are sold with a single pair of cut positions — not the ones that cut both sides of their site, and not the methylation-dependent ones, whose site alone would not tell Ori where they cut."
            }
        }
        if no_sites_named {
            p { class: "muted", "That enzyme has no site in this molecule." }
        }
        table { class: "list",
            thead {
                tr {
                    th { "Enzyme" }
                    th { "Site" }
                    th { "Ends" }
                    th { class: "num", "Cuts" }
                    th { "Position(s)" }
                    th { "" }
                }
            }
            tbody {
                for (e , cuts) in cutters {
                    {
                        let e: &'static Enzyme = e;
                        let positions = cuts.iter().take(6).map(|c| c.cut.to_string()).collect::<Vec<_>>().join(", ")
                            + if cuts.len() > 6 { ", …" } else { "" };
                        let first = cuts[0].site_start;
                        let in_digest = digest_set.contains(&e.name);
                        let ends = overhang_text(e);
                        let n_cuts = cuts.len();
                        let key = sel_key(&Sel::Site { enzyme: e.name, site_start: first });
                        // The names this row stands in for: a freezer holds
                        // one of them, not necessarily this one.
                        let same: Vec<&str> =
                            ori_core::enzymes::alternatives(e).iter().map(|x| x.name).collect();
                        let also = if same.is_empty() {
                            String::new()
                        } else {
                            format!("Same cut: {}", same.join(", "))
                        };
                        let tip = Hover {
                            key: key.clone(),
                            title: e.name.to_string(),
                            detail: if also.is_empty() {
                                format!("{} · {n_cuts} site(s)", e.site)
                            } else {
                                format!("{} · {n_cuts} site(s) · {also}", e.site)
                            },
                        };
                        rsx! {
                            tr {
                                class: if n_cuts == 1 { "unique" } else { "" },
                                "data-key": "{key}",
                                onmouseenter: move |_| ori.hover.set(Some(tip.clone())),
                                onmouseleave: move |_| ori.hover.set(None),
                                onclick: move |_| ori.select(Sel::Site { enzyme: e.name, site_start: first }),
                                td { class: "name",
                                    "{e.name}"
                                    if !same.is_empty() {
                                        span { class: "muted small-text", title: "{also}", " +{same.len()}" }
                                    }
                                }
                                td { class: "mono", "{e.site}" }
                                td { class: "muted", "{ends}" }
                                td { class: "num", "{n_cuts}" }
                                td { class: "num", "{positions}" }
                                td {
                                    button {
                                        class: if in_digest { "chip on" } else { "chip" },
                                        title: "Add to virtual digest",
                                        onclick: move |ev| {
                                            ev.stop_propagation();
                                            let mut set = ori.digest_set.write();
                                            if let Some(i) = set.iter().position(|n| *n == e.name) {
                                                set.remove(i);
                                            } else {
                                                set.push(e.name);
                                            }
                                        },
                                        if in_digest { "✓ digest" } else { "+ digest" }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if !searching && (often > 0 || quiet > 0) {
            p { class: "muted small-text",
                if often > 0 {
                    "{often} more cut this more often than {USABLE_CUTS} times. "
                }
                if quiet > 0 {
                    "{quiet} have no site in it at all. "
                }
                "Search by name for any of them."
            }
        }
    }
}

/// What a primer does to itself, where there is anything to say.
///
/// Renders nothing at all most of the time, and that is the point: Ori
/// reports the structures it finds and stays quiet otherwise, so there is
/// deliberately no "looks fine" state for this to draw. Anything that
/// turned the quiet into reassurance would be making a claim
/// `ori_core::fold` refuses to make — see `WORTH_WARNING_C`.
#[component]
pub(crate) fn StructureNotes(seq: Vec<u8>, cond: TmConditions) -> Element {
    let c = fold::concerns(&seq, cond);
    if !c.any() {
        return rsx! {};
    }
    rsx! {
        ul { class: "structure-notes",
            for line in c.lines(ori_core::dna::clean(&seq).len()) {
                li { class: if line.serious { "warn" } else { "" }, "{line.text}" }
            }
        }
    }
}

/// What the primers in the tube will make on the molecule on screen.
///
/// Deliberately *below* the designing section rather than inside it: the
/// primers checked here are usually not the ones Ori just designed. They are
/// the ones already in the freezer, and the question is being asked because a
/// gel came out wrong.
///
/// Two things on screen are load-bearing, and both were added after reading
/// the output rather than the code. The **annealing temperature** is an
/// input, because it is what decides which sites fire and only the user knows
/// it; it is pre-filled with the one a person would have set for these very
/// primers, so the common case needs no thought. And the **sites found**
/// count is shown even when there is no product, because "no product" and
/// "this primer is for another plasmid" are different problems and that
/// number is what tells them apart.
#[component]
fn PcrProducts(pair: Option<(String, String)>) -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let cond = TmConditions::default();
    let mut one = use_signal(String::new);
    let mut two = use_signal(String::new);
    // None means "whatever these primers imply", which is what the field
    // shows until somebody types over it. Kept as an override rather than a
    // value so that changing a primer moves the temperature with it.
    let mut set_at = use_signal(|| None::<f64>);

    // An empty box is not a primer, but it must not shift the other one's
    // number: `lines` names them "primer 1" and "primer 2" to match the
    // labels on screen, so the positions are kept and the blanks ignored.
    let primers: Vec<Vec<u8>> = [one.read().clone(), two.read().clone()]
        .iter()
        .map(|s| ori_core::dna::clean(s.as_bytes()))
        .collect();
    let any = primers.iter().any(|s| !s.is_empty());
    let usual = pcr::usual_anneal(&primers, cond);
    let at = set_at.read().unwrap_or(usual);
    let out = any.then(|| pcr::amplify(&p, &primers, cond, at));

    rsx! {
        h3 { "What will this PCR make?" }
        p { class: "muted small-text",
            "The primers you have, against the molecule on screen. Ori finds every place each one anneals by its 3′ end — on either strand, and whether or not it was designed for this plasmid — then reports every product the pair would make. Two products is the answer that explains a gel with two bands."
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
        div { class: "form-row",
            label {
                "Anneals at "
                input {
                    r#type: "number",
                    class: "small",
                    step: "0.5",
                    value: "{at:.0}",
                    oninput: move |e| set_at.set(e.value().parse().ok()),
                }
                " °C"
            }
            if any && set_at.read().is_some() && (at - usual).abs() > 0.4 {
                button {
                    class: "ghost",
                    onclick: move |_| set_at.set(None),
                    "Use {usual:.0} °C, the usual for these"
                }
            }
            if let Some((f, r)) = pair.clone() {
                button {
                    class: "ghost",
                    onclick: move |_| {
                        one.set(f.clone());
                        two.set(r.clone());
                        set_at.set(None);
                    },
                    "Check the pair above"
                }
            }
        }
        match out {
            None => rsx! {
                p { class: "muted small-text",
                    "Paste one primer, or two. One on its own is a real question: a primer that anneals twice, facing itself, amplifies without a partner."
                }
            },
            Some(out) => {
                let lines = out.lines(&[]);
                let (head, rest) = lines
                    .split_first()
                    .map(|(h, r)| (h.clone(), r.to_vec()))
                    .unwrap_or_default();
                let class = match out.products.len() {
                    1 => "ok",
                    0 => "bad",
                    // Several bands still gives you yours, so it is a caution
                    // rather than a failure — the same use of amber the
                    // sequencing verdict makes.
                    _ => "unsure",
                };
                rsx! {
                    // Its own class as well as the shared one, for the same
                    // reason `pcr-notes` has: a check reading `.verdict`
                    // across the page finds whichever card is first in the
                    // DOM, and drive53 started reading the *ordering* verdict
                    // in the details pane the day that was added.
                    div { class: "verdict pcr-verdict {class}", strong { "{head}" } }
                    if !rest.is_empty() {
                        // Its own class as well as the shared one: the
                        // structure notes of a *primer* are rendered with
                        // `ul.structure-notes` too, and drive52.py reads
                        // those across the page.
                        ul { class: "structure-notes pcr-notes",
                            for (i , line) in rest.iter().enumerate() {
                                li { key: "{i}", "{line}" }
                            }
                        }
                    }
                    for (i , band) in out.products.iter().chain(&out.faint).enumerate() {
                        {
                            let (start, end, len) = (band.start, band.end, band.len());
                            let seq = String::from_utf8_lossy(&band.seq).into_owned();
                            let cold = !band.primes_at(out.anneal);
                            let anneal = out.anneal;
                            rsx! {
                                div { class: "hit pcr-band", key: "{i}",
                                    span {
                                        onclick: move |_| ori.select(Sel::Region {
                                            start,
                                            end,
                                            label: format!("PCR product, {len} bp"),
                                        }),
                                        "{len} bp · {fmt_range(start, end)}"
                                        if cold {
                                            span { class: "muted", " · only below {anneal:.0} °C" }
                                        }
                                    }
                                    button {
                                        class: "ghost",
                                        onclick: move |_| copy_to_clipboard(&seq),
                                        "Copy product"
                                    }
                                }
                            }
                        }
                    }
                    p { class: "stats pcr-stats",
                        span { class: if out.hits.is_empty() { "warn" } else { "" },
                            "{out.hits.len()} site(s) found"
                        }
                        span { "at {out.anneal:.0} °C" }
                    }
                }
            }
        }
    }
}

/// The three halves — thirds — of the Primers tab: designing what to
/// sequence, reading back what came of it, and comparing the result with
/// another sequence somebody already has. A view switch rather than more
/// tabs: the bar only just fits seven, and these are three ends of one job.
#[derive(Clone, Copy, PartialEq)]
enum PrimerView {
    Design,
    Verify,
    Compare,
}

#[component]
fn PrimersPanel() -> Element {
    let mut ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let view = use_signal(|| PrimerView::Design);
    if *view.read() == PrimerView::Verify {
        return rsx! {
            PrimerViewSwitch { view }
            crate::verify_panel::VerifyView {}
        };
    }
    if *view.read() == PrimerView::Compare {
        return rsx! {
            PrimerViewSwitch { view }
            crate::compare_panel::CompareView {}
        };
    }
    let cond = TmConditions::default();

    // Seed the PCR region from the current selection when the panel opens.
    let initial = ori
        .selection
        .peek()
        .as_ref()
        .and_then(|s| resolve(&p, s))
        .map(|r| (r.start + 1, if r.end == 0 { p.len() } else { r.end }, r.label));
    let mut pcr_start = use_signal(|| initial.as_ref().map(|r| r.0.to_string()).unwrap_or_default());
    let mut pcr_end = use_signal(|| initial.as_ref().map(|r| r.1.to_string()).unwrap_or_default());
    let pcr_label = initial.map(|r| r.2);
    let mut target_tm = use_signal(|| 60.0f64);
    // Computed on demand: a walk searches the whole molecule for each primer.
    let mut walk = use_signal(|| None::<sequencing::Walk>);
    // ...and thrown away when a different molecule is opened. The walk lives
    // in the panel rather than in `Ori`, so `open()` doesn't clear it, and a
    // set of primers shown over the sequence they were *not* designed for is
    // a quietly wrong answer of the worst kind. `doc` is bumped only on load.
    use_effect(move || {
        ori.doc.read();
        walk.set(None);
    });

    let query = ori.primer_query.read().clone();
    let cleaned = ori_core::dna::clean(query.as_bytes());
    let q_tm = primer::tm(&cleaned, cond);
    let q_gc = ori_core::dna::gc_fraction(&cleaned) * 100.0;
    let hits = ori.primer_hits.read().clone();

    let design = {
        let s = pcr_start.read().trim().parse::<usize>().ok();
        let e = pcr_end.read().trim().parse::<usize>().ok();
        match (s, e) {
            (Some(s), Some(e)) if s >= 1 && e <= p.len() && s != e + 1 => {
                primer::design_pcr(&p, s - 1, e % p.len(), *target_tm.read(), cond).ok_or("Region must be at least 40 bp.")
            }
            (None, None) => Err(""),
            _ => Err("Enter a start and end between 1 and the plasmid length."),
        }
    };

    // Taken before the design is rendered, since rendering consumes it.
    let designed_pair = design.as_ref().ok().map(|d| {
        (
            String::from_utf8_lossy(&d.forward.seq).into_owned(),
            String::from_utf8_lossy(&d.reverse.seq).into_owned(),
        )
    });
    let saved = ori.saved_primers.read().clone();

    rsx! {
        PrimerViewSwitch { view }
        if !saved.is_empty() {
            h3 { "Primers in this file" }
            p { class: "muted small-text", "Saved with the file. Click one to see where it binds." }
            table { class: "list",
                tbody {
                    for (i , pr) in saved.iter().enumerate() {
                        {
                            let seq = String::from_utf8_lossy(&pr.seq).into_owned();
                            let tm = primer::tm(&pr.seq, cond);
                            let (name, nt, tip) = (pr.name.clone(), pr.seq.len(), pr.description.clone());
                            let pick = seq.clone();
                            rsx! {
                                tr {
                                    key: "{i}",
                                    title: "{tip}",
                                    class: if seq == query { "active" } else { "" },
                                    onclick: move |_| ori.primer_query.set(pick.clone()),
                                    td { class: "name", "{name}" }
                                    td { class: "mono small-text", "{seq}" }
                                    td { class: "num", "{nt} nt" }
                                    td { class: "num muted",
                                        match tm {
                                            Some(t) => rsx! { "Tm {t:.0} °C" },
                                            None => rsx! {},
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        h3 { "Primer check" }
        p { class: "muted small-text",
            "Paste a primer to get its Tm, see where it binds (the 3′-most 15 nt must match; 5′ tails are fine), and be told if it folds on itself or pairs with another copy of itself."
        }
        input {
            class: "mono wide",
            placeholder: "e.g. GTAAAACGACGGCCAGT",
            value: "{query}",
            oninput: move |e| ori.primer_query.set(e.value()),
        }
        if !cleaned.is_empty() {
            div { class: "stats",
                span { "{cleaned.len()} nt" }
                span { "GC {q_gc:.0}%" }
                match q_tm {
                    Some(t) => rsx! {
                        span { "Tm {t:.1} °C" }
                    },
                    None => rsx! {
                        span { class: "warn", "Tm needs A/C/G/T only" }
                    },
                }
                if cleaned.len() >= 10 {
                    span { class: if hits.is_empty() { "warn" } else { "" },
                        "{hits.len()} binding site(s)"
                    }
                }
            }
            StructureNotes { seq: cleaned.clone(), cond }
            for h in hits.iter().copied() {
                div {
                    class: "hit",
                    onclick: move |_| ori.select(Sel::Region {
                        start: h.start,
                        end: h.end,
                        label: format!("primer binding site ({} mismatches)", h.mismatches),
                    }),
                    "{strand_symbol(h.strand)} {fmt_range(h.start, h.end)}"
                    if h.mismatches > 0 {
                        span { class: "muted", " · {h.mismatches} mismatches (5′ end)" }
                    } else {
                        span { class: "muted", " · perfect match" }
                    }
                }
            }
        }

        h3 { "Design PCR primers" }
        if let Some(l) = pcr_label {
            p { class: "muted small-text", "Seeded from selection: {l}" }
        }
        div { class: "form-row",
            label {
                "Start "
                input {
                    r#type: "number",
                    class: "small",
                    value: "{pcr_start}",
                    oninput: move |e| pcr_start.set(e.value()),
                }
            }
            label {
                "End "
                input {
                    r#type: "number",
                    class: "small",
                    value: "{pcr_end}",
                    oninput: move |e| pcr_end.set(e.value()),
                }
            }
            label {
                "Target Tm "
                input {
                    r#type: "number",
                    class: "small",
                    step: "0.5",
                    value: "{target_tm}",
                    oninput: move |e| {
                        if let Ok(v) = e.value().parse() {
                            target_tm.set(v);
                        }
                    },
                }
                " °C"
            }
        }
        match design {
            Ok(d) => {
                let f = String::from_utf8_lossy(&d.forward.seq).to_string();
                let r = String::from_utf8_lossy(&d.reverse.seq).to_string();
                let (f2, r2) = (f.clone(), r.clone());
                rsx! {
                    div { class: "primer-card",
                        div { class: "primer-title",
                            "Forward →"
                            button { class: "ghost", onclick: move |_| copy_to_clipboard(&f2), "Copy" }
                        }
                        code { "5′-{f}-3′" }
                        div { class: "stats",
                            span { "{d.forward.seq.len()} nt" }
                            span { "Tm {d.forward.tm:.1} °C" }
                            span { "GC {d.forward.gc * 100.0:.0}%" }
                            if !d.forward.gc_clamp {
                                span { class: "warn", "no 3′ GC clamp" }
                            }
                        }
                        StructureNotes { seq: d.forward.seq.clone(), cond }
                    }
                    div { class: "primer-card",
                        div { class: "primer-title",
                            "Reverse ←"
                            button { class: "ghost", onclick: move |_| copy_to_clipboard(&r2), "Copy" }
                        }
                        code { "5′-{r}-3′" }
                        div { class: "stats",
                            span { "{d.reverse.seq.len()} nt" }
                            span { "Tm {d.reverse.tm:.1} °C" }
                            span { "GC {d.reverse.gc * 100.0:.0}%" }
                            if !d.reverse.gc_clamp {
                                span { class: "warn", "no 3′ GC clamp" }
                            }
                        }
                        StructureNotes { seq: d.reverse.seq.clone(), cond }
                    }
                    // The pair, which is a different question from either
                    // primer: these two share a tube, and the structure
                    // they make between them is the one that turns a PCR
                    // into primer-dimer. Neither card above can see it.
                    if let Some(line) = fold::concerns_for_pair(&d.forward.seq, &d.reverse.seq, cond) {
                        ul { class: "structure-notes pair-note",
                            li { class: if line.serious { "warn" } else { "" }, "{line.text}" }
                        }
                    }
                    p { class: "stats",
                        span { "Product {d.product_len} bp" }
                        span { "ΔTm {(d.forward.tm - d.reverse.tm).abs():.1} °C" }
                    }
                }
            }
            Err(msg) if !msg.is_empty() => rsx! {
                p { class: "warn", "{msg}" }
            },
            Err(_) => rsx! {
                p { class: "muted small-text", "Select a feature on the map, or type a region (1-based, inclusive)." }
            },
        }
        // What the pair in the tube will actually make, which is a
        // question about the template rather than about the primers.
        PcrProducts { pair: designed_pair }
        h3 { "Sequence the whole thing" }
        p { class: "muted small-text",
            "A set of primers spaced so that every base is read by something — what you order to prove a construct is the construct. Each one is checked for binding exactly once, since a primer with two sites gives a mixed trace. Both strands designs a second set facing the other way, so every base is read by two traces that had to agree."
        }
        match walk.read().clone() {
            None => {
                // Primers the file came with are free coverage: the walk
                // designs around them rather than over them.
                let in_hand: Vec<sequencing::Owned> = saved
                    .iter()
                    .map(|pr| sequencing::Owned { name: pr.name.clone(), seq: pr.seq.clone() })
                    .collect();
                // Each button owns a copy: two handlers can't share one.
                let (twice, have) = (p.clone(), in_hand.clone());
                rsx! {
                    if !in_hand.is_empty() {
                        p { class: "muted small-text",
                            "The {in_hand.len()} primer(s) saved in this file are counted first, where they bind exactly once."
                        }
                    }
                    div { class: "panel-controls walk-start",
                        button {
                            class: "ghost",
                            onclick: move |_| {
                                walk.set(Some(sequencing::walk_with(&p, *target_tm.peek(), cond, false, &in_hand)))
                            },
                            "Design a sequencing walk"
                        }
                        button {
                            class: "ghost",
                            onclick: move |_| {
                                walk.set(Some(sequencing::walk_with(&twice, *target_tm.peek(), cond, true, &have)))
                            },
                            "Both strands"
                        }
                    }
                }
            }
            Some(w) => {
                let n_primers = w.primers.len();
                let uncovered = w.uncovered;
                let once_only = w.single_stranded;
                let complete = w.is_complete();
                let confirmed = w.is_confirmed();
                let reverse = w.primers.iter().filter(|sp| sp.letter() == 'R').count();
                // Did we *walk* both strands? An owned reverse primer makes
                // `reverse > 0` without that being true.
                let both_ways = w.both_strands;
                let counted = if both_ways {
                    format!("{} forward · {reverse} reverse", n_primers - reverse)
                } else {
                    format!("{n_primers} primers")
                };
                // What the set actually establishes, in as few words as it takes.
                let coverage = if !complete {
                    format!("{uncovered} bp unread")
                } else if confirmed {
                    "every base read both ways".to_string()
                } else if both_ways {
                    format!("{once_only} bp on one strand only")
                } else {
                    "every base read once".to_string()
                };
                let stem = crate::file_stem(&p.name);
                let already = w.primers.iter().filter(|sp| sp.owned.is_some()).count();
                // An order sheet: one name and one sequence per line. A primer
                // already in hand is not on it — the sheet is what to buy, and
                // a line for something in the freezer is a line someone pays
                // for twice.
                let sheet = w
                    .primers
                    .iter()
                    .filter(|sp| sp.owned.is_none())
                    .map(|sp| {
                        format!(
                            "{stem}_{}{}\t{}",
                            sp.letter(),
                            sp.position(),
                            String::from_utf8_lossy(&sp.primer.seq)
                        )
                    })
                    .collect::<Vec<_>>()
                    .join("\n");
                let to_order = n_primers - already;
                // A primer you already have keeps its own name; a new one is
                // named after the file and where it sits. Worked out once, so
                // the table and the structure notes below cannot disagree
                // about which primer is which.
                let name_of = |sp: &sequencing::SeqPrimer| match &sp.owned {
                    Some(had) => had.clone(),
                    None => format!("{stem}_{}{}", sp.letter(), sp.position()),
                };
                // What the set does to itself. This is where it matters most:
                // a walk hands over a dozen primers at once and they are all
                // paid for before anybody runs one. Primers already in hand
                // are included — the point is which traces will come back
                // empty, not which invoice they are on.
                let structures: Vec<(String, Vec<fold::Line>)> = w
                    .primers
                    .iter()
                    .filter_map(|sp| {
                        let c = fold::concerns(&sp.primer.seq, cond);
                        c.any().then(|| (name_of(sp), c.lines(sp.primer.seq.len())))
                    })
                    .collect();
                // How many are the serious kind is the thing to say first.
                // Four primers with a cold fold and four that cannot start
                // are the same count and a different morning, and a heading
                // that cannot tell them apart is one that gets ignored.
                let serious = structures
                    .iter()
                    .filter(|(_, lines)| lines.iter().any(|l| l.serious))
                    .count();
                let troubled: std::collections::HashSet<String> =
                    structures.iter().map(|(n, _)| n.clone()).collect();
                rsx! {
                    div { class: "stats",
                        span { "{counted}" }
                        if complete && (confirmed || !both_ways) {
                            span { "{coverage}" }
                        } else {
                            span { class: "warn", "{coverage}" }
                        }
                        if already > 0 {
                            span { "{already} already in hand · {to_order} to order" }
                        }
                        span { class: "muted", "{sequencing::READ_LEN} bp reads, first {sequencing::DEAD_ZONE} discarded" }
                    }
                    if !complete && n_primers > 0 {
                        p { class: "muted small-text",
                            "A linear molecule's first bases can't be reached by a forward primer. Both strands designs a reverse set that reads them, or use a vector primer upstream."
                        }
                    }
                    if complete && !confirmed && both_ways && !p.circular {
                        p { class: "muted small-text",
                            "Every base is read, but the stretches at each end are read from one direction only: nothing facing forward reaches a linear molecule's first bases and nothing facing back reaches its last. A circular molecule has no such ends."
                        }
                    }
                    if complete && !both_ways {
                        p { class: "muted small-text",
                            "Submissions are usually expected to be read from both directions, so that a doubtful base has a second trace to settle it — Both strands designs that set."
                        }
                    }
                    table { class: "list",
                        thead {
                            tr {
                                th { "Name" }
                                th { "Primer" }
                                th { class: "num", "At" }
                                th { class: "num", "Tm" }
                                th { "Reads" }
                            }
                        }
                        tbody {
                            for sp in w.primers.iter().cloned() {
                                {
                                    let seq = String::from_utf8_lossy(&sp.primer.seq).into_owned();
                                    let (tm, nt) = (sp.primer.tm, sp.primer.seq.len());
                                    let name = name_of(&sp);
                                    let troubles = troubled.contains(&name);
                                    let have_it = sp.owned.is_some();
                                    // Which way the trace runs, not just where it lands.
                                    let reads = if sp.letter() == 'R' {
                                        format!("← {}", fmt_range(sp.reads_start, sp.reads_end))
                                    } else {
                                        format!("{} →", fmt_range(sp.reads_start, sp.reads_end))
                                    };
                                    let (rs, re) = (sp.reads_start, sp.reads_end);
                                    let at = sp.position();
                                    rsx! {
                                        tr {
                                            class: if have_it { "have-it" } else { "" },
                                            title: if have_it { "Saved in this file — no need to order it" } else { "" },
                                            onclick: move |_| ori.select(Sel::Region {
                                                start: rs,
                                                end: re,
                                                label: "sequencing read".into(),
                                            }),
                                            td { class: "name", title: "{name}",
                                                "{name}"
                                                if have_it {
                                                    span { class: "muted", " · have it" }
                                                }
                                                if troubles {
                                                    span { class: "warn", " ⚠" }
                                                }
                                            }
                                            td { class: "mono small-text", "{seq}" }
                                            td { class: "num", "{at}" }
                                            td { class: "num muted", "{tm:.0} °C · {nt} nt" }
                                            td { class: "num muted", "{reads}" }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if !structures.is_empty() {
                        div { class: "walk-structures",
                            h4 {
                                "{structures.len()} of these fold or pair with themselves"
                                if serious == 0 {
                                    span { class: "muted", " · none over a 3′ end" }
                                } else {
                                    span { class: "warn", " · {serious} over a 3′ end" }
                                }
                            }
                            p { class: "muted small-text",
                                "A fold away from the 3′ end costs some yield and no more. One over the 3′ end, or a pair of copies that anneal there, is what gives a blank trace — and then the stretch that primer was for stays unread, which is the thing the walk was for. Worth looking at before the order goes out."
                            }
                            for (name, lines) in structures.iter().cloned() {
                                div { class: "walk-structure",
                                    span { class: "mono small-text", "{name}" }
                                    ul { class: "structure-notes",
                                        for line in lines {
                                            li { class: if line.serious { "warn" } else { "" }, "{line.text}" }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    div { class: "panel-controls",
                        button { class: "ghost", onclick: move |_| copy_to_clipboard(&sheet), "Copy order sheet" }
                        button { class: "ghost", onclick: move |_| walk.set(None), "Clear" }
                    }
                }
            }
        }

        p { class: "muted small-text footnote",
            "Tm: SantaLucia 1998 nearest-neighbour, 50 mM Na⁺, 250 nM primer. Polymerase vendors' calculators (e.g. for Q5 or Phusion) use buffer-specific corrections and can read 3–8 °C higher."
        }
    }
}

#[component]
fn DigestPanel() -> Element {
    let mut ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let chosen: Vec<&'static Enzyme> = ori.digest_set.read().iter().filter_map(|n| Enzyme::by_name(n)).collect();
    let sites = ori.sites.read().clone();
    // Prototypes that cut few enough to be worth a lane, plus whatever is
    // already picked. A chip per name would be hundreds of them, most of
    // them the same cut; and an enzyme cutting 67 times is not a digest
    // anybody is choosing from a wall of chips. The Enzymes tab has the
    // search, and an enzyme added there keeps its chip here however often
    // it cuts — which is the way to reach the rest.
    const USABLE_CUTS: usize = 3;
    let mut cutters: Vec<(&'static str, usize)> = sites
        .iter()
        .filter(|(_, c)| !c.is_empty())
        .filter(|(e, c)| {
            chosen.iter().any(|x| x.name == e.name) || (e.prototype && c.len() <= USABLE_CUTS)
        })
        .map(|(e, c)| (e.name, c.len()))
        .collect();
    cutters.sort_by_key(|&(n, c)| (c, n));
    let rest = sites
        .iter()
        .filter(|(e, c)| {
            e.prototype && c.len() > USABLE_CUTS && !chosen.iter().any(|x| x.name == e.name)
        })
        .count();
    let d = digest::digest(&p, &chosen);
    let names = chosen.iter().map(|e| e.name).collect::<Vec<_>>().join(" + ");
    let n = p.len();

    rsx! {
        p { class: "muted small-text",
            "Pick enzymes (cut count in brackets):"
            if rest > 0 {
                " {rest} more cut this more than {USABLE_CUTS} times — add those from the Enzymes tab, which has a search."
            }
        }
        div { class: "chips",
            for (name , count) in cutters {
                {
                    let on = chosen.iter().any(|e| e.name == name);
                    rsx! {
                        button {
                            class: if on { "chip on" } else { "chip" },
                            onclick: move |_| {
                                let mut set = ori.digest_set.write();
                                if let Some(i) = set.iter().position(|n| *n == name) {
                                    set.remove(i);
                                } else {
                                    set.push(name);
                                }
                            },
                            "{name} ({count})"
                        }
                    }
                }
            }
        }
        if chosen.is_empty() {
            p { class: "muted", "No enzymes chosen: showing uncut plasmid." }
        } else {
            h3 { "{names}" }
        }
        div { class: "digest-body",
            gel::Gel { fragments: d.fragments.iter().map(|f| f.len).collect::<Vec<_>>(), uncut: d.uncut_circular }
            table { class: "list",
                thead {
                    tr {
                        th { class: "num", "Size" }
                        th { "Ends" }
                        th { "Region" }
                    }
                }
                tbody {
                    for f in d.fragments.clone() {
                        {
                            let ends = format!("{} – {}", f.left.unwrap_or("end"), f.right.unwrap_or("end"));
                            let range = if d.uncut_circular { "whole plasmid".to_string() } else { fmt_range(f.start, f.end) };
                            let (s, e, len) = (f.start, f.end, f.len);
                            rsx! {
                                tr {
                                    onclick: move |_| {
                                        if len < n {
                                            ori.select(Sel::Region {
                                                start: s,
                                                end: e,
                                                label: format!("{len} bp fragment"),
                                            })
                                        }
                                    },
                                    td { class: "num", "{len} bp" }
                                    td { class: "muted", "{ends}" }
                                    td { class: "num", "{range}" }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Design, or check what came back. Deliberately two words each: the switch
/// sits in a pane that clips rather than scrolls.
#[component]
fn PrimerViewSwitch(view: Signal<PrimerView>) -> Element {
    let mut view = view;
    rsx! {
        div { class: "view-switch",
            button {
                class: if *view.read() == PrimerView::Design { "active" } else { "" },
                onclick: move |_| view.set(PrimerView::Design),
                "Design"
            }
            button {
                class: if *view.read() == PrimerView::Verify { "active" } else { "" },
                title: "Check this construct against its sequencing traces",
                onclick: move |_| view.set(PrimerView::Verify),
                "Verify"
            }
            button {
                class: if *view.read() == PrimerView::Compare { "active" } else { "" },
                title: "Compare this construct with another sequence",
                onclick: move |_| view.set(PrimerView::Compare),
                "Compare"
            }
        }
    }
}

/// Will two parts of this molecule read as one protein?
///
/// Shown under the feature list because that is where the parts are. It says
/// nothing at all unless the molecule has two coding parts, which is most
/// files: a panel that announces it has nothing to say is noise on every
/// plasmid that was never a fusion.
///
/// Two ways in, matching the two in `ori_core::fusion`: the fusions the file
/// itself says were intended, answered without being asked, and a pair you
/// name. An answer you asked for is kept with the molecule it was computed on
/// (its fingerprint), so editing a base does not leave a verdict on screen
/// about bases that have changed — the same rule as every other answer in
/// Ori.
#[component]
fn Fusions() -> Element {
    let ori = use_ori();
    let mut up = use_signal(|| 0usize);
    let mut down = use_signal(|| 0usize);
    let mut asked = use_signal(|| None::<(u32, fusion::Fusion)>);
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };

    let coding: Vec<usize> = (0..p.features.len())
        .filter(|&i| p.features[i].kind.eq_ignore_ascii_case("CDS"))
        .filter(|&i| p.features[i].strand != ori_core::plasmid::Strand::None)
        .collect();
    if coding.len() < 2 {
        return rsx! {};
    }
    let stamp = ori_core::dna::fingerprint(&p.seq);
    let found = fusion::fusions(&p);
    let mine = asked.read().clone().filter(|(s, _)| *s == stamp).map(|(_, f)| f);

    rsx! {
        h3 { "Will these read as one protein?" }
        p { class: "muted small-text",
            "A tag in front of an insert makes the protein somebody designed only if the bases between them are a whole number of codons and no stop codon is in the way. Ori does not guess which parts you meant to join: it answers the pairs this file says were meant to join — a part that does not end in a stop codon, in front of another part — and any pair you name."
        }
        for (i , f) in found.iter().enumerate() {
            FusionCard { key: "{i}", f: f.clone() }
        }
        if found.is_empty() {
            p { class: "muted small-text",
                "Every coding part here ends in its own stop codon, so this file says they are separate proteins. Name two below to ask anyway."
            }
        }
        div { class: "form-row fusion-pick",
            label {
                "First "
                select {
                    onchange: move |e| {
                        if let Ok(v) = e.value().parse::<usize>() { up.set(v) }
                    },
                    for &i in &coding {
                        option { key: "{i}", value: "{i}", selected: *up.read() == i,
                            "{part_name(&p.features[i])}"
                        }
                    }
                }
            }
            label {
                "then "
                select {
                    onchange: move |e| {
                        if let Ok(v) = e.value().parse::<usize>() { down.set(v) }
                    },
                    for &i in &coding {
                        option { key: "{i}", value: "{i}", selected: *down.read() == i,
                            "{part_name(&p.features[i])}"
                        }
                    }
                }
            }
            button {
                class: "primary",
                disabled: *up.read() == *down.read(),
                onclick: {
                    let p = p.clone();
                    move |_| {
                        let (a, b) = (*up.read(), *down.read());
                        asked.set(fusion::check(&p, &p.features[a], &p.features[b]).map(|f| (stamp, f)));
                    }
                },
                "Read these two"
            }
        }
        if let Some(f) = mine {
            FusionCard { f }
        }
    }
}

/// A feature as an option in the pair picker: its name and where it is, since
/// a vector often carries two features with the same label.
fn part_name(f: &ori_core::plasmid::Feature) -> String {
    let label = if f.label.trim().is_empty() { f.kind.clone() } else { f.label.trim().to_string() };
    format!("{label} · {}", fmt_range(f.start, f.end))
}

/// One answer: the verdict, the junction as protein, and the one thing to do
/// about it.
///
/// The button selects the bases to change rather than describing them. A stop
/// codon to remove is three bases somewhere in four thousand, and "remove the
/// stop codon at 2,814" leaves the person counting; selecting it means Delete
/// is the next keystroke. Out of frame, it selects the junction itself, which
/// is where the bases have to go.
#[component]
fn FusionCard(f: fusion::Fusion) -> Element {
    let ori = use_ori();
    let class = if f.works() { "ok" } else { "bad" };
    let line = f.line();
    let junction = f.junction(12);
    let fix = f.fix();
    rsx! {
        div { class: "verdict {class}", strong { "{line}" } }
        div { class: "hit fusion-junction",
            span { class: "mono", "{junction}" }
            if let Some(fusion::Fix::DropStop(at)) = fix {
                button {
                    class: "ghost",
                    onclick: move |_| ori.select(Sel::Region {
                        start: at,
                        end: at + 3,
                        label: "the stop codon in the way".into(),
                    }),
                    "Select the stop codon"
                }
            }
        }
    }
}
