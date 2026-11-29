//! Gibson / Golden Gate assembly panel.
//!
//! Fragments are staged in `ori.assembly` and survive opening another file, so
//! a fragment from one plasmid can be combined with a fragment from the next.

use std::rc::Rc;

use dioxus::prelude::*;
use ori_core::assembly::{self, Assembly, AssemblyPrimer, Fragment, HOMOLOGY_RANGE, Junction, Method};
use ori_core::dna::Host;
use ori_core::domesticate::{self, Change, Plan, Reason};
use ori_core::enzymes::Enzyme;
use ori_core::gateway;
use ori_core::ta;
use ori_core::infusion;
use ori_core::ligate;
use ori_core::plasmid::Plasmid;
use ori_core::fold;
use ori_core::primer::TmConditions;

use crate::protein::{Lookup, MODEL_MB, Status, use_protein};
use crate::{copy_to_clipboard, resolve, use_ori};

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

/// 1363228 → "1.4M". Codon counts are shown so the reader can weigh a ranking,
/// and for that only the order of magnitude matters.
fn compact(n: u32) -> String {
    match n {
        n if n >= 1_000_000 => format!("{:.1}M", f64::from(n) / 1e6),
        n if n >= 1_000 => format!("{}k", n / 1_000),
        n => n.to_string(),
    }
}

#[component]
pub fn AssemblyPanel() -> Element {
    let mut ori = use_ori();
    let state = ori.assembly.read().clone();
    let plasmid = ori.plasmid.read().clone();
    let mut pasted = use_signal(String::new);
    let mut paste_name = use_signal(String::new);
    // A file read for its fragments only: it is never opened, so the plasmid
    // on screen stays put. Lives in the panel, so it is forgotten on a tab
    // switch — the flow is pick file, pick part, add.
    let mut donor = use_signal(|| None::<Rc<Plasmid>>);
    let mut donor_pick = use_signal(|| "whole".to_string());
    let mut donor_error = use_signal(|| None::<String>);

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

        details { class: "file-fragment",
            summary { class: "muted small-text", "Take a fragment from another file" }
            p { class: "muted small-text",
                "Reads the file without opening it, so what you are looking at stays where it is. Pick the whole molecule, or one of its features — the annotations come along and end up on the product."
            }
            label { class: "button ghost",
                "Choose a file…"
                input {
                    r#type: "file",
                    accept: ".dna,.gb,.gbk,.genbank,.gbff,.ape,.fa,.fasta,.fna,.fas,.txt,.seq",
                    style: "display:none",
                    onchange: move |e| {
                        let files = e.files();
                        spawn(async move {
                            let Some(f) = files.into_iter().next() else { return };
                            match f.read_bytes().await {
                                Ok(bytes) => match Plasmid::parse(&bytes, &f.name()) {
                                    Ok(p) => {
                                        donor.set(Some(Rc::new(p)));
                                        donor_pick.set("whole".into());
                                        donor_error.set(None);
                                    }
                                    Err(err) => {
                                        donor.set(None);
                                        donor_error.set(Some(format!("Couldn't read {}: {err}", f.name())));
                                    }
                                },
                                Err(err) => donor_error.set(Some(format!("{err}"))),
                            }
                        });
                    },
                }
            }
            if let Some(msg) = donor_error.read().clone() {
                p { class: "warn small-text", "{msg}" }
            }
            if let Some(d) = donor.read().clone() {
                {
                    // Only the features big enough to be a fragment, since
                    // anything shorter can't be assembled anyway.
                    let choices: Vec<(usize, String)> = d
                        .features
                        .iter()
                        .enumerate()
                        .filter(|(_, f)| d.region_len(f.start, f.end) >= assembly::MIN_FRAGMENT)
                        .map(|(i, f)| {
                            (i, format!("{} · {} bp · {}", f.label, d.region_len(f.start, f.end), f.kind))
                        })
                        .collect();
                    let pick = donor_pick.read().clone();
                    let (dname, dlen) = (d.name.clone(), d.len());
                    let topo = if d.circular { "circular" } else { "linear" };
                    let donor_p = d.clone();
                    rsx! {
                        div { class: "stats",
                            span { "{dname}" }
                            span { "{dlen} bp" }
                            span { class: "muted", "{topo}" }
                            span { class: "muted", "{choices.len()} feature(s) big enough" }
                        }
                        select {
                            class: "wide",
                            onchange: move |e| donor_pick.set(e.value()),
                            option { value: "whole", selected: pick == "whole", "Whole molecule — {dlen} bp" }
                            for (i , label) in choices.iter().cloned() {
                                option { value: "{i}", selected: pick == i.to_string(), "{label}" }
                            }
                        }
                        button {
                            class: "primary",
                            onclick: move |_| {
                                let p = donor_p.clone();
                                let frag = match donor_pick.peek().parse::<usize>() {
                                    Ok(i) => p.features.get(i).map(|f| {
                                        Fragment::from_region(&p, f.start, f.end, &f.label)
                                    }),
                                    // The whole molecule, opened at its first
                                    // base: a circular donor has to be cut
                                    // somewhere to become a fragment.
                                    Err(_) => Some(Fragment::opened_at(&p, 0, &p.name)),
                                };
                                if let Some(frag) = frag {
                                    add(frag);
                                }
                            },
                            "Add fragment"
                        }
                    }
                }
            }
        }

        // Its own section, not a child of the donor block above. Nested
        // inside that `details` — a grid — it sized itself from too little
        // and overlapped the method controls underneath; and it is a
        // different job anyway, so it reads better standing on its own.
        if let Some(d) = donor.read().clone() {
            RestrictionPlans { donor: d.clone(), pick: donor_pick.read().clone() }
            InFusionPlan { donor: d.clone(), pick: donor_pick.read().clone() }
            GatewayPlan { donor: d.clone(), _pick: donor_pick.read().clone() }
            TaPlan { donor: d, pick: donor_pick.read().clone() }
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
                AssemblyResult { assembly: a, method }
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

/// One staged fragment with a site to clean up, and what can be done about it.
struct Job {
    /// Index in the staged list.
    at: usize,
    /// The fragment as staged, which a rescue is applied to.
    staged: Fragment,
    /// The same fragment with every silent fix applied.
    clean: Fragment,
    found: usize,
    plan: Plan,
}

/// Offers to mutate away the type IIS sites sitting inside the staged
/// fragments, which Golden Gate would otherwise cut the assembly apart at.
///
/// When a site has no silent way out, the protein model turns the dead end into
/// a decision: see the rescue section of `ori_core::domesticate`.
#[component]
fn Domestication(enzyme: &'static Enzyme) -> Element {
    let mut ori = use_ori();
    let protein = use_protein();
    let parts = ori.assembly.read().parts.clone();
    let host = ori.host();

    // Only fragments with a site to fix; planning is skipped for the rest.
    let jobs: Vec<Job> = {
        // What the planner reads: masked marginals where the dear pass has
        // landed, the cheap single-pass numbers otherwise. The fallback is the
        // conservative direction — leaving the wild-type residue visible makes
        // the model prefer it, so fewer substitutions clear MIN_ODDS, not more.
        let (scores, masked) = (protein.scores.read(), protein.masked.read());
        let tol = Lookup { scores: &scores, masked: &masked };
        let advice = domesticate::Advice { host: Some(host), tolerance: Some(&tol) };
        parts
            .iter()
            .enumerate()
            .filter_map(|(at, f)| {
                let found = f.internal_sites(enzyme).len();
                (found > 0).then(|| {
                    let (clean, plan) = f.domesticated_with(enzyme, advice);
                    Job { at, staged: f.clone(), clean, found, plan }
                })
            })
            .collect()
    };

    // Measure exactly the residues a dead-ended site turns on, and nothing
    // else: one masked forward pass per position is the dear part of this.
    use_effect(move || {
        if !protein.is_ready() {
            return;
        }
        // Explicit dependencies. Each batch that lands re-runs this, which
        // queues the next, until there's nothing left to ask about.
        let _ = protein.scores.read();
        let _ = protein.masked.read();
        let parts = ori.assembly.read().parts.clone();

        let mut want: Vec<(String, Vec<usize>)> = vec![];
        for f in &parts {
            if f.internal_sites(enzyme).is_empty() {
                continue;
            }
            protein.ensure_scored(&domesticate::proteins(&f.seq, false, &f.features));
            // Which sites are stuck doesn't depend on the model — it only
            // decides what to offer for them — so this plan is the cheap one.
            let (_, plan) = f.domesticated(enzyme);
            for u in &plan.unfixable {
                let at = domesticate::residues_at(&f.seq, false, &f.features, u.site_start, enzyme.site.len());
                for (p, i) in at {
                    match want.iter_mut().find(|(q, _)| *q == p) {
                        Some((_, idx)) => idx.push(i),
                        None => want.push((p, vec![i])),
                    }
                }
            }
        }
        // One call per protein: only the first gets through (passes are queued),
        // and finishing it re-runs this effect for the next.
        for (p, idx) in &want {
            protein.ensure_masked(p, idx);
        }
    });

    if jobs.is_empty() {
        return rsx! {};
    }
    let fixable: Vec<(usize, Fragment)> = jobs
        .iter()
        .filter(|j| !j.plan.changes.is_empty())
        .map(|j| (j.at, j.clean.clone()))
        .collect();
    // A site nothing silent can clear is where the model earns its keep,
    // so that is where it's offered rather than buried in the sequence view.
    let stuck = jobs.iter().any(|j| j.plan.stuck() > 0);

    rsx! {
        h3 { "Domestication" }
        p { class: "muted small-text",
            "{enzyme.name} cuts every copy of its site, including the ones inside a fragment, so the assembly would come apart. These point mutations remove them: inside a CDS only where the protein is untouched, choosing the synonymous codon the host below reads most often. The fragment ends are left alone, since the junctions are built on them. Where no silent change will do, Ori can ask a protein model what else would fit and offer those one at a time."
        }
        div { class: "form-row",
            label {
                "Codon usage "
                select {
                    value: "{host.name}",
                    onchange: move |e| {
                        if let Some(h) = Host::by_name(&e.value()) {
                            ori.host.set(h.name);
                        }
                    },
                    for h in ori_core::dna::HOSTS {
                        option {
                            value: "{h.name}",
                            selected: h.name == host.name,
                            title: "{h.latin} — Kazusa, {compact(h.codons)} codons counted",
                            "{h.name}"
                        }
                    }
                }
            }
            span { class: "muted small-text",
                i { "{host.latin}" }
                // Shown because the tables differ by three orders of
                // magnitude, and how much a ranking is worth depends on it.
                " · {compact(host.codons)} codons counted"
            }
        }
        if fixable.len() > 1 {
            div { class: "panel-controls",
                button {
                    class: "primary",
                    // Silent changes only, always. A substitution that alters a
                    // protein is never part of a "fix everything" button — the
                    // core keeps those out of `plan.changes` for this reason.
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
        if stuck {
            StuckHint {}
        }

        for job in jobs {
            {
                let Job { at, staged, clean, found, plan } = job;
                // A pasted fragment arrives as bare bases, so the frames come
                // from the sequence itself. Named here because everything below
                // is reasoning about a frame Ori inferred rather than one the
                // author wrote down, and the reader is entitled to know which.
                let inferred: Vec<String> = if domesticate::has_cds(&staged.features) {
                    vec![]
                } else {
                    domesticate::reading_frames(&staged.seq, false, &staged.features)
                        .iter()
                        .map(|f| f.label.clone())
                        .collect()
                };
                rsx! {
                    div { class: "primer-card dom-card", key: "dom-{at}-{clean.name}",
                        div { class: "primer-title",
                            "{clean.name} · {found} internal {enzyme.name} site" {if found == 1 { "" } else { "s" }}
                            if plan.changes.is_empty() {
                                span { class: "muted small-text", "nothing silent to change" }
                            } else {
                                button {
                                    class: "primary",
                                    title: "Replace the staged fragment with the domesticated sequence",
                                    onclick: {
                                        let clean = clean.clone();
                                        move |_| ori.assembly.write().parts[at] = clean.clone()
                                    },
                                    "Domesticate ({plan.changes.len()} change"
                                    {if plan.changes.len() == 1 { ")" } else { "s)" }}
                                }
                            }
                        }
                        if !inferred.is_empty() {
                            p { class: "muted small-text inferred-frames",
                                "Nothing is annotated on this fragment, so the reading "
                                {if inferred.len() == 1 { "frame is" } else { "frames are" }}
                                " Ori's own: "
                                span { class: "mono", "{inferred.join(\", \")}" }
                                ". Changes below are judged against "
                                {if inferred.len() == 1 { "it" } else { "those" }}
                                ", not against an annotation — an open reading frame of {domesticate::MIN_INFERRED_AA} codons or more is read as coding, on either strand."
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
                                    "the site at {u.site_start + 1} has to stay: {u.reason}."
                                    if u.rescues.is_empty() {
                                        " Redesign that stretch by hand, or cut the fragment somewhere else."
                                    }
                                }
                            }
                        }
                        for u in plan.unfixable.iter().filter(|u| !u.rescues.is_empty()) {
                            Rescues {
                                site: u.site_start,
                                offers: u.rescues.clone(),
                                apply: {
                                    let (staged, plan) = (staged.clone(), plan.clone());
                                    EventHandler::new(move |c: Change| {
                                        ori.assembly.write().parts[at] = staged.with(&plan, &c);
                                    })
                                },
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Turning the model on, offered where it pays for itself: beside a site that
/// has no silent way out.
#[component]
fn StuckHint() -> Element {
    let protein = use_protein();
    let status = protein.status.read().clone();
    rsx! {
        p { class: "muted small-text",
            match status {
                Status::Off => rsx! {
                    "One site has no silent way out. A protein language model can say whether the residues there are ones evolution has been holding, which turns that into a choice rather than a dead end. "
                    button {
                        class: "ghost",
                        title: "Loads the protein language model that ships with Ori ({MODEL_MB} MB) and runs it here. Nothing is downloaded and your sequence is not uploaded.",
                        onclick: move |_| protein.enable(),
                        "Score the proteins"
                    }
                },
                Status::Loading(p) => rsx! { "Loading protein model… {p}% of {MODEL_MB} MB" },
                Status::Ready => rsx! {
                    "Scoring the residues at the sites with no silent fix. Each one is re-read with the residue hidden, which takes a moment."
                },
                Status::Failed(e) => rsx! { "The protein model could not be loaded: {e}" },
            }
        }
    }
}

/// One offered substitution, unpacked for display.
#[derive(Clone)]
struct Offer {
    cds: String,
    codon: usize,
    was: u8,
    now: u8,
    constraint: f32,
    p_was: f32,
    p_now: f32,
    masked: bool,
}

impl Offer {
    /// The mutation the way a protein engineer writes it: `G239S`.
    fn label(&self) -> String {
        format!("{}{}{}", self.was as char, self.codon + 1, self.now as char)
    }

    /// The two probabilities, which are the whole argument for the change.
    fn odds(&self) -> String {
        format!(
            "{} {:.0}% vs {} {:.0}%",
            self.now as char,
            self.p_now * 100.0,
            self.was as char,
            self.p_was * 100.0
        )
    }

    /// How the numbers were come by, which decides how much they're worth.
    fn reading(&self) -> &'static str {
        if self.masked {
            "What the model expects at that position with the residue that's there hidden from it."
        } else {
            "Read with the residue that's there still visible, which makes the model favour it — so the alternative is understated."
        }
    }

    /// How opinionated the model is about the position at all, as a word.
    /// Deliberately not a verdict on the change: a concentrated distribution
    /// can be concentrated on the replacement.
    fn concentration(&self) -> &'static str {
        match self.constraint {
            c if c >= 0.6 => "the model has a firm view of this position",
            c if c >= 0.35 => "the model has some view of this position",
            _ => "the model has little view of this position",
        }
    }
}

/// The substitutions offered for one site that nothing silent could clear.
///
/// Each one changes the protein, so each is applied on its own, by its own
/// button, with the model's numbers next to it. There is deliberately no
/// "apply all": the whole point is that someone looks at these.
#[component]
fn Rescues(site: usize, offers: Vec<Change>, apply: EventHandler<Change>) -> Element {
    // Flattened before rendering: every offer is a `Reason::Coding` by
    // construction, and unpacking it here keeps the markup free of a match
    // whose other arm can't happen.
    let offers: Vec<(Change, Offer)> = offers
        .into_iter()
        .filter_map(|c| match c.reason.clone() {
            Reason::Coding { cds, codon, was, now, constraint, p_was, p_now, masked, .. } => {
                Some((c, Offer { cds, codon, was, now, constraint, p_was, p_now, masked }))
            }
            _ => None,
        })
        .collect();

    rsx! {
        div { class: "rescues",
            p { class: "small-text",
                "Nothing silent clears the site at {site + 1}. These substitutions would, at the cost of changing the protein. The percentages are what the model expects at that position — a prior drawn from natural proteins, not a prediction about your experiment."
            }
            ul { class: "warnings",
                for (c , o) in offers {
                    li { key: "{c.pos}-{c.to}",
                        span { class: "mono", "{c.pos + 1} {c.from as char}→{c.to as char}" }
                        " · {o.cds} {o.label()} · "
                        span { title: "{o.reading()}", "{o.odds()}" }
                        span { class: "muted", title: "{o.concentration()}", " · {o.constraint:.2}" }
                        button {
                            class: "ghost",
                            title: "Replace the staged fragment with the domesticated sequence including this one protein change",
                            onclick: move |_| apply.call(c.clone()),
                            "Use {o.label()}"
                        }
                    }
                }
            }
        }
    }
}

/// Junctions whose overhang would misbehave, each with the places it could be
/// moved to instead.
///
/// Moving a junction doesn't change the product — it is the fragments
/// concatenated either way — so this only re-chooses which bases become the
/// sticky end. That's why it can be a button rather than advice; see
/// `assembly::suggest_shifts`.
#[component]
fn Shifts(enzyme: &'static Enzyme, junctions: Vec<Junction>) -> Element {
    let mut ori = use_ori();
    let parts = ori.assembly.read().parts.clone();
    let clashes: Vec<(usize, String)> = (0..junctions.len())
        .filter_map(|i| assembly::overhang_clash(&junctions, i).map(|why| (i, why)))
        .collect();
    if clashes.is_empty() {
        return rsx! {};
    }

    // With more than one junction in trouble, fixing them one at a time can be
    // a dead end: each one's best move is blocked by an overhang that is itself
    // about to move. So offer the whole arrangement as well.
    let whole = (clashes.len() > 1).then(|| assembly::clean_set(&parts, enzyme)).flatten();

    rsx! {
        div { class: "rescues shifts",
            p { class: "small-text",
                "A junction can be moved along the sequence without changing the finished plasmid at all — the bases simply change hands between the two fragments, so a different four become the sticky end. These are the nearest positions whose overhang is clean and at least two bases clear of every other junction."
            }
            if let Some(set) = whole {
                {
                    let moves = set
                        .shifts
                        .iter()
                        .map(|s| format!("{} by {} bp", s.junction + 1, s.delta))
                        .collect::<Vec<_>>()
                        .join(", ");
                    let (n_moves, total) = (set.shifts.len(), set.total_shift());
                    let fragments = set.fragments.clone();
                    rsx! {
                        ul { class: "warnings",
                            li {
                                strong { "All {clashes.len()} junctions at once: " }
                                "move {moves} — {n_moves} junction(s), {total} bp in all."
                                button {
                                    class: "primary",
                                    title: "Move every junction that needs moving, in one step. The finished plasmid is unchanged.",
                                    onclick: move |_| {
                                        ori.assembly.write().parts = fragments.clone();
                                    },
                                    "Fix the whole set"
                                }
                            }
                        }
                    }
                }
            } else if clashes.len() > 1 {
                ul { class: "warnings",
                    li { class: "muted",
                        "No arrangement within {assembly::MAX_SHIFT} bases makes all {clashes.len()} clean together. The moves below fix one junction each; past that the fragments need re-cutting or reordering."
                    }
                }
            }
            for (i , why) in clashes {
                {
                    let shifts = assembly::suggest_shifts(&parts, enzyme, i);
                    rsx! {
                        ul { class: "warnings", key: "shift-{i}",
                            li { class: "warn", "{why}." }
                            if shifts.is_empty() {
                                li { class: "muted",
                                    "Nothing within {assembly::MAX_SHIFT} bases either way is clear. Re-cut the fragment somewhere else, or reorder the fragments so the two ends don't meet."
                                }
                            }
                            for s in shifts.into_iter().take(3) {
                                li { key: "{s.delta}",
                                    span { class: "mono", "{show(&s.bases)}" }
                                    " · {s.delta.abs()} bp "
                                    {if s.delta > 0 { "later" } else { "earlier" }}
                                    button {
                                        class: "ghost",
                                        title: "Move the junction, which only changes where the two fragments are cut",
                                        onclick: {
                                            let parts = parts.clone();
                                            move |_| {
                                                if let Ok(moved) = assembly::shifted(&parts, i, s.delta) {
                                                    ori.assembly.write().parts = moved;
                                                }
                                            }
                                        },
                                        "Move junction"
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
fn AssemblyResult(assembly: Assembly, method: Method) -> Element {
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
                onclick: move |_| {
                    let (p, notice) = (built.clone(), built_notice.clone());
                    // The parts may be from the construct on screen, edits and
                    // all; replacing it with the product asks first like any
                    // other way of taking it off screen.
                    ori.replace_then(&p.name.clone(), move |ori| ori.open(p, true, Some(notice)));
                },
                "Open assembled plasmid"
            }
            button {
                class: "ghost",
                onclick: {
                    let sheet = order_sheet.clone();
                    move |_| ori.offer("primers.tsv".into(), crate::save::Payload::Text(sheet.clone()), String::new(), |_| {})
                },
                "{crate::save::VERB} primers"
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
        if let Method::GoldenGate { enzyme } = method {
            Shifts { enzyme, junctions: a.junctions.clone() }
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
        // Each fragment is amplified in its own reaction, so the pair
        // question is asked per fragment — `gfp_F` against `gfp_R` — and
        // never across fragments, whose primers never share a tube.
        for (name, line) in pair_notes(&a.primers) {
            div { class: "walk-structure",
                span { class: "mono small-text", "{name}" }
                ul { class: "structure-notes",
                    li { class: if line.serious { "warn" } else { "" }, "{line.text}" }
                }
            }
        }
    }
}

/// The two primers of each fragment against each other.
///
/// Assembly primers carry a 5′ tail — a homology arm or an enzyme site and
/// overhang — and a tail is the most fold-prone thing Ori ever adds to a
/// primer: it is GC-rich, it is often near-palindromic, and it is bolted on
/// without regard to what the annealing half already is. The two primers of
/// one fragment carry *related* tails, which is exactly the way to make
/// them anneal to each other.
fn pair_notes(primers: &[AssemblyPrimer]) -> Vec<(String, fold::Line)> {
    let cond = TmConditions::default();
    let mut out = Vec::new();
    for f in primers.iter().filter(|p| p.name.ends_with("_F")) {
        let stem = &f.name[..f.name.len() - 2];
        let Some(r) = primers.iter().find(|p| p.name == format!("{stem}_R")) else { continue };
        if let Some(line) = fold::concerns_for_pair(&f.seq(), &r.seq(), cond) {
            out.push((format!("{} + {}", f.name, r.name), line));
        }
    }
    out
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
            // The whole primer, tail included: a tail that pairs with the
            // annealing half is the classic way a Gibson primer fails, and
            // the 3′ end it would hold down is the end that has to start.
            crate::panels::StructureNotes { seq: primer.seq(), cond: TmConditions::default() }
        }
    }
}

/// Putting one fragment into the plasmid on screen with restriction enzymes.
///
/// It lives under the donor picker rather than beside Gibson and Golden Gate
/// because it is a different shape of job: those stage several fragments and
/// design primers, this takes one piece and asks which digest would carry
/// it. The donor file and the chosen feature are the ones already picked
/// above, so nothing is chosen twice.
#[component]
fn RestrictionPlans(donor: Rc<Plasmid>, pick: String) -> Element {
    let ori = use_ori();
    let Some(vector) = ori.plasmid.read().clone() else { return rsx! {} };
    let v_sites = ori.sites.read().clone();
    // The donor's own sites. Worked out here rather than memoised because
    // this component only re-renders when the donor or the chosen piece
    // changes, which is exactly when they would have to be worked out again.
    let d_sites = ori_core::enzymes::find_all(&donor.seq, donor.circular);

    // Restriction cloning moves a *piece*, so it needs one named: the whole
    // molecule is not a piece, it is the thing a piece is cut out of.
    let Some(region) = pick.parse::<usize>().ok().and_then(|i| donor.features.get(i)).map(|f| {
        (f.start, f.end, f.label.clone(), donor.region_len(f.start, f.end))
    }) else {
        return rsx! {
            h3 { "Cut and paste with enzymes" }
            p { class: "muted small-text",
                "Pick a feature above to move it into {vector.name} with restriction enzymes. The whole molecule is not a piece — it is what a piece is cut out of."
            }
        };
    };
    let (start, end, label, want_len) = region;
    let found = ligate::plans(&vector, &v_sites, &donor, &d_sites, (start, end));

    rsx! {
        h3 { "Cut and paste with enzymes" }
        p { class: "muted small-text",
            "Digests that would move {label} ({want_len} bp) into {vector.name}: each cuts the vector twice, cuts {donor.name} either side of the piece, and nowhere inside it."
        }
        if found.is_empty() {
            p { class: "muted small-text",
                "No digest does it with one or two enzymes from the catalogue — every candidate either cuts inside the piece, cuts the vector too often, or leaves ends that will not join. Gibson or Golden Gate above do not need matching sites."
            }
        } else {
            table { class: "list",
                thead {
                    tr {
                        th { "Digest" }
                        th { class: "num", "Insert" }
                        th { "What to expect" }
                        th { "" }
                    }
                }
                tbody {
                    for plan in found.iter().take(6).cloned() {
                        {
                            let names = plan.enzymes.join(" + ");
                            let note = expectation(&plan);
                            let clean = plan.clean();
                            let extra = plan.extra;
                            let in_len = plan.insert_len;
                            let product_name = format!("{}_{}", crate::file_stem(&vector.name), crate::file_stem(&label));
                            let made = plan.product.clone();
                            let insert_label = label.clone();
                            rsx! {
                                tr {
                                    td { class: "name", title: "{plan.enzymes.join(\" and \")}", "{names}" }
                                    td {
                                        class: "num",
                                        title: "{extra} bp of {donor.name} comes along either side",
                                        "{in_len} bp"
                                    }
                                    td { class: if clean { "small-text" } else { "small-text warn" }, "{note}" }
                                    td {
                                        button {
                                            class: "chip",
                                            title: "Build it and open the product",
                                            onclick: move |_| {
                                                let p = ligate::to_plasmid(&made, &product_name, &insert_label);
                                                let n = p.len();
                                                // The vector's genes come across with it, and
                                                // the ones this digest cut through are in the
                                                // product as parts of themselves. Said here
                                                // because the map cannot show it: a feature
                                                // called `tet` that is half of tet looks
                                                // exactly like tet.
                                                let cut_through = made.trimmed();
                                                let also = if cut_through.is_empty() {
                                                    String::new()
                                                } else {
                                                    format!(" · {} cut through, so the product has part of it", cut_through.join(" and "))
                                                };
                                                let msg = format!("{} · {n} bp · from a {names} digest{also}", p.name);
                                                ori.replace_then(&p.name.clone(), move |ori| {
                                                    ori.open(p, true, Some(msg));
                                                });
                                            },
                                            "Build"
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

/// Putting one fragment in without needing a single matching site.
///
/// It sits directly under [`RestrictionPlans`] and shares its two inputs — the
/// donor file and the feature picked above — because it answers the same wish
/// in the case that panel has to refuse: In-Fusion needs no site in common
/// between vector and insert, so "no digest does it" is where this starts
/// being the answer rather than the fallback.
///
/// The one thing it does need is somewhere to open the vector, so the choice
/// offered is the enzymes that cut it exactly once. That is the method's own
/// shape: linearise the vector wherever is convenient, since the arms are
/// designed to match whatever the cut turned out to be.
#[component]
fn InFusionPlan(donor: Rc<Plasmid>, pick: String) -> Element {
    let ori = use_ori();
    let mut chosen = use_signal(String::new);
    let Some(vector) = ori.plasmid.read().clone() else { return rsx! {} };

    // Enzymes cutting the vector exactly once, which is the simplest way to
    // open it and always available. A double digest would avoid the empty
    // re-closing this warns about; it is not offered yet.
    let singles: Vec<&'static Enzyme> = ori
        .sites
        .read()
        .iter()
        .filter(|(_, s)| s.len() == 1)
        .map(|(e, _)| *e)
        .collect();

    let Some(region) = pick.parse::<usize>().ok().and_then(|i| donor.features.get(i)) else {
        return rsx! {
            h3 { "In-Fusion: one PCR, no matching sites" }
            p { class: "muted small-text",
                "Pick a feature above to put it into {vector.name} without needing a site the two share."
            }
        };
    };
    let label = clean_name(&region.label);
    let insert = donor.subseq(region.start, region.end);

    let picked = singles.iter().copied().find(|e| e.name == chosen.read().as_str());
    let designed = picked.map(|e| {
        let cut = ligate::cut(&vector, &[e]);
        // A circular vector cut once gives one piece; a linear one gives two,
        // and the larger is the one somebody means by "the vector".
        match cut.into_iter().max_by_key(|p| p.len()) {
            Some(piece) => infusion::design(
                &piece,
                &insert,
                &label,
                &format!("{}_{}", crate::file_stem(&vector.name), crate::file_stem(&label)),
                infusion::ARM,
                60.0,
                TmConditions::default(),
            ),
            None => Err(infusion::InFusionError(format!("{} does not cut {}", e.name, vector.name))),
        }
    });

    rsx! {
        h3 { "In-Fusion: one PCR, no matching sites" }
        p { class: "muted small-text",
            "Open {vector.name} with any single enzyme and amplify {label} ({insert.len()} bp) with two primers that copy the cut ends. Nothing has to match between the two molecules, and the join leaves no scar."
        }
        if singles.is_empty() {
            p { class: "muted small-text",
                "No enzyme in the catalogue cuts {vector.name} exactly once, so there is no simple way to open it."
            }
        } else {
            div { class: "form-row",
                label { r#for: "if-enzyme", "Open the vector with" }
                select {
                    id: "if-enzyme",
                    class: "if-enzyme",
                    onchange: move |e| chosen.set(e.value()),
                    option { value: "", "Pick an enzyme…" }
                    for e in singles.iter() {
                        option { value: "{e.name}", "{e.name}" }
                    }
                }
            }
        }
        match &designed {
            None => rsx! {},
            Some(Err(e)) => rsx! { p { class: "warn small-text", "{e}" } },
            Some(Ok(d)) => rsx! {
                p { class: "verdict if-verdict", "{d.verdict()}" }
                for w in d.warnings.iter() {
                    p { class: "warn small-text", "{w}" }
                }
                PrimerCard { primer: d.forward.clone() }
                PrimerCard { primer: d.reverse.clone() }
                button {
                    class: "chip",
                    title: "Build it and open the product",
                    onclick: {
                        let p = d.plasmid.clone();
                        let enzyme = picked.map(|e| e.name).unwrap_or_default();
                        let arm = d.arms.0.len();
                        move |_| {
                            let p = p.clone();
                            let n = p.len();
                            let msg = format!(
                                "{} · {n} bp · In-Fusion into {enzyme}-cut vector with {arm} bp arms",
                                p.name
                            );
                            ori.replace_then(&p.name.clone(), move |ori| {
                                ori.open(p, true, Some(msg));
                            });
                        }
                    },
                    "Build"
                }
            },
        }
    }
}

/// Moving a gene between vectors with no enzyme at all.
///
/// Sits under the other two because it needs no feature picked and no
/// enzyme chosen: Gateway's sites are already on both molecules, or they are
/// not and there is nothing to offer. The donor file above is one parent and
/// the plasmid on screen is the other.
///
/// **Which way round is not asked.** Both directions are tried, and the one
/// whose by-product carries the toxin is the one that will give colonies —
/// that is what the selection is for, so it is also how Ori can tell. A
/// direction is only presented with its warnings if neither works.
#[component]
fn GatewayPlan(donor: Rc<Plasmid>, _pick: String) -> Element {
    let ori = use_ori();
    let Some(vector) = ori.plasmid.read().clone() else { return rsx! {} };

    let here = gateway::sites(&vector);
    let there = gateway::sites(&donor);

    let name = format!("{}_{}", crate::file_stem(&donor.name), crate::file_stem(&vector.name));
    // Both ways round. `recombine` names its first argument the one whose
    // flanked segment is kept, so this is "the donor's insert onto the
    // vector" against "the vector's insert onto the donor".
    let tries = [
        gateway::recombine(&donor, &vector, &name),
        gateway::recombine(&vector, &donor, &name),
    ];
    let best = tries
        .iter()
        .flatten()
        .min_by_key(|g| g.warnings.len())
        .cloned();

    rsx! {
        h3 { "Gateway: recombination, no enzyme" }
        if here.is_empty() || there.is_empty() {
            // Either side being bare is the common case, not both: somebody
            // pastes their gene and then opens a real vector against it. The
            // message has to name which molecule is missing them and what to
            // do, rather than leave a panel that silently offers nothing.
            p { class: "muted small-text",
                "{missing_sites(&vector.name, &here, &donor.name, &there)} Gateway reads its att sites from the annotations in the file — bare bases pasted in do not carry any, so opening the supplier's GenBank file is the fix."
            }
        } else {
            p { class: "muted small-text",
                "att sites: {show_sites(&vector.name, &here)} · {show_sites(&donor.name, &there)}. A 1 only recombines with a 1, B only with P, and L only with R — which is why the insert cannot go in backwards."
            }
            match &best {
                Some(g) => rsx! {
                    p { class: "verdict gw-verdict", "{g.verdict()}" }
                    for w in g.warnings.iter() {
                        p { class: "warn small-text", "{w}" }
                    }
                    p { class: "muted small-text",
                        "Needs {g.reaction.clonase()}. The by-product is the other circle the reaction makes; the selection has to kill it."
                    }
                    button {
                        class: "chip",
                        title: "Build the product and open it",
                        onclick: {
                            let p = g.product.clone();
                            let (r, by) = (g.reaction.name(), g.byproduct.len());
                            move |_| {
                                let p = p.clone();
                                let n = p.len();
                                let msg = format!(
                                    "{} · {n} bp · {r} reaction, with a {by} bp by-product the selection kills",
                                    p.name
                                );
                                ori.replace_then(&p.name.clone(), move |ori| {
                                    ori.open(p, true, Some(msg));
                                });
                            }
                        },
                        "Build"
                    }
                },
                None => rsx! {
                    p { class: "muted small-text",
                        "{first_reason(&tries)}"
                    }
                },
            }
        }
    }
}

/// Which molecule has no att sites on it, said plainly.
fn missing_sites(here: &str, a: &[gateway::Site], there: &str, b: &[gateway::Site]) -> String {
    match (a.is_empty(), b.is_empty()) {
        (true, true) => format!("Neither {here} nor {there} has an att site annotated."),
        (true, false) => format!("{here} has no att site annotated, though {there} does."),
        (false, true) => format!("{there} has no att site annotated, though {here} does."),
        (false, false) => String::new(),
    }
}

/// "pDONR221: attP1, attP2" — or that it has none.
fn show_sites(name: &str, sites: &[gateway::Site]) -> String {
    if sites.is_empty() {
        return format!("{name} has none");
    }
    let names: Vec<String> =
        sites.iter().map(|s| format!("att{}{}", s.kind, s.number)).collect();
    format!("{name} has {}", names.join(", "))
}

/// Why neither direction ran, in the words that say what to do about it.
fn first_reason(tries: &[Result<gateway::Gateway, gateway::GatewayError>]) -> String {
    tries
        .iter()
        .find_map(|t| t.as_ref().err())
        .map(|e| e.0.clone())
        .unwrap_or_else(|| "no reaction is possible between these two".into())
}

/// A PCR product straight into a T-vector, with no site to match at all.
///
/// The vector is opened with a single cutter and given its T overhangs,
/// which is how a home-made T-vector is really made (a blunt cutter, then
/// Taq and dTTP). The insert is the feature picked above.
///
/// The panel's job is not to celebrate the ligation — TA always works or
/// always fails for reasons off the screen — but to answer the question it
/// leaves behind: **the insert goes in both ways round, so which digest
/// tells the two apart?** That is `screen`'s answer, reused.
#[component]
fn TaPlan(donor: Rc<Plasmid>, pick: String) -> Element {
    let ori = use_ori();
    let mut chosen = use_signal(String::new);
    let Some(vector) = ori.plasmid.read().clone() else { return rsx! {} };

    let singles: Vec<&'static Enzyme> = ori
        .sites
        .read()
        .iter()
        .filter(|(_, s)| s.len() == 1)
        .map(|(e, _)| *e)
        .collect();

    let Some(region) = pick.parse::<usize>().ok().and_then(|i| donor.features.get(i)) else {
        return rsx! {
            h3 { "TA: an A into a T, no site at all" }
            p { class: "muted small-text",
                "Pick a feature above to put it into {vector.name} with no restriction site, no primer tail and no homology arm — just the A that Taq leaves."
            }
        };
    };
    let label = clean_name(&region.label);
    let insert = donor.subseq(region.start, region.end);

    let picked = singles.iter().copied().find(|e| e.name == chosen.read().as_str());
    let built = picked.and_then(|e| {
        let at = ori_core::enzymes::find_sites(&vector.seq, vector.circular, e)
            .first()
            .map(|s| s.cut)?;
        let v = ta::t_vector(&vector, at).ok()?;
        let i = ta::a_tailed(&insert, vec![]).ok()?;
        Some((e, at, ta::clone_in(&v, &i)))
    });

    rsx! {
        h3 { "TA: an A into a T, no site at all" }
        p { class: "muted small-text",
            "Taq leaves a single A on each 3′ end of {label} ({insert.len()} bp); a T-vector waits with a single T. Nothing has to match, and a T-vector cannot close on itself, because T does not pair with T."
        }
        if singles.is_empty() {
            p { class: "muted small-text",
                "No enzyme cuts {vector.name} exactly once, so there is nowhere simple to open it and add the T overhangs."
            }
        } else {
            div { class: "form-row",
                label { r#for: "ta-enzyme", "Open the vector with" }
                select {
                    id: "ta-enzyme",
                    class: "ta-enzyme",
                    onchange: move |e| chosen.set(e.value()),
                    option { value: "", "Pick an enzyme…" }
                    for e in singles.iter() {
                        option { value: "{e.name}", "{e.name}" }
                    }
                }
            }
        }
        match &built {
            None => rsx! {},
            Some((_, _, Err(e))) => rsx! { p { class: "warn small-text", "{e}" } },
            Some((enzyme, at, Ok(t))) => {
                let name = format!("{}_{}", crate::file_stem(&vector.name), crate::file_stem(&label));
                let screen = t.how_to_tell(&name, &label);
                rsx! {
                    p { class: "verdict ta-verdict", "{t.verdict()}" }
                    // Not a warning: it is a condition of the method, and it
                    // is the reason most TA reactions that give nothing gave
                    // nothing. Ori cannot read the polymerase off the bases,
                    // so it says so rather than assuming.
                    p { class: "muted small-text",
                        "This only works if the product came off Taq or another non-proofreading polymerase: {ta::A_TAILING}."
                    }
                    // The question TA leaves behind, answered with the same
                    // sentences the Library tab uses: a gel that tells two
                    // constructs apart is one problem, not two.
                    match &screen {
                        Some(s) => rsx! {
                            h4 { "Which digest tells them apart" }
                            for (i , line) in s.lines(&[format!("{label} forward"), format!("{label} reverse")]).into_iter().enumerate() {
                                p { key: "{i}", class: if i == 0 { "screen-line strong-line" } else { "screen-line" }, "{line}" }
                            }
                            if s.best().is_none() {
                                p { class: "warn small-text",
                                    "Nothing on the gel separates them, so sequence across the junction or screen by PCR with one primer in the insert."
                                }
                            }
                        },
                        None => rsx! {},
                    }
                    for (which , p) in t.as_plasmids(&name, &label).into_iter().enumerate() {
                        button {
                            class: "chip",
                            title: "Build this orientation and open it",
                            onclick: {
                                let (p, enzyme, at) = (p.clone(), enzyme.name, *at);
                                move |_| {
                                    let p = p.clone();
                                    let n = p.len();
                                    let msg = format!(
                                        "{} · {n} bp · TA into a {enzyme}-opened vector at {} · one of two orientations",
                                        p.name,
                                        at + 1
                                    );
                                    ori.replace_then(&p.name.clone(), move |ori| {
                                        ori.open(p, true, Some(msg));
                                    });
                                }
                            },
                            if which == 0 { "Build forward" } else { "Build reverse" }
                        }
                    }
                }
            }
        }
    }
}

/// What the plate will look like, in the words somebody would use.
///
/// The two things worth being told before the ligation rather than after the
/// sequencing: whether the insert can go in backwards, and whether the
/// vector can close with nothing in it.
fn expectation(plan: &ligate::Plan) -> String {
    let mut parts: Vec<&str> = Vec::new();
    if plan.both_ways {
        parts.push("goes in either way round");
    } else {
        parts.push("one way round only");
    }
    if plan.self_closes {
        parts.push("vector can re-close empty — use phosphatase");
    }
    if !plan.product.sites_lost.is_empty() {
        return format!("{} · loses the {} site(s)", parts.join(" · "), plan.product.sites_lost.join(" and "));
    }
    parts.join(" · ")
}
