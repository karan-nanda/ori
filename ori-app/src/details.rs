//! Details card for whatever is selected on the map or in a table.

use dioxus::prelude::*;
use ori_core::dna;
use ori_core::enzymes::Enzyme;
use ori_core::express;
use ori_core::optimize;
use ori_core::plasmid::{Feature, Strand};
use ori_core::primer::{self, TmConditions};
use ori_core::silent;
use ori_core::stats;
use ori_core::synthesis;

use crate::{Sel, Tab, copy_to_clipboard, file_stem, fmt_range, resolve, sel_key, strand_symbol, use_ori};

const MAX_SHOWN_BP: usize = 3000;

/// Longest selection for which the single-stranded weight and a melting
/// temperature are the interesting numbers — i.e. one you might order as an
/// oligo rather than hold as a duplex.
const OLIGO_BP: usize = 60;

/// Shortest selection the ordering check says anything about.
///
/// Nobody orders a hundred bases from a gene synthesis company — that is an
/// oligo, and its own panel already covers it — and a check that complains
/// about a short selection is one nobody reads twice.
const ORDER_BP: usize = 100;

/// Weight at the scale it belongs to: a primer in g/mol, a plasmid in MDa.
fn fmt_mw(mw: f64) -> String {
    if mw >= 1e6 {
        format!("{:.2} MDa", mw / 1e6)
    } else if mw >= 1e4 {
        format!("{:.1} kDa", mw / 1e3)
    } else {
        format!("{mw:.1} g/mol")
    }
}

/// Base counts, GC and weight for a stretch of DNA.
#[component]
fn CompositionBlock(seq: Vec<u8>) -> Element {
    let c = stats::composition(&seq);
    let (gc, at) = (c.gc() * 100.0, c.at() * 100.0);
    let skew = c.gc_skew();
    let short = c.len <= OLIGO_BP;
    let mw_ds = c.molecular_weight(true);
    // Single-stranded weight and Tm are for things you'd order, not for a
    // whole plasmid, where neither number means much.
    let mw_ss = short.then(|| c.molecular_weight(false)).flatten();
    let tm = short.then(|| primer::tm(&seq, TmConditions::default())).flatten();

    rsx! {
        div { class: "stats",
            span { "A {c.a}" }
            span { "C {c.c}" }
            span { "G {c.g}" }
            span { "T {c.t}" }
            if c.other > 0 {
                span { class: "warn", title: "IUPAC ambiguity codes: counted as neither GC nor AT", "other {c.other}" }
            }
            span { "GC {gc:.1}%" }
            span { "AT {at:.1}%" }
            if let Some(s) = skew {
                span { class: "muted", title: "(G − C) / (G + C) on the top strand", "skew {s:+.2}" }
            }
            match mw_ds {
                Some(m) => rsx! {
                    span { title: "Anhydrous free acid, both strands", "{fmt_mw(m)} ds" }
                },
                None => rsx! {
                    span { class: "muted", "weight needs A/C/G/T only" }
                },
            }
            if let Some(m) = mw_ss {
                span { title: "One strand, as an oligo datasheet quotes it", "{fmt_mw(m)} ss" }
            }
            if let Some(t) = tm {
                span { title: "SantaLucia 1998, 50 mM Na⁺, 250 nM", "Tm {t:.1} °C" }
            }
        }
    }
}

/// Codon usage for a coding selection, and the one-click rewrite.
///
/// `seq` is the feature read 5'->3' on its own strand, and `feature` is what
/// maps a codon back onto the molecule — including the complementing a
/// reverse-strand gene needs, which is why the rewrite goes through
/// `feature_positions` rather than arithmetic done here.
#[component]
fn CodonBlock(feature: Feature, seq: Vec<u8>) -> Element {
    let ori = use_ori();
    let host = ori.host();
    let offset = feature.codon_offset();
    let coding = &seq[offset.min(seq.len())..];
    // A coding length that isn't a whole number of codons means the feature
    // has been clipped, so nobody knows where its codons begin. Domestication
    // refuses to touch such a CDS and so does this.
    let frame_known = coding.len() >= 3 && coding.len().is_multiple_of(3);
    let rewrite = frame_known.then(|| optimize::optimize(coding, host));
    let codons = coding.len() / 3;

    rsx! {
        h3 { "Codon usage" }
        div { class: "form-row",
            HostPicker {}
            span { class: "muted small-text", "Shared with domestication in the Assembly tab." }
        }
        match &rewrite {
            None => rsx! {
                p { class: "muted small-text",
                    "This feature's coding length isn't a whole number of codons, so Ori can't tell where its codons begin and won't guess."
                }
            },
            Some(r) => {
                let before = r.cai_before.unwrap_or(0.0);
                let after = r.cai_after.unwrap_or(0.0);
                let n = r.changes.len();
                let bases = r.changed_bases();
                let (feat, rw) = (feature.clone(), r.clone());
                let what = format!("Optimised {n} codon(s) of {} for {}", feature.label, host.name);
                rsx! {
                    div { class: "stats",
                        span { title: "Codon adaptation index: 1.00 is this host's favourite codon everywhere", "CAI {before:.2}" }
                        if n > 0 {
                            span { class: "muted", "→ {after:.2} if optimised" }
                        }
                        span { "{codons} codons" }
                        span { class: "muted", "{n} not this host's favourite" }
                    }
                    if n > 0 {
                        button {
                            class: "ghost",
                            title: "Rewrite every codon as this host's favourite synonym. The protein is unchanged.",
                            onclick: move |_| {
                                let (feat, rw) = (feat.clone(), rw.clone());
                                ori.mutate(&what, move |p| {
                                    // Positions in reading order, so a reverse
                                    // gene's codons land back to front, as they
                                    // should — and its bases complemented.
                                    let pos = p.feature_positions(&feat);
                                    let reverse = feat.strand == Strand::Reverse;
                                    let mut subs = Vec::new();
                                    for c in &rw.changes {
                                        for k in 0..3 {
                                            if c.from[k] == c.to[k] {
                                                continue;
                                            }
                                            let Some(&at) = pos.get(offset + c.index * 3 + k) else { continue };
                                            subs.push((at, if reverse { dna::complement(c.to[k]) } else { c.to[k] }));
                                        }
                                    }
                                    p.substitute(&subs)
                                });
                            },
                            "Optimise {n} codon(s) ({bases} bp)"
                        }
                        p { class: "muted small-text",
                            "Silent: every codon becomes a synonym, so the protein is identical. It can create or destroy restriction sites — check the Enzymes tab afterwards, or domesticate in the Assembly tab. The stop codon is left as written."
                        }
                    }
                }
            }
        }
    }
}

/// Longest shortlist of silent sites worth showing in the card.
/// How many unique-site enzymes to name. A handful is a suggestion; the whole
/// list is the dropdown, which is already there.
const SHOWN_UNIQUE: usize = 6;
const SHOWN_SILENT: usize = 8;

/// Write a restriction site into a coding selection without changing the
/// protein — the inverse of domestication.
#[component]
fn SilentSiteBlock(feature: Feature, seq: Vec<u8>) -> Element {
    // Hooks first: everything below may decide there is nothing to show.
    let mut chosen = use_signal(|| "EcoRI".to_string());
    let ori = use_ori();
    let host = ori.host();
    let sites = ori.sites.read().clone();
    let offset = feature.codon_offset();
    let coding = seq[offset.min(seq.len())..].to_vec();
    if coding.len() < 3 || !coding.len().is_multiple_of(3) {
        // Same refusal the codon block makes, for the same reason.
        return rsx! {};
    }
    let Some(plasmid) = ori.plasmid.read().clone() else { return rsx! {} };
    let Some(enzyme) = Enzyme::by_name(&chosen.read()) else { return rsx! {} };
    // Where each base of this gene sits in the molecule, in its reading order.
    let positions = plasmid.feature_positions(&feature);
    let cuts: Vec<(&'static str, usize)> = sites.iter().map(|(e, c)| (e.name, c.len())).collect();
    let here = cuts.iter().find(|(n, _)| *n == enzyme.name).map(|&(_, c)| c).unwrap_or(0);
    let candidates = silent::silent_sites(&coding, enzyme, host);
    // Which enzymes could go in here *and* cut nowhere else. Answering that by
    // clicking down the dropdown is how it had to be answered before.
    let cut_pairs: Vec<(&'static Enzyme, usize)> =
        sites.iter().map(|(e, c)| (*e, c.len())).collect();
    let unique_options: Vec<silent::SilentOption> = silent::silent_options(&coding, &cut_pairs, host)
        .into_iter()
        .filter(|o| o.unique())
        .take(SHOWN_UNIQUE)
        .collect();
    let strand = feature.strand;

    rsx! {
        h3 { "Add a cut site" }
        p { class: "muted small-text",
            "Move the third base of a codon or two until the site is there. The protein comes out identical — this is the genetic code's redundancy being spent on a cloning handle."
        }
        if !unique_options.is_empty() {
            p { class: "muted small-text unique-options",
                "Cuts nowhere else, so the new site would be unique: "
                for o in unique_options.iter().cloned() {
                    {
                        let name = o.enzyme.name;
                        let n = o.best.changes.len();
                        // Formatted here, not in the rsx string: a literal
                        // "{n} bases" would be printed with its braces.
                        let bp = if n == 1 { "1 base".to_string() } else { format!("{n} bases") };
                        rsx! {
                            button {
                                key: "{name}",
                                class: if name == enzyme.name { "chip on" } else { "chip" },
                                title: "{name} ({o.enzyme.site}) can be written into this gene by changing {bp}, and cuts nowhere else in this molecule",
                                onclick: move |_| chosen.set(name.to_string()),
                                "{name} · {bp}"
                            }
                        }
                    }
                }
            }
        }
        div { class: "form-row",
            label {
                "Enzyme "
                select {
                    onchange: move |e| chosen.set(e.value()),
                    for (name , count) in cuts.iter().copied() {
                        option {
                            value: "{name}",
                            selected: name == enzyme.name,
                            if count == 0 {
                                "{name} — doesn't cut"
                            } else {
                                "{name} — cuts {count}×"
                            }
                        }
                    }
                }
            }
            if here > 0 {
                span { class: "warn small-text",
                    "{enzyme.name} already cuts this molecule {here}×, so a new site won't be unique."
                }
            }
        }
        if candidates.is_empty() {
            p { class: "muted small-text",
                "No way to write {enzyme.name}'s site ({enzyme.site}) into this gene silently. A long or GC-rich site often has none; try another enzyme."
            }
        } else {
            table { class: "list",
                thead {
                    tr {
                        th { "Where" }
                        th { "Change" }
                        th { "Residues" }
                        th { class: "num", "Codon use" }
                        th { "" }
                    }
                }
                tbody {
                    for h in candidates.iter().take(SHOWN_SILENT).cloned() {
                        {
                            // Anchor the site in the molecule: the position of
                            // its first base in the gene's own reading order,
                            // which on a reverse gene is its highest.
                            let anchor = positions.get(offset + h.at).copied();
                            let residues = h
                                .codons
                                .iter()
                                .map(|c| format!("{}", c + 1))
                                .collect::<Vec<_>>()
                                .join(", ");
                            let change = h.describe(0);
                            let n_bp = h.changes.len();
                            let usage = h.worst_usage;
                            let orientation = if h.reverse { "reverse" } else { "forward" };
                            let where_text = match anchor {
                                Some(a) => format!("{} {}", a + 1, strand_symbol(strand)),
                                None => format!("CDS {}", h.at + 1),
                            };
                            let (feat, cand) = (feature.clone(), h.clone());
                            let what = format!(
                                "Added a silent {} site in {} ({n_bp} bp changed)",
                                enzyme.name, feature.label,
                            );
                            rsx! {
                                tr {
                                    td { class: "num", title: "{orientation} orientation", "{where_text}" }
                                    td { class: "mono small-text", title: "offsets within the coding sequence", "{change}" }
                                    td { class: "num", "{residues}" }
                                    td {
                                        class: if usage < 0.3 { "num warn" } else { "num" },
                                        title: "Relative usage of the worst codon this introduces, in this host",
                                        "{usage:.2}"
                                    }
                                    td {
                                        button {
                                            class: "chip",
                                            onclick: move |_| {
                                                let (feat, cand) = (feat.clone(), cand.clone());
                                                ori.mutate(&what, move |p| {
                                                    let pos = p.feature_positions(&feat);
                                                    let reverse = feat.strand == Strand::Reverse;
                                                    let mut subs = Vec::new();
                                                    for &(at, _, to) in &cand.changes {
                                                        let Some(&plasmid_at) = pos.get(offset + at) else { continue };
                                                        subs.push((plasmid_at, if reverse { dna::complement(to) } else { to }));
                                                    }
                                                    p.substitute(&subs)
                                                });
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
            p { class: "muted small-text",
                "Positions are in the molecule; the change column is offsets within this gene's own sequence, 5′→3′ on its strand. “Codon use” is the worst codon the change introduces, relative to this host's favourite for that amino acid."
            }
        }
    }
}


/// The host dropdown, in one place.
///
/// Three cards now turn on the chosen host — codon usage, domestication and
/// whether anything would be expressed — and a second copy of this `select`
/// would be a second place for the signal's name to drift from `Ori::host`.
#[component]
fn HostPicker() -> Element {
    let mut ori = use_ori();
    let host = ori.host();
    rsx! {
        label {
            "Host "
            select {
                onchange: move |e| {
                    if let Some(h) = ori_core::dna::Host::by_name(&e.value()) {
                        ori.host.set(h.name);
                    }
                },
                for h in ori_core::dna::HOSTS {
                    option {
                        value: "{h.name}",
                        selected: h.name == host.name,
                        title: "{h.latin} — Kazusa codon usage, {h.codons} codons counted",
                        "{h.name}"
                    }
                }
            }
        }
    }
}

/// Will anything be made from this molecule?
///
/// One entry per coding part, worst first, each with the bases to look at.
/// The verdict names the promoter and the gap it measured because that is the
/// evidence a reader needs to disagree with it — see `ori_core::express` for
/// why no distance threshold is applied to that number here or anywhere.
#[component]
fn ExpressBlock() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let all = express::survey(&p, ori.host());

    rsx! {
        div { class: "form-row", HostPicker {} }
        p { class: "express-verdict", strong { "{express::headline(&all)}" } }
        for e in all {
            div { class: "express-part",
                p {
                    class: if e.dead() { "express-dead" } else { "" },
                    "{e.verdict()} "
                    button {
                        class: "link",
                        onclick: {
                            let (at, name) = (e.at, e.name.clone());
                            move |_| ori.select(Sel::Region { start: at.0, end: at.1, label: name.clone() })
                        },
                        "Show it"
                    }
                    if let Some(d) = e.driver.clone() {
                        " "
                        button {
                            class: "link",
                            onclick: {
                                let label = d.label.clone();
                                move |_| ori.select(Sel::Region {
                                    start: d.at.0,
                                    end: d.at.1,
                                    label: label.clone(),
                                })
                            },
                            "Show the promoter"
                        }
                    }
                }
                for q in e.problems.iter() {
                    p { class: "muted small-text",
                        "{q.line()}"
                        if let express::Problem::InternalStop { at, .. } = *q {
                            " "
                            button {
                                class: "link",
                                onclick: move |_| ori.select(Sel::Region {
                                    start: at,
                                    end: at + 3,
                                    label: "stop codon".into(),
                                }),
                                "Show the stop"
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Whole-molecule composition, shown when nothing is selected.
#[component]
fn MoleculeStats() -> Element {
    let ori = use_ori();
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    // A tenth of the molecule, bounded either side: wide enough to be a
    // region rather than noise, narrow enough to be somewhere to look.
    let window = (p.len() / 10).clamp(50, 500);
    let extremes = (p.len() >= 200).then(|| stats::gc_extremes(&p.seq, p.circular, window)).flatten();

    rsx! {
        h3 { "This molecule" }
        CompositionBlock { seq: p.seq.to_vec() }
        // The ordering check belongs here as well as under a selection. A
        // whole construct is a thing people order — plasmid synthesis is a
        // service now — and there is no way to *select* a whole molecule:
        // Ctrl+A does nothing, which `drive56.py` found while trying to. The
        // card for "nothing is selected" is where whole-molecule facts live,
        // so this is one of them.
        // Folded, and that is not a matter of taste. Always-on, this card
        // added some 275px to the "nothing is selected" pane and nothing to
        // the selection pane — so clicking a base swapped a tall card for a
        // short one, the page shrank under the pointer between mousedown and
        // mouseup, and the mouseup landed on the backdrop that clears
        // selections. The base selected, then unselected itself, and
        // `drive14.py` failed looking for an Edit button that never appeared.
        //
        // (The fragility is Ori's, not this card's: a big enough layout shift
        // between the two states of this pane can cancel a click. Worth
        // knowing. The card's job is not to provoke it.)
        details { class: "order-fold",
            summary { class: "muted small-text", "Will a vendor make this?" }
            OrderBlock { seq: p.seq.to_vec(), start: 0 }
        }
        // Folded for the same reason as the card above it, and in the same
        // place for the same reason: expression is a property of the whole
        // molecule, and there is no way to select one.
        details { class: "express-fold",
            summary { class: "muted small-text", "Will anything be made?" }
            ExpressBlock {}
        }
        if let Some((lo, hi)) = extremes {
            p { class: "muted small-text",
                "Over {window} bp windows, the "
                button {
                    class: "link",
                    onclick: move |_| ori.select(Sel::Region {
                        start: lo.start,
                        end: lo.end,
                        label: "AT-richest window".into(),
                    }),
                    "AT-richest"
                }
                " is {fmt_range(lo.start, lo.end)} at GC {lo.gc * 100.0:.0}%, the "
                button {
                    class: "link",
                    onclick: move |_| ori.select(Sel::Region {
                        start: hi.start,
                        end: hi.end,
                        label: "GC-richest window".into(),
                    }),
                    "GC-richest"
                }
                " {fmt_range(hi.start, hi.end)} at GC {hi.gc * 100.0:.0}%."
            }
        }
    }
}

/// Lines of 60 bases split into blocks of 10, GenBank-style.
fn format_seq(seq: &[u8], first_pos: usize) -> Vec<(usize, String)> {
    seq.chunks(60)
        .enumerate()
        .map(|(i, line)| {
            let blocks: Vec<&str> = line.chunks(10).map(|b| std::str::from_utf8(b).unwrap_or("")).collect();
            (first_pos + i * 60, blocks.join(" "))
        })
        .collect()
}

#[component]
pub fn Details() -> Element {
    let mut ori = use_ori();
    let mut editing = use_signal(|| false);
    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let Some(sel) = ori.selection.read().clone() else {
        return rsx! {
            div { class: "details",
                p { class: "muted",
                    "Click a feature, cut site or ORF on the map, or drag along the DNA to select a region. Selections can be edited and annotated."
                }
                MoleculeStats {}
            }
        };
    };
    if let Some(at) = sel.cursor() {
        return rsx! {
            CursorBox { key: "{at}", at, len: p.len(), circular: p.circular }
        };
    }
    let Some(r) = resolve(&p, &sel) else { return rsx! {} };

    // Sequence as read on the feature's own strand.
    let top = p.subseq(r.start, r.end);
    let seq = if r.strand == Strand::Reverse { dna::revcomp(&top) } else { top };
    let len = seq.len();
    let gc = dna::gc_fraction(&seq) * 100.0;
    let protein = r.coding.then(|| dna::translate(&seq));
    let shown = format_seq(&seq[..len.min(MAX_SHOWN_BP)], 1);
    let truncated = len > MAX_SHOWN_BP;
    let seq_str = String::from_utf8_lossy(&seq).to_string();
    let rc_str = String::from_utf8_lossy(&dna::revcomp(&seq)).to_string();
    let range = fmt_range(r.start, r.end);
    let strand = match r.strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse (shown 5'→3' on that strand)",
        Strand::None => "—",
    };
    // The selection as a FASTA record of its own, so the file says what it is
    // and which molecule it came out of.
    let last = if r.end == 0 { p.len() } else { r.end };
    let fasta_name = format!("{}_{}-{}.fasta", file_stem(&p.name), r.start + 1, last);
    let fasta = ori_core::genbank::fasta_record(
        &format!("{}_{}", file_stem(&p.name), file_stem(&r.label)),
        &format!(
            "{} {} {len} bp{}",
            p.name,
            range,
            if r.strand == Strand::Reverse { " reverse strand" } else { "" }
        ),
        &seq,
    );
    let qualifiers = match sel {
        Sel::Feature(i) => p.features[i].qualifiers.clone(),
        _ => vec![],
    };
    let feature_index = match sel {
        Sel::Feature(i) => Some(i),
        _ => None,
    };
    let key = sel_key(&sel);
    // What a codon rewrite would be applied to. A real feature brings its
    // `/codon_start` with it; an ORF has none and begins at its first base.
    let coding_feature = r.coding.then(|| match feature_index {
        Some(i) => p.features[i].clone(),
        None => Feature {
            kind: r.kind.clone(),
            label: r.label.clone(),
            start: r.start,
            end: r.end,
            strand: r.strand,
            qualifiers: vec![],
        },
    });
    let (rs, re) = (r.start, r.end);
    let (sym, label, kind) = (strand_symbol(r.strand), r.label.clone(), r.kind.clone());
    // Strand only means something for stranded items (features, ORFs).
    let summary = match r.strand {
        Strand::None => format!("{kind} · {range} · {len} bp · GC {gc:.1}%"),
        _ => format!("{kind} · {range} · {len} bp · {sym} {strand} · GC {gc:.1}%"),
    };

    rsx! {
        div { class: "details",
            div { class: "details-head",
                div {
                    h2 { "{label}" }
                    div { class: "muted", "{summary}" }
                }
                div { class: "details-actions",
                    button {
                        class: "ghost",
                        title: "The selection, 5′→3′ on its own strand",
                        onclick: move |_| copy_to_clipboard(&seq_str),
                        "Copy DNA"
                    }
                    button {
                        class: "ghost",
                        title: "Reverse complement of the selection",
                        onclick: move |_| copy_to_clipboard(&rc_str),
                        "Copy ⇄"
                    }
                    if let Some(prot) = protein.clone() {
                        button {
                            class: "ghost",
                            onclick: move |_| copy_to_clipboard(&prot),
                            "Copy protein"
                        }
                    }
                    button {
                        class: "ghost",
                        title: "{crate::save::VERB} just this selection as a FASTA file",
                        onclick: move |_| {
                            ori.offer(fasta_name.clone(), crate::save::Payload::Text(fasta.clone()), String::new(), |_| {});
                        },
                        "Save FASTA"
                    }
                    button {
                        class: "ghost",
                        onclick: move |_| ori.tab.set(Tab::Primers),
                        "Design PCR primers →"
                    }
                    button {
                        class: if editing() { "ghost on" } else { "ghost" },
                        title: "Edit the sequence or annotations here",
                        onclick: move |_| editing.toggle(),
                        "✎ Edit"
                    }
                    button {
                        class: "ghost",
                        title: "Clear selection",
                        onclick: move |_| ori.selection.set(None),
                        "✕"
                    }
                }
            }
            CompositionBlock { seq: seq.clone() }
            if editing() {
                EditBox {
                    key: "{key}",
                    start: rs,
                    end: re,
                    len,
                    feature: feature_index,
                    label: label.clone(),
                }
            }
            if !qualifiers.is_empty() {
                dl { class: "qualifiers",
                    for (k , v) in qualifiers {
                        dt { "{k}" }
                        dd { "{v}" }
                    }
                }
            }
            if let Some(prot) = protein {
                h3 { "Translation ({prot.trim_end_matches('*').len()} aa)" }
                pre { class: "protein", "{prot}" }
            }
            if let Some(f) = coding_feature {
                CodonBlock { feature: f.clone(), seq: seq.clone() }
                SilentSiteBlock { feature: f, seq: seq.clone() }
            }
            OrderBlock { seq: seq.clone(), start: rs }
            h3 { "Sequence" }
            pre { class: "sequence",
                for (pos , line) in shown {
                    span { class: "pos", "{pos:>6} " }
                    "{line}\n"
                }
                if truncated {
                    span { class: "muted", "… {len - MAX_SHOWN_BP} more bp (use Copy DNA for the full sequence)" }
                }
            }
        }
    }
}

/// The card for a cursor: a place to type bases into, and nothing else.
///
/// A cursor covers no bases, so every action the selection card offers —
/// copy, translate, compose, replace, delete — has no subject. What is left
/// is the one thing a point *can* do, which is take an insertion.
#[component]
fn CursorBox(at: usize, len: usize, circular: bool) -> Element {
    let mut ori = use_ori();
    let mut bases = use_signal(String::new);
    let typed = dna::clean(bases.read().as_bytes());
    let n = typed.len();
    let bad: Vec<char> = typed.iter().filter(|b| !b"ACGTURYSWKMBDHVN".contains(b)).map(|&b| b as char).collect();
    let can_insert = n > 0 && bad.is_empty();
    // "Before base 1" on a circle is also after the last base, and on a
    // linear molecule the end is past the last base, not before anything.
    let where_it_is = if at >= len && !circular {
        format!("after base {len}, at the end")
    } else {
        format!("before base {}", at + 1)
    };

    rsx! {
        div { class: "details",
            div { class: "details-head",
                div {
                    h2 { "Cursor" }
                    div { class: "muted", "{where_it_is} · nothing selected" }
                }
                div { class: "details-actions",
                    button {
                        class: "ghost",
                        title: "Put the cursor away",
                        onclick: move |_| ori.selection.set(None),
                        "✕"
                    }
                }
            }
            div { class: "editbox",
                div { class: "edit-row",
                    textarea {
                        class: "bases",
                        rows: "2",
                        placeholder: "Bases to insert here (top strand, 5'→3')",
                        spellcheck: "false",
                        value: "{bases}",
                        oninput: move |e| bases.set(e.value()),
                    }
                    div { class: "muted small-text",
                        if !bad.is_empty() {
                            span { class: "warn", "Not DNA: {bad.iter().collect::<String>()}" }
                        } else if n > 0 {
                            "{n} bp"
                        } else {
                            "Insertion point"
                        }
                    }
                }
                div { class: "edit-buttons",
                    button {
                        disabled: !can_insert,
                        onclick: move |_| {
                            let b = dna::clean(bases.peek().as_bytes());
                            ori.edit(&format!("Inserted {n} bp {where_it_is}"), move |p| p.insert(at, &b));
                        },
                        "Insert {n} bp here"
                    }
                }
            }
            p { class: "muted small-text",
                "Click a base, or drag along the DNA, to select bases instead."
            }
            MoleculeStats {}
        }
    }
}

const KINDS: &[(&str, &str)] = &[
    ("misc_feature", "misc feature"),
    ("CDS", "CDS (coding)"),
    ("promoter", "promoter"),
    ("terminator", "terminator"),
    ("RBS", "RBS"),
    ("rep_origin", "origin"),
    ("primer_bind", "primer site"),
    ("protein_bind", "protein binding"),
    ("polyA_signal", "polyA signal"),
];

/// Sequence editing + annotation for the current selection.
#[component]
fn EditBox(start: usize, end: usize, len: usize, feature: Option<usize>, label: String) -> Element {
    let ori = use_ori();
    let mut bases = use_signal(String::new);
    let mut name = use_signal(|| if feature.is_some() { label.clone() } else { String::new() });
    let mut kind = use_signal(|| "misc_feature".to_string());
    let mut reverse = use_signal(|| false);

    let typed = dna::clean(bases.read().as_bytes());
    let n = typed.len();
    let bad: Vec<char> = typed.iter().filter(|b| !b"ACGTURYSWKMBDHVN".contains(b)).map(|&b| b as char).collect();
    let can_insert = n > 0 && bad.is_empty();
    let range = fmt_range(start, end);
    let edit = move |what: String, op: Op| {
        let b = dna::clean(bases.peek().as_bytes());
        ori.edit(&what, move |p| match op {
            Op::Before => p.insert(start, &b),
            Op::After => p.insert(if end == 0 { p.len() } else { end }, &b),
            Op::Replace => p.replace(start, end, &b),
            Op::Delete => p.delete(start, end),
            Op::Flip => {
                let rc = dna::revcomp(&p.subseq(start, end));
                p.replace(start, end, &rc)
            }
        });
    };

    rsx! {
        div { class: "editbox",
            div { class: "edit-row",
                textarea {
                    class: "bases",
                    rows: "2",
                    placeholder: "Bases to insert or replace with (top strand, 5'→3')",
                    spellcheck: "false",
                    value: "{bases}",
                    oninput: move |e| bases.set(e.value()),
                }
                div { class: "muted small-text",
                    if !bad.is_empty() {
                        span { class: "warn", "Not DNA: {bad.iter().collect::<String>()}" }
                    } else if n > 0 {
                        "{n} bp"
                    } else {
                        "Selection {range} · {len} bp"
                    }
                }
            }
            div { class: "edit-buttons",
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Inserted {n} bp before {}", start + 1), Op::Before),
                    "Insert before"
                }
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Inserted {n} bp after {}", if end == 0 { 0 } else { end }), Op::After),
                    "Insert after"
                }
                button {
                    disabled: !can_insert,
                    onclick: move |_| edit(format!("Replaced {} ({len} bp) with {n} bp", fmt_range(start, end)), Op::Replace),
                    "Replace selection"
                }
                button {
                    title: "Reverse-complement the selected bases in place",
                    onclick: move |_| edit(format!("Reverse-complemented {}", fmt_range(start, end)), Op::Flip),
                    "Flip ⇄"
                }
                button {
                    class: "danger",
                    onclick: move |_| edit(format!("Deleted {} ({len} bp)", fmt_range(start, end)), Op::Delete),
                    "Delete {len} bp"
                }
            }
            div { class: "edit-row annotate",
                input {
                    r#type: "text",
                    placeholder: "Feature name",
                    value: "{name}",
                    oninput: move |e| name.set(e.value()),
                }
                if let Some(i) = feature {
                    button {
                        disabled: name.read().trim().is_empty(),
                        onclick: move |_| {
                            let new = name.peek().trim().to_string();
                            ori.annotate(&format!("Renamed to {new}"), move |p| {
                                let f = &mut p.features[i];
                                f.label = new.clone();
                                match f.qualifiers.iter_mut().find(|(k, _)| k == "label") {
                                    Some(q) => q.1 = new,
                                    None => f.qualifiers.insert(0, ("label".into(), new)),
                                }
                                Some(Sel::Feature(i))
                            });
                        },
                        "Rename"
                    }
                    button {
                        class: "danger",
                        title: "Remove the annotation; the DNA stays",
                        onclick: move |_| {
                            ori.annotate("Removed annotation (sequence unchanged)", move |p| {
                                let f = p.features.remove(i);
                                Some(Sel::Region { start: f.start, end: f.end, label: f.label })
                            });
                        },
                        "Remove annotation"
                    }
                } else {
                    select {
                        value: "{kind}",
                        onchange: move |e| kind.set(e.value()),
                        for (k , text) in KINDS {
                            option { value: "{k}", "{text}" }
                        }
                    }
                    select {
                        value: if reverse() { "rev" } else { "fwd" },
                        onchange: move |e| reverse.set(e.value() == "rev"),
                        option { value: "fwd", "→ forward" }
                        option { value: "rev", "← reverse" }
                    }
                    button {
                        class: "primary",
                        disabled: name.read().trim().is_empty(),
                        onclick: move |_| {
                            let label = name.peek().trim().to_string();
                            let kind = kind.peek().clone();
                            let strand = if *reverse.peek() { Strand::Reverse } else { Strand::Forward };
                            ori.annotate(&format!("Added {kind} {label}"), move |p| {
                                let i = p.add_feature(Feature {
                                    kind,
                                    label: label.clone(),
                                    start,
                                    end,
                                    strand,
                                    qualifiers: vec![("label".into(), label)],
                                });
                                Some(Sel::Feature(i))
                            });
                        },
                        "Add feature"
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Op {
    Before,
    After,
    Replace,
    Delete,
    Flip,
}

/// Will a vendor make this as written?
///
/// Under the selection, because the thing somebody orders is a stretch they
/// have selected — an insert, a gene, a whole construct. Silent under
/// [`ORDER_BP`]: a check that complains about a ten-base selection is a check
/// nobody reads twice, and nobody orders ten bases from a synthesis company.
///
/// The limits are shown and editable rather than applied from behind the
/// curtain. `ori_core::synthesis` can only say what *usually* holds an order
/// up — every vendor's numbers differ and move — so a panel that hid them
/// would be claiming an authority the module is careful not to take.
#[component]
fn OrderBlock(seq: Vec<u8>, start: usize) -> Element {
    let ori = use_ori();
    let mut limits = use_signal(synthesis::Limits::default);
    let lim = *limits.read();
    if seq.len() < ORDER_BP {
        return rsx! {};
    }
    let out = synthesis::check(&seq, lim);
    let class = if out.impossible() {
        "bad"
    } else if out.clean() {
        "ok"
    } else {
        // Reviewed is not refused: it costs time and sometimes money, which
        // is a caution rather than a failure.
        "unsure"
    };

    rsx! {
        h3 { "Ordering this" }
        // Not a `.verdict`, although it is dressed as one: that class means
        // *the* answer to a question somebody asked, and this card is always
        // on. Adding a second one broke twelve browser checks that read
        // `.verdict` across the page, which is what the whole app means by
        // it — and a permanent verdict would compete with every real one for
        // a reader's attention as surely as it did for theirs.
        div { class: "order-verdict {class}", strong { "{out.verdict()}" } }
        for (i , t) in out.troubles.iter().enumerate() {
            {
                let line = t.line();
                let (s, e) = t.at();
                let (from, to) = (start + s, start + e);
                rsx! {
                    div { class: "hit order-trouble", key: "{i}",
                        span {
                            onclick: move |_| {
                                if to > from {
                                    ori.select(Sel::Region {
                                        start: from,
                                        end: to,
                                        label: "a stretch a vendor would query".into(),
                                    });
                                }
                            },
                            "{line}"
                        }
                    }
                }
            }
        }
        details { class: "order-limits",
            summary { class: "muted small-text", "Limits" }
            p { class: "muted small-text",
                "Every supplier's numbers differ and change; these are the middle of what the common ones publish for standard synthesis. Set them from the quote in front of you."
            }
            div { class: "form-row",
                label {
                    "GC in any "
                    input {
                        r#type: "number",
                        class: "small",
                        min: "10",
                        step: "10",
                        value: "{lim.window}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                limits.write().window = v.max(10);
                            }
                        },
                    }
                    " bases: "
                    input {
                        r#type: "number",
                        class: "small",
                        step: "5",
                        value: "{lim.window_gc.0 * 100.0:.0}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<f64>() {
                                limits.write().window_gc.0 = v / 100.0;
                            }
                        },
                    }
                    "–"
                    input {
                        r#type: "number",
                        class: "small",
                        step: "5",
                        value: "{lim.window_gc.1 * 100.0:.0}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<f64>() {
                                limits.write().window_gc.1 = v / 100.0;
                            }
                        },
                    }
                    "%"
                }
            }
            div { class: "form-row",
                label {
                    "Longest run, A/T "
                    input {
                        r#type: "number",
                        class: "small",
                        min: "1",
                        value: "{lim.run_at}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                limits.write().run_at = v.max(1);
                            }
                        },
                    }
                }
                label {
                    "G/C "
                    input {
                        r#type: "number",
                        class: "small",
                        min: "1",
                        value: "{lim.run_gc}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                limits.write().run_gc = v.max(1);
                            }
                        },
                    }
                }
                label {
                    "Longest repeat "
                    input {
                        r#type: "number",
                        class: "small",
                        min: "8",
                        value: "{lim.repeat}",
                        onchange: move |e| {
                            if let Ok(v) = e.value().parse::<usize>() {
                                limits.write().repeat = v.max(8);
                            }
                        },
                    }
                }
            }
        }
    }
}
