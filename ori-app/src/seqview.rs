//! Base-level sequence view: both strands, cut sites, feature bars and CDS
//! translations, wrapped to the panel width. Click a base to select it; drag
//! or Shift-click to extend. Shares `ori.selection` with the map, so the edit
//! box works on exactly the bases picked here.
//!
//! Everything is positioned in character columns (`--cw` = one monospace
//! character in px), so a click's x offset maps straight to a base.

use std::rc::Rc;

use dioxus::prelude::*;
use ori_core::domesticate;
use ori_core::dna;
use ori_core::orf::Orf;
use ori_core::plasmid::{Feature, Plasmid, Strand};

use crate::protein::{MODEL_MB, ScoreMap, Scores, Status, constraint_color, constraint_word, use_protein};
use crate::{Sel, SiteTable, feature_color, fmt_range, resolve, sel_key, use_ori, visible_features};

/// Width of the position column, in characters.
const GUTTER: usize = 8;
/// Height of one feature-bar / cut-label lane, px.
const BAR_LANE: usize = 16;
const CUT_LANE: usize = 14;

#[derive(Clone, PartialEq, Debug)]
pub struct Bar {
    pub c0: usize,
    pub c1: usize,
    pub lane: usize,
    pub label: String,
    pub color: &'static str,
    pub feature: usize,
    /// The feature's real end (arrow tip) falls in this row.
    pub tip: Option<Strand>,
}

#[derive(Clone, PartialEq, Debug)]
pub struct AaLine {
    /// One char per column: amino acid under the middle base of its codon, else space.
    pub text: String,
    /// What clicking a blank part of the line selects: the annotated CDS, or
    /// the open reading frame it was read from when nothing was annotated.
    pub sel: Sel,
    /// The frame itself, so a click on a residue can work out which codon it
    /// was. Carried rather than recomputed: the row knows the column, and
    /// only the frame knows where its codons begin.
    pub frame: Feature,
    pub color: &'static str,
    /// Per-codon constraint blocks, when the protein model has scored this CDS.
    pub strip: Vec<StripCell>,
}

/// One codon's block in the tolerance strip under a translation.
#[derive(Clone, PartialEq, Debug)]
pub struct StripCell {
    /// Column of the codon's first base.
    pub col: usize,
    /// How far the codon's 3 bases reach (clipped at the row edge).
    pub width: usize,
    pub color: String,
    pub title: String,
}

#[derive(Clone, PartialEq, Debug)]
pub struct CutMark {
    /// Column of the base just after the top-strand cut.
    pub col: usize,
    pub lane: usize,
    pub name: &'static str,
    pub site_start: usize,
    pub unique: bool,
}

#[derive(Clone, PartialEq, Debug)]
pub struct Row {
    pub start: usize,
    pub top: String,
    pub bottom: String,
    pub cuts: Vec<CutMark>,
    pub cut_lanes: usize,
    pub aa: Vec<AaLine>,
    pub bars: Vec<Bar>,
    pub bar_lanes: usize,
}

/// Linear pieces of `[start, end)`, split at the origin when it wraps.
pub fn pieces(start: usize, end: usize, n: usize, circular: bool) -> Vec<(usize, usize)> {
    if end > start {
        vec![(start, end)]
    } else if circular {
        [(start, n), (0, end)].into_iter().filter(|(a, b)| b > a).collect()
    } else {
        vec![]
    }
}

/// Greedy lanes for `[c0, c1)` spans already sorted by `c0`. Returns (lane per span, lane count).
fn lanes(spans: impl Iterator<Item = (usize, usize)>) -> (Vec<usize>, usize) {
    let mut ends: Vec<usize> = vec![];
    let out = spans
        .map(|(c0, c1)| match ends.iter().position(|&e| e <= c0) {
            Some(l) => {
                ends[l] = c1;
                l
            }
            None => {
                ends.push(c1);
                ends.len() - 1
            }
        })
        .collect();
    (out, ends.len())
}

/// The protein of a CDS as the model sees it: the translation without its
/// stop codon. Doubles as the key scores are stored under.
pub fn protein_key(p: &Plasmid, f: &ori_core::plasmid::Feature) -> String {
    dna::translate(&p.feature_seq(f)).trim_end_matches('*').to_string()
}

/// The reading frames Ori infers for a sequence with nothing annotated on it —
/// anything pasted. Empty for a sequence that has a CDS of its own.
///
/// The same frames `domesticate` plans against, so the strip shows exactly the
/// residues the Assembly tab reasons about, and they are translated here
/// because otherwise an unannotated sequence has no translation row at all, and
/// so nowhere to hang the conserved/variable strip: "show which residues are
/// conserved" did nothing whatever on a pasted gene.
pub fn inferred_frames(p: &Plasmid) -> Vec<ori_core::plasmid::Feature> {
    if domesticate::has_cds(&p.features) {
        return vec![];
    }
    domesticate::reading_frames(&p.seq, p.circular, &p.features)
}

/// An inferred frame as a selection, which is the ORF the map and the ORF list
/// already know — so the same frame highlights in all three places, and the
/// details panel translates it.
fn frame_sel(p: &Plasmid, f: &ori_core::plasmid::Feature) -> Sel {
    // `aa_len` counted the way `orf::find_orfs` counts it — codons less the
    // stop — so the key matches the ORF the map and the list already hold.
    let len = p.region_len(f.start, f.end);
    Sel::Orf(Orf { start: f.start, end: f.end, strand: f.strand, aa_len: (len / 3).saturating_sub(1) })
}

/// The distinct proteins of the visible CDSs and of any inferred frames, in
/// the order they appear. This is what gets scored.
pub fn cds_proteins(p: &Plasmid, vis: &[usize]) -> Vec<String> {
    let mut out: Vec<String> = vec![];
    let mut push = |s: String| {
        if !s.is_empty() && !out.contains(&s) {
            out.push(s);
        }
    };
    for &i in vis {
        if p.features[i].kind == "CDS" {
            push(protein_key(p, &p.features[i]));
        }
    }
    for f in inferred_frames(p) {
        push(protein_key(p, &f));
    }
    out
}

/// How the map draws an ORF, reused for an inferred frame's translation so the
/// two read as the same thing.
const ORF_COLOR: &str = "#8b8fb0";

/// One frame being translated under the bases, whether annotated or inferred.
struct Frame<'a> {
    sel: Sel,
    feature: Feature,
    /// Amino acids, stop included — indexed by codon number.
    prot: Vec<u8>,
    scores: Option<&'a Scores>,
    color: &'static str,
    /// Linear stretches, split at the origin if it wraps.
    pieces: Vec<(usize, usize)>,
    start: usize,
    /// Exclusive, with 0 read as the full length.
    end: usize,
    strand: Strand,
}

/// Wrap the plasmid into rows of `width` bases.
pub fn layout(
    p: &Plasmid,
    width: usize,
    vis: &[usize],
    sites: &SiteTable,
    max_cuts: usize,
    scores: &ScoreMap,
) -> Vec<Row> {
    let n = p.len();
    if n == 0 || width == 0 {
        return vec![];
    }
    let feats: Vec<(usize, Vec<(usize, usize)>)> = vis
        .iter()
        .map(|&i| {
            let f = &p.features[i];
            (i, pieces(f.start, f.end, n, p.circular))
        })
        .collect();
    // Every frame to translate: the visible CDSs, then — for a sequence with
    // no CDS at all — the frames inferred from the DNA itself, drawn in the
    // ORF colour so they don't read as something the author annotated.
    let inferred = inferred_frames(p);
    let frames: Vec<Frame> = vis
        .iter()
        .filter(|&&i| p.features[i].kind == "CDS")
        .map(|&i| (Sel::Feature(i), &p.features[i], feature_color("CDS")))
        .chain(inferred.iter().map(|f| (frame_sel(p, f), f, ORF_COLOR)))
        .map(|(sel, f, color)| Frame {
            sel,
            feature: f.clone(),
            prot: dna::translate(&p.feature_seq(f)).into_bytes(),
            scores: scores.get(&protein_key(p, f)),
            color,
            pieces: pieces(f.start, f.end, n, p.circular),
            start: f.start,
            end: if f.end == 0 { n } else { f.end },
            strand: f.strand,
        })
        .collect();
    let mut cuts: Vec<(usize, &'static str, usize, bool)> = sites
        .iter()
        .filter(|(_, c)| !c.is_empty() && c.len() <= max_cuts)
        .flat_map(|(e, c)| c.iter().map(move |s| (s.cut % n, e.name, s.site_start, c.len() == 1)))
        .collect();
    cuts.sort_by_key(|c| c.0);

    (0..n)
        .step_by(width)
        .map(|r0| {
            let r1 = (r0 + width).min(n);
            let top = String::from_utf8_lossy(&p.seq[r0..r1]).into_owned();
            let bottom: String = p.seq[r0..r1].iter().map(|&b| dna::complement(b) as char).collect();

            // Cut labels, laned so neighbouring names don't overlap.
            let mut row_cuts: Vec<CutMark> = cuts
                .iter()
                .filter(|c| (r0..r1).contains(&c.0))
                .map(|&(abs, name, site_start, unique)| CutMark { col: abs - r0, lane: 0, name, site_start, unique })
                .collect();
            let (cl, cut_lanes) = lanes(row_cuts.iter().map(|c| (c.col, c.col + c.name.len() + 1)));
            for (c, l) in row_cuts.iter_mut().zip(cl) {
                c.lane = l;
            }

            // Feature bars.
            let mut bars = vec![];
            for (i, ps) in &feats {
                let f = &p.features[*i];
                let fe = if f.end == 0 { n } else { f.end };
                for &(a, b) in ps {
                    let (a, b) = (a.max(r0), b.min(r1));
                    if b <= a {
                        continue;
                    }
                    let tip = match f.strand {
                        Strand::Forward if b == fe => Some(Strand::Forward),
                        Strand::Reverse if a == f.start => Some(Strand::Reverse),
                        _ => None,
                    };
                    bars.push(Bar {
                        c0: a - r0,
                        c1: b - r0,
                        lane: 0,
                        label: f.label.clone(),
                        color: feature_color(&f.kind),
                        feature: *i,
                        tip,
                    });
                }
            }
            bars.sort_by_key(|b| (b.c0, std::cmp::Reverse(b.c1)));
            let (bl, bar_lanes) = lanes(bars.iter().map(|b| (b.c0, b.c1)));
            for (b, l) in bars.iter_mut().zip(bl) {
                b.lane = l;
            }

            // Translations: each amino acid under the middle base of its codon.
            let mut aa = vec![];
            for fr in &frames {
                let (prot, sc) = (&fr.prot, fr.scores);
                let mut buf = vec![b' '; r1 - r0];
                let mut strip = vec![];
                let mut any = false;
                for &(a, b) in fr.pieces.iter() {
                    for pos in a.max(r0)..b.min(r1) {
                        let off = match fr.strand {
                            Strand::Reverse => (fr.end - 1 + n - pos) % n,
                            _ => (pos + n - fr.start) % n,
                        };
                        if off % 3 != 1 {
                            continue;
                        }
                        let Some(&c) = prot.get(off / 3) else { continue };
                        buf[pos - r0] = c;
                        any = true;

                        // The codon's three bases sit at pos-1, pos, pos+1 in
                        // display order on either strand; clip at the row edge.
                        if let Some(&v) = sc.and_then(|s| s.c.get(off / 3)) {
                            let c0 = (pos - r0).saturating_sub(1);
                            let c1 = (pos - r0 + 2).min(r1 - r0);
                            let alt = sc
                                .map(|s| s.top(off / 3, 3))
                                .filter(|a| !a.is_empty())
                                .map(|a| format!("  ·  most likely here: {a}"))
                                .unwrap_or_default();
                            strip.push(StripCell {
                                col: c0,
                                width: c1 - c0,
                                color: constraint_color(v),
                                title: format!(
                                    "{}{} — {}{alt}",
                                    c as char,
                                    off / 3 + 1,
                                    constraint_word(v)
                                ),
                            });
                        }
                    }
                }
                if any {
                    aa.push(AaLine {
                        text: String::from_utf8(buf).unwrap_or_default(),
                        sel: fr.sel.clone(),
                        frame: fr.feature.clone(),
                        color: fr.color,
                        strip,
                    });
                }
            }

            Row { start: r0, top, bottom, cuts: row_cuts, cut_lanes, aa, bars, bar_lanes }
        })
        .collect()
}

/// Selection from `anchor` to `pos` (either order), inclusive of both bases.
fn base_range(anchor: usize, pos: usize, n: usize, circular: bool) -> (usize, usize) {
    let (s, e) = (anchor.min(pos), anchor.max(pos) + 1);
    // Circular regions that reach the last base end at 0 (same as the map).
    (s, if circular && e == n { 0 } else { e })
}

#[derive(Clone, Copy)]
struct SeqCtx {
    /// One monospace character, px.
    cw: Signal<f64>,
    anchor: Signal<Option<usize>>,
    dragging: Signal<bool>,
    /// The last selection change came from this view (so don't scroll to it).
    own: Signal<bool>,
}

#[component]
pub fn SeqView() -> Element {
    let mut ori = use_ori();
    let mut cw = use_signal(|| 0.0f64);
    let mut width_px = use_signal(|| 0.0f64);
    let mut ctx = use_context_provider(|| SeqCtx {
        cw,
        anchor: Signal::new(None),
        dragging: Signal::new(false),
        own: Signal::new(false),
    });

    let per_line = use_memo(move || {
        let (w, c) = (width_px(), cw());
        if c <= 0.0 || w <= 0.0 {
            return 0;
        }
        ((w / c) as usize).saturating_sub(GUTTER + 1) / 10 * 10
    });
    let per_line_v = per_line().max(10);
    let protein = use_protein();
    let rows = use_memo(move || {
        let w = per_line();
        let Some(p) = ori.plasmid.read().clone() else { return Rc::new(vec![]) };
        let vis = visible_features(&p, *ori.show_small.read());
        let sites = ori.sites.read().clone();
        let max_cuts = ori.enzyme_filter.read().max_cuts();
        let scores = protein.scores.read();
        Rc::new(
            layout(&p, w.max(10), &vis, &sites, max_cuts, &scores)
                .into_iter()
                .map(Rc::new)
                .collect::<Vec<_>>(),
        )
    });

    // Score the visible CDSs, one at a time. Writing a result re-runs this,
    // which picks up the next unscored protein until there are none left.
    use_effect(move || {
        if !protein.is_ready() {
            return;
        }
        let _ = protein.scores.read();
        let Some(p) = ori.plasmid.read().clone() else { return };
        let vis = visible_features(&p, *ori.show_small.read());
        protein.ensure_scored(&cds_proteins(&p, &vis));
    });

    // Follow selections made elsewhere (map, lists, edits).
    use_effect(move || {
        let sel = ori.selection.read().clone();
        let w = per_line();
        if *ctx.own.peek() {
            ctx.own.set(false);
            return;
        }
        let Some(p) = ori.plasmid.peek().clone() else { return };
        // A cursor is followed like a selection: it is where the next thing
        // typed will land, so it has to be on screen to be any use.
        let start = match sel.as_ref() {
            Some(s) => match s.cursor() {
                Some(at) => at.min(p.len().saturating_sub(1)),
                None => match resolve(&p, s) {
                    Some(r) => r.start,
                    None => return,
                },
            },
            None => return,
        };
        ctx.anchor.set(Some(start));
        if w == 0 {
            return;
        }
        let row = start / w;
        document::eval(&format!(
            "const c = document.querySelector('.seq-scroll'), r = document.getElementById('seq-row-{row}');
             if (c && r) {{
               const t = r.offsetTop, b = t + r.offsetHeight;
               if (t < c.scrollTop || b > c.scrollTop + c.clientHeight) c.scrollTo({{ top: Math.max(0, t - 24), behavior: 'smooth' }});
             }}"
        ));
    });

    let Some(p) = ori.plasmid.read().clone() else { return rsx! {} };
    let sel_pieces: Vec<(usize, usize)> = ori
        .selection
        .read()
        .as_ref()
        .and_then(|s| resolve(&p, s))
        .map(|r| pieces(r.start, r.end, p.len(), p.circular))
        .unwrap_or_default();
    let caret_at = ori.selection.read().as_ref().and_then(|s| s.cursor());
    let sel_info = match caret_at {
        Some(at) if at >= p.len() && !p.circular => Some(format!("cursor after base {}", p.len())),
        Some(at) => Some(format!("cursor before base {}", at + 1)),
        None => ori.selection.read().as_ref().and_then(|s| resolve(&p, s)).map(|r| {
            format!("{} · {} bp", fmt_range(r.start, r.end), p.region_len(r.start, r.end))
        }),
    };
    let ready = cw() > 0.0 && width_px() > 0.0;
    // Frames Ori read for itself, which only happens when nothing is annotated.
    let inferred = inferred_frames(&p);

    rsx! {
        div {
            class: "seqview",
            style: "--cw: {cw}px",
            onmouseup: move |_| ctx.dragging.set(false),
            div { class: "seqview-head",
                h3 { "Sequence" }
                span { class: "muted small-text",
                    match sel_info {
                        Some(s) => s,
                        None => "Click a base to select it · drag or Shift-click to extend".to_string(),
                    }
                }
                if ori.selection.read().is_some() {
                    button {
                        class: "link small-text",
                        onclick: move |_| ori.selection.set(None),
                        "Clear"
                    }
                }
                ProteinToggle {}
            }
            // The colour and the details card already carry this, but neither
            // says it: a translation under an unannotated sequence is Ori's own
            // reading of an open reading frame, not something in the file.
            if !inferred.is_empty() {
                p { class: "muted small-text seq-inferred",
                    "No CDS is annotated, so the {inferred.len()} translation(s) below are Ori's own reading: open reading frames of {ori_core::domesticate::MIN_INFERRED_AA} codons or more, on either strand. Nothing is added to the sequence, and a chance frame at this length is not rare."
                }
            }
            // Observed rather than measured once: the stylesheet (and its
            // monospace font) may apply after mount.
            span {
                class: "seq-measure",
                onresize: move |e| {
                    if let Ok(s) = e.get_border_box_size() {
                        cw.set(s.width / 10.0);
                    }
                },
                "ACGTACGTAC"
            }
            div {
                class: "seq-scroll",
                onresize: move |e| {
                    if let Ok(s) = e.get_content_box_size() {
                        width_px.set(s.width);
                    }
                },
                if ready {
                    for (i , row) in rows().iter().enumerate() {
                        SeqRow {
                            key: "{per_line_v}-{row.start}",
                            idx: i,
                            row: row.clone(),
                            sel: row_sel(&sel_pieces, row.start, row.top.len()),
                            caret: row_caret(caret_at, row.start, row.top.len(), p.len()),
                        }
                    }
                }
            }
        }
    }
}

/// Turns the protein model on, and reports what it's doing while it loads.
///
/// Deliberately explicit about the download and about what the colours mean:
/// the strip is a prior drawn from natural proteins, not a prediction about
/// the user's experiment, and the wording shouldn't let anyone think otherwise.
#[component]
fn ProteinToggle() -> Element {
    let protein = use_protein();
    let status = protein.status.read().clone();
    rsx! {
        match status {
            Status::Off => rsx! {
                button {
                    class: "link small-text",
                    title: "Loads the protein language model that ships with Ori ({MODEL_MB} MB) and runs it here. Nothing is downloaded and your sequence is not uploaded.",
                    onclick: move |_| protein.enable(),
                    "Show which residues are conserved"
                }
            },
            Status::Loading(p) => rsx! {
                span { class: "muted small-text", "Loading protein model… {p}% of {MODEL_MB} MB" }
            },
            Status::Ready => rsx! {
                span { class: "legend small-text muted",
                    "Conserved"
                    span { class: "legend-ramp" }
                    "Variable"
                }
            },
            Status::Failed(e) => rsx! {
                span { class: "muted small-text warn", title: "{e}", "Protein model unavailable" }
            },
        }
    }
}

/// The codon of `frame` holding top-strand base `pos`, as something to
/// select: `None` when there is no codon there.
///
/// Clicking a translation used to select the whole CDS, which is the answer
/// to a question nobody asked twice — the bar under it already does that,
/// and what a reader points at a residue to ask is "which bases are *this*
/// one?". The label carries the residue and its number so the card says
/// which one it is, since three bases on their own look like any other three.
fn codon_sel(ori: crate::Ori, frame: &Feature, pos: usize) -> Option<Sel> {
    let p = ori.plasmid.peek().clone()?;
    let (k, (start, end)) = frame.codon_at(pos, p.len(), p.circular)?;
    let aa = dna::translate(&p.feature_seq(&Feature { start, end, ..frame.clone() }));
    let label = match frame.label.trim() {
        "" => format!("{aa}{k}"),
        name => format!("{aa}{k} of {name}"),
    };
    Some(Sel::Region { start, end, label })
}

/// Which column of this row the caret sits before, if any.
///
/// A caret is a boundary, not a base, so the one past the last base of the
/// molecule belongs at the right-hand edge of the final row rather than at
/// column 0 of a row that doesn't exist.
fn row_caret(at: Option<usize>, r0: usize, len: usize, n: usize) -> Option<usize> {
    let at = at?;
    if at >= r0 && at < r0 + len {
        Some(at - r0)
    } else if at >= n && r0 + len == n {
        Some(len)
    } else {
        None
    }
}

/// The selected columns within one row.
fn row_sel(pieces: &[(usize, usize)], r0: usize, len: usize) -> Vec<(usize, usize)> {
    pieces
        .iter()
        .map(|&(a, b)| (a.max(r0), b.min(r0 + len)))
        .filter(|(a, b)| b > a)
        .map(|(a, b)| (a - r0, b - r0))
        .collect()
}

#[component]
fn SeqRow(row: Rc<Row>, idx: usize, sel: Vec<(usize, usize)>, caret: Option<usize>) -> Element {
    let ori = use_ori();
    let mut ctx = use_context::<SeqCtx>();
    let r0 = row.start;
    let len = row.top.len();

    let pos_at = move |e: &MouseEvent| {
        let cw = ctx.cw.peek().max(1.0);
        let col = (e.element_coordinates().x / cw).floor().max(0.0) as usize;
        r0 + col.min(len.saturating_sub(1))
    };
    let mut pick = move |s: Sel| {
        if ori.selection.peek().as_ref() != Some(&s) {
            ctx.own.set(true);
            ori.select(s);
        }
    };
    let mut select_bases = move |anchor: usize, pos: usize| {
        let Some((n, circ)) = ori.plasmid.peek().as_ref().map(|p| (p.len(), p.circular)) else { return };
        let (start, end) = base_range(anchor, pos, n, circ);
        pick(Sel::Region { start, end, label: "Selection".into() });
    };

    let cut_h = row.cut_lanes * CUT_LANE;
    let bars_h = row.bar_lanes * BAR_LANE;

    rsx! {
        div { class: "seq-row", id: "seq-row-{idx}",
            div { class: "seq-pos", style: "padding-top: {cut_h}px", "{r0 + 1}" }
            div { class: "seq-body", style: "width: calc(var(--cw) * {len})",
                if cut_h > 0 {
                    div { class: "seq-cuts", style: "height: {cut_h}px",
                        for c in row.cuts.iter().cloned() {
                            span {
                                class: if c.unique { "cut unique" } else { "cut" },
                                style: "left: calc(var(--cw) * {c.col}); top: {c.lane * CUT_LANE}px",
                                title: "{c.name} cuts after {r0 + c.col}",
                                onclick: move |_| pick(Sel::Site { enzyme: c.name, site_start: c.site_start }),
                                "{c.name}"
                            }
                        }
                    }
                }
                div {
                    class: "dna",
                    onmousedown: move |e| {
                        e.prevent_default();
                        let pos = pos_at(&e);
                        let prev = *ctx.anchor.peek();
                        let anchor = match prev {
                            Some(a) if e.modifiers().shift() => a,
                            _ => {
                                ctx.anchor.set(Some(pos));
                                pos
                            }
                        };
                        ctx.dragging.set(true);
                        select_bases(anchor, pos);
                    },
                    onmousemove: move |e| {
                        if !*ctx.dragging.peek() {
                            return;
                        }
                        if e.held_buttons().is_empty() {
                            ctx.dragging.set(false);
                            return;
                        }
                        if let Some(a) = *ctx.anchor.peek() {
                            select_bases(a, pos_at(&e));
                        }
                    },
                    for (a , b) in sel {
                        div { class: "seq-sel", style: "left: calc(var(--cw) * {a}); width: calc(var(--cw) * {b - a})" }
                    }
                    if let Some(col) = caret {
                        div { class: "seq-caret", style: "left: calc(var(--cw) * {col})" }
                    }
                    for c in row.cuts.iter() {
                        div { class: "cut-line", style: "left: calc(var(--cw) * {c.col})" }
                    }
                    div { class: "strand", "{row.top}" }
                    div { class: "strand bottom", "{row.bottom}" }
                }
                for line in row.aa.iter().cloned() {
                    div {
                        class: "aa",
                        "data-key": sel_key(&line.sel),
                        style: "color: {line.color}",
                        onclick: {
                            let (sel, frame) = (line.sel.clone(), line.frame.clone());
                            move |e: MouseEvent| {
                                // The codon under the pointer, or the whole
                                // frame when the click was on blank line —
                                // between two pieces, or past the last codon.
                                let cw = ctx.cw.peek().max(1.0);
                                let col = (e.element_coordinates().x / cw).floor().max(0.0) as usize;
                                pick(codon_sel(ori, &frame, r0 + col).unwrap_or_else(|| sel.clone()));
                            }
                        },
                        "{line.text}"
                    }
                    if !line.strip.is_empty() {
                        div {
                            class: "aa-strip",
                            "data-key": sel_key(&line.sel),
                            onclick: {
                                let sel = line.sel.clone();
                                move |_| pick(sel.clone())
                            },
                            for cell in line.strip.iter() {
                                div {
                                    class: "aa-cell",
                                    style: "left: calc(var(--cw) * {cell.col}); width: calc(var(--cw) * {cell.width}); background: {cell.color}",
                                    title: "{cell.title}",
                                }
                            }
                        }
                    }
                }
                if bars_h > 0 {
                    div { class: "seq-bars", style: "height: {bars_h}px",
                        for b in row.bars.iter().cloned() {
                            div {
                                class: "seq-bar",
                                "data-key": sel_key(&Sel::Feature(b.feature)),
                                title: "{b.label}",
                                style: "left: calc(var(--cw) * {b.c0}); width: calc(var(--cw) * {b.c1 - b.c0}); top: {b.lane * BAR_LANE}px; background: {b.color}",
                                onclick: move |_| pick(Sel::Feature(b.feature)),
                                if b.tip == Some(Strand::Reverse) { "◀ " }
                                "{b.label}"
                                if b.tip == Some(Strand::Forward) { " ▶" }
                            }
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plasmid(seq: &str, circular: bool, features: Vec<Feature>) -> Plasmid {
        Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: seq.as_bytes().to_vec(),
            circular,
            features,
        }
    }

    fn feat(kind: &str, start: usize, end: usize, strand: Strand) -> Feature {
        Feature { kind: kind.into(), label: kind.into(), start, end, strand, qualifiers: vec![] }
    }

    /// The caret belongs to the row holding the base it sits before. The one
    /// place that is not true is a caret past the last base of a linear
    /// molecule: it has no base to sit before, and belongs at the right-hand
    /// edge of the last row rather than vanishing.
    #[test]
    fn the_caret_lands_on_one_row_and_the_end_lands_on_the_last() {
        // 25 bases in rows of 10: rows start at 0, 10, 20 (the last is 5 long).
        assert_eq!(row_caret(Some(4), 0, 10, 25), Some(4));
        assert_eq!(row_caret(Some(4), 10, 10, 25), None);
        assert_eq!(row_caret(Some(12), 10, 10, 25), Some(2));
        // Exactly on a row boundary: the row that owns base 10, not the one
        // that ends before it — or the caret would draw twice.
        assert_eq!(row_caret(Some(10), 0, 10, 25), None);
        assert_eq!(row_caret(Some(10), 10, 10, 25), Some(0));
        // Past the end: the last row's far edge, and only the last row's.
        assert_eq!(row_caret(Some(25), 20, 5, 25), Some(5));
        assert_eq!(row_caret(Some(25), 0, 10, 25), None);
        assert_eq!(row_caret(None, 0, 10, 25), None);
    }

    #[test]
    fn pieces_split_at_origin() {
        assert_eq!(pieces(2, 5, 10, true), vec![(2, 5)]);
        assert_eq!(pieces(8, 3, 10, true), vec![(8, 10), (0, 3)]);
        assert_eq!(pieces(8, 0, 10, true), vec![(8, 10)]);
        assert_eq!(pieces(8, 3, 10, false), vec![]);
    }

    #[test]
    fn rows_wrap_and_complement() {
        let p = plasmid("ACGTACGTACGTA", false, vec![]);
        let rows = layout(&p, 10, &[], &vec![], 0, &Default::default());
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].top, "ACGTACGTAC");
        assert_eq!(rows[0].bottom, "TGCATGCATG");
        assert_eq!((rows[1].start, rows[1].top.as_str()), (10, "GTA"));
    }

    #[test]
    fn forward_translation_under_codon_middles() {
        // ATG GCC TAA starting at 1.
        let p = plasmid("CATGGCCTAAC", false, vec![feat("CDS", 1, 10, Strand::Forward)]);
        let rows = layout(&p, 20, &[0], &vec![], 0, &Default::default());
        assert_eq!(rows[0].aa[0].text, "  M  A  *  ");
        assert_eq!(rows[0].bars[0].tip, Some(Strand::Forward));
    }

    #[test]
    fn reverse_translation_reads_right_to_left() {
        // Reverse strand of TTAGGCCAT (1..10) reads ATGGCCTAA = M A *.
        let p = plasmid("CTTAGGCCATC", false, vec![feat("CDS", 1, 10, Strand::Reverse)]);
        let rows = layout(&p, 20, &[0], &vec![], 0, &Default::default());
        assert_eq!(rows[0].aa[0].text, "  *  A  M  ");
        assert_eq!(rows[0].bars[0].tip, Some(Strand::Reverse));
    }

    /// ATG, 70 ordinary codons, a stop: long enough to be read as a frame.
    fn pasted_gene() -> String {
        format!("ATG{}TAA", "GCTAAGACCGTTCATTCTGAAATCCCATTGAACCAA".repeat(7))
    }

    #[test]
    fn a_pasted_sequence_gets_its_frame_translated() {
        // The complaint this answers: with no CDS annotated there was no
        // translation row at all, so "show which residues are conserved" had
        // nothing to draw on and a pasted gene showed nothing whatever.
        let p = plasmid(&pasted_gene(), false, vec![]);
        let rows = layout(&p, 30, &[], &vec![], 0, &Default::default());
        let line = &rows[0].aa[0];
        // The frame starts at base 0, so each letter sits one column in, under
        // the middle base of its codon.
        assert!(line.text.starts_with(" M  A  K"), "{:?}", line.text);
        // Drawn as an ORF, not as something the author annotated, and clicking
        // it selects the ORF the map and the ORF list already know.
        assert_eq!(line.color, ORF_COLOR);
        let Sel::Orf(o) = &line.sel else { panic!("{:?}", line.sel) };
        // 85 residues plus the stop, and `aa_len` counted the way
        // `orf::find_orfs` counts it, so the key is the very same ORF.
        assert_eq!((o.start, o.end, o.aa_len), (0, p.len(), 85));
        assert_eq!(
            ori_core::orf::find_orfs(&p.seq, false, 60).first().map(|o| o.aa_len),
            Some(85)
        );
        assert_eq!(sel_key(&line.sel), format!("o0-{}-f", p.len()));
    }

    #[test]
    fn an_annotated_sequence_keeps_exactly_its_own_frames() {
        // One CDS, so nothing is inferred beside it — not even over the rest
        // of a sequence that is one long open reading frame.
        let gene = pasted_gene();
        let p = plasmid(&gene, false, vec![feat("CDS", 0, 9, Strand::Forward)]);
        let rows = layout(&p, 30, &[0], &vec![], 0, &Default::default());
        assert_eq!(rows[0].aa.len(), 1);
        assert_eq!(rows[0].aa[0].sel, Sel::Feature(0));
        assert_eq!(rows[0].aa[0].color, feature_color("CDS"));
        assert!(inferred_frames(&p).is_empty());
    }

    #[test]
    fn short_bare_dna_is_still_bare() {
        let p = plasmid("CATGGCCTAAC", false, vec![]);
        assert!(inferred_frames(&p).is_empty());
        assert!(layout(&p, 20, &[], &vec![], 0, &Default::default())[0].aa.is_empty());
    }

    #[test]
    fn feature_through_origin_splits_with_one_arrow() {
        let p = plasmid("AAAAAAAAAAAAAAAAAAAA", true, vec![feat("misc_feature", 15, 5, Strand::Forward)]);
        let rows = layout(&p, 10, &[0], &vec![], 0, &Default::default());
        let b0 = &rows[0].bars[0];
        let b1 = &rows[1].bars[0];
        assert_eq!((b0.c0, b0.c1, b0.tip), (0, 5, Some(Strand::Forward)));
        assert_eq!((b1.c0, b1.c1, b1.tip), (5, 10, None));
    }

    #[test]
    fn overlapping_bars_get_lanes() {
        let f = vec![
            feat("a", 0, 6, Strand::None),
            feat("b", 3, 9, Strand::None),
            feat("c", 7, 10, Strand::None),
        ];
        let p = plasmid("AAAAAAAAAA", false, f);
        let rows = layout(&p, 10, &[0, 1, 2], &vec![], 0, &Default::default());
        let lanes: Vec<usize> = rows[0].bars.iter().map(|b| b.lane).collect();
        assert_eq!(lanes, vec![0, 1, 0]);
        assert_eq!(rows[0].bar_lanes, 2);
    }

    #[test]
    fn cut_sites_land_in_their_row() {
        let p = plasmid("AAAAAAAAAAAAGAATTCAAAAAA", true, vec![]);
        let sites = ori_core::enzymes::find_all(&p.seq, true);
        let rows = layout(&p, 10, &[], &sites, 1, &Default::default());
        let eco = rows.iter().flat_map(|r| r.cuts.iter().map(move |c| (r.start + c.col, c.name))).find(|c| c.1 == "EcoRI");
        assert_eq!(eco, Some((13, "EcoRI"))); // G^AATTC at 12
    }

    #[test]
    fn base_ranges() {
        assert_eq!(base_range(5, 2, 10, true), (2, 6));
        assert_eq!(base_range(3, 3, 10, true), (3, 4));
        assert_eq!(base_range(7, 9, 10, true), (7, 0));
        assert_eq!(base_range(7, 9, 10, false), (7, 10));
    }
}
