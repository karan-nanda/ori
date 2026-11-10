//! Circular plasmid map rendered as SVG.
//!
//! Rendering is split so that frequent interactions stay cheap:
//! - `Geometry` (every path, label and tick) is computed in a memo that only
//!   reruns when the plasmid or the display options change.
//! - Zoom/pan is one CSS transform on a wrapping `<g>`; the browser animates
//!   it on the GPU and the geometry layer is not re-rendered.
//! - Hover and selection highlighting are emitted as a few lines of CSS that
//!   target `data-key` attributes, so a mouse move never touches the SVG tree.
//!   The same keys are on the side-panel rows, which links list and map.

use std::f64::consts::{PI, TAU};
use std::rc::Rc;

use dioxus::prelude::*;
use ori_core::plasmid::{Plasmid, Strand};

use crate::{Hover, Sel, feature_color, fmt_range, resolve, sel_key, use_ori, visible_features};

const W: f64 = 1000.0;
const H: f64 = 760.0;
const CX: f64 = 500.0;
const CY: f64 = 380.0;
const R: f64 = 185.0;
const LANE: f64 = 15.0;
const THICK: f64 = 11.0;
const LABEL_GAP: f64 = 14.5;
const MIN_ZOOM: f64 = 0.6;
const MAX_ZOOM: f64 = 8.0;

fn ang(pos: f64, n: f64) -> f64 {
    TAU * pos / n - PI / 2.0
}

fn pt(a: f64, r: f64) -> (f64, f64) {
    (CX + r * a.cos(), CY + r * a.sin())
}

fn xy(a: f64, r: f64) -> String {
    let (x, y) = pt(a, r);
    format!("{x:.2} {y:.2}")
}

/// Annular sector a0..a1 (a1 > a0) centred on radius r with width w,
/// with an arrow head on the leading end for stranded features.
fn arc_shape(a0: f64, a1: f64, r: f64, w: f64, strand: Strand) -> String {
    let a1 = a1.min(a0 + TAU - 1e-3);
    let (ro, ri) = (r + w / 2.0, r - w / 2.0);
    let head = (8.0 / r).min((a1 - a0) * 0.6);
    let (b0, b1) = match strand {
        Strand::Forward => (a0, a1 - head),
        Strand::Reverse => (a0 + head, a1),
        Strand::None => (a0, a1),
    };
    let large = if b1 - b0 > PI { 1 } else { 0 };
    let mut d = format!("M {} A {ro:.2} {ro:.2} 0 {large} 1 {} ", xy(b0, ro), xy(b1, ro));
    if strand == Strand::Forward {
        d += &format!("L {} ", xy(a1, r));
    }
    d += &format!("L {} A {ri:.2} {ri:.2} 0 {large} 0 {} ", xy(b1, ri), xy(b0, ri));
    if strand == Strand::Reverse {
        d += &format!("L {} ", xy(a0, r));
    }
    d + "Z"
}

/// Spans in unwrapped bp: (start, start + len).
fn span(p: &Plasmid, start: usize, end: usize) -> (f64, f64) {
    let len = if start == end && p.circular { p.len() } else { p.region_len(start, end) };
    (start as f64, (start + len) as f64)
}

fn overlaps(a: (f64, f64), b: (f64, f64), n: f64) -> bool {
    [-n, 0.0, n].iter().any(|s| a.0 < b.1 + s && b.0 + s < a.1)
}

/// Greedy lane packing, longest first so big features hug the backbone.
fn assign_lanes(spans: &[(f64, f64)], n: f64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..spans.len()).collect();
    order.sort_by(|&a, &b| (spans[b].1 - spans[b].0).total_cmp(&(spans[a].1 - spans[a].0)));
    let mut lanes: Vec<Vec<usize>> = vec![];
    let mut out = vec![0; spans.len()];
    for i in order {
        let lane = lanes
            .iter()
            .position(|l| l.iter().all(|&j| !overlaps(spans[i], spans[j], n)))
            .unwrap_or_else(|| {
                lanes.push(vec![]);
                lanes.len() - 1
            });
        lanes[lane].push(i);
        out[i] = lane;
    }
    out
}

fn nice_step(n: usize) -> usize {
    [10, 20, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10_000, 20_000, 50_000, 100_000]
        .into_iter()
        .find(|s| n / s <= 10)
        .unwrap_or(250_000)
}

#[derive(Clone, PartialEq)]
struct Shape {
    d: String,
    fill: &'static str,
    class: &'static str,
    key: String,
    sel: Sel,
    tip: Hover,
}

#[derive(Clone, PartialEq)]
struct Label {
    angle: f64,
    r_anchor: f64,
    text: String,
    class: &'static str,
    key: String,
    sel: Sel,
    tip: Hover,
}

#[derive(Clone, PartialEq)]
struct Placed {
    x: f64,
    y: f64,
    right: bool,
    leader: String,
    label: Label,
}

/// Stack labels on each side of the circle so they never overlap, keeping
/// each one as close as possible to the angle it points at.
fn layout_labels(labels: Vec<Label>, r_label: f64) -> Vec<Placed> {
    let max_per_side = ((H - 24.0) / LABEL_GAP) as usize;
    let mut out = vec![];
    for right in [true, false] {
        // Labels arrive in priority order; drop overflow before layout.
        let mut side: Vec<(f64, Label)> = labels
            .iter()
            .filter(|l| (l.angle.cos() >= 0.0) == right)
            .take(max_per_side)
            .map(|l| (pt(l.angle, r_label).1, l.clone()))
            .collect();
        side.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut ys: Vec<f64> = side.iter().map(|s| s.0).collect();
        for i in 1..ys.len() {
            ys[i] = ys[i].max(ys[i - 1] + LABEL_GAP);
        }
        if let Some(last) = ys.last_mut() {
            *last = last.min(H - 12.0);
        }
        for i in (0..ys.len().saturating_sub(1)).rev() {
            ys[i] = ys[i].min(ys[i + 1] - LABEL_GAP);
        }
        for ((_, l), y) in side.into_iter().zip(ys) {
            let dy = y - CY;
            let dx = (r_label * r_label - dy * dy).max(0.0).sqrt().max(40.0);
            let x = if right { CX + dx } else { CX - dx };
            let (ax, ay) = pt(l.angle, l.r_anchor);
            let (ex, ey) = pt(l.angle, l.r_anchor + 12.0);
            let lx = if right { x - 3.0 } else { x + 3.0 };
            out.push(Placed { x, y, right, leader: format!("{ax:.1},{ay:.1} {ex:.1},{ey:.1} {lx:.1},{y:.1}"), label: l });
        }
    }
    out
}

/// Everything drawn on the map except selection/hover state.
#[derive(PartialEq)]
struct Geometry {
    plasmid_key: String,
    shapes: Vec<Shape>,
    ticks: Vec<String>,
    placed: Vec<Placed>,
    ruler_r: f64,
    inner: f64,
    outer: f64,
    name: String,
    length: String,
    topo: &'static str,
}

fn tip(title: impl Into<String>, p: &Plasmid, start: usize, end: usize, extra: &str) -> Hover {
    Hover {
        key: String::new(),
        title: title.into(),
        detail: format!("{extra}{} · {} bp", fmt_range(start, end), p.region_len(start, end).max(1)),
    }
}

fn build_geometry(ori: crate::Ori) -> Option<Geometry> {
    let p = ori.plasmid.read().clone()?;
    let n = p.len() as f64;
    let sites = ori.sites.read().clone();
    let orfs = ori.orfs.read().clone();
    let hits = ori.primer_hits.read().clone();

    // Features in lanes: forward outside the backbone, others inside.
    let vis = visible_features(&p, *ori.show_small.read());
    let (fwd, rev): (Vec<usize>, Vec<usize>) = vis.into_iter().partition(|&i| p.features[i].strand == Strand::Forward);
    let mut shapes = vec![];
    let mut labels = vec![];
    let mut outer = R + 8.0;
    let mut inner = R - 8.0;
    for (group, dir) in [(&fwd, 1.0), (&rev, -1.0)] {
        let spans: Vec<_> = group.iter().map(|&i| span(&p, p.features[i].start, p.features[i].end)).collect();
        let lanes = assign_lanes(&spans, n);
        for ((&i, sp), lane) in group.iter().zip(&spans).zip(lanes) {
            let f = &p.features[i];
            let r = R + dir * (14.0 + LANE * lane as f64);
            if dir > 0.0 {
                outer = outer.max(r + THICK / 2.0);
            } else {
                inner = inner.min(r - THICK / 2.0);
            }
            let (a0, a1) = (ang(sp.0, n), ang(sp.1, n));
            let sel = Sel::Feature(i);
            let t = tip(f.label.clone(), &p, f.start, f.end, &format!("{} · ", f.kind));
            shapes.push(Shape {
                d: arc_shape(a0, a1, r, THICK, f.strand),
                fill: feature_color(&f.kind),
                class: "feature",
                key: sel_key(&sel),
                sel: sel.clone(),
                tip: t.clone(),
            });
            labels.push(Label {
                angle: (a0 + a1) / 2.0,
                r_anchor: if dir > 0.0 { r + THICK / 2.0 } else { R + 4.0 },
                text: f.label.clone(),
                class: "label feature-label",
                key: sel_key(&sel),
                sel,
                tip: t,
            });
        }
    }

    // ORFs on thin rings inside the reverse lanes.
    if *ori.show_orfs.read() {
        let spans: Vec<_> = orfs.iter().map(|o| span(&p, o.start, o.end)).collect();
        let lanes = assign_lanes(&spans, n);
        let base = inner - 8.0;
        for ((o, sp), lane) in orfs.iter().zip(&spans).zip(lanes) {
            let r = base - 9.0 * lane as f64;
            inner = inner.min(r - 4.0);
            let sel = Sel::Orf(*o);
            shapes.push(Shape {
                d: arc_shape(ang(sp.0, n), ang(sp.1, n), r, 6.0, o.strand),
                fill: "#b197fc",
                class: "orf",
                key: sel_key(&sel),
                sel,
                tip: tip(format!("ORF · {} aa", o.aa_len), &p, o.start, o.end, ""),
            });
        }
    }

    // Primer binding sites: just outside everything else.
    let primer_r = outer + 10.0;
    if !hits.is_empty() {
        outer = primer_r + 5.0;
    }
    for h in hits.iter() {
        let sp = span(&p, h.start, h.end);
        let label = format!("primer hit ({} mismatches)", h.mismatches);
        let sel = Sel::Region { start: h.start, end: h.end, label: label.clone() };
        shapes.push(Shape {
            d: arc_shape(ang(sp.0, n), ang(sp.1, n), primer_r, 8.0, h.strand),
            fill: if h.mismatches == 0 { "#8a5a2b" } else { "#d9a066" },
            class: "primer",
            key: sel_key(&sel),
            sel,
            tip: tip(label, &p, h.start, h.end, ""),
        });
    }

    // Restriction sites, labelled after features (lower priority).
    let max_cuts = ori.enzyme_filter.read().max_cuts();
    let mut ticks = vec![];
    for (e, cuts) in sites.iter().filter(|(_, c)| !c.is_empty() && c.len() <= max_cuts) {
        for c in cuts {
            let a = ang(c.cut as f64, n);
            ticks.push(format!("M {} L {}", xy(a, R - 5.0), xy(a, R + 5.0)));
            let sel = Sel::Site { enzyme: e.name, site_start: c.site_start };
            labels.push(Label {
                angle: a,
                r_anchor: R + 5.0,
                text: format!("{} ({})", e.name, c.cut),
                class: if cuts.len() == 1 { "label site-label unique" } else { "label site-label" },
                key: sel_key(&sel),
                sel,
                tip: Hover {
                    key: String::new(),
                    title: e.name.to_string(),
                    detail: format!(
                        "{} · cuts after {} · {}",
                        e.site,
                        c.cut,
                        if cuts.len() == 1 { "unique cutter".to_string() } else { format!("{} sites", cuts.len()) }
                    ),
                },
            });
        }
    }

    let placed = layout_labels(labels, outer + 42.0);

    let ruler_r = inner - 10.0;

    Some(Geometry {
        plasmid_key: ori.doc.peek().to_string(),
        shapes,
        ticks,
        placed,
        ruler_r,
        inner,
        outer,
        name: p.name.clone(),
        length: format!("{} bp", p.len()),
        topo: if p.circular { "circular" } else { "linear (drawn circular)" },
    })
}

/// Zoom/pan state, shared with the layers through context.
#[derive(Clone, Copy)]
struct View {
    k: Signal<f64>,
    tx: Signal<f64>,
    ty: Signal<f64>,
    /// True once a pointer drag has moved far enough to count as a pan or a
    /// selection, so the click that ends the drag doesn't also select something.
    panned: Signal<bool>,
    /// Region being drag-selected right now (start, end), before mouse-up.
    live: Signal<Option<(usize, usize)>>,
}

/// What a pointer drag is doing.
#[derive(Clone, Copy, PartialEq)]
enum Drag {
    Pan { x0: f64, y0: f64, tx0: f64, ty0: f64 },
    /// `anchor` is where the drag began (bp); `delta` is the signed distance
    /// dragged so far, accumulated step by step so crossing the origin works.
    Select { x0: f64, y0: f64, anchor: usize, last: usize, delta: i64 },
}

/// Base-pair position under a map point (map units, not screen pixels).
fn pos_at(mx: f64, my: f64, n: usize) -> usize {
    let a = ((my - CY).atan2(mx - CX) + PI / 2.0).rem_euclid(TAU);
    ((a / TAU * n as f64).round() as usize) % n
}

/// Region covered by a drag from `anchor` by `delta` bp (either direction).
fn drag_region(anchor: usize, delta: i64, n: usize) -> (usize, usize) {
    let n = n as i64;
    let (a, b) = if delta >= 0 { (anchor as i64, anchor as i64 + delta) } else { (anchor as i64 + delta, anchor as i64) };
    (a.rem_euclid(n) as usize, b.rem_euclid(n) as usize)
}

#[component]
pub fn PlasmidMap() -> Element {
    let ori = use_ori();
    let geo = use_memo(move || build_geometry(ori).map(Rc::new));

    let mut view = use_context_provider(|| View {
        k: Signal::new(1.0),
        tx: Signal::new(0.0),
        ty: Signal::new(0.0),
        panned: Signal::new(false),
        live: Signal::new(None),
    });
    // Screen rect of the SVG (for converting pointer px to map units).
    let mut rect = use_signal(|| (0.0f64, 0.0f64, 1.0f64));
    let mut svg_el = use_signal(|| None::<Rc<MountedData>>);
    let mut drag = use_signal(|| None::<Drag>);
    let mut hover_pos = use_signal(|| (0.0f64, 0.0f64));
    let mut ori_hover = ori.hover;

    // Reset the view whenever a different plasmid is loaded.
    let plasmid_key = geo.read().as_ref().map(|g| g.plasmid_key.clone());
    use_effect(use_reactive!(|plasmid_key| {
        let _ = plasmid_key;
        view.k.set(1.0);
        view.tx.set(0.0);
        view.ty.set(0.0);
    }));

    let refresh_rect = move || {
        spawn(async move {
            if let Some(el) = svg_el.peek().clone()
                && let Ok(r) = el.get_client_rect().await {
                    rect.set((r.origin.x, r.origin.y, r.size.width.max(1.0)));
                }
        });
    };

    // Screen (client px) -> SVG viewBox units.
    let to_view = move |cx: f64, cy: f64| {
        let (rx, ry, rw) = *rect.peek();
        let s = W / rw;
        ((cx - rx) * s, (cy - ry) * s)
    };
    // Screen -> map units (undoing the current zoom/pan).
    let to_map = move |cx: f64, cy: f64| {
        let (vx, vy) = to_view(cx, cy);
        let k = *view.k.peek();
        ((vx - *view.tx.peek()) / k, (vy - *view.ty.peek()) / k)
    };

    // Zoom by `factor` keeping the view point (mx, my) fixed.
    let mut zoom_at = move |mx: f64, my: f64, factor: f64| {
        let k = *view.k.peek();
        let k2 = (k * factor).clamp(MIN_ZOOM, MAX_ZOOM);
        let (tx, ty) = (*view.tx.peek(), *view.ty.peek());
        view.k.set(k2);
        view.tx.set(mx - (mx - tx) * k2 / k);
        view.ty.set(my - (my - ty) * k2 / k);
    };

    let mut finish_drag = move || {
        if let Some((start, end)) = *view.live.peek() {
            ori.select(Sel::Region { start, end, label: "Selection".into() });
        }
        view.live.set(None);
        drag.set(None);
        ori_hover.set(None);
    };

    let (k, tx, ty) = (*view.k.read(), *view.tx.read(), *view.ty.read());
    let frame_class = match *drag.read() {
        Some(Drag::Pan { .. }) => "map-frame panning",
        Some(Drag::Select { .. }) => "map-frame selecting",
        None => "map-frame",
    };
    let zoom_pct = (k * 100.0).round();
    let inv = 1.0 / k;

    rsx! {
        div {
            class: frame_class,
            onmousemove: move |e| {
                let c = e.client_coordinates();
                let (rx, ry, _) = *rect.peek();
                hover_pos.set((c.x - rx, c.y - ry));
            },
            svg {
                class: "map",
                view_box: "0 0 {W} {H}",
                onmounted: move |e| {
                    svg_el.set(Some(e.data()));
                    refresh_rect();
                },
                onmouseenter: move |_| refresh_rect(),
                onwheel: move |e| {
                    e.prevent_default();
                    let c = e.client_coordinates();
                    let (vx, vy) = to_view(c.x, c.y);
                    let dy = e.delta().strip_units().y;
                    zoom_at(vx, vy, (-dy * 0.0015).exp().clamp(0.5, 2.0));
                },
                onmousedown: move |e| {
                    let c = e.client_coordinates();
                    view.panned.set(false);
                    view.live.set(None);
                    // Press on the DNA ring => select; anywhere else => pan.
                    let (mx, my) = to_map(c.x, c.y);
                    let r = ((mx - CX).powi(2) + (my - CY).powi(2)).sqrt();
                    let on_ring = geo.peek().as_ref().is_some_and(|g| r >= g.inner - 6.0 && r <= g.outer + 6.0);
                    let n = ori.plasmid.peek().as_ref().map(|p| p.len()).unwrap_or(0);
                    if on_ring && n > 0 {
                        let anchor = pos_at(mx, my, n);
                        drag.set(Some(Drag::Select { x0: c.x, y0: c.y, anchor, last: anchor, delta: 0 }));
                    } else {
                        drag.set(Some(Drag::Pan { x0: c.x, y0: c.y, tx0: *view.tx.peek(), ty0: *view.ty.peek() }));
                    }
                },
                onmousemove: move |e| {
                    let c = e.client_coordinates();
                    let current = *drag.peek();
                    match current {
                        Some(Drag::Pan { x0, y0, tx0, ty0 }) => {
                            let s = W / rect.peek().2;
                            let (dx, dy) = ((c.x - x0) * s, (c.y - y0) * s);
                            if dx.abs() + dy.abs() > 4.0 {
                                view.panned.set(true);
                                ori_hover.set(None);
                            }
                            if *view.panned.peek() {
                                view.tx.set(tx0 + dx);
                                view.ty.set(ty0 + dy);
                            }
                        }
                        Some(Drag::Select { x0, y0, anchor, last, delta }) => {
                            let Some(p) = ori.plasmid.peek().clone() else { return };
                            let n = p.len();
                            let (mx, my) = to_map(c.x, c.y);
                            let cur = pos_at(mx, my, n);
                            // Shortest step from the last position, so crossing bp 1 is continuous.
                            let mut step = cur as i64 - last as i64;
                            let half = n as i64 / 2;
                            if step > half {
                                step -= n as i64;
                            } else if step < -half {
                                step += n as i64;
                            }
                            let mut delta = (delta + step).clamp(-(n as i64 - 1), n as i64 - 1);
                            // Linear molecules can't be selected through the ends.
                            if !p.circular {
                                delta = delta.clamp(-(anchor as i64), (n - anchor) as i64);
                            }
                            drag.set(Some(Drag::Select { x0, y0, anchor, last: cur, delta }));
                            if (c.x - x0).abs() + (c.y - y0).abs() > 4.0 && delta != 0 {
                                view.panned.set(true);
                                let (start, end) = drag_region(anchor, delta, n);
                                let end = if end == 0 && !p.circular { n } else { end };
                                view.live.set(Some((start, end)));
                                ori_hover.set(Some(Hover {
                                    key: String::new(),
                                    title: "Selecting".into(),
                                    detail: format!("{} · {} bp", fmt_range(start, end), delta.unsigned_abs()),
                                }));
                            }
                        }
                        None => {}
                    }
                },
                onmouseup: move |_| finish_drag(),
                onmouseleave: move |_| finish_drag(),
                ondoubleclick: move |e| {
                    let c = e.client_coordinates();
                    let (vx, vy) = to_view(c.x, c.y);
                    zoom_at(vx, vy, 2.0);
                },
                g {
                    class: "zoom-layer",
                    // --inv lets labels counter-scale to a constant on-screen size.
                    style: "transform: translate({tx}px, {ty}px) scale({k}); --inv: {inv}",
                    if let Some(g) = geo() {
                        MapLayer { key: "{g.plasmid_key}", geo }
                    }
                }
            }
            HighlightStyle {}
            Tooltip { pos: hover_pos }
            div { class: "zoom-controls",
                button {
                    title: "Zoom in",
                    onclick: move |_| zoom_at(CX * k + tx, CY * k + ty, 1.5),
                    "+"
                }
                button {
                    title: "Zoom out",
                    onclick: move |_| zoom_at(CX * k + tx, CY * k + ty, 1.0 / 1.5),
                    "−"
                }
                button {
                    title: "Reset view (or double-click to zoom in)",
                    class: if (k - 1.0).abs() < 1e-6 && tx == 0.0 && ty == 0.0 { "dim" } else { "" },
                    onclick: move |_| {
                        view.k.set(1.0);
                        view.tx.set(0.0);
                        view.ty.set(0.0);
                    },
                    "{zoom_pct}%"
                }
            }
            p { class: "map-hint muted",
                "Drag along the DNA to select · drag elsewhere to pan · scroll to zoom · double-click to zoom in"
            }
        }
    }
}

/// Position ruler. Gets finer as you zoom in; the only part redrawn on zoom.
#[component]
fn ZoomRuler(ruler_r: f64) -> Element {
    let ori = use_ori();
    let view = use_context::<View>();
    let k = *view.k.read();
    let Some(n) = ori.plasmid.peek().as_ref().map(|p| p.len()) else { return rsx! {} };
    let step = nice_step(((n as f64) / k.max(1.0)) as usize);
    let nf = n as f64;
    let ticks: Vec<(String, f64, f64, String)> = (0..n)
        .step_by(step)
        .map(|pos| {
            let a = ang(pos as f64, nf);
            let (tx, ty) = pt(a, ruler_r - 14.0);
            let tick = format!("M {} L {}", xy(a, ruler_r - 4.0), xy(a, ruler_r + 2.0));
            (tick, tx, ty, if pos == 0 { "1".into() } else { pos.to_string() })
        })
        .collect();
    let show_labels = ruler_r > 70.0;
    rsx! {
        circle { class: "ruler", cx: "{CX}", cy: "{CY}", r: "{ruler_r}" }
        for (tick , tx , ty , txt) in ticks {
            path { class: "ruler-tick", d: "{tick}" }
            if show_labels {
                text {
                    class: "ruler-label",
                    x: "{tx}",
                    y: "{ty}",
                    text_anchor: "middle",
                    dominant_baseline: "middle",
                    "{txt}"
                }
            }
        }
    }
}

/// The static drawing. Re-renders only when the geometry memo changes.
#[component]
fn MapLayer(geo: Memo<Option<Rc<Geometry>>>) -> Element {
    let ori = use_ori();
    let view = use_context::<View>();
    let Some(g) = geo() else { return rsx! {} };
    let mut hover = ori.hover;
    let click = move |s: Sel| {
        if !*view.panned.peek() {
            ori.select(s);
        }
    };

    rsx! {
        g { class: "map-layer",
            // Invisible band over the DNA ring: shows the I-beam cursor for drag-select.
            path {
                class: "select-ring",
                fill_rule: "evenodd",
                d: "M {CX - g.outer - 6.0} {CY} a {g.outer + 6.0} {g.outer + 6.0} 0 1 0 {2.0 * (g.outer + 6.0)} 0 a {g.outer + 6.0} {g.outer + 6.0} 0 1 0 {-2.0 * (g.outer + 6.0)} 0 Z M {CX - g.inner + 6.0} {CY} a {g.inner - 6.0} {g.inner - 6.0} 0 1 0 {2.0 * (g.inner - 6.0)} 0 a {g.inner - 6.0} {g.inner - 6.0} 0 1 0 {-2.0 * (g.inner - 6.0)} 0 Z",
            }
            SelectionWedge { inner: g.inner, outer: g.outer }
            circle { class: "backbone", cx: "{CX}", cy: "{CY}", r: "{R}" }
            circle { class: "backbone inner", cx: "{CX}", cy: "{CY}", r: "{R - 3.0}" }
            ZoomRuler { ruler_r: g.ruler_r }
            for t in g.ticks.iter().cloned() {
                path { class: "site-tick", d: "{t}" }
            }
            for (i , s) in g.shapes.iter().cloned().enumerate() {
                path {
                    class: "{s.class}",
                    style: "animation-delay: {(i as f64 * 12.0).min(400.0)}ms",
                    "data-key": "{s.key}",
                    d: "{s.d}",
                    fill: "{s.fill}",
                    onmouseenter: {
                        let t = s.tip.clone();
                        let key = s.key.clone();
                        move |_| hover.set(Some(Hover { key: key.clone(), ..t.clone() }))
                    },
                    onmouseleave: move |_| hover.set(None),
                    onclick: move |_| click(s.sel.clone()),
                }
            }
            for (i , l) in g.placed.iter().cloned().enumerate() {
                g {
                    class: "label-group",
                    style: "animation-delay: {150.0 + (i as f64 * 8.0).min(350.0)}ms",
                    polyline { class: "leader", "data-key": "{l.label.key}", points: "{l.leader}" }
                    text {
                        class: "{l.label.class}",
                        "data-key": "{l.label.key}",
                        x: "{l.x}",
                        y: "{l.y}",
                        text_anchor: if l.right { "start" } else { "end" },
                        dominant_baseline: "middle",
                        onmouseenter: {
                            let t = l.label.tip.clone();
                            let key = l.label.key.clone();
                            move |_| hover.set(Some(Hover { key: key.clone(), ..t.clone() }))
                        },
                        onmouseleave: move |_| hover.set(None),
                        onclick: move |_| click(l.label.sel.clone()),
                        "{l.label.text}"
                    }
                }
            }
            text { class: "center-name", x: "{CX}", y: "{CY - 8.0}", text_anchor: "middle", "{g.name}" }
            text { class: "center-len", x: "{CX}", y: "{CY + 14.0}", text_anchor: "middle", "{g.length}" }
            text { class: "center-topo", x: "{CX}", y: "{CY + 32.0}", text_anchor: "middle", "{g.topo}" }
        }
    }
}

/// Translucent wedge behind the selected region. Re-renders on selection only.
#[component]
fn SelectionWedge(inner: f64, outer: f64) -> Element {
    let ori = use_ori();
    let view = use_context::<View>();
    let live = *view.live.read();
    let sel = ori.selection.read().clone();
    let Some(p) = ori.plasmid.peek().clone() else { return rsx! {} };
    let range = match live {
        Some(r) => Some(r),
        None => sel.as_ref().and_then(|s| resolve(&p, s)).map(|r| (r.start, r.end)),
    };
    let Some((start, end)) = range else { return rsx! {} };
    let n = p.len() as f64;
    let sp = span(&p, start, end);
    let (lo, hi) = (inner - 4.0, outer + 4.0);
    let (a0, a1) = (ang(sp.0, n), ang(sp.1, n).max(ang(sp.0, n) + 0.004));
    let d = arc_shape(a0, a1, (lo + hi) / 2.0, hi - lo, Strand::None);
    rsx! {
        path { class: if live.is_some() { "wedge live" } else { "wedge" }, d: "{d}" }
    }
}

/// Highlights for the hovered and selected items, as CSS keyed on `data-key`.
/// Changing this re-styles map + lists without re-rendering either.
#[component]
fn HighlightStyle() -> Element {
    let ori = use_ori();
    let sel = ori.selection.read().as_ref().map(sel_key);
    let hov = ori.hover.read().as_ref().map(|h| h.key.clone());
    let mut css = String::new();
    if let Some(k) = sel {
        css += &format!(
            "path[data-key=\"{k}\"]{{stroke:var(--text);stroke-width:2.2}}\
             text[data-key=\"{k}\"]{{fill:var(--accent);font-weight:700}}\
             tr[data-key=\"{k}\"]{{background:var(--accent-soft)}}\
             .seq-bar[data-key=\"{k}\"]{{box-shadow:0 0 0 2px var(--text)}}\
             .aa[data-key=\"{k}\"]{{background:var(--accent-soft)}}"
        );
    }
    if let Some(k) = hov {
        css += &format!(
            "path[data-key=\"{k}\"]{{filter:brightness(1.25) drop-shadow(0 0 3px var(--glow))}}\
             text[data-key=\"{k}\"]{{fill:var(--accent)}}\
             polyline[data-key=\"{k}\"]{{stroke:var(--accent);opacity:1}}\
             tr[data-key=\"{k}\"]{{background:var(--surface-2)}}\
             .seq-bar[data-key=\"{k}\"]{{filter:brightness(1.2)}}"
        );
    }
    rsx! {
        style { "{css}" }
    }
}

/// Floating HTML tooltip that follows the pointer.
#[component]
fn Tooltip(pos: Signal<(f64, f64)>) -> Element {
    let ori = use_ori();
    let Some(h) = ori.hover.read().clone() else { return rsx! {} };
    let (x, y) = pos();
    rsx! {
        div { class: "tooltip", style: "transform: translate({x + 14.0}px, {y + 16.0}px)",
            strong { "{h.title}" }
            div { "{h.detail}" }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn label(i: usize) -> Label {
        Label {
            angle: ang((i % 7) as f64, 100.0),
            r_anchor: R,
            text: format!("l{i}"),
            class: "label",
            key: format!("f{i}"),
            sel: Sel::Feature(i),
            tip: Hover::default(),
        }
    }

    #[test]
    fn lanes_separate_overlaps_and_wraps() {
        let n = 100.0;
        // b overlaps a; c wraps the origin and overlaps a's start.
        let spans = [(0.0, 30.0), (20.0, 40.0), (90.0, 105.0), (50.0, 60.0)];
        let lanes = assign_lanes(&spans, n);
        assert_ne!(lanes[0], lanes[1]);
        assert_ne!(lanes[0], lanes[2]);
        assert_eq!(lanes[3], 0);
    }

    #[test]
    fn pointer_angle_to_position() {
        // Top of the circle is bp 0, then clockwise: right = n/4, bottom = n/2, left = 3n/4.
        assert_eq!(pos_at(CX, CY - 100.0, 1000), 0);
        assert_eq!(pos_at(CX + 100.0, CY, 1000), 250);
        assert_eq!(pos_at(CX, CY + 100.0, 1000), 500);
        assert_eq!(pos_at(CX - 100.0, CY, 1000), 750);
    }

    #[test]
    fn drag_regions_both_directions_and_through_origin() {
        assert_eq!(drag_region(100, 50, 1000), (100, 150));
        assert_eq!(drag_region(100, -50, 1000), (50, 100));
        // Clockwise through the origin: 980 -> 20.
        assert_eq!(drag_region(980, 40, 1000), (980, 20));
        // Counter-clockwise through the origin: 20 -> 980.
        assert_eq!(drag_region(20, -40, 1000), (980, 20));
    }

    #[test]
    fn labels_never_overlap() {
        let placed = layout_labels((0..60).map(label).collect(), 260.0);
        for side in [true, false] {
            let mut ys: Vec<f64> = placed.iter().filter(|p| p.right == side).map(|p| p.y).collect();
            ys.sort_by(f64::total_cmp);
            assert!(ys.windows(2).all(|w| w[1] - w[0] >= LABEL_GAP - 1e-9));
        }
    }
}
