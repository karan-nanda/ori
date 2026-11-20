//! Plasmid map rendered as SVG, as a circle or as a straight line.
//!
//! Both views share everything except the geometry: a [`Frame`] decides
//! whether a base position becomes an angle on a ring or an x on a line, and
//! the drag, zoom, highlight and tooltip code below is written once against
//! that. A linear molecule opens as a line and a circular one as a ring, and
//! the toggle in the corner overrides it either way.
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

use crate::{Hover, Ori, Sel, feature_color, file_stem, fmt_range, resolve, sel_key, use_ori, visible_features};

/// Filename for an exported map: the molecule's name plus how it's drawn, so
/// the ring and the line don't overwrite each other in a downloads folder.
fn export_stem(ori: &Ori) -> String {
    let name = ori.plasmid.peek().as_ref().map(|p| p.name.clone()).unwrap_or_else(|| "map".into());
    let shape = if *ori.linear_view.peek() { "line" } else { "map" };
    format!("{}_{shape}", file_stem(&name))
}

/// Save the map as a standalone SVG, or as a PNG at 2x.
///
/// On the web the script downloads the file itself. On the desktop there is
/// no download to make, so the script hands the finished bytes back and they
/// go through `Ori::offer` and its Save dialog like any other file.
///
/// The map on screen carries almost no paint of its own: the colours, widths
/// and type come from `main.css` classes, from custom properties (`--inv`),
/// and from the generated highlight rules. A copy of the markup is therefore
/// an unstyled mess, and the browser's own "save image" can't see it at all.
///
/// So every element's *computed* value for the properties SVG actually paints
/// with is written onto the copy, which is what makes the file stand on its
/// own in Inkscape, Illustrator or another browser. Two details that would
/// otherwise go quietly wrong:
///
/// - The copy is measured, not the original. Styles are read off a detached
///   copy that has been un-zoomed first — transform cleared and `--inv` set
///   back to 1 — so the values are simply what an unzoomed map has. Reading
///   the live element and multiplying the font sizes by the zoom factor looks
///   equivalent and isn't: `getComputedStyle` reports an inherited font size
///   on *every* element, paths included, and only the five label classes
///   counter-scale, so the correction lands on sizes that never moved. The
///   export is always the whole map rather than the current view.
/// - The map's background is a CSS `background`, which SVG doesn't paint, so
///   an exported file would be transparent and its dark ink would vanish on a
///   dark background. A rect of that same colour goes in behind everything.
///
/// `plain` drops everything that is *state* rather than the molecule: the
/// selection wedge, the Find marks, and the highlight emphasis. Those are
/// generated CSS on `data-key`, so stripping the keys before measuring is what
/// un-highlights them — after measuring (where the keys were being removed
/// anyway, to keep the file tidy) the emphasis is already baked in.
fn export_map(ori: Ori, png: bool, plain: bool, stem: &str) {
    let ev = document::eval(
        r#"
        const kind = await dioxus.recv();
        const stem = await dioxus.recv();
        const plain = await dioxus.recv();
        const keep = await dioxus.recv();
        const src = document.querySelector("svg.map");
        if (!src) { return { error: "no map on screen" }; }

        const vb = src.viewBox.baseVal;
        const w = vb.width || src.clientWidth;
        const h = vb.height || src.clientHeight;
        const bg = getComputedStyle(src).backgroundColor;

        // Measure a detached copy rather than the original, so that clearing
        // the zoom gives the styles an unzoomed map would really have. It has
        // to be in the document for the stylesheet to reach it, so it goes
        // off-screen and comes straight back out.
        const clone = src.cloneNode(true);
        const holder = document.createElement("div");
        holder.setAttribute("style", "position:fixed;left:-20000px;top:0;width:" + w + "px");
        holder.appendChild(clone);
        document.body.appendChild(holder);
        const layer = clone.querySelector(".zoom-layer");
        if (layer) {
            layer.style.transform = "none";
            layer.style.setProperty("--inv", "1");
        }
        // A copy entering the document *starts the entrance animation over*,
        // and `.map-layer`'s fade-in begins at opacity 0 — which is what gets
        // measured and inlined, giving a file that is correct in every respect
        // except that it is invisible. Stop animations and transitions on the
        // copy before measuring anything.
        for (const el of clone.querySelectorAll("*")) {
            el.style.animation = "none";
            el.style.transition = "none";
        }
        // A plain figure is the molecule without what happens to be selected
        // or searched for. The wedge and the Find marks are real elements, so
        // they go; the emphasis is CSS keyed on data-key, so the keys go too,
        // and it has to happen *before* the computed styles are read or the
        // highlight colours are what gets inlined.
        if (plain) {
            for (const el of clone.querySelectorAll(".wedge, .find-mark")) { el.remove(); }
            for (const el of clone.querySelectorAll("[data-key]")) { el.removeAttribute("data-key"); }
        }

        const PAINT = ["fill", "fill-opacity", "fill-rule", "stroke", "stroke-width",
            "stroke-opacity", "stroke-linecap", "stroke-linejoin", "stroke-dasharray",
            "opacity", "display", "visibility"];
        const TYPE = ["font-family", "font-size", "font-style", "font-weight",
            "letter-spacing", "text-anchor", "dominant-baseline", "paint-order"];
        const els = [...clone.querySelectorAll("*")];
        // Read everything first: writing as we go would have each element's
        // own inline style feeding into what the next one inherits.
        const flat = els.map(el => {
            const cs = getComputedStyle(el);
            const tag = el.tagName.toLowerCase();
            const props = tag === "text" || tag === "tspan" ? PAINT.concat(TYPE) : PAINT;
            let css = "";
            for (const prop of props) {
                const v = cs.getPropertyValue(prop);
                if (v) { css += prop + ":" + v + ";"; }
            }
            return css;
        });
        els.forEach((el, i) => {
            // Writing the whole attribute drops the zoom transform with it.
            el.setAttribute("style", flat[i]);
            el.removeAttribute("class");
            el.removeAttribute("data-key");
        });
        document.body.removeChild(holder);

        clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
        clone.setAttribute("width", w);
        clone.setAttribute("height", h);
        clone.removeAttribute("class");
        clone.removeAttribute("style");

        // A painted background, since CSS backgrounds don't travel.
        if (bg && bg !== "transparent" && !bg.startsWith("rgba(0, 0, 0, 0")) {
            const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
            rect.setAttribute("x", vb.x);
            rect.setAttribute("y", vb.y);
            rect.setAttribute("width", w);
            rect.setAttribute("height", h);
            rect.setAttribute("style", "fill:" + bg);
            clone.insertBefore(rect, clone.firstChild);
        }

        const text = new XMLSerializer().serializeToString(clone);
        // Download it here, or hand the bytes back for a Save dialog.
        const save = async (blob, ext) => {
            const name = stem + "." + ext;
            if (keep) {
                return { name, bytes: Array.from(new Uint8Array(await blob.arrayBuffer())) };
            }
            const url = URL.createObjectURL(blob);
            const a = Object.assign(document.createElement("a"), { href: url, download: name });
            document.body.appendChild(a); a.click(); a.remove();
            setTimeout(() => URL.revokeObjectURL(url), 1000);
            return { name };
        };

        if (kind !== "png") {
            return await save(new Blob([text], { type: "image/svg+xml;charset=utf-8" }), "svg");
        }

        // PNG: rasterise the standalone SVG. It references nothing external,
        // so the canvas stays untainted and can be read back.
        const scale = 2;
        const url = URL.createObjectURL(new Blob([text], { type: "image/svg+xml;charset=utf-8" }));
        const img = new Image();
        const done = new Promise((ok, fail) => { img.onload = ok; img.onerror = () => fail("rasterise failed"); });
        img.src = url;
        try { await done; } catch (e) { URL.revokeObjectURL(url); return { error: String(e) }; }
        const canvas = document.createElement("canvas");
        canvas.width = Math.round(w * scale);
        canvas.height = Math.round(h * scale);
        const ctx = canvas.getContext("2d");
        ctx.scale(scale, scale);
        ctx.drawImage(img, 0, 0, w, h);
        URL.revokeObjectURL(url);
        const blob = await new Promise(ok => canvas.toBlob(ok, "image/png"));
        if (!blob) { return { error: "canvas gave nothing" }; }
        return await save(blob, "png");
        "#,
    );
    let _ = ev.send(if png { "png" } else { "svg" }.to_string());
    let _ = ev.send(stem.to_string());
    let _ = ev.send(plain);
    let _ = ev.send(crate::save::KEEP_BYTES);

    /// What the script hands back: an error, or the file's name and — when
    /// asked to keep them — its bytes.
    #[derive(serde::Deserialize, Default)]
    struct Exported {
        #[serde(default)]
        error: Option<String>,
        #[serde(default)]
        name: Option<String>,
        #[serde(default)]
        bytes: Option<Vec<u8>>,
    }
    let mut ori = ori;
    spawn(async move {
        match ev.join::<Exported>().await {
            Ok(Exported { error: Some(e), .. }) => ori.error.set(Some(format!("Couldn't export the map ({e})."))),
            Ok(Exported { name: Some(name), bytes: Some(bytes), .. }) => {
                ori.offer(name, crate::save::Payload::Bytes(bytes), String::new(), |_| {})
            }
            // Downloaded by the script itself.
            Ok(_) => {}
            Err(e) => ori.error.set(Some(format!("Couldn't export the map ({e:?})."))),
        }
    });
}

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

// ---- The straight-line view ---------------------------------------------

const LX0: f64 = 70.0;
const LX1: f64 = 930.0;
const LY: f64 = 380.0;

/// How a base position is placed: around a ring, or along a line.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Frame {
    Circular,
    Linear,
}

fn x_of(pos: f64, n: f64) -> f64 {
    LX0 + (LX1 - LX0) * pos / n
}

/// Rectangle from `x0` to `x1` centred on `y`, with an arrow head on the
/// leading end for stranded features. The line counterpart of `arc_shape`.
fn bar_shape(x0: f64, x1: f64, y: f64, w: f64, strand: Strand) -> String {
    let (top, bot) = (y - w / 2.0, y + w / 2.0);
    let head = 7.0f64.min((x1 - x0) * 0.6).max(0.0);
    let (hf, hr) = (x1 - head, x0 + head);
    match strand {
        Strand::Forward => {
            format!("M {x0:.2} {top:.2} L {hf:.2} {top:.2} L {x1:.2} {y:.2} L {hf:.2} {bot:.2} L {x0:.2} {bot:.2} Z")
        }
        Strand::Reverse => {
            format!("M {x1:.2} {top:.2} L {hr:.2} {top:.2} L {x0:.2} {y:.2} L {hr:.2} {bot:.2} L {x1:.2} {bot:.2} Z")
        }
        Strand::None => format!("M {x0:.2} {top:.2} L {x1:.2} {top:.2} L {x1:.2} {bot:.2} L {x0:.2} {bot:.2} Z"),
    }
}

/// A region as spans in unwrapped bp. One span on a ring, where going past
/// the end simply comes round again; two on a line, because a circular
/// feature through bp 1 has to be drawn as a piece at each end.
fn pieces(p: &Plasmid, frame: Frame, start: usize, end: usize) -> Vec<(f64, f64)> {
    let n = p.len();
    let len = if start == end && p.circular { n } else { p.region_len(start, end) };
    if frame == Frame::Linear && start + len > n {
        vec![(start as f64, n as f64), (0.0, (start + len - n) as f64)]
    } else {
        vec![(start as f64, (start + len) as f64)]
    }
}

/// Only one piece of a split feature carries the arrow head: the one holding
/// the 3′ end. The rest are drawn blunt.
fn piece_strand(strand: Strand, i: usize, total: usize) -> Strand {
    match strand {
        _ if total == 1 => strand,
        Strand::Forward if i + 1 == total => Strand::Forward,
        Strand::Reverse if i == 0 => Strand::Reverse,
        _ => Strand::None,
    }
}

/// One feature bar or arc. `off` is the signed distance from the backbone:
/// outward on the ring, upward on the line.
fn shape(frame: Frame, sp: (f64, f64), n: f64, off: f64, w: f64, strand: Strand) -> String {
    match frame {
        Frame::Circular => arc_shape(ang(sp.0, n), ang(sp.1, n), R + off, w, strand),
        Frame::Linear => bar_shape(x_of(sp.0, n), x_of(sp.1, n), LY - off, w, strand),
    }
}

/// Where a label's leader starts, and the unit vector it leaves along.
fn anchor(frame: Frame, at: f64, n: f64, off: f64) -> (f64, f64, f64, f64) {
    match frame {
        Frame::Circular => {
            let a = ang(at, n);
            let (x, y) = pt(a, R + off);
            (x, y, a.cos(), a.sin())
        }
        Frame::Linear => (x_of(at, n), LY - off, 0.0, if off >= 0.0 { -1.0 } else { 1.0 }),
    }
}

/// Rough width of a label in map units, for packing them into rows.
fn text_w(s: &str) -> f64 {
    6.3 * s.chars().count() as f64 + 8.0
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
    /// Where the leader starts, on the edge of the shape.
    ax: f64,
    ay: f64,
    /// Unit vector the leader leaves along (radial, or straight up/down).
    dx: f64,
    dy: f64,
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
    anchor: &'static str,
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
            .filter(|l| (l.dx >= 0.0) == right)
            .take(max_per_side)
            .map(|l| (CY + r_label * l.dy, l.clone()))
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
            let (ex, ey) = (l.ax + 12.0 * l.dx, l.ay + 12.0 * l.dy);
            let lx = if right { x - 3.0 } else { x + 3.0 };
            let leader = format!("{:.1},{:.1} {ex:.1},{ey:.1} {lx:.1},{y:.1}", l.ax, l.ay);
            out.push(Placed { x, y, anchor: if right { "start" } else { "end" }, leader, label: l });
        }
    }
    out
}

/// Greedy row packing: the first row where this box touches nothing already
/// placed. Used to stack labels above and below the line.
fn pack_rows(boxes: &[(f64, f64)]) -> Vec<usize> {
    let mut rows: Vec<Vec<(f64, f64)>> = vec![];
    let mut out = vec![0; boxes.len()];
    for (i, b) in boxes.iter().enumerate() {
        let row = rows.iter().position(|r| r.iter().all(|o| b.1 <= o.0 || o.1 <= b.0)).unwrap_or_else(|| {
            rows.push(vec![]);
            rows.len() - 1
        });
        rows[row].push(*b);
        out[i] = row;
    }
    out
}

/// At most this many rows of labels on each side of the line. The canvas
/// grows to fit them, so the cap is only there to stop a heavily annotated
/// sequence from turning the map into a wall of text.
const MAX_LABEL_ROWS: usize = 10;

/// Labels for the line view: centred over what they point at, stacked into
/// rows away from the backbone. `top` and `bottom` are the edges of the
/// drawing, which the first row of labels clears.
fn layout_linear_labels(labels: Vec<Label>, top: f64, bottom: f64) -> Vec<Placed> {
    let mut out = vec![];
    for above in [true, false] {
        let edge = if above { top } else { bottom };
        // Labels arrive in priority order, so packing in that order keeps the
        // important ones closest to the backbone.
        let side: Vec<&Label> = labels.iter().filter(|l| (l.dy < 0.0) == above).collect();
        let boxes: Vec<(f64, f64)> = side
            .iter()
            .map(|l| {
                let w = text_w(&l.text);
                let x = l.ax.clamp(4.0 + w / 2.0, W - 4.0 - w / 2.0);
                (x - w / 2.0, x + w / 2.0)
            })
            .collect();
        for ((l, b), row) in side.iter().zip(&boxes).zip(pack_rows(&boxes)) {
            if row >= MAX_LABEL_ROWS {
                continue;
            }
            let x = (b.0 + b.1) / 2.0;
            let step = 14.0 + LABEL_GAP * row as f64;
            let y = if above { edge - step } else { edge + step };
            let (ex, ey) = (l.ax, l.ay + if above { -6.0 } else { 6.0 });
            let ly = if above { y + 5.0 } else { y - 5.0 };
            let leader = format!("{:.1},{:.1} {ex:.1},{ey:.1} {x:.1},{ly:.1}", l.ax, l.ay);
            out.push(Placed { x, y, anchor: "middle", leader, label: (*l).clone() });
        }
    }
    out
}

/// Everything drawn on the map except selection/hover state.
#[derive(PartialEq)]
struct Geometry {
    plasmid_key: String,
    frame: Frame,
    shapes: Vec<Shape>,
    ticks: Vec<String>,
    placed: Vec<Placed>,
    /// Radius of the ruler on the ring, or its y on the line.
    ruler: f64,
    /// Where the name, length and topology go: (x, y, text-anchor).
    name_pos: (f64, f64, &'static str),
    /// The SVG viewBox as (y origin, height). The ring always fills the
    /// square canvas; the line only takes the height its content needs, so
    /// the map doesn't sit in a tall empty box.
    vb: (f64, f64),
    /// The far edge of the forward side, and of the reverse side: the largest
    /// and smallest radius on the ring, the smallest and largest y on the line.
    fwd_edge: f64,
    rev_edge: f64,
    name: String,
    length: String,
    topo: &'static str,
}

impl Geometry {
    /// Is this point on the DNA (so a press there starts a selection)?
    /// Pan values that keep some of the molecule on screen, in the way the
    /// gesture calls for (see [`Keep`]).
    ///
    /// Zoom keeps the point under the pointer fixed, which is right until that
    /// point is the empty middle of a ring: scroll there and the DNA slides off
    /// every edge at once, leaving a blank card with the plasmid's name floating
    /// in it. The geometry was never wrong — there is simply nothing in the
    /// middle of a circle to magnify.
    ///
    /// So: if the visible box no longer touches the DNA, the view is moved the
    /// short way back onto it — to the nearest point of the ring, or of the
    /// line. Zooming into the hole therefore settles on the nearest piece of
    /// ring and magnifies that, and a pan can't throw the molecule away either.
    /// While any part of the DNA is still visible this does nothing at all,
    /// which includes the whole of the zoomed-out view.
    fn keep_dna_visible(&self, k: f64, tx: f64, ty: f64, keep: Keep) -> (f64, f64) {
        let (vb_y, vb_h) = self.vb;
        // The visible box in map units, and its centre.
        let (x0, x1) = (-tx / k, (W - tx) / k);
        let (y0, y1) = ((vb_y - ty) / k, (vb_y + vb_h - ty) / k);
        let (cx, cy) = ((x0 + x1) / 2.0, (y0 + y1) / 2.0);

        // How much of the molecule has to stay inside the box. The *same*
        // number decides whether the view is already fine and where a
        // correction puts it: a correction that went further in than the test
        // demands is undone by the next step of a drag and reapplied by the
        // one after, which is a view that shudders against its own edge
        // rather than resting on it.
        let room = (x1 - x0).min(y1 - y0) * 0.4;

        // Move the visible box by this much, in map units, or leave it be.
        let shift = match self.frame {
            Frame::Circular => {
                let (rin, rout) = (self.rev_edge, self.fwd_edge);
                // Never ask for more room than the band itself has, or the
                // demand can't be met and every frame is a correction.
                let need = 60.0_f64.min(room).min((rout - rin) / 2.0).max(0.0);
                // The box's nearest and farthest points from the ring's centre.
                let (px, py) = (CX.clamp(x0, x1), CY.clamp(y0, y1));
                let near = ((CX - px).powi(2) + (CY - py).powi(2)).sqrt();
                let far = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)]
                    .iter()
                    .map(|(x, y)| ((x - CX).powi(2) + (y - CY).powi(2)).sqrt())
                    .fold(0.0, f64::max);
                if near <= rout - need && far >= rin + need {
                    None // enough of the ring is in the box
                } else if keep == Keep::Onto {
                    // Land on the band, along the way we were already looking;
                    // dead centre has no direction, so take the top of the
                    // ring, where base 1 is.
                    let (ux, uy) = unit(cx - CX, cy - CY);
                    let r = (rin + rout) / 2.0;
                    Some((CX + ux * r - cx, CY + uy * r - cy))
                } else if near > rout - need {
                    // Pushed off the outside: back to where the test is happy.
                    let (ux, uy) = unit(CX - px, CY - py);
                    let d = near - (rout - need);
                    Some((ux * d, uy * d))
                } else {
                    // Inside the hole: out to where the test is happy.
                    let (ux, uy) = unit(cx - CX, cy - CY);
                    let d = (rin + need) - far;
                    Some((ux * d, uy * d))
                }
            }
            Frame::Linear => {
                let (top, bottom) = (self.fwd_edge, self.rev_edge);
                // Not `clamp`: the upper bound is computed and can come out
                // below zero on a collapsed layout, which `clamp` panics on.
                // The `max(0.0)` deliberately wins last.
                #[allow(clippy::manual_clamp)]
                let need_x = 60.0_f64.min((x1 - x0) * 0.4).min((LX1 - LX0) / 2.0).max(0.0);
                #[allow(clippy::manual_clamp)]
                let need_y = 60.0_f64.min((y1 - y0) * 0.4).min((bottom - top).max(1.0) / 2.0).max(0.0);
                let over_x = x1.min(LX1) - x0.max(LX0);
                let over_y = y1.min(bottom) - y0.max(top);
                if over_x >= need_x && over_y >= need_y {
                    None
                } else if keep == Keep::Onto {
                    Some((cx.clamp(LX0, LX1) - cx, cy.clamp(top, bottom) - cy))
                } else {
                    let vx = if over_x >= need_x {
                        0.0
                    } else if cx < LX0 {
                        (LX0 + need_x) - x1
                    } else {
                        (LX1 - need_x) - x0
                    };
                    let vy = if over_y >= need_y {
                        0.0
                    } else if cy < top {
                        (top + need_y) - y1
                    } else {
                        (bottom - need_y) - y0
                    };
                    Some((vx, vy))
                }
            }
        };

        match shift {
            None => (tx, ty),
            // Moving the box right by `vx` means panning the drawing left.
            Some((vx, vy)) => (tx - vx * k, ty - vy * k),
        }
    }

    fn on_dna(&self, mx: f64, my: f64) -> bool {
        match self.frame {
            Frame::Circular => {
                let r = ((mx - CX).powi(2) + (my - CY).powi(2)).sqrt();
                r >= self.rev_edge - 6.0 && r <= self.fwd_edge + 6.0
            }
            Frame::Linear => {
                (self.fwd_edge - 6.0..=self.rev_edge + 6.0).contains(&my)
                    && (LX0 - 6.0..=LX1 + 6.0).contains(&mx)
            }
        }
    }
}

/// Which way [`Geometry::keep_dna_visible`] should put the molecule back.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Keep {
    /// Stop at the edge: the smallest move that keeps DNA in view, so a drag
    /// runs into a wall rather than being teleported somewhere else.
    Edge,
    /// Land on the molecule: put the view on the nearest piece of it. What
    /// zooming wants, since the alternative is magnifying empty space.
    Onto,
}

/// A unit vector, or straight up when there is no direction to speak of.
fn unit(dx: f64, dy: f64) -> (f64, f64) {
    let len = (dx * dx + dy * dy).sqrt();
    if len < 1e-6 { (0.0, -1.0) } else { (dx / len, dy / len) }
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
    let frame = if *ori.linear_view.read() { Frame::Linear } else { Frame::Circular };
    let sites = ori.sites.read().clone();
    let orfs = ori.orfs.read().clone();
    let hits = ori.primer_hits.read().clone();

    // `off` is the signed distance from the backbone, so the same numbers
    // describe both views: + is outward on the ring and upward on the line.
    let mut shapes = vec![];
    let mut labels = vec![];
    let mut fwd_off = 8.0f64;
    let mut rev_off = 8.0f64;
    let mut add = |sp: &[(f64, f64)], off: f64, w: f64, strand: Strand, fill, class, sel: &Sel, t: &Hover| {
        for (i, s) in sp.iter().enumerate() {
            shapes.push(Shape {
                d: shape(frame, *s, n, off, w, piece_strand(strand, i, sp.len())),
                fill,
                class,
                key: sel_key(sel),
                sel: sel.clone(),
                tip: t.clone(),
            });
        }
    };

    // Features in lanes: forward on the outside / above, others inside / below.
    let vis = visible_features(&p, *ori.show_small.read());
    let (fwd, rev): (Vec<usize>, Vec<usize>) = vis.into_iter().partition(|&i| p.features[i].strand == Strand::Forward);
    for (group, dir) in [(&fwd, 1.0), (&rev, -1.0)] {
        // Lane packing still runs on the unwrapped spans, so a feature through
        // the origin keeps its own lane even when it's drawn as two pieces.
        let spans: Vec<_> = group
            .iter()
            .map(|&i| {
                let f = &p.features[i];
                let len = if f.start == f.end && p.circular { p.len() } else { p.region_len(f.start, f.end) };
                (f.start as f64, (f.start + len) as f64)
            })
            .collect();
        let lanes = assign_lanes(&spans, n);
        for ((&i, _), lane) in group.iter().zip(&spans).zip(lanes) {
            let f = &p.features[i];
            let off = dir * (14.0 + LANE * lane as f64);
            if dir > 0.0 {
                fwd_off = fwd_off.max(off + THICK / 2.0);
            } else {
                rev_off = rev_off.max(-off + THICK / 2.0);
            }
            let sel = Sel::Feature(i);
            let t = tip(f.label.clone(), &p, f.start, f.end, &format!("{} · ", f.kind));
            let parts = pieces(&p, frame, f.start, f.end);
            add(&parts, off, THICK, f.strand, feature_color(&f.kind), "feature", &sel, &t);
            // The label points at the middle of the longest piece.
            let big = parts.iter().copied().max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0))).unwrap_or((0.0, 0.0));
            let (ax, ay, dx, dy) = anchor(frame, (big.0 + big.1) / 2.0, n, if dir > 0.0 { off + THICK / 2.0 } else { off - THICK / 2.0 });
            labels.push(Label { ax, ay, dx, dy, text: f.label.clone(), class: "label feature-label", key: sel_key(&sel), sel, tip: t });
        }
    }

    // ORFs on thin lanes past the reverse features.
    if *ori.show_orfs.read() {
        let spans: Vec<_> = orfs.iter().map(|o| (o.start as f64, (o.start + p.region_len(o.start, o.end)) as f64)).collect();
        let lanes = assign_lanes(&spans, n);
        let base = rev_off + 8.0;
        for (o, lane) in orfs.iter().zip(lanes) {
            let off = -(base + 9.0 * lane as f64);
            rev_off = rev_off.max(-off + 4.0);
            let sel = Sel::Orf(*o);
            let t = tip(format!("ORF · {} aa", o.aa_len), &p, o.start, o.end, "");
            add(&pieces(&p, frame, o.start, o.end), off, 6.0, o.strand, "#8b8fb0", "orf", &sel, &t);
        }
    }

    // Primer binding sites: past everything on the forward side.
    let primer_off = fwd_off + 10.0;
    if !hits.is_empty() {
        fwd_off = primer_off + 5.0;
    }
    for h in hits.iter() {
        let label = format!("primer hit ({} mismatches)", h.mismatches);
        let sel = Sel::Region { start: h.start, end: h.end, label: label.clone() };
        let t = tip(label, &p, h.start, h.end, "");
        let fill = if h.mismatches == 0 { "#6f5b45" } else { "#a89275" };
        add(&pieces(&p, frame, h.start, h.end), primer_off, 8.0, h.strand, fill, "primer", &sel, &t);
    }

    // Restriction sites, labelled after features (lower priority).
    let max_cuts = ori.enzyme_filter.read().max_cuts();
    let mut ticks = vec![];
    for (e, cuts) in sites.iter().filter(|(_, c)| !c.is_empty() && c.len() <= max_cuts) {
        for c in cuts {
            let at = c.cut as f64;
            ticks.push(match frame {
                Frame::Circular => format!("M {} L {}", xy(ang(at, n), R - 5.0), xy(ang(at, n), R + 5.0)),
                Frame::Linear => format!("M {:.2} {:.2} L {:.2} {:.2}", x_of(at, n), LY - 5.0, x_of(at, n), LY + 5.0),
            });
            let sel = Sel::Site { enzyme: e.name, site_start: c.site_start };
            let (ax, ay, dx, dy) = anchor(frame, at, n, 5.0);
            labels.push(Label {
                ax,
                ay,
                dx,
                dy,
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

    // Middle of the ring, or above the labels on the line.
    let mut name_pos = (CX, CY, "middle");
    let (fwd_edge, rev_edge, ruler, placed, vb) = match frame {
        Frame::Circular => {
            let (outer, inner) = (R + fwd_off, R - rev_off);
            (outer, inner, inner - 10.0, layout_labels(labels, outer + 42.0), (0.0, H))
        }
        Frame::Linear => {
            let (top, bottom) = (LY - fwd_off, LY + rev_off);
            // Labels stack straight off the features, and the ruler goes
            // under the lot, so no leader line has to cross it.
            let placed = layout_linear_labels(labels, top, bottom);
            let ruler = placed.iter().map(|p| p.y).fold(bottom, f64::max) + 22.0;
            // Fit the canvas to what's actually drawn: the name block sits
            // just above the topmost label rather than at a fixed height,
            // so there's no empty band when a sequence has few labels.
            let lo = placed.iter().map(|p| p.y - 12.0).fold(top, f64::min);
            // Enough room under the ruler's numbers for the hint line.
            let hi = ruler + 36.0;
            name_pos = (LX0, lo - 50.0, "start");
            (top, bottom, ruler, placed, (lo - 86.0, hi - lo + 96.0))
        }
    };

    Some(Geometry {
        plasmid_key: format!("{}-{}", ori.doc.peek(), if frame == Frame::Linear { "lin" } else { "circ" }),
        frame,
        shapes,
        ticks,
        placed,
        ruler,
        vb,
        name_pos,
        fwd_edge,
        rev_edge,
        name: p.name.clone(),
        length: format!("{} bp", p.len()),
        topo: match (p.circular, frame) {
            (true, Frame::Linear) => "circular · unrolled",
            (true, _) => "circular",
            (false, _) => "linear",
        },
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
    /// `x0`/`y0` are the *previous* pointer position, not the drag's origin,
    /// and the pan moves by each step's delta from there. Measuring from the
    /// origin instead looks identical until the view is held at an edge: the
    /// overshoot keeps accumulating, and dragging back does nothing until all
    /// of it has been retraced, which is the rubber band people feel.
    Pan { x0: f64, y0: f64, moved: f64 },
    /// `anchor` is where the drag began (bp); `delta` is the signed distance
    /// dragged so far, accumulated step by step so crossing the origin works.
    Select { x0: f64, y0: f64, anchor: usize, last: usize, delta: i64 },
}

/// Base-pair position under a map point (map units, not screen pixels).
fn pos_at(frame: Frame, mx: f64, my: f64, n: usize) -> usize {
    match frame {
        Frame::Circular => {
            let a = ((my - CY).atan2(mx - CX) + PI / 2.0).rem_euclid(TAU);
            ((a / TAU * n as f64).round() as usize) % n
        }
        Frame::Linear => {
            let t = ((mx - LX0) / (LX1 - LX0) * n as f64).round();
            t.clamp(0.0, (n - 1) as f64) as usize
        }
    }
}

/// Region covered by a drag from `anchor` by `delta` bp (either direction).
fn drag_region(anchor: usize, delta: i64, n: usize) -> (usize, usize) {
    let n = n as i64;
    let (a, b) = if delta >= 0 { (anchor as i64, anchor as i64 + delta) } else { (anchor as i64 + delta, anchor as i64) };
    (a.rem_euclid(n) as usize, b.rem_euclid(n) as usize)
}

#[component]
pub fn PlasmidMap() -> Element {
    let mut ori = use_ori();
    let geo = use_memo(move || build_geometry(ori).map(Rc::new));

    let mut view = use_context_provider(|| View {
        k: Signal::new(1.0),
        tx: Signal::new(0.0),
        ty: Signal::new(0.0),
        panned: Signal::new(false),
        live: Signal::new(None),
    });
    // Leave the selection and Find marks out of an exported image.
    let mut plain = use_signal(|| false);
    // Screen rect of the SVG (for converting pointer px to map units).
    let mut rect = use_signal(|| (0.0f64, 0.0f64, 1.0f64, 1.0f64));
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

    // Measure the map on screen. This asks the page, rather than the mounted
    // element's own `get_client_rect`: that call never answers in the desktop
    // build, so the cached rect stayed at its 1x1 starting value and every
    // pixel of a drag was read as a thousand map units — the map slammed into
    // its edge the instant you touched it. Nothing said so; it simply never
    // resolved.
    let refresh_rect = move || {
        spawn(async move {
            let got = document::eval(
                r#"
                const el = document.querySelector("svg.map");
                if (!el) { return null; }
                const r = el.getBoundingClientRect();
                return [r.left, r.top, r.width, r.height];
                "#,
            )
            .join::<Option<[f64; 4]>>()
            .await;
            if let Ok(Some([x, y, w, h])) = got
                && w > 1.0
                && h > 1.0
            {
                rect.set((x, y, w, h));
            }
        });
    };

    // Where the viewBox actually lands on screen: (left, top, px per unit,
    // y origin). The map is capped in height, so the element is often a
    // different shape from the viewBox, and the default preserveAspectRatio
    // then scales the drawing to fit and centres it. Assuming it fills the
    // element would put every click in the wrong place.
    let fit = move || {
        let (rx, ry, rw, rh) = *rect.peek();
        let (vb_y, vb_h) = geo.peek().as_ref().map(|g| g.vb).unwrap_or((0.0, H));
        let k = (rw / W).min(rh / vb_h);
        (rx + (rw - W * k) / 2.0, ry + (rh - vb_h * k) / 2.0, k, vb_y)
    };
    // Screen (client px) -> SVG viewBox units.
    let to_view = move |cx: f64, cy: f64| {
        let (ox, oy, k, vb_y) = fit();
        ((cx - ox) / k, (cy - oy) / k + vb_y)
    };
    // Screen -> map units (undoing the current zoom/pan).
    let to_map = move |cx: f64, cy: f64| {
        let (vx, vy) = to_view(cx, cy);
        let k = *view.k.peek();
        ((vx - *view.tx.peek()) / k, (vy - *view.ty.peek()) / k)
    };

    // Zoom by `factor` keeping the view point (mx, my) fixed — unless that
    // would leave the molecule off screen (`keep_dna_visible`).
    let mut zoom_at = move |mx: f64, my: f64, factor: f64| {
        let k = *view.k.peek();
        let k2 = (k * factor).clamp(MIN_ZOOM, MAX_ZOOM);
        let (tx, ty) = (*view.tx.peek(), *view.ty.peek());
        let (tx2, ty2) = (mx - (mx - tx) * k2 / k, my - (my - ty) * k2 / k);
        let (tx2, ty2) = match geo.peek().as_ref() {
            Some(g) => g.keep_dna_visible(k2, tx2, ty2, Keep::Onto),
            None => (tx2, ty2),
        };
        view.k.set(k2);
        view.tx.set(tx2);
        view.ty.set(ty2);
    };

    // `released` is true on mouse-up and false when the pointer just leaves
    // the map, which must not count as a click.
    let mut finish_drag = move |released: bool| {
        if let Some((start, end)) = *view.live.peek() {
            ori.select(Sel::Region { start, end, label: "Selection".into() });
        } else if released && !*view.panned.peek() {
            // A plain click that didn't drag anything: drop the highlight.
            // Anything clickable re-selects itself in its own `onclick`,
            // which the browser fires after this.
            ori.clear_selection();
        }
        view.live.set(None);
        drag.set(None);
        ori_hover.set(None);
    };

    let (k, tx, ty) = (*view.k.read(), *view.tx.read(), *view.ty.read());
    // The two views are sized differently, so the CSS needs to tell them apart.
    let shape_class = if *ori.linear_view.read() { "line" } else { "ring" };
    let frame_class = match *drag.read() {
        Some(Drag::Pan { .. }) => format!("map-frame {shape_class} panning"),
        Some(Drag::Select { .. }) => format!("map-frame {shape_class} selecting"),
        None => format!("map-frame {shape_class}"),
    };
    let zoom_pct = (k * 100.0).round();
    let inv = 1.0 / k;
    let linear = *ori.linear_view.read();
    // Someone asked for the whole molecule back (the View menu, the button in
    // the corner): the map owns the zoom and pan, so it answers that here.
    use_effect(move || {
        let _ = ori.reset_view.read();
        view.k.clone().set(1.0);
        view.tx.clone().set(0.0);
        view.ty.clone().set(0.0);
    });

    // Clicking a gene while zoomed in used to highlight it somewhere off the
    // edge of the card: the wedge was drawn, correctly, where nobody could see
    // it. If what has just been selected is not on screen, bring it there.
    // Only when it isn't: a selection made by dragging on the map is already
    // under the pointer, and the view must not jump out from under it.
    use_effect(move || {
        let sel = ori.selection.read().clone();
        let Some(sel) = sel else { return };
        let Some(p) = ori.plasmid.peek().clone() else { return };
        let Some(g) = geo.peek().clone() else { return };
        let Some(r) = resolve(&p, &sel) else { return };
        let n = p.len();
        if n == 0 {
            return;
        }
        // The middle of what was selected, in map units.
        let mid_bp = (r.start + p.region_len(r.start, r.end).max(1) / 2) % n;
        let (mx, my) = match g.frame {
            Frame::Circular => {
                let a = ang(mid_bp as f64, n as f64);
                let rad = (g.rev_edge + g.fwd_edge) / 2.0;
                (CX + rad * a.cos(), CY + rad * a.sin())
            }
            Frame::Linear => (x_of(mid_bp as f64, n as f64), (g.fwd_edge + g.rev_edge) / 2.0),
        };
        let (k, tx, ty) = (*view.k.peek(), *view.tx.peek(), *view.ty.peek());
        let (vb_y, vb_h) = g.vb;
        let (x0, x1) = (-tx / k, (W - tx) / k);
        let (y0, y1) = ((vb_y - ty) / k, (vb_y + vb_h - ty) / k);
        // A tenth of the view in from each edge, so something selected right
        // at the rim is still brought properly into sight.
        let (ix, iy) = ((x1 - x0) * 0.1, (y1 - y0) * 0.1);
        if mx >= x0 + ix && mx <= x1 - ix && my >= y0 + iy && my <= y1 - iy {
            return;
        }
        let (tx, ty) = (W / 2.0 - mx * k, vb_y + vb_h / 2.0 - my * k);
        let (tx, ty) = g.keep_dna_visible(k, tx, ty, Keep::Edge);
        view.tx.clone().set(tx);
        view.ty.clone().set(ty);
    });

    // The hint under the map is for the first few seconds of a molecule's
    // life. It goes after five of them, or the moment the pointer moves over
    // the map — by then it is being read by nobody and is only in the way.
    let mut hint = use_signal(|| true);
    use_effect(move || {
        let _ = ori.doc.read(); // a newly opened molecule gets it again
        hint.set(true);
        spawn(async move {
            let _ = document::eval("await new Promise(r => setTimeout(r, 5000)); return 1;")
                .join::<i32>()
                .await;
            hint.set(false);
        });
    });
    // A circular molecule's normal look is the ring, a linear one's is the
    // line. The toggle is an override on top of that, so a reset has to undo
    // it as well as the zoom — otherwise "back to normal" leaves the plasmid
    // cut open on screen.
    let circular = ori.plasmid.read().as_ref().is_some_and(|p| p.circular);
    let shape_overridden = linear == circular;
    let untouched = (k - 1.0).abs() < 1e-6 && tx == 0.0 && ty == 0.0 && !shape_overridden;
    let (vb_y, vb_h) = geo.read().as_ref().map(|g| g.vb).unwrap_or((0.0, H));
    // Centre of the visible box, for the zoom buttons.
    let mid_y = vb_y + vb_h / 2.0;

    // What a press on the map does. It lives here, rather than only on the
    // `<svg>`, because a press that lands on a shape never reaches the svg in
    // the desktop build: there, an event stops at the nearest element that has
    // any listener of its own, and every arc and label has one for its tooltip.
    // In a browser it bubbles and the svg alone would do — which is exactly why
    // this looked fine in every browser check while the desktop app could not
    // be dragged by the molecule at all.
    let press = move |e: Event<MouseData>| {
        let (mut view, mut drag) = (view, drag);
        refresh_rect();
        let c = e.client_coordinates();
        view.panned.set(false);
        view.live.set(None);
        // Press on the DNA => select; anywhere else => pan. Holding
        // Alt, or using the middle button, pans wherever you grab:
        // zoomed in, the molecule fills the card and there is no
        // empty space left to take hold of.
        let force_pan = e.modifiers().alt()
            || e.trigger_button() == Some(dioxus::html::input_data::MouseButton::Auxiliary);
        if force_pan {
            e.prevent_default(); // the middle button's autoscroll
        }
        let (mx, my) = to_map(c.x, c.y);
        let on_dna = !force_pan && geo.peek().as_ref().is_some_and(|g| g.on_dna(mx, my));
        let frame = geo.peek().as_ref().map(|g| g.frame).unwrap_or(Frame::Circular);
        let n = ori.plasmid.peek().as_ref().map(|p| p.len()).unwrap_or(0);
        if on_dna && n > 0 {
            let anchor = pos_at(frame, mx, my, n);
            drag.set(Some(Drag::Select { x0: c.x, y0: c.y, anchor, last: anchor, delta: 0 }));
        } else {
            drag.set(Some(Drag::Pan { x0: c.x, y0: c.y, moved: 0.0 }));
        }
    };

    rsx! {
        div {
            class: "{frame_class}",
            // Lets the CSS size the card from the drawing's own proportions.
            style: "--vbh: {vb_h}",
            onmousemove: move |e| {
                let c = e.client_coordinates();
                let (rx, ry, _, _) = *rect.peek();
                hover_pos.set((c.x - rx, c.y - ry));
            },
            svg {
                class: "map {shape_class}",
                view_box: "0 {vb_y} {W} {vb_h}",
                onmounted: move |e| {
                    svg_el.set(Some(e.data()));
                    refresh_rect();
                },
                onmouseenter: move |_| refresh_rect(),
                onwheel: move |e| {
                    refresh_rect();
                    e.prevent_default();
                    let c = e.client_coordinates();
                    let (vx, vy) = to_view(c.x, c.y);
                    let dy = e.delta().strip_units().y;
                    zoom_at(vx, vy, (-dy * 0.0015).exp().clamp(0.5, 2.0));
                },
                onmousedown: press,
                onmousemove: move |e| {
                    if *hint.peek() {
                        hint.set(false);
                    }
                    let c = e.client_coordinates();
                    let current = *drag.peek();
                    match current {
                        Some(Drag::Pan { x0, y0, moved }) => {
                            let s = 1.0 / fit().2;
                            let (dx, dy) = ((c.x - x0) * s, (c.y - y0) * s);
                            let moved = moved + dx.abs() + dy.abs();
                            // Barely any travel before this counts as a pan —
                            // about a pixel and a half on screen. Enough that a
                            // click with a shaky hand is still a click, little
                            // enough that the map starts moving when the hand
                            // does. None of it is lost either way.
                            if moved > 2.0 {
                                view.panned.set(true);
                                ori_hover.set(None);
                            }
                            if *view.panned.peek() {
                                let k = *view.k.peek();
                                let (tx, ty) = (*view.tx.peek() + dx, *view.ty.peek() + dy);
                                let (tx, ty) = match geo.peek().as_ref() {
                                    Some(g) => g.keep_dna_visible(k, tx, ty, Keep::Edge),
                                    None => (tx, ty),
                                };
                                view.tx.set(tx);
                                view.ty.set(ty);
                            }
                            drag.set(Some(Drag::Pan { x0: c.x, y0: c.y, moved }));
                        }
                        Some(Drag::Select { x0, y0, anchor, last, delta }) => {
                            let Some(p) = ori.plasmid.peek().clone() else { return };
                            let n = p.len();
                            let (mx, my) = to_map(c.x, c.y);
                            let frame = geo.peek().as_ref().map(|g| g.frame).unwrap_or(Frame::Circular);
                            let cur = pos_at(frame, mx, my, n);
                            let mut step = cur as i64 - last as i64;
                            // On the ring, take the shortest way round, so
                            // crossing bp 1 is continuous. On the line there's
                            // no way round, so the step is just the difference.
                            let half = n as i64 / 2;
                            if frame == Frame::Circular {
                                if step > half {
                                    step -= n as i64;
                                } else if step < -half {
                                    step += n as i64;
                                }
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
                onmouseup: move |_| finish_drag(true),
                onmouseleave: move |e: Event<MouseData>| {
                    // The desktop build reports a leave the moment the pointer
                    // is over one of the map's own children — an arc, a label —
                    // so a drag that crossed the molecule was abandoned where it
                    // started. A browser never does this, which is why every
                    // browser check passed while the desktop app could not be
                    // dragged by the plasmid at all. A leave whose position is
                    // still inside the map's box is that, and not an exit.
                    let c = e.client_coordinates();
                    let (rx, ry, rw, rh) = *rect.peek();
                    let inside = c.x >= rx && c.x <= rx + rw && c.y >= ry && c.y <= ry + rh;
                    if !inside {
                        finish_drag(false);
                    }
                },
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
            // The hint and the export controls share the bottom edge in one row,
            // so a narrow map wraps the hint instead of running it under the
            // buttons (each used to be pinned to the corner on its own).
            div { class: "map-foot",
                p {
                    class: if hint() { "map-hint muted" } else { "map-hint muted gone" },
                    "Drag the DNA to select, click to clear · drag elsewhere, Alt-drag or middle-drag to pan · scroll to zoom"
                }
                div { class: "map-export",
                    span { class: "export-label", "Image" }
                    button {
                        class: if plain() { "plain-toggle on" } else { "plain-toggle" },
                        title: if plain() {
                            "Plain: the export leaves out the selection and any Find marks. Click to include them again."
                        } else {
                            "The export shows what you see, selection and Find marks included. Click for a plain figure."
                        },
                        onclick: move |_| {
                            let v = plain();
                            plain.set(!v);
                        },
                        "Plain"
                    }
                    button {
                        title: "{crate::save::VERB} the whole map as an SVG — vector, for a figure",
                        onclick: move |_| export_map(ori, false, plain(), &export_stem(&ori)),
                        "SVG"
                    }
                    button {
                        title: "{crate::save::VERB} the whole map as a PNG at 2× — for a slide",
                        onclick: move |_| export_map(ori, true, plain(), &export_stem(&ori)),
                        "PNG"
                    }
                }
            }
            div { class: "zoom-controls",
                button {
                    class: "view-toggle",
                    title: if linear { "Show as a circle" } else { "Show as a straight line" },
                    onclick: move |_| {
                        let v = *ori.linear_view.peek();
                        ori.linear_view.set(!v);
                    },
                    // Drawn, not typed: the em dash this used to use reads as
                    // a window's minimise button sitting in the corner of a card.
                    if linear {
                        // Back to a ring.
                        svg { class: "shape-icon", view_box: "0 0 16 16", "aria-hidden": "true",
                            circle { cx: "8", cy: "8", r: "5.4", fill: "none", stroke: "currentColor", stroke_width: "1.6" }
                        }
                    } else {
                        // Cut it open into a line: a strand with two blunt ends.
                        svg { class: "shape-icon", view_box: "0 0 16 16", "aria-hidden": "true",
                            path {
                                // End caps kept short: taller ones read as a
                                // capital H rather than a strand with two ends.
                                d: "M2.4 5.6v4.8M13.6 5.6v4.8M2.4 8h11.2",
                                fill: "none",
                                stroke: "currentColor",
                                stroke_width: "1.6",
                                stroke_linecap: "round",
                            }
                        }
                    }
                }
                button {
                    class: if untouched { "reset-view dim" } else { "reset-view" },
                    title: if shape_overridden {
                        "Back to the whole plasmid, drawn as it really is"
                    } else {
                        "Back to the whole plasmid"
                    },
                    "aria-label": "Reset the view",
                    onclick: move |_| {
                        view.k.set(1.0);
                        view.tx.set(0.0);
                        view.ty.set(0.0);
                        ori.linear_view.set(!circular);
                    },
                    // Corner brackets: the whole thing, back inside the frame.
                    svg { class: "shape-icon", view_box: "0 0 16 16", "aria-hidden": "true",
                        path {
                            d: "M2.6 6V2.6H6M10 2.6h3.4V6M13.4 10v3.4H10M6 13.4H2.6V10",
                            fill: "none",
                            stroke: "currentColor",
                            stroke_width: "1.6",
                            stroke_linecap: "round",
                            stroke_linejoin: "round",
                        }
                    }
                }
                button {
                    title: "Zoom in",
                    onclick: move |_| zoom_at(CX * k + tx, mid_y * k + ty, 1.5),
                    "+"
                }
                button {
                    title: "Zoom out",
                    onclick: move |_| zoom_at(CX * k + tx, mid_y * k + ty, 1.0 / 1.5),
                    "−"
                }
                button {
                    title: if shape_overridden {
                        "Back to the whole plasmid, drawn as it really is (or double-click to zoom in)"
                    } else {
                        "Back to the whole plasmid (or double-click to zoom in)"
                    },
                    class: if untouched { "dim" } else { "" },
                    onclick: move |_| {
                        view.k.set(1.0);
                        view.tx.set(0.0);
                        view.ty.set(0.0);
                        // The shape goes back to the molecule's own, so one
                        // button undoes everything done to the view.
                        ori.linear_view.set(!circular);
                    },
                    "{zoom_pct}%"
                }
            }
        }
    }
}

/// Position ruler. Gets finer as you zoom in; the only part redrawn on zoom.
#[component]
fn ZoomRuler(frame: Frame, ruler: f64) -> Element {
    let ori = use_ori();
    let view = use_context::<View>();
    let k = *view.k.read();
    let Some(n) = ori.plasmid.peek().as_ref().map(|p| p.len()) else { return rsx! {} };
    let step = nice_step(((n as f64) / k.max(1.0)) as usize);
    let nf = n as f64;
    // On the line the far end is a real edge, so it gets its own tick unless
    // the last stepped one is already close enough to crowd it.
    let last = (n - 1) / step * step;
    let end = (frame == Frame::Linear && n - last > step / 2).then_some(n);
    let ticks: Vec<(String, f64, f64, String)> = (0..n)
        .step_by(step)
        .chain(end)
        .map(|pos| {
            let txt = if pos == 0 { "1".into() } else { pos.to_string() };
            match frame {
                Frame::Circular => {
                    let a = ang(pos as f64, nf);
                    let (tx, ty) = pt(a, ruler - 14.0);
                    (format!("M {} L {}", xy(a, ruler - 4.0), xy(a, ruler + 2.0)), tx, ty, txt)
                }
                Frame::Linear => {
                    let x = x_of(pos as f64, nf);
                    (format!("M {x:.2} {:.2} L {x:.2} {:.2}", ruler - 4.0, ruler + 4.0), x, ruler + 14.0, txt)
                }
            }
        })
        .collect();
    let show_labels = frame == Frame::Linear || ruler > 70.0;
    rsx! {
        match frame {
            Frame::Circular => rsx! {
                circle { class: "ruler", cx: "{CX}", cy: "{CY}", r: "{ruler}" }
            },
            Frame::Linear => rsx! {
                path { class: "ruler", d: "M {LX0} {ruler} L {LX1} {ruler}" }
            },
        }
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

    // Invisible band over the DNA: shows the I-beam cursor for drag-select.
    let (band, backbone) = match g.frame {
        Frame::Circular => {
            let ring = |r: f64| format!("M {} {CY} a {r} {r} 0 1 0 {} 0 a {r} {r} 0 1 0 {} 0 Z", CX - r, 2.0 * r, -2.0 * r);
            (format!("{} {}", ring(g.fwd_edge + 6.0), ring(g.rev_edge - 6.0)), String::new())
        }
        Frame::Linear => {
            let (top, bot) = (g.fwd_edge - 6.0, g.rev_edge + 6.0);
            let (cap0, cap1) = (LY - 7.0, LY + 7.0);
            (
                format!("M {LX0} {top} H {LX1} V {bot} H {LX0} Z"),
                // Blunt caps at both ends say "this molecule has two ends".
                format!("M {LX0} {cap0} V {cap1} M {LX0} {LY} H {LX1} M {LX1} {cap0} V {cap1}"),
            )
        }
    };

    rsx! {
        g { class: "map-layer",
            path { class: "select-ring", fill_rule: "evenodd", d: "{band}" }
            SelectionWedge { frame: g.frame, fwd_edge: g.fwd_edge, rev_edge: g.rev_edge }
            FindMarks { frame: g.frame }
            match g.frame {
                Frame::Circular => rsx! {
                    circle { class: "backbone", cx: "{CX}", cy: "{CY}", r: "{R}" }
                    circle { class: "backbone inner", cx: "{CX}", cy: "{CY}", r: "{R - 3.0}" }
                },
                Frame::Linear => rsx! {
                    path { class: "backbone line", d: "{backbone}" }
                },
            }
            ZoomRuler { frame: g.frame, ruler: g.ruler }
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
                        text_anchor: "{l.anchor}",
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
            // In the middle of the ring, or out of the way at the top left.
            {
                let (x, y, mid) = g.name_pos;
                rsx! {
                    text { class: "center-name", x: "{x}", y: "{y - 8.0}", text_anchor: "{mid}", "{g.name}" }
                    text { class: "center-len", x: "{x}", y: "{y + 14.0}", text_anchor: "{mid}", "{g.length}" }
                    text { class: "center-topo", x: "{x}", y: "{y + 32.0}", text_anchor: "{mid}", "{g.topo}" }
                }
            }
        }
    }
}

/// Translucent wedge behind the selected region. Re-renders on selection only.
#[component]
fn SelectionWedge(frame: Frame, fwd_edge: f64, rev_edge: f64) -> Element {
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
    let class = if live.is_some() { "wedge live" } else { "wedge" };
    // A one-base selection would be invisible, so each piece gets a floor.
    let parts: Vec<String> = pieces(&p, frame, start, end)
        .into_iter()
        .map(|sp| match frame {
            Frame::Circular => {
                let (lo, hi) = (rev_edge - 4.0, fwd_edge + 4.0);
                let a0 = ang(sp.0, n);
                arc_shape(a0, ang(sp.1, n).max(a0 + 0.004), (lo + hi) / 2.0, hi - lo, Strand::None)
            }
            Frame::Linear => {
                let (top, bot) = (fwd_edge - 4.0, rev_edge + 4.0);
                let x0 = x_of(sp.0, n);
                bar_shape(x0, x_of(sp.1, n).max(x0 + 1.2), (top + bot) / 2.0, bot - top, Strand::None)
            }
        })
        .collect();
    rsx! {
        for d in parts {
            path { class, d: "{d}" }
        }
    }
}

/// Most Find hits to mark on the map. The same ceiling the hit list uses: past
/// a couple of hundred the map is a band of accent colour and says nothing.
const MAX_MARKS: usize = 200;

/// Every Find hit, marked on the DNA.
///
/// The hits change on every keystroke, so this sits beside [`SelectionWedge`]
/// rather than in the memoized geometry — the thing the memo exists to avoid
/// re-running. Selecting a hit highlights one; this is the answer to "where is
/// this motif?", which is a question about all of them at once.
#[component]
fn FindMarks(frame: Frame) -> Element {
    let ori = use_ori();
    let view = use_context::<View>();
    let hits = ori.find_hits.read().clone();
    let Some(p) = ori.plasmid.peek().clone() else { return rsx! {} };
    if hits.is_empty() {
        return rsx! {};
    }
    let n = p.len() as f64;
    let label = {
        let needle = crate::find_needle(&ori.find_query.read(), *ori.find_protein.read());
        format!("{} match", String::from_utf8_lossy(&needle))
    };

    // A six-base motif is a thousandth of a plasmid, so each mark needs a
    // floor to be visible at all — the same trick the selection wedge uses.
    let mut marks: Vec<(String, usize, usize)> = Vec::new();
    for h in hits.iter().take(MAX_MARKS) {
        for sp in pieces(&p, frame, h.start, h.end) {
            let d = match frame {
                Frame::Circular => {
                    let a0 = ang(sp.0, n);
                    arc_shape(a0, ang(sp.1, n).max(a0 + 0.005), R, 19.0, Strand::None)
                }
                Frame::Linear => {
                    let x0 = x_of(sp.0, n);
                    bar_shape(x0, x_of(sp.1, n).max(x0 + 1.4), LY, 19.0, Strand::None)
                }
            };
            marks.push((d, h.start, h.end));
        }
    }

    rsx! {
        for (d , start , end) in marks {
            path {
                class: "find-mark",
                d: "{d}",
                onclick: {
                    let label = label.clone();
                    move |_| {
                        if !*view.panned.peek() {
                            ori.select(Sel::Region { start, end, label: label.clone() });
                        }
                    }
                },
            }
        }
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
        let a = ang((i % 7) as f64, 100.0);
        let (x, y) = pt(a, R);
        Label {
            ax: x,
            ay: y,
            dx: a.cos(),
            dy: a.sin(),
            text: format!("l{i}"),
            class: "label",
            key: format!("f{i}"),
            sel: Sel::Feature(i),
            tip: Hover::default(),
        }
    }

    fn lin_label(i: usize, x: f64, above: bool, text: &str) -> Label {
        Label {
            ax: x,
            ay: if above { LY - 20.0 } else { LY + 20.0 },
            dx: 0.0,
            dy: if above { -1.0 } else { 1.0 },
            text: text.into(),
            class: "label",
            key: format!("f{i}"),
            sel: Sel::Feature(i),
            tip: Hover::default(),
        }
    }

    fn plasmid(n: usize, circular: bool) -> Plasmid {
        Plasmid {
            name: "t".into(),
            description: String::new(),
            seq: vec![b'A'; n],
            circular,
            features: vec![],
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
        let c = Frame::Circular;
        assert_eq!(pos_at(c, CX, CY - 100.0, 1000), 0);
        assert_eq!(pos_at(c, CX + 100.0, CY, 1000), 250);
        assert_eq!(pos_at(c, CX, CY + 100.0, 1000), 500);
        assert_eq!(pos_at(c, CX - 100.0, CY, 1000), 750);
    }

    #[test]
    fn pointer_x_to_position_on_the_line() {
        let l = Frame::Linear;
        assert_eq!(pos_at(l, LX0, LY, 1000), 0);
        assert_eq!(pos_at(l, (LX0 + LX1) / 2.0, LY, 1000), 500);
        // The ends clamp: there's nothing past them on a linear molecule.
        assert_eq!(pos_at(l, LX1, LY, 1000), 999);
        assert_eq!(pos_at(l, LX1 + 200.0, LY, 1000), 999);
        assert_eq!(pos_at(l, LX0 - 200.0, LY, 1000), 0);
    }

    #[test]
    fn a_feature_through_the_origin_splits_only_on_the_line() {
        let p = plasmid(1000, true);
        // 950..50 wraps, so the line needs two pieces and the ring one.
        assert_eq!(pieces(&p, Frame::Circular, 950, 50), [(950.0, 1050.0)]);
        assert_eq!(pieces(&p, Frame::Linear, 950, 50), [(950.0, 1000.0), (0.0, 50.0)]);
        // An ordinary feature is one piece either way.
        assert_eq!(pieces(&p, Frame::Linear, 100, 200), [(100.0, 200.0)]);
        // On a linear molecule nothing wraps in the first place.
        assert_eq!(pieces(&plasmid(1000, false), Frame::Linear, 100, 200), [(100.0, 200.0)]);
    }

    #[test]
    fn only_one_piece_of_a_split_feature_keeps_the_arrow() {
        // Forward reads into the second piece, so that's where the head goes.
        assert_eq!(piece_strand(Strand::Forward, 0, 2), Strand::None);
        assert_eq!(piece_strand(Strand::Forward, 1, 2), Strand::Forward);
        // Reverse reads the other way, so its head is on the first.
        assert_eq!(piece_strand(Strand::Reverse, 0, 2), Strand::Reverse);
        assert_eq!(piece_strand(Strand::Reverse, 1, 2), Strand::None);
        // An unsplit feature is left alone.
        assert_eq!(piece_strand(Strand::Forward, 0, 1), Strand::Forward);
    }

    #[test]
    fn bars_point_the_way_the_feature_reads() {
        // The arrow head is a fifth point, and it's at the leading end.
        let f = bar_shape(100.0, 200.0, 50.0, 10.0, Strand::Forward);
        assert!(f.contains("L 200.00 50.00"), "{f}");
        let r = bar_shape(100.0, 200.0, 50.0, 10.0, Strand::Reverse);
        assert!(r.contains("L 100.00 50.00"), "{r}");
        // A strandless feature is a plain rectangle: four corners, no point.
        let n = bar_shape(100.0, 200.0, 50.0, 10.0, Strand::None);
        assert_eq!(n.matches('L').count(), 3);
        // A bar shorter than the head keeps its head inside itself.
        let tiny = bar_shape(100.0, 102.0, 50.0, 10.0, Strand::Forward);
        assert!(tiny.contains("L 100.80"), "{tiny}");
    }

    #[test]
    fn label_rows_fill_up_only_when_they_have_to() {
        // Three boxes: the first two clash, the third is clear of both.
        let rows = pack_rows(&[(0.0, 50.0), (40.0, 90.0), (100.0, 150.0)]);
        assert_eq!(rows, [0, 1, 0]);
        // Boxes that only touch at the edge can share a row.
        assert_eq!(pack_rows(&[(0.0, 50.0), (50.0, 90.0)]), [0, 0]);
    }

    #[test]
    fn linear_labels_stack_without_overlapping() {
        // Twenty labels crowded into the middle, all on the same side.
        let labels: Vec<Label> = (0..20).map(|i| lin_label(i, 400.0 + i as f64 * 6.0, true, "a feature")).collect();
        let placed = layout_linear_labels(labels, LY - 30.0, LY + 30.0);
        assert!(!placed.is_empty());
        for a in &placed {
            for b in &placed {
                if std::ptr::eq(a, b) || (a.y - b.y).abs() > 1.0 {
                    continue;
                }
                let (wa, wb) = (text_w(&a.label.text) / 2.0, text_w(&b.label.text) / 2.0);
                assert!((a.x - b.x).abs() >= wa + wb - 1e-9, "labels overlap at y={}", a.y);
            }
        }
        // They stay on the canvas.
        assert!(placed.iter().all(|p| p.y > 0.0 && p.y < H));
    }

    #[test]
    fn a_label_near_the_edge_is_pulled_back_onto_the_canvas() {
        let placed = layout_linear_labels(vec![lin_label(0, W - 2.0, true, "a long feature name")], 300.0, 460.0);
        let w = text_w("a long feature name");
        assert!(placed[0].x + w / 2.0 <= W, "{} overflows", placed[0].x);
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
            let mut ys: Vec<f64> = placed.iter().filter(|p| (p.anchor == "start") == side).map(|p| p.y).collect();
            ys.sort_by(f64::total_cmp);
            assert!(ys.windows(2).all(|w| w[1] - w[0] >= LABEL_GAP - 1e-9));
        }
    }
}
