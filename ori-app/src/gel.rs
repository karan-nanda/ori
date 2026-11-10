//! Simulated agarose gel: ladder lane + digest lane.

use dioxus::prelude::*;
use ori_core::digest::{LADDER_1KB, migration, migration_supercoiled};

const GW: f64 = 240.0;
const GH: f64 = 340.0;
const TOP: f64 = 22.0;
const RUN: f64 = 300.0;

#[component]
pub fn Gel(fragments: Vec<usize>, uncut: bool) -> Element {
    let y = |m: f64| TOP + m * RUN;
    let ladder: Vec<(f64, String, bool)> = LADDER_1KB
        .iter()
        .map(|&bp| (y(migration(bp)), if bp >= 1000 { format!("{} kb", bp as f64 / 1000.0) } else { format!("{bp}") }, bp == 3000))
        .collect();
    // Fragments that co-migrate stack into a brighter band.
    let mut bands: Vec<(f64, f64, usize)> = vec![];
    for &bp in &fragments {
        let yy = y(if uncut { migration_supercoiled(bp) } else { migration(bp) });
        match bands.iter_mut().find(|b| (b.0 - yy).abs() < 2.0) {
            Some(b) => b.1 += 1.0,
            None => bands.push((yy, 1.0, bp)),
        }
    }
    let tiny: Vec<usize> = fragments.iter().copied().filter(|&b| b < 250).collect();

    rsx! {
        div { class: "gel-wrap",
            svg { class: "gel", view_box: "0 0 {GW} {GH}",
                rect { class: "gel-bg", x: "40", y: "0", width: "{GW - 40.0}", height: "{GH}", rx: "6" }
                rect { class: "well", x: "62", y: "8", width: "50", height: "6" }
                rect { class: "well", x: "128", y: "8", width: "50", height: "6" }
                for (yy , label , bright) in ladder {
                    rect {
                        class: if bright { "band ladder bright" } else { "band ladder" },
                        x: "62",
                        y: "{yy - 1.5}",
                        width: "50",
                        height: "3",
                    }
                    text { class: "gel-label", x: "36", y: "{yy}", text_anchor: "end", dominant_baseline: "middle", "{label}" }
                }
                for (yy , weight , bp) in bands {
                    rect {
                        class: "band sample",
                        x: "128",
                        y: "{yy - 2.0}",
                        width: "50",
                        height: "4",
                        opacity: "{(0.55 + 0.25 * weight).min(1.0)}",
                    }
                    text { class: "gel-size", x: "182", y: "{yy}", dominant_baseline: "middle", "{bp}" }
                }
                text { class: "gel-label", x: "87", y: "{GH - 6.0}", text_anchor: "middle", "1 kb" }
                text { class: "gel-label", x: "153", y: "{GH - 6.0}", text_anchor: "middle", "digest" }
            }
            if uncut {
                p { class: "muted small-text", "Uncut circular DNA runs as supercoiled, ahead of its true size (approximate)." }
            }
            if !tiny.is_empty() {
                p { class: "muted small-text", "Fragments under 250 bp run off the bottom or are faint on a 1% gel." }
            }
        }
    }
}
