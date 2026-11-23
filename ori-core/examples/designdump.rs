//! Print every primer Ori would really hand somebody, with the raw
//! temperature of the worst fold and the worst self-dimer in it:
//!
//! ```sh
//! cargo run -q --release -p ori-core --example designdump samples/*.gb
//! ```
//!
//! Out, tab-separated: the file, where the primer came from (`walk` or
//! `pcr`), the primer, its length, the primer's own Tm, the hairpin's Tm
//! or `-`, whether that fold sits over the 3′ end, the self-dimer's Tm or
//! `-`, and whether a 3′ end is inside that duplex.
//!
//! The primer's own Tm is in there because a fold's temperature means
//! nothing on its own: 59 °C competes with annealing in a primer that
//! anneals at 60 °C and is already melted in one that anneals at 72 °C.
//!
//! **The temperatures here are unfiltered** — `fold::concerns` is not
//! asked, because the point of this dump is to sweep the threshold
//! `concerns` applies. `tools/oligo_check.py` sweeps the same threshold
//! over arbitrary oligos sliced out of a plasmid; those are the primers
//! nobody orders. These are the ones Ori puts in front of somebody, which
//! is where a threshold is felt as noise.

use std::io::Write;

use ori_core::fold;
use ori_core::plasmid::Plasmid;
use ori_core::primer::{self, TmConditions};
use ori_core::sequencing;

fn main() {
    let cond = TmConditions::default();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for path in std::env::args().skip(1) {
        let Ok(data) = std::fs::read(&path) else { continue };
        let name = std::path::Path::new(&path)
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let Ok(p) = Plasmid::parse(&data, &name) else { continue };
        let mut rows: Vec<(&str, Vec<u8>)> = Vec::new();
        for sp in sequencing::walk_both(&p, 60.0, cond).primers {
            rows.push(("walk", sp.primer.seq));
        }
        // Pairs over a spread of regions round the plasmid: the same thing
        // somebody does when they amplify a gene out of it.
        let step = (p.len() / 8).max(1);
        for start in (0..p.len().saturating_sub(600)).step_by(step) {
            if let Some(d) = primer::design_pcr(&p, start, start + 600, 60.0, cond) {
                rows.push(("pcr", d.forward.seq));
                rows.push(("pcr", d.reverse.seq));
            }
        }
        for (source, seq) in rows {
            let len = seq.len();
            let h = fold::hairpin(&seq);
            let d = fold::self_dimer_at(&seq, cond);
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name,
                source,
                String::from_utf8_lossy(&seq),
                len,
                primer::tm(&seq, cond).map_or("-".to_string(), |t| format!("{t:.1}")),
                h.as_ref().map_or("-".to_string(), |h| format!("{:.1}", h.tm)),
                h.as_ref()
                    .is_some_and(|h| h.covers_three_prime(len, fold::EXTENDS_REACH)),
                d.as_ref().map_or("-".to_string(), |d| format!("{:.1}", d.tm)),
                d.as_ref().is_some_and(|d| d.extends),
            )
            .expect("write");
        }
    }
}
