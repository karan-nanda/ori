//! Design a PCR pair over each region given on stdin and print the two
//! primers, so a check can measure what Ori would really hand somebody
//! rather than a pair of arbitrary oligos:
//!
//! ```sh
//! printf 'samples/pBR322.gb\t0\t600\n' |
//!   cargo run -q --release -p ori-core --example pcrdump
//! ```
//!
//! In: a file path, a start and an end, tab-separated, one region per line.
//! Out: the forward and reverse primer, tab-separated. Regions that cannot
//! be designed over are skipped silently — this exists to produce material
//! for a measurement, not to report on one.

use std::io::{BufRead, Write};

use ori_core::plasmid::Plasmid;
use ori_core::primer::{self, TmConditions};

fn main() {
    let cond = TmConditions::default();
    let stdin = std::io::stdin();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    // One file is asked about many times over; parsing it once keeps this
    // to a second or two rather than a minute.
    let mut loaded: Vec<(String, Plasmid)> = Vec::new();
    for line in stdin.lock().lines() {
        let line = line.expect("read");
        let bits: Vec<&str> = line.trim().split('\t').collect();
        let [path, start, end] = bits[..] else { continue };
        let (Ok(start), Ok(end)) = (start.parse::<usize>(), end.parse::<usize>()) else {
            continue;
        };
        let p = match loaded.iter().find(|(k, _)| k == path) {
            Some((_, p)) => p,
            None => {
                let Ok(data) = std::fs::read(path) else { continue };
                let name = std::path::Path::new(path)
                    .file_stem()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .into_owned();
                let Ok(p) = Plasmid::parse(&data, &name) else { continue };
                loaded.push((path.to_string(), p));
                &loaded.last().expect("just pushed").1
            }
        };
        if end > p.len() {
            continue;
        }
        let Some(d) = primer::design_pcr(p, start, end, 60.0, cond) else { continue };
        writeln!(
            out,
            "{}\t{}",
            String::from_utf8_lossy(&d.forward.seq),
            String::from_utf8_lossy(&d.reverse.seq)
        )
        .expect("write");
    }
}
