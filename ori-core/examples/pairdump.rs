//! Print the best cross-dimer Ori finds between each pair of primers given
//! on stdin — one pair per line, the two separated by a tab — for checking
//! it against Primer3's `calc_heterodimer`:
//!
//! ```sh
//! cargo run -q --release -p ori-core --example pairdump < pairs.txt
//! ```
//!
//! Tab-separated out: the two sequences, melting temperature, dG37, dH, dS,
//! how many bases are paired, how many helices they make, and whether a 3′
//! end is inside the duplex — or `-` where the two cannot pair at all.

use std::io::{BufRead, Write};

use ori_core::fold;
use ori_core::primer::TmConditions;

fn main() {
    let cond = TmConditions::default();
    let stdin = std::io::stdin();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in stdin.lock().lines() {
        let line = line.expect("read");
        let Some((a, b)) = line.trim().split_once('\t') else { continue };
        if a.is_empty() || b.is_empty() {
            continue;
        }
        match fold::cross_dimer(a.as_bytes(), b.as_bytes(), cond) {
            None => writeln!(out, "{a}\t{b}\t-\t-\t-\t-\t-\t-\t-").expect("write"),
            Some(d) => writeln!(
                out,
                "{a}\t{b}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}",
                d.tm,
                d.dg37,
                d.dh,
                d.ds,
                d.paired(),
                d.helices().len(),
                if d.extends { "extends" } else { "no" },
            )
            .expect("write"),
        }
    }
}
