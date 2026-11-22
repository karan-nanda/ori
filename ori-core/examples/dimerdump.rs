//! Print the best self-dimer Ori finds in each sequence given on stdin, one
//! per line, for checking it against Primer3's `calc_homodimer`:
//!
//! ```sh
//! cargo run -q --release -p ori-core --example dimerdump < primers.txt
//! ```
//!
//! Tab-separated out: the sequence, melting temperature, dG37, dH, dS, how
//! many bases are paired, how many helices they make, the two spans, and
//! whether a 3′ end is inside the duplex — or `-` where the two copies
//! cannot pair at all.

use std::io::{BufRead, Write};

use ori_core::fold;

fn main() {
    let stdin = std::io::stdin();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in stdin.lock().lines() {
        let line = line.expect("read");
        let seq = line.trim();
        if seq.is_empty() {
            continue;
        }
        match fold::self_dimer(seq.as_bytes()) {
            None => writeln!(out, "{seq}\t-\t-\t-\t-\t-\t-\t-\t-\t-").expect("write"),
            Some(d) => {
                let (ta, tb) = d.top().expect("a structure has a span");
                let (pa, pb) = d.partner().expect("a structure has a span");
                writeln!(
                    out,
                    "{seq}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{ta}-{tb}\t{pa}-{pb}\t{}",
                    d.tm,
                    d.dg37,
                    d.dh,
                    d.ds,
                    d.paired(),
                    d.helices().len(),
                    if d.extends { "extends" } else { "no" },
                )
                .expect("write");
            }
        }
    }
}
