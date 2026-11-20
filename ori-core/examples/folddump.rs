//! Print the best hairpin Ori finds in each sequence given on stdin, one per
//! line, for checking the fold against Primer3:
//!
//! ```sh
//! cargo run -q --release -p ori-core --example folddump < primers.txt
//! ```
//!
//! Tab-separated out: the sequence, melting temperature, dG37, dH, dS, the
//! closing pair and the loop size, or `-` where nothing folds.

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
        match fold::hairpin(seq.as_bytes()) {
            None => writeln!(out, "{seq}\t-\t-\t-\t-\t-\t-").expect("write"),
            Some(h) => {
                let (i, j) = h.innermost().unwrap_or((0, 0));
                let (ci, cj) = h.closing().unwrap_or((0, 0));
                writeln!(
                    out,
                    "{seq}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{ci}-{cj}\t{}",
                    h.tm,
                    h.dg37,
                    h.dh,
                    h.ds,
                    j.saturating_sub(i).saturating_sub(1)
                )
                .expect("write");
            }
        }
    }
}
