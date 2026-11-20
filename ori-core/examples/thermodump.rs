//! Print the thermodynamics Ori computes for a duplex that may hold
//! mismatches, for checking the tables against Biopython:
//!
//! ```sh
//! cargo run -p ori-core --example thermodump < pairs.txt
//! ```
//!
//! Input is one duplex per line as `TOP<tab>BOTTOM`, with `BOTTOM` written
//! 3'->5' so position i of each faces the other. Output adds the melting
//! temperature under the same conditions Ori quotes primers at.

use std::io::{BufRead, Write};

use ori_core::primer::{TmConditions, tm_from};
use ori_core::thermo;

fn main() {
    let cond = TmConditions::default();
    let stdin = std::io::stdin();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in stdin.lock().lines() {
        let line = line.expect("read");
        let Some((top, bottom)) = line.trim().split_once('\t') else { continue };
        match thermo::duplex(top.as_bytes(), bottom.as_bytes()) {
            None => writeln!(out, "{top}\t{bottom}\t-\t-\t-").expect("write"),
            Some((dh, ds)) => {
                let t = tm_from(dh, ds, top.len(), top.as_bytes(), cond);
                writeln!(
                    out,
                    "{top}\t{bottom}\t{dh:.4}\t{ds:.4}\t{}",
                    t.map(|x| format!("{x:.4}")).unwrap_or_else(|| "-".into())
                )
                .expect("write");
            }
        }
    }
}
