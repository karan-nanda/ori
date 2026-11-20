//! Print the melting temperature Ori computes for a spread of real
//! sequences, for checking the nearest-neighbour table against somebody
//! else's:
//!
//! ```sh
//! cargo run -p ori-core --example tmdump -- 50 250 samples/pBR322.gb
//! ```
//!
//! The arguments are the monovalent salt (mM), the primer concentration
//! (nM), and the files to take windows out of. Every 97th position, at
//! lengths 16 to 30, which is deterministic and lands on every dinucleotide
//! and both terminal cases many times over.

use ori_core::plasmid::Plasmid;
use ori_core::primer::{TmConditions, tm};

fn main() {
    let mut args = std::env::args().skip(1);
    let na_mm: f64 = args.next().expect("salt mM").parse().expect("salt");
    let primer_nm: f64 = args.next().expect("primer nM").parse().expect("primer");
    let cond = TmConditions { na_mm, primer_nm };

    for path in args {
        let data = std::fs::read(&path).expect("read");
        let name =
            std::path::Path::new(&path).file_stem().unwrap_or_default().to_string_lossy().into_owned();
        let p = match Plasmid::parse(&data, &name) {
            Err(e) => {
                println!("!!\t{path}\t{e}");
                continue;
            }
            Ok(p) => p,
        };
        let mut pos = 0;
        while pos + 30 < p.len() {
            for len in 16..=30 {
                let s = &p.seq[pos..pos + len];
                if let Some(t) = tm(s, cond) {
                    println!("{}\t{:.6}", String::from_utf8_lossy(s), t);
                }
            }
            pos += 97;
        }
    }
}
