//! Print what a sequence file parses to, for checking an importer by hand:
//!
//! ```sh
//! cargo run -p ori-core --example dump -- some.dna
//! ```

use ori_core::plasmid::Plasmid;
use ori_core::snapgene;

fn main() {
    for path in std::env::args().skip(1) {
        let data = std::fs::read(&path).expect("read");
        let name = std::path::Path::new(&path).file_stem().unwrap_or_default().to_string_lossy().into_owned();
        println!("=== {path}");
        match Plasmid::parse(&data, &name) {
            Err(e) => println!("  !! {e}"),
            Ok(p) => {
                println!("  {} | {} bp | {} | {:?}", p.name, p.len(), if p.circular { "circular" } else { "linear" }, p.description);
                println!("  {}…{}", String::from_utf8_lossy(&p.seq[..20.min(p.len())]), String::from_utf8_lossy(&p.seq[p.len().saturating_sub(10)..]));
                for f in &p.features {
                    let wrap = if f.end <= f.start { " (wraps)" } else { "" };
                    println!("  {:<14} {:<22} {:>6}..{:<6} {:?}{wrap}", f.kind, f.label, f.start, f.end, f.strand);
                    for (k, v) in &f.qualifiers {
                        println!("      /{k}={v:?}");
                    }
                }
                for pr in snapgene::saved_primers(&data) {
                    println!("  primer {:<20} {} {:?}", pr.name, String::from_utf8_lossy(&pr.seq), pr.description);
                }
            }
        }
    }
}
