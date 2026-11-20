//! Print the enzyme catalogue and where it cuts a sequence, for checking
//! both against REBASE:
//!
//! ```sh
//! cargo run -p ori-core --example enz -- samples/pBR322.gb
//! ```
//!
//! Two kinds of line. `enzyme` lines are the table itself — name, site, and
//! the two cut offsets. `cut` lines are what [`find_sites`] actually returns
//! for each file given, which is the part the table is only half of: an
//! offset transcribed correctly can still be applied the wrong way round on
//! the bottom strand, or through the origin.

use ori_core::enzymes::{self, ENZYMES};
use ori_core::plasmid::Plasmid;

fn main() {
    for e in ENZYMES {
        println!("enzyme\t{}\t{}\t{}\t{}", e.name, e.site, e.cut_top, e.cut_bottom);
    }
    for path in std::env::args().skip(1) {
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
        println!("seq\t{path}\t{}\t{}", p.len(), if p.circular { "circular" } else { "linear" });
        for (e, sites) in enzymes::find_all(&p.seq, p.circular) {
            for s in &sites {
                println!(
                    "cut\t{path}\t{}\t{}\t{}\t{}",
                    e.name,
                    s.site_start,
                    s.cut,
                    if s.reverse { '-' } else { '+' }
                );
            }
        }
    }
}
