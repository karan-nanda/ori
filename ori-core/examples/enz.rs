//! Print the enzyme catalogue and where it cuts a sequence, for checking
//! both against REBASE:
//!
//! ```sh
//! cargo run -p ori-core --example enz -- samples/pBR322.gb
//! ```
//!
//! Three kinds of line. `enzyme` lines are the table itself — name, site,
//! and the two cut offsets. `cut` lines are what [`enzymes::find_sites`]
//! actually returns for each file given, which is the part the table is only
//! half of: an offset transcribed correctly can still be applied the wrong
//! way round on the bottom strand, or through the origin. `frag` lines are
//! the digest's fragment lengths — for every enzyme that cuts, and every
//! pair of them, since one cut and two cuts take different paths through
//! `digest` and the fragment that wraps the origin only exists in the
//! second.

use ori_core::enzymes::{self, ENZYMES, Enzyme};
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
        let mut cutters: Vec<&'static Enzyme> = Vec::new();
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
            if !sites.is_empty() {
                cutters.push(e);
            }
        }

        let frags = |label: String, set: &[&'static Enzyme]| {
            let d = ori_core::digest::digest(&p, set);
            let lens: Vec<String> = d.fragments.iter().map(|f| f.len.to_string()).collect();
            println!(
                "frag\t{path}\t{label}\t{}\t{}",
                if d.uncut_circular { "uncut" } else { "cut" },
                lens.join(",")
            );
        };
        for (i, a) in cutters.iter().enumerate() {
            frags(a.name.to_string(), &[a]);
            for b in &cutters[i + 1..] {
                frags(format!("{}+{}", a.name, b.name), &[a, b]);
            }
        }
    }
}
