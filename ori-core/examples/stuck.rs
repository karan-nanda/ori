//! Which type IIS sites in a plasmid domestication has to leave in place.
//!
//! `cargo run -p ori-core --example stuck -- samples/pBR322.gb`
//!
//! This is the tool the rescue thresholds were set with, and the thing it
//! showed is worth knowing before changing them: **pBR322 has no dead ends**.
//! Every type IIS site in it, in the whole plasmid or in any one CDS staged on
//! its own, has a silent fix. That is not luck. A six-base site always covers
//! a wobble base in whatever frame it lands in, and every amino acid except
//! Met and Trp has a synonym reachable through its wobble.
//!
//! So a site with no silent way out needs something more: a second reading
//! frame over the same bases, a junction overhang frozen across it, or a CDS
//! clipped so its frame is unknowable. `tools/e2e/mkstuck.py` builds the first
//! of those, and this prints what it did.
//!
//! The last section lists every site against each CDS's frame, which is how
//! you work out where an overlapping frame would have to sit to box one in.

use ori_core::assembly::{self, Fragment};
use ori_core::domesticate;
use ori_core::enzymes;
use ori_core::plasmid::{Plasmid, Strand, region_len};

fn main() {
    let path = std::env::args().nth(1).unwrap_or_else(|| "samples/pBR322.gb".into());
    let data = std::fs::read(&path).expect("read the file");
    let p = Plasmid::parse(&data, "x").expect("parse it");
    println!("{} — {} bp, {} features", p.name, p.len(), p.features.len());

    // The whole plasmid, plus every CDS staged on its own: cutting exactly on
    // a gene's bounds is what a real Golden Gate design does to move it, and
    // it keeps the frame intact where `from_region` elsewhere would clip it.
    let mut frags = vec![Fragment::opened_at(&p, 0, &p.name)];
    for f in p.features.iter().filter(|f| f.kind == "CDS") {
        frags.push(Fragment::from_region(&p, f.start, f.end, &f.label));
    }
    for frag in &frags {
        println!("\n=== fragment {} ({} bp) ===", frag.name, frag.seq.len());
        report(frag);
    }

    println!("\n=== every site, against each CDS's frame ===");
    for e in assembly::type_iis() {
        for s in enzymes::find_sites(&p.seq, true, e) {
            let seen = p.subseq(s.site_start, s.site_start + e.site.len());
            print!(
                "{:7} at {:5} {} {}",
                e.name,
                s.site_start + 1,
                String::from_utf8_lossy(&seen),
                if s.reverse { "rev" } else { "fwd" }
            );
            for f in p.features.iter().filter(|f| f.kind == "CDS") {
                let len = region_len(p.len(), true, f.start, f.end);
                let i = match f.strand {
                    Strand::Reverse => (f.end + p.len() - 1 - s.site_start) % p.len(),
                    _ => (s.site_start + p.len() - f.start) % p.len(),
                };
                if i < len {
                    print!("  | {} base {} = codon {} pos {}", f.label, i, i / 3, i % 3);
                }
            }
            println!();
        }
    }
}

fn report(frag: &Fragment) {
    for e in assembly::type_iis() {
        let found = frag.internal_sites(e).len();
        if found == 0 {
            continue;
        }
        let (_, plan) = frag.domesticated(e);
        println!(
            "\n{:7} {found} site(s): {} silent, {} risky, {} left in place",
            e.name,
            plan.silent(),
            plan.risky(),
            plan.unfixable.len()
        );
        for u in &plan.unfixable {
            println!("  {} at {}: {}", u.enzyme, u.site_start + 1, u.reason);
            // The residues a rescue here would be about — what the browser
            // goes and measures, one masked forward pass each.
            for (q, i) in domesticate::residues_at(&frag.seq, false, &frag.features, u.site_start, e.site.len()) {
                println!("      residue {} of a {} aa protein ({}…)", i + 1, q.len(), &q[..6.min(q.len())]);
            }
        }
    }
}
