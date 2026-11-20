//! Print the protein Ori reads out of every CDS in a sequence file, for
//! checking it against the one the depositor wrote into the file:
//!
//! ```sh
//! cargo run -p ori-core --example prot -- samples/pBR322.gb
//! ```
//!
//! One line per CDS: the file, the feature's bounds as Ori holds them, the
//! strand, `/codon_start`, and the residues. Everything a comparison needs is
//! on the line, so the checker never has to re-derive Ori's view of the
//! feature from the file it is also reading itself.

use ori_core::dna;
use ori_core::plasmid::{Plasmid, Strand};

fn main() {
    for path in std::env::args().skip(1) {
        let data = std::fs::read(&path).expect("read");
        let name =
            std::path::Path::new(&path).file_stem().unwrap_or_default().to_string_lossy().into_owned();
        let plasmids = match Plasmid::parse_all(&data, &name) {
            Err(e) => {
                println!("!! {path}\t{e}");
                continue;
            }
            Ok(p) => p,
        };
        for p in &plasmids {
            for f in p.features.iter().filter(|f| f.kind == "CDS") {
                let offset = f.codon_offset();
                let seq = p.feature_seq(f);
                let aa = dna::translate(&seq[offset.min(seq.len())..]);
                let strand = match f.strand {
                    Strand::Reverse => '-',
                    Strand::Forward => '+',
                    Strand::None => '.',
                };
                // Tab-separated: the checker splits on tabs, and a /product
                // can hold anything else.
                println!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    path,
                    p.name,
                    f.start,
                    f.end,
                    strand,
                    offset + 1,
                    aa
                );
            }
        }
    }
}
