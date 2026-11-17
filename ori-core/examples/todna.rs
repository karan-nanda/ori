//! Write any sequence file Ori reads as a SnapGene `.dna`, for checking the
//! writer with a reader that isn't Ori's own:
//!
//! ```sh
//! cargo run -p ori-core --example todna -- in.gb out.dna
//! ```
//!
//! Saved primers in a `.dna` input are carried over.

use ori_core::plasmid::Plasmid;
use ori_core::snapgene;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [input, output] = args.as_slice() else {
        eprintln!("usage: todna <in> <out.dna>");
        std::process::exit(2);
    };
    let data = std::fs::read(input).expect("read");
    let name = std::path::Path::new(input).file_name().unwrap_or_default().to_string_lossy().into_owned();
    let p = Plasmid::parse(&data, &name).unwrap_or_else(|e| {
        eprintln!("{input}: {e}");
        std::process::exit(1);
    });
    let primers = snapgene::saved_primers(&data);
    std::fs::write(output, snapgene::to_snapgene(&p, &primers, &|_| "#8d887c".to_string())).expect("write");
}
