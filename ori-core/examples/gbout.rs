//! Write a sequence file back out as the GenBank Ori writes, on stdout:
//!
//! ```sh
//! cargo run -p ori-core --example gbout -- samples/pBR322.gb > out.gb
//! ```
//!
//! One file in, one record out, so a checker can hand the same file to
//! another reader and compare what the two of them got.

use ori_core::genbank;
use ori_core::plasmid::Plasmid;

fn main() {
    let path = std::env::args().nth(1).expect("a file to read");
    let data = std::fs::read(&path).expect("read");
    let name =
        std::path::Path::new(&path).file_stem().unwrap_or_default().to_string_lossy().into_owned();
    match Plasmid::parse(&data, &name) {
        Err(e) => {
            eprintln!("{path}: {e}");
            std::process::exit(1);
        }
        Ok(p) => print!("{}", genbank::to_genbank(&p)),
    }
}
