//! Build or read a library file, for checking it with tools that aren't Ori:
//!
//! ```sh
//! cargo run -p ori-core --example lib -- out.gb in1.gb in2.dna ...
//! cargo run -p ori-core --example lib -- --read some-library.gb
//! ```

use ori_core::library::Library;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((first, rest)) = args.split_first() else {
        eprintln!("usage: lib <out.gb> <in>...   |   lib --read <library.gb>");
        std::process::exit(2);
    };

    if first == "--read" {
        for path in rest {
            let data = std::fs::read(path).expect("read");
            match Library::from_file(&data, "library") {
                Err(e) => println!("{path}: !! {e}"),
                Ok((lib, outcomes)) => {
                    println!("{path}: {} construct(s), {} bp", lib.len(), lib.bases());
                    for (p, o) in lib.entries().iter().zip(&outcomes) {
                        let topo = if p.circular { "circular" } else { "linear" };
                        println!("  {:<36} {:>7} bp  {topo:<8} {:>2} features  {o:?}", p.name, p.len(), p.features.len());
                    }
                }
            }
        }
        return;
    }

    let mut lib = Library::new();
    for path in rest {
        let data = std::fs::read(path).expect("read");
        let name = std::path::Path::new(path).file_stem().unwrap_or_default().to_string_lossy().into_owned();
        for outcome in lib.merge_file(&data, &name).unwrap_or_else(|e| {
            eprintln!("{path}: {e}");
            std::process::exit(1);
        }) {
            println!("{path}: {outcome:?}");
        }
    }
    std::fs::write(first, lib.to_genbank()).expect("write");
    println!("wrote {first}: {} construct(s), {} bp", lib.len(), lib.bases());
}
