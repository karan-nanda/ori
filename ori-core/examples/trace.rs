//! What Ori makes of a Sanger trace file, for checking against another
//! reader (see `tools/trace_check.py`).
//!
//!     cargo run -p ori-core --example trace -- read.ab1 [read2.ab1 ...]

use ori_core::ab1;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("usage: trace <file.ab1> [...]");
        std::process::exit(2);
    }
    for path in args {
        let data = match std::fs::read(&path) {
            Ok(d) => d,
            Err(e) => {
                println!("{path}\tERROR\t{e}");
                continue;
            }
        };
        let name = std::path::Path::new(&path)
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_default();
        match ab1::parse(&data, &name) {
            Err(e) => println!("{name}\tERROR\t{e}"),
            Ok(t) => {
                let (from, to) = t.usable();
                println!("{name}\tname\t{}", t.name);
                println!("{name}\trun\t{}", t.run.as_deref().unwrap_or("-"));
                println!("{name}\tbases\t{}", t.bases.len());
                println!("{name}\tseq\t{}", String::from_utf8_lossy(&t.bases));
                println!(
                    "{name}\tquality\t{}",
                    t.quality.iter().map(|q| q.to_string()).collect::<Vec<_>>().join(",")
                );
                println!("{name}\tgood\t{from}\t{to}");
                match &t.chroma {
                    None => println!("{name}\tchroma\tnone"),
                    Some(c) => {
                        println!(
                            "{name}\tchroma\t{}\t{}\t{}",
                            String::from_utf8_lossy(&c.order),
                            c.channels[0].len(),
                            c.peaks.len()
                        );
                        for (i, ch) in c.channels.iter().enumerate() {
                            let step = ch.len().max(1) / 20 + 1;
                            let some: Vec<String> =
                                ch.iter().step_by(step).take(20).map(|v| v.to_string()).collect();
                            println!("{name}\tchannel{i}\t{}", some.join(","));
                        }
                    }
                }
            }
        }
    }
}
