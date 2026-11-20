//! Two people and one file, played out on real plasmids.
//!
//!     cargo run -p ori-core --example team -- <out.gb>
//!
//! The unit tests prove convergence on toy sequences. This does it with
//! pBR322 and pUC19 and writes the file out, so that a reader which isn't
//! Ori can be pointed at it — see `tools/team_check.py`.

use std::env;
use std::fs;

use ori_core::history::{History, Verb};
use ori_core::library::Library;
use ori_core::plasmid::Plasmid;
use ori_core::sync::{TeamFile, merge};

struct Bench {
    who: &'static str,
    library: Library,
    history: History,
}

impl Bench {
    fn new(who: &'static str) -> Self {
        Bench { who, library: Library::new(), history: History::new() }
    }

    fn save(&mut self, at: &str, p: Plasmid) {
        let verb = if self.library.get(&p.name).is_some() { Verb::Edited } else { Verb::Added };
        self.history.record(self.who, at, verb, &p);
        let name = p.name.clone();
        self.library.replace(&name, p);
    }

    fn delete(&mut self, at: &str, name: &str) {
        if let Some(gone) = self.library.remove(name) {
            self.history.record_removal(self.who, at, &gone);
        }
    }

    fn file(&self) -> TeamFile {
        TeamFile::new(self.library.clone(), self.history.clone())
    }
}

fn load(path: &str, name: &str) -> Plasmid {
    Plasmid::parse(&fs::read(path).expect("fixture"), name).expect("parse")
}

fn main() {
    let out = env::args().nth(1).unwrap_or_else(|| "team.gb".to_string());
    let pbr = load("samples/pBR322.gb", "pBR322");
    let puc = load("samples/pUC19.gb", "pUC19");

    // Kim starts the library and puts it on the shared drive.
    let mut kim = Bench::new("kim");
    kim.save("2026-11-18T09:00:00Z", pbr.clone());
    kim.save("2026-11-18T09:05:00Z", puc.clone());

    // Sam picks it up, so they start from the same place.
    let mut sam = Bench::new("sam");
    merge(&mut sam.library, &mut sam.history, kim.file());

    // Then they work apart for the morning. Both edit pBR322; Sam later.
    let mut kims = kim.library.get(&pbr.name).unwrap().clone();
    kims.delete(100, 112).expect("delete");
    kim.save("2026-11-18T10:00:00Z", kims);

    let mut sams = sam.library.get(&pbr.name).unwrap().clone();
    sams.delete(200, 206).expect("delete");
    sam.save("2026-11-18T11:00:00Z", sams);

    // Sam throws out pUC19; Kim doesn't know yet.
    sam.delete("2026-11-18T11:30:00Z", &puc.name);

    // And each makes something of their own.
    let mut mine = puc.clone();
    mine.name = "kim_construct".into();
    kim.save("2026-11-18T10:30:00Z", mine);
    let mut theirs = pbr.clone();
    theirs.name = "sam_construct".into();
    sam.save("2026-11-18T11:45:00Z", theirs);

    // Now they meet on the drive, in the awkward order.
    let (fk, fs) = (kim.file(), sam.file());
    let rk = merge(&mut kim.library, &mut kim.history, fs);
    let rs = merge(&mut sam.library, &mut sam.history, fk);

    println!("kim's sync: {}", rk.summary());
    println!("sam's sync: {}", rs.summary());
    println!();
    println!("kim holds: {:?}", kim.library.entries().iter().map(|p| &p.name).collect::<Vec<_>>());
    println!("sam holds: {:?}", sam.library.entries().iter().map(|p| &p.name).collect::<Vec<_>>());

    let (a, b) = (kim.file().to_genbank(), sam.file().to_genbank());
    println!();
    println!("same file on both machines: {}", if a == b { "yes" } else { "NO" });
    let pbr_now = kim.library.get(&pbr.name).expect("pbr322 survived");
    println!("{} is {} bp — sam's edit, which came later", pbr.name, pbr_now.len());
    println!("{} is gone: {}", puc.name, kim.library.get(&puc.name).is_none());
    println!("...but still in the history: {}", !kim.history.of(&puc.name).is_empty());

    fs::write(&out, &a).expect("write");
    println!();
    println!("{out}: {} bytes, {} construct(s), {} revision(s)", a.len(), kim.library.len(), kim.history.len());
}
