//! GenBank and FASTA export.
//!
//! The writer emits the subset of the flat-file format every tool reads:
//! LOCUS, DEFINITION, FEATURES (with `complement(..)` and `join(..)` for
//! features through the origin), ORIGIN. Output re-parses to the same plasmid.

use std::fmt::Write;

use crate::plasmid::{Feature, Plasmid, Strand};

/// Qualifiers GenBank writes without quotes.
const UNQUOTED: &[&str] = &["codon_start", "transl_table", "number", "citation", "rpt_unit_range", "anticodon"];

fn location(f: &Feature, n: usize) -> String {
    let base = if f.end > f.start {
        // Single base features print as just the position.
        if f.end - f.start == 1 { format!("{}", f.start + 1) } else { format!("{}..{}", f.start + 1, f.end) }
    } else if f.end == 0 {
        format!("{}..{}", f.start + 1, n)
    } else {
        format!("join({}..{},1..{})", f.start + 1, n, f.end)
    };
    if f.strand == Strand::Reverse { format!("complement({base})") } else { base }
}

/// Wrap `text` to 79 columns behind the 21-column feature indent.
fn push_wrapped(out: &mut String, text: &str) {
    const INDENT: &str = "                     ";
    const WIDTH: usize = 79 - 21;
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let mut j = (i + WIDTH).min(chars.len());
        if j < chars.len() {
            // Prefer to break after a space.
            if let Some(k) = chars[i..j].iter().rposition(|c| *c == ' ')
                && k > 0 {
                    j = i + k + 1;
                }
        }
        let line: String = chars[i..j].iter().collect();
        let _ = writeln!(out, "{INDENT}{}", line.trim_end());
        i = j;
    }
}

pub fn to_genbank(p: &Plasmid) -> String {
    let n = p.len();
    let mut out = String::with_capacity(n * 2 + 4096);
    let name: String = p.name.chars().filter(|c| !c.is_whitespace()).take(16).collect();
    let name = if name.is_empty() { "untitled".to_string() } else { name };
    let topo = if p.circular { "circular" } else { "linear" };
    let _ = writeln!(out, "LOCUS       {name:<16} {n:>11} bp    DNA     {topo:<8} SYN");
    let def = if p.description.trim().is_empty() { ".".to_string() } else { p.description.trim().to_string() };
    let _ = writeln!(out, "DEFINITION  {def}");
    let _ = writeln!(out, "FEATURES             Location/Qualifiers");
    let _ = writeln!(out, "     source          1..{n}");
    let _ = writeln!(out, "                     /mol_type=\"other DNA\"");
    for f in &p.features {
        let kind: String = f.kind.chars().filter(|c| !c.is_whitespace()).take(15).collect();
        let _ = writeln!(out, "     {kind:<15} {}", location(f, n));
        for (k, v) in &f.qualifiers {
            let v = v.replace(['\n', '\r'], " ");
            let q = if v.is_empty() {
                format!("/{k}")
            } else if UNQUOTED.contains(&k.as_str()) {
                format!("/{k}={v}")
            } else {
                format!("/{k}=\"{}\"", v.replace('"', "\"\""))
            };
            push_wrapped(&mut out, &q);
        }
    }
    let _ = writeln!(out, "ORIGIN");
    let lower = p.seq.to_ascii_lowercase();
    for (i, line) in lower.chunks(60).enumerate() {
        let _ = write!(out, "{:>9}", i * 60 + 1);
        for block in line.chunks(10) {
            out.push(' ');
            out.push_str(std::str::from_utf8(block).unwrap_or(""));
        }
        out.push('\n');
    }
    out.push_str("//\n");
    out
}

pub fn to_fasta(p: &Plasmid) -> String {
    fasta_record(&p.name, &p.description, &p.seq)
}

/// One FASTA record. The identifier can't contain whitespace — that is where
/// the description starts — so any is replaced rather than silently splitting
/// the name in two.
pub fn fasta_record(name: &str, description: &str, seq: &[u8]) -> String {
    let mut out = format!(">{} {}\n", name.replace(char::is_whitespace, "_"), description.trim());
    for line in seq.chunks(70) {
        out.push_str(std::str::from_utf8(line).unwrap_or(""));
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_record_for_part_of_a_sequence_round_trips() {
        let rec = fasta_record("pBR322 tet", "  pBR322 86..1276 1191 bp reverse strand  ", b"ATGAAATAG");
        // Whitespace in the identifier would split it from the description,
        // so it becomes an underscore.
        assert!(rec.starts_with(">pBR322_tet pBR322 86..1276 1191 bp reverse strand\n"), "{rec}");
        let q = Plasmid::parse(rec.as_bytes(), "x").unwrap();
        assert_eq!(q.seq, b"ATGAAATAG");
        assert_eq!(q.name, "pBR322_tet");
        assert_eq!(q.description, "pBR322 86..1276 1191 bp reverse strand");

        // Sequence lines wrap at 70.
        let long = fasta_record("x", "", &vec![b'A'; 150]);
        assert_eq!(long.lines().count(), 4);
        assert!(long.lines().skip(1).all(|l| l.len() <= 70));
    }

    #[test]
    fn pbr322_round_trips() {
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let gb = to_genbank(&p);
        let q = Plasmid::parse(gb.as_bytes(), "y").unwrap();
        assert_eq!(q.seq, p.seq);
        assert_eq!(q.circular, p.circular);
        assert_eq!(q.name, p.name);
        assert_eq!(q.features.len(), p.features.len());
        for (a, b) in p.features.iter().zip(&q.features) {
            assert_eq!((&a.kind, &a.label, a.start, a.end, a.strand), (&b.kind, &b.label, b.start, b.end, b.strand));
            assert_eq!(a.qualifiers, b.qualifiers, "{}", a.label);
        }
    }

    #[test]
    fn edited_plasmid_with_origin_feature_round_trips() {
        let mut p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        p.insert(0, b"GAATTC").unwrap();
        p.add_feature(Feature {
            kind: "misc_feature".into(),
            label: "spans ori".into(),
            start: p.len() - 10,
            end: 12,
            strand: Strand::Reverse,
            qualifiers: vec![("label".into(), "spans ori".into()), ("note".into(), "a \"quoted\" note".into())],
        });
        let q = Plasmid::parse(to_genbank(&p).as_bytes(), "y").unwrap();
        assert_eq!(q.seq, p.seq);
        let f = q.features.last().unwrap();
        assert_eq!((f.start, f.end, f.strand), (p.len() - 10, 12, Strand::Reverse));
        assert_eq!(f.qualifiers[1].1, "a \"quoted\" note");
    }

    #[test]
    fn fasta_round_trips() {
        let p = Plasmid::parse(include_bytes!("../../samples/pUC19.gb"), "x").unwrap();
        let q = Plasmid::parse(to_fasta(&p).as_bytes(), "y").unwrap();
        assert_eq!(q.seq, p.seq);
    }
}
