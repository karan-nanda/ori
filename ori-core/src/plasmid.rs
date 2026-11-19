//! The in-memory plasmid model and loaders.
//!
//! Coordinates are 0-based, half-open `[start, end)`. On a circular
//! sequence a region may wrap through the origin, in which case
//! `end <= start` (e.g. `start=4300, end=50` on a 4361 bp plasmid).

use gb_io::seq::{Location, Topology};

use crate::dna;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
    None,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Feature {
    pub kind: String,
    pub label: String,
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    pub qualifiers: Vec<(String, String)>,
}

impl Feature {
    /// Bases before the first whole codon: GenBank's `/codon_start` minus one,
    /// clamped to `0..=2`. Zero when the qualifier is absent or unreadable,
    /// which is also what `codon_start=1` means.
    ///
    /// Anything that reads this feature's codons has to agree about where they
    /// begin, so there is one definition of it rather than one per caller.
    pub fn codon_offset(&self) -> usize {
        self.qualifiers
            .iter()
            .find(|(k, _)| k == "codon_start")
            .and_then(|(_, v)| v.trim().parse::<usize>().ok())
            .map(|v| v.saturating_sub(1).min(2))
            .unwrap_or(0)
    }

    /// The codon of this feature holding top-strand base `pos`: its number
    /// counting from 1, and the `[start, end)` it covers on the top strand.
    ///
    /// On the reverse strand the codon is still a run of three *top-strand*
    /// bases — the same three, read the other way — so what comes back is a
    /// region any part of Ori can select or slice, not a reading order.
    ///
    /// `None` outside the feature, and `None` in a trailing partial codon:
    /// those bases are not translated, so there is no codon there to mean.
    pub fn codon_at(&self, pos: usize, n: usize, circular: bool) -> Option<(usize, (usize, usize))> {
        if n == 0 {
            return None;
        }
        let len = region_len(n, circular, self.start, self.end);
        // How far into the coding sequence, counting from its own 5' end.
        let i = match self.strand {
            Strand::Reverse => (self.end + n - 1 - pos % n) % n,
            _ => (pos % n + n - self.start) % n,
        };
        if i >= len {
            return None;
        }
        let offset = self.codon_offset();
        let r = i.checked_sub(offset)?;
        let k = r / 3;
        if k >= (len - offset) / 3 {
            return None;
        }
        let start = match self.strand {
            Strand::Reverse => (self.end + n - 3 - offset - 3 * k) % n,
            _ => (self.start + offset + 3 * k) % n,
        };
        Some((k + 1, (start, (start + 3) % n)))
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Plasmid {
    pub name: String,
    pub description: String,
    pub seq: Vec<u8>,
    pub circular: bool,
    pub features: Vec<Feature>,
}

/// What a byte slice looks like. The UI needs this too — a paste has a
/// topology nobody stated, and saying which one was assumed means knowing the
/// input was bare bases — so the sniffing lives here rather than being
/// repeated by every caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    SnapGene,
    GenBank,
    Fasta,
    /// Bare sequence: no header, so nothing states a name or a topology.
    Bases,
}

impl Format {
    pub fn of(data: &[u8]) -> Format {
        // SnapGene is binary, so it's sniffed before any whitespace is skipped.
        if crate::snapgene::is_snapgene(data) {
            return Format::SnapGene;
        }
        let start = data.iter().position(|b| !b.is_ascii_whitespace()).unwrap_or(0);
        let head = &data[start..];
        if head.starts_with(b"LOCUS") {
            Format::GenBank
        } else if head.starts_with(b">") {
            Format::Fasta
        } else {
            Format::Bases
        }
    }
}

#[derive(Debug)]
pub struct LoadError(pub String);

impl std::fmt::Display for LoadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for LoadError {}

impl Plasmid {
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Length of a region, accounting for wrap-around.
    pub fn region_len(&self, start: usize, end: usize) -> usize {
        region_len(self.len(), self.circular, start, end)
    }

    /// Extract `[start, end)` (wrapping through the origin if circular).
    pub fn subseq(&self, start: usize, end: usize) -> Vec<u8> {
        if end > start || !self.circular {
            self.seq[start..end.max(start)].to_vec()
        } else {
            let mut v = self.seq[start..].to_vec();
            v.extend_from_slice(&self.seq[..end]);
            v
        }
    }

    /// Sequence of a feature as read 5'->3' on its own strand.
    pub fn feature_seq(&self, f: &Feature) -> Vec<u8> {
        let s = self.subseq(f.start, f.end);
        if f.strand == Strand::Reverse { dna::revcomp(&s) } else { s }
    }

    /// Top-strand position of each base of [`Plasmid::feature_seq`], in the
    /// order that reads them.
    ///
    /// This is what turns a result computed on a feature's own sequence — a
    /// rewritten codon, say — back into positions in the molecule. For a
    /// reverse-strand feature the positions run backwards and the bases
    /// themselves still need complementing; that part is the caller's, since
    /// only the caller knows whether it holds bases or something else.
    pub fn feature_positions(&self, f: &Feature) -> Vec<usize> {
        let n = self.len();
        if n == 0 {
            return vec![];
        }
        let len = self.region_len(f.start, f.end);
        match f.strand {
            Strand::Reverse => (0..len).map(|i| (f.start + len - 1 - i) % n).collect(),
            _ => (0..len).map(|i| (f.start + i) % n).collect(),
        }
    }

    /// Auto-detect SnapGene / GenBank / FASTA / raw sequence.
    pub fn parse(data: &[u8], fallback_name: &str) -> Result<Plasmid, LoadError> {
        match Format::of(data) {
            Format::SnapGene => crate::snapgene::parse(data, fallback_name),
            Format::GenBank => Self::from_genbank(data),
            Format::Fasta => Self::from_fasta(data, fallback_name),
            Format::Bases => {
                let seq = dna::clean(data);
                validate_seq(&seq)?;
                Ok(Plasmid {
                    name: fallback_name.to_string(),
                    description: String::new(),
                    seq,
                    // Bare bases are what someone pastes, and what people paste
                    // is overwhelmingly a gene they have had synthesised rather
                    // than a plasmid. Topology isn't cosmetic — it decides what
                    // can run through the origin, and so which reading frames
                    // are found — so the quieter wrong answer is the linear one,
                    // and the UI says which was assumed.
                    circular: false,
                    features: vec![],
                })
            }
        }
    }

    /// Every record in the file, not only the first.
    ///
    /// GenBank and FASTA both hold any number of records in one file, and that
    /// is how a set of constructs travels between people — a team's shared
    /// library is one such file. Reading only the first record means a library
    /// opens as whichever construct happens to be at the top, with the rest
    /// gone and nothing said about it, so this is what the loader should
    /// normally use; [`Plasmid::parse`] is the single-record shorthand.
    ///
    /// Never returns an empty list: a file with no records at all is an error,
    /// because "nothing here" and "one thing here" must not look alike.
    pub fn parse_all(data: &[u8], fallback_name: &str) -> Result<Vec<Plasmid>, LoadError> {
        match Format::of(data) {
            // A `.dna` holds exactly one sequence.
            Format::SnapGene | Format::Bases => Ok(vec![Self::parse(data, fallback_name)?]),
            Format::GenBank => {
                let records = gb_io::reader::parse_slice(data).map_err(|e| LoadError(format!("GenBank parse error: {e}")))?;
                if records.is_empty() {
                    return Err(LoadError("no GenBank record found".into()));
                }
                records.iter().map(Self::from_record).collect()
            }
            Format::Fasta => Self::fasta_all(data, fallback_name),
        }
    }

    pub fn from_fasta(data: &[u8], fallback_name: &str) -> Result<Plasmid, LoadError> {
        Self::fasta_all(data, fallback_name)?.into_iter().next().ok_or_else(|| LoadError("no sequence found".into()))
    }

    /// Every FASTA record in the file.
    fn fasta_all(data: &[u8], fallback_name: &str) -> Result<Vec<Plasmid>, LoadError> {
        let text = String::from_utf8_lossy(data);
        let mut out: Vec<Plasmid> = Vec::new();
        // (header, bases) per record. Anything before the first `>` is a
        // headerless record, which is what a pasted sequence with one record
        // appended to it looks like.
        let mut header: Option<&str> = None;
        let mut seq: Vec<u8> = Vec::new();
        let flush = |header: Option<&str>, seq: &mut Vec<u8>, out: &mut Vec<Plasmid>| -> Result<(), LoadError> {
            if header.is_none() && seq.is_empty() {
                return Ok(());
            }
            let seq = std::mem::take(seq);
            // A header with no bases under it is a record that went missing,
            // not a blank line to skip over.
            validate_seq(&seq)?;
            let header = header.unwrap_or("").trim();
            let (name, description) = match header.split_once(char::is_whitespace) {
                Some((n, d)) => (n.to_string(), d.trim().to_string()),
                None if !header.is_empty() => (header.to_string(), String::new()),
                None => (fallback_name.to_string(), String::new()),
            };
            // FASTA has no topology; plasmids are circular far more often than not.
            out.push(Plasmid { name, description, seq, circular: true, features: vec![] });
            Ok(())
        };
        for line in text.lines() {
            if let Some(h) = line.strip_prefix('>') {
                flush(header, &mut seq, &mut out)?;
                header = Some(h);
            } else {
                seq.extend(dna::clean(line.as_bytes()));
            }
        }
        flush(header, &mut seq, &mut out)?;
        if out.is_empty() {
            return Err(LoadError("no sequence found".into()));
        }
        Ok(out)
    }

    pub fn from_genbank(data: &[u8]) -> Result<Plasmid, LoadError> {
        let records = gb_io::reader::parse_slice(data)
            .map_err(|e| LoadError(format!("GenBank parse error: {e}")))?;
        let rec = records.first().ok_or_else(|| LoadError("no GenBank record found".into()))?;
        Self::from_record(rec)
    }

    fn from_record(rec: &gb_io::seq::Seq) -> Result<Plasmid, LoadError> {
        let seq = dna::clean(&rec.seq);
        validate_seq(&seq)?;
        let n = seq.len();
        let circular = rec.topology == Topology::Circular;

        let features = rec
            .features
            .iter()
            .filter(|f| f.kind != "source")
            .filter_map(|f| {
                let (start, end) = f.location.find_bounds().ok()?;
                let (start, end) = (start.rem_euclid(n as i64) as usize, end as usize);
                // gb-io returns end exclusive; a wrapped join gives end < start.
                let end = if end > n { end % n } else { end };
                let qualifiers: Vec<(String, String)> = f
                    .qualifiers
                    .iter()
                    .map(|(k, v)| (k.to_string(), clean_qualifier(k, v.as_deref().unwrap_or(""))))
                    .collect();
                Some(Feature {
                    label: feature_label(&f.kind, &qualifiers),
                    kind: f.kind.to_string(),
                    start,
                    end,
                    strand: strand_of(&f.location),
                    qualifiers,
                })
            })
            .collect();

        Ok(Plasmid {
            name: rec.name.clone().unwrap_or_else(|| "untitled".into()),
            // GenBank writes a bare "." for a record with no definition (as
            // this crate's own writer does), so reading it as the description
            // would turn an empty one into "." on every round trip.
            description: match rec.definition.as_deref().map(str::trim) {
                None | Some(".") => String::new(),
                Some(d) => d.to_string(),
            },
            seq,
            circular,
            features,
        })
    }
}

pub fn region_len(n: usize, circular: bool, start: usize, end: usize) -> usize {
    if end > start {
        end - start
    } else if circular {
        n - start + end
    } else {
        0
    }
}

pub(crate) fn validate_seq(seq: &[u8]) -> Result<(), LoadError> {
    if seq.is_empty() {
        return Err(LoadError("no sequence found".into()));
    }
    if let Some(&bad) = seq.iter().find(|&&b| !b"ACGTURYSWKMBDHVN".contains(&b)) {
        return Err(LoadError(format!("unexpected character {:?} in sequence", bad as char)));
    }
    Ok(())
}

fn strand_of(loc: &Location) -> Strand {
    match loc {
        Location::Complement(_) => Strand::Reverse,
        Location::Join(parts) | Location::Order(parts) => {
            if !parts.is_empty() && parts.iter().all(|p| matches!(p, Location::Complement(_))) {
                Strand::Reverse
            } else {
                Strand::Forward
            }
        }
        _ => Strand::Forward,
    }
}

/// Multi-line qualifier values arrive with their line breaks; protein
/// translations lose all whitespace, everything else collapses to single spaces.
pub(crate) fn clean_qualifier(key: &str, v: &str) -> String {
    if key == "translation" {
        v.chars().filter(|c| !c.is_whitespace()).collect()
    } else {
        v.split_whitespace().collect::<Vec<_>>().join(" ")
    }
}

/// Pick a human-friendly label, in the order most tools use.
pub(crate) fn feature_label(kind: &str, quals: &[(String, String)]) -> String {
    for key in ["label", "gene", "product", "standard_name", "note", "bound_moiety"] {
        if let Some((_, v)) = quals.iter().find(|(k, v)| k == key && !v.is_empty()) {
            let v = v.split_whitespace().collect::<Vec<_>>().join(" ");
            return if v.chars().count() > 40 { format!("{}…", v.chars().take(39).collect::<String>()) } else { v };
        }
    }
    kind.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    const GB: &str = "\
LOCUS       pTEST                     20 bp    DNA     circular SYN 01-JAN-2026
DEFINITION  test plasmid.
FEATURES             Location/Qualifiers
     source          1..20
                     /organism=\"synthetic\"
     CDS             3..11
                     /gene=\"fwdgene\"
     promoter        complement(12..18)
                     /label=\"revprom\"
     misc_feature    join(18..20,1..2)
                     /note=\"wraps the origin\"
ORIGIN
        1 aaatgaaata gcccgggaat
//
";

    fn cds(start: usize, end: usize, strand: Strand, codon_start: Option<&str>) -> Feature {
        Feature {
            kind: "CDS".into(),
            label: "g".into(),
            start,
            end,
            strand,
            qualifiers: codon_start.map(|v| vec![("codon_start".to_string(), v.to_string())]).unwrap_or_default(),
        }
    }

    /// The claim is "this codon holds that base", so the test checks exactly
    /// that for every base of the feature rather than checking the arithmetic
    /// at a couple of points: each base must come back in a codon that
    /// contains it, and consecutive triples must number 1, 2, 3, …
    #[test]
    fn every_base_of_a_cds_lands_in_a_codon_that_holds_it() {
        for strand in [Strand::Forward, Strand::Reverse] {
            let f = cds(3, 12, strand, None); // 9 bases = 3 whole codons
            for pos in 3..12 {
                let (k, (s, e)) = f.codon_at(pos, 20, true).expect("inside the CDS");
                assert!((1..=3).contains(&k), "{strand:?} {pos}: codon {k}");
                assert_eq!(e, (s + 3) % 20, "a codon is three bases");
                assert!(pos >= s && pos < s + 3, "{strand:?} {pos} not in codon {k} at {s}..{e}");
            }
            // The numbering runs the way the protein does, which on the
            // reverse strand is right to left along the top strand.
            let first = f.codon_at(if strand == Strand::Reverse { 11 } else { 3 }, 20, true).unwrap();
            assert_eq!(first.0, 1, "{strand:?}");
            let last = f.codon_at(if strand == Strand::Reverse { 3 } else { 11 }, 20, true).unwrap();
            assert_eq!(last.0, 3, "{strand:?}");
        }
    }

    /// A trailing base or two that no codon translates has no codon to point
    /// at, and saying "codon 4" there would be inventing a residue.
    #[test]
    fn a_partial_codon_at_the_end_is_not_a_codon() {
        let f = cds(0, 11, Strand::Forward, None); // 11 bases: 3 codons + 2 over
        assert_eq!(f.codon_at(8, 20, true).unwrap().0, 3);
        assert_eq!(f.codon_at(9, 20, true), None);
        assert_eq!(f.codon_at(10, 20, true), None);
        // Outside the feature entirely.
        assert_eq!(f.codon_at(11, 20, true), None);
        assert_eq!(f.codon_at(19, 20, true), None);
    }

    /// `/codon_start=2` means the first base is not part of a codon. Anything
    /// reading codons has to agree about that, which is why `codon_offset`
    /// exists; this is the same rule applied to picking one.
    #[test]
    fn codon_start_moves_the_first_codon_along() {
        let f = cds(0, 10, Strand::Forward, Some("2"));
        assert_eq!(f.codon_at(0, 20, true), None, "the skipped base is in no codon");
        assert_eq!(f.codon_at(1, 20, true).unwrap(), (1, (1, 4)));
        assert_eq!(f.codon_at(4, 20, true).unwrap(), (2, (4, 7)));
    }

    /// A CDS through the origin numbers its codons straight past it, and the
    /// region that comes back wraps rather than running off the end.
    #[test]
    fn a_codon_can_sit_across_the_origin() {
        let f = cds(18, 6, Strand::Forward, None); // 18,19,0,1,2,3,4,5 -> 8 bases
        assert_eq!(f.codon_at(18, 20, true).unwrap(), (1, (18, 1)));
        assert_eq!(f.codon_at(0, 20, true).unwrap(), (1, (18, 1)));
        assert_eq!(f.codon_at(1, 20, true).unwrap(), (2, (1, 4)));
        // 8 bases is two whole codons and two spare.
        assert_eq!(f.codon_at(4, 20, true), None);
    }

    /// The codon a base lands in must be the one whose bases translate to the
    /// residue at that position — the arithmetic above is only worth anything
    /// if it agrees with the protein the rest of Ori shows.
    #[test]
    fn the_codon_picked_translates_to_the_residue_at_that_number() {
        let p = Plasmid::parse(GB.as_bytes(), "x").unwrap();
        let f = p.features.iter().find(|f| f.kind == "CDS").unwrap().clone();
        let protein = crate::dna::translate(&p.subseq(f.start, f.end));
        for pos in [f.start, f.start + 4, f.start + 8] {
            let (k, (s, e)) = f.codon_at(pos, p.len(), p.circular).unwrap();
            let codon = p.subseq(s, e);
            let aa = crate::dna::translate(&codon);
            assert_eq!(aa, protein[k - 1..k].to_string(), "codon {k} at {s}..{e}");
        }
    }

    #[test]
    fn genbank_features_and_strands() {
        let p = Plasmid::parse(GB.as_bytes(), "x").unwrap();
        assert_eq!(p.name, "pTEST");
        assert!(p.circular);
        assert_eq!(p.len(), 20);
        assert_eq!(p.features.len(), 3);

        let cds = &p.features[0];
        assert_eq!((cds.label.as_str(), cds.start, cds.end, cds.strand), ("fwdgene", 2, 11, Strand::Forward));
        assert_eq!(p.feature_seq(cds), b"ATGAAATAG");

        let prom = &p.features[1];
        assert_eq!((prom.start, prom.end, prom.strand), (11, 18, Strand::Reverse));

        let wrap = &p.features[2];
        assert_eq!((wrap.start, wrap.end), (17, 2));
        assert_eq!(p.region_len(wrap.start, wrap.end), 5);
        assert_eq!(p.subseq(wrap.start, wrap.end), b"AATAA");
    }

    #[test]
    fn feature_positions_follow_the_reading_order() {
        let p = Plasmid::parse(GB.as_bytes(), "x").unwrap();

        // Forward: positions ascend, and each one holds the base the feature
        // sequence reads there.
        let cds = &p.features[0];
        let pos = p.feature_positions(cds);
        assert_eq!(pos, vec![2, 3, 4, 5, 6, 7, 8, 9, 10]);
        let seq = p.feature_seq(cds);
        assert!(pos.iter().zip(&seq).all(|(&i, &b)| p.seq[i] == b));

        // Reverse: positions descend from the feature's far end, and the base
        // there is the complement of what the feature sequence reads.
        let prom = &p.features[1];
        let pos = p.feature_positions(prom);
        assert_eq!(pos, vec![17, 16, 15, 14, 13, 12, 11]);
        let seq = p.feature_seq(prom);
        assert!(pos.iter().zip(&seq).all(|(&i, &b)| p.seq[i] == dna::complement(b)));

        // Through the origin: 17,18,19,0,1 on a 20 bp plasmid.
        let wrap = &p.features[2];
        assert_eq!(p.feature_positions(wrap), vec![17, 18, 19, 0, 1]);
        assert_eq!(p.feature_positions(wrap).len(), p.region_len(wrap.start, wrap.end));

        // A reverse feature through the origin reads the other way round.
        let mut rev_wrap = wrap.clone();
        rev_wrap.strand = Strand::Reverse;
        assert_eq!(p.feature_positions(&rev_wrap), vec![1, 0, 19, 18, 17]);
        let seq = p.feature_seq(&rev_wrap);
        assert!(p.feature_positions(&rev_wrap).iter().zip(&seq).all(|(&i, &b)| p.seq[i] == dna::complement(b)));
    }

    #[test]
    fn fasta_and_raw() {
        let p = Plasmid::parse(b">pX my vector\nACGT\nacgt\n", "f").unwrap();
        assert_eq!((p.name.as_str(), p.description.as_str()), ("pX", "my vector"));
        assert_eq!(p.seq, b"ACGTACGT");

        let p = Plasmid::parse(b"  1 acgt acgt\n 9 ggcc", "pasted").unwrap();
        assert_eq!(p.seq, b"ACGTACGTGGCC");
        assert!(Plasmid::parse(b"ACGTXQ", "bad").is_err());

        // A FASTA file is usually a plasmid; bare pasted bases are usually a
        // gene. Topology decides which reading frames are found, so the two
        // defaults differ deliberately and the UI says which it assumed.
        assert!(Plasmid::parse(b">pX my vector\nACGT\n", "f").unwrap().circular);
        assert!(!Plasmid::parse(b"acgtacgt", "pasted").unwrap().circular);
        assert_eq!(Format::of(b"acgtacgt"), Format::Bases);
        assert_eq!(Format::of(b"  \n>x\nACGT"), Format::Fasta);
        assert_eq!(Format::of(GB.as_bytes()), Format::GenBank);
        assert_eq!(Format::of(b""), Format::Bases);
    }

    #[test]
    fn real_pbr322_loads() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        assert_eq!(p.len(), 4361);
        assert!(p.circular);
        let tet = p.features.iter().find(|f| f.kind == "CDS" && f.label == "tet").unwrap();
        // tetracycline resistance protein: 1191 bp, starts ATG, ends in a stop codon.
        let s = p.feature_seq(tet);
        assert_eq!(s.len(), 1191);
        assert_eq!(&s[..3], b"ATG");
        assert!(dna::is_stop(&s[s.len() - 3..]));
    }
}
