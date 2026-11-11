//! Domestication: removing an enzyme's recognition sites from a sequence
//! without changing what it codes for.
//!
//! Golden Gate cuts every copy of its enzyme's site, so a site *inside* a
//! fragment gets cut as well and the assembly falls apart. The fix is to
//! mutate the site away before ordering the DNA — one base is enough, as long
//! as the protein is untouched.
//!
//! A candidate base change is accepted only if, over the whole sequence, the
//! number of target sites strictly drops: that both kills the site in hand and
//! rules out a change that quietly creates another one somewhere else. Among
//! the survivors the ranking is:
//!
//! 1. a base outside every annotated feature — nothing known is at stake;
//! 2. a silent change inside a CDS, preferring the synonym *E. coli* actually
//!    uses (see [`dna::codon_usage`]) and the third base of the codon;
//! 3. a base in some non-coding feature (a promoter, an RBS), which is a real
//!    risk, so it comes last and is reported as such.
//!
//! Anything that would change an amino acid is never proposed. If a site has
//! no acceptable change at all it is left alone and reported in
//! [`Plan::unfixable`] with the reason, rather than silently mangled.
//!
//! Reading frames come from the CDS features themselves (honouring
//! `codon_start`). A CDS whose length isn't a multiple of three has been
//! clipped — by [`crate::assembly::Fragment::from_region`], say — so its frame
//! is unknowable and its bases are refused instead of guessed at.

use std::collections::HashSet;

use crate::dna;
use crate::enzymes::{self, Enzyme};
use crate::plasmid::{Feature, Strand, region_len};

/// What justifies changing a base.
#[derive(Debug, Clone, PartialEq)]
pub enum Reason {
    /// Inside one or more CDSs, every one of which keeps its amino acid.
    Silent {
        /// The CDS the codon belongs to (the first, if several overlap).
        cds: String,
        /// 0-based codon number within that CDS.
        codon: usize,
        /// The amino acid, which is the same before and after.
        aa: u8,
        from: Vec<u8>,
        to: Vec<u8>,
    },
    /// Not in any CDS. `inside` names the other features it falls in, which is
    /// empty for a base nothing is annotated over.
    Neutral { inside: Vec<String> },
}

impl Reason {
    /// Is anything annotated over this base?
    pub fn is_bare(&self) -> bool {
        matches!(self, Reason::Neutral { inside } if inside.is_empty())
    }
}

/// One base substitution.
#[derive(Debug, Clone, PartialEq)]
pub struct Change {
    pub pos: usize,
    pub from: u8,
    pub to: u8,
    /// The enzyme whose site this change destroys.
    pub enzyme: &'static str,
    /// Where that site started.
    pub site_start: usize,
    pub reason: Reason,
}

/// A site that was left in place, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct Unfixable {
    pub enzyme: &'static str,
    pub site_start: usize,
    pub reason: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    /// The domesticated sequence. Substitutions only, so it is the same length
    /// as the input and every feature keeps its coordinates.
    pub seq: Vec<u8>,
    pub changes: Vec<Change>,
    pub unfixable: Vec<Unfixable>,
}

impl Plan {
    /// No target sites left.
    pub fn is_clean(&self) -> bool {
        self.unfixable.is_empty()
    }

    pub fn is_empty(&self) -> bool {
        self.changes.is_empty() && self.unfixable.is_empty()
    }

    /// Changes that keep an annotated protein identical.
    pub fn silent(&self) -> usize {
        self.changes.iter().filter(|c| matches!(c.reason, Reason::Silent { .. })).count()
    }

    /// Changes landing in a non-coding feature, which are the ones worth a look.
    pub fn risky(&self) -> usize {
        self.changes.iter().filter(|c| matches!(&c.reason, Reason::Neutral { inside } if !inside.is_empty())).count()
    }

    /// One line per change, for a primer order sheet or a log.
    pub fn summary(&self) -> String {
        let mut out = String::new();
        for c in &self.changes {
            let what = match &c.reason {
                Reason::Silent { cds, codon, aa, from, to } => format!(
                    "silent in {cds} ({}{} {}→{})",
                    *aa as char,
                    codon + 1,
                    show(from),
                    show(to)
                ),
                Reason::Neutral { inside } if inside.is_empty() => "outside every feature".to_string(),
                Reason::Neutral { inside } => format!("in {}", inside.join(", ")),
            };
            out += &format!("{} {}→{}\t{}\t{}\n", c.pos + 1, c.from as char, c.to as char, c.enzyme, what);
        }
        for u in &self.unfixable {
            out += &format!("{}\t{}\tLEFT IN PLACE: {}\n", u.site_start + 1, u.enzyme, u.reason);
        }
        out
    }
}

/// Plan the changes that clear every `targets` site out of `seq`.
///
/// `frozen` lists half-open ranges that must not be touched — an assembly
/// fragment's junction overhangs, for instance, which the rest of the design
/// depends on. Nothing is mutated here: the result carries the new sequence.
pub fn plan(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    targets: &[&'static Enzyme],
    frozen: &[(usize, usize)],
) -> Plan {
    let mut cur = seq.to_vec();
    let mut changes = Vec::new();
    let mut unfixable = Vec::new();
    let cdss: Vec<Cds> = features.iter().filter(|f| f.kind == "CDS").map(|f| Cds::new(f, seq.len(), circular)).collect();
    let mut given_up: HashSet<(&str, usize, bool)> = HashSet::new();

    // One site per pass, rescanning in between: a single change can clear two
    // overlapping sites at once, and the rescan is what notices.
    let budget = 2 * sites(&cur, circular, targets).len() + 8;
    for _ in 0..budget {
        let Some(site) = sites(&cur, circular, targets)
            .into_iter()
            .find(|s| !given_up.contains(&(s.enzyme.name, s.site_start, s.reverse)))
        else {
            break;
        };
        match best_change(&cur, circular, features, &cdss, targets, frozen, &site) {
            Ok(c) => {
                cur[c.pos] = c.to;
                changes.push(c);
            }
            Err(reason) => {
                given_up.insert((site.enzyme.name, site.site_start, site.reverse));
                unfixable.push(Unfixable { enzyme: site.enzyme.name, site_start: site.site_start, reason });
            }
        }
    }
    Plan { seq: cur, changes, unfixable }
}

/// Every target site, in sequence order.
pub fn sites(seq: &[u8], circular: bool, targets: &[&'static Enzyme]) -> Vec<enzymes::CutSite> {
    let mut out: Vec<_> = targets.iter().flat_map(|&e| enzymes::find_sites(seq, circular, e)).collect();
    out.sort_by_key(|s| (s.site_start, s.reverse));
    out
}

/// Pick the best single base change that clears `site`, or say why there isn't one.
fn best_change(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    cdss: &[Cds],
    targets: &[&'static Enzyme],
    frozen: &[(usize, usize)],
    site: &enzymes::CutSite,
) -> Result<Change, String> {
    let n = seq.len();
    let before = sites(seq, circular, targets).len();
    let mut best: Option<(Key, Change)> = None;
    let mut refusals: Vec<String> = Vec::new();
    let note = |refusals: &mut Vec<String>, r: String| {
        if !refusals.contains(&r) {
            refusals.push(r);
        }
    };

    for off in 0..site.enzyme.site.len() {
        let pos = (site.site_start + off) % n;
        if frozen.iter().any(|&(s, e)| (s..e).contains(&pos)) {
            note(&mut refusals, "part of it must stay as it is".into());
            continue;
        }
        let from = seq[pos];
        for &to in b"ACGT" {
            if to == from {
                continue;
            }
            let mut trial = seq.to_vec();
            trial[pos] = to;
            // The site in hand has to go, and the sequence as a whole has to
            // end up with fewer sites than it started with.
            let still_there = enzymes::find_sites(&trial, circular, site.enzyme)
                .iter()
                .any(|s| s.site_start == site.site_start && s.reverse == site.reverse);
            if still_there {
                continue;
            }
            if sites(&trial, circular, targets).len() >= before {
                note(&mut refusals, "the alternatives all create another site".into());
                continue;
            }
            match classify(seq, pos, to, n, features, cdss) {
                Ok(reason) => {
                    let key = rank(&reason, pos, to, cdss, n);
                    let change = Change {
                        pos,
                        from,
                        to,
                        enzyme: site.enzyme.name,
                        site_start: site.site_start,
                        reason,
                    };
                    if best.as_ref().is_none_or(|(k, _)| key < *k) {
                        best = Some((key, change));
                    }
                }
                Err(r) => note(&mut refusals, r),
            }
        }
    }

    match best {
        Some((_, c)) => Ok(c),
        None if refusals.is_empty() => Err("no base in the site can be changed".into()),
        None => Err(refusals.join("; ")),
    }
}

/// Sort key: lower is better. Bare DNA first, then silent changes, then a base
/// inside a non-coding feature. Silent changes are ordered by how good the new
/// codon is for its own amino acid, then by how much that improves on the old
/// one — which is deliberately strand-symmetric, so a CDS and its reverse
/// complement get the same answer. `pos` and `to` make the plan deterministic.
type Key = (u8, i64, i64, u8, usize, u8);

fn rank(reason: &Reason, pos: usize, to: u8, cdss: &[Cds], n: usize) -> Key {
    // Usage keys are negated and scaled to integers: the key sorts ascending,
    // and a better codon should come first.
    let scaled = |x: f64| -(x * 1000.0) as i64;
    let (class, best, gain, wobble) = match reason {
        Reason::Neutral { inside } if inside.is_empty() => (0, 0, 0, 0),
        Reason::Silent { cds, from: old, to: new, .. } => {
            let off = cdss
                .iter()
                .filter(|c| c.label == *cds)
                .find_map(|c| c.codon_at(pos, n))
                .map_or(0, |(_, off)| off);
            (
                1,
                scaled(dna::relative_codon_usage(new)),
                scaled(dna::codon_usage(new) - dna::codon_usage(old)),
                2 - off as u8,
            )
        }
        Reason::Neutral { .. } => (2, 0, 0, 0),
    };
    (class, best, gain, wobble, pos, to)
}

/// Decide whether changing `seq[pos]` to `to` is allowed, and what to call it.
fn classify(
    seq: &[u8],
    pos: usize,
    to: u8,
    n: usize,
    features: &[Feature],
    cdss: &[Cds],
) -> Result<Reason, String> {
    let mut coding: Option<Reason> = None;
    for c in cdss {
        let Some((codon, _)) = c.codon_at(pos, n) else { continue };
        if !c.frame_known {
            return Err(format!("{} is clipped, so its reading frame is unknown", c.label));
        }
        let ps = c.codon_positions(codon, n);
        let old: Vec<u8> = ps.iter().map(|&p| c.read(seq, p)).collect();
        let new: Vec<u8> = ps.iter().map(|&p| c.read(seq, p)).enumerate()
            .map(|(j, b)| if ps[j] == pos { c.orient(to) } else { b })
            .collect();
        let (was, now) = (dna::translate_codon(&old), dna::translate_codon(&new));
        if was != now {
            return Err(format!("every option would change {}{} of {}", was as char, codon + 1, c.label));
        }
        coding.get_or_insert(Reason::Silent {
            cds: c.label.clone(),
            codon,
            aa: was,
            from: old,
            to: new,
        });
    }
    Ok(coding.unwrap_or_else(|| Reason::Neutral {
        inside: features
            .iter()
            .filter(|f| covers(f, pos, n))
            .map(|f| f.label.clone())
            .collect(),
    }))
}

fn covers(f: &Feature, pos: usize, n: usize) -> bool {
    if f.end > f.start {
        (f.start..f.end).contains(&pos)
    } else {
        // Wraps the origin (or is empty, which covers nothing).
        f.end != f.start && (pos >= f.start || pos < f.end) && n > 0
    }
}

/// A CDS and the codon grid it imposes on the top strand.
struct Cds {
    label: String,
    strand: Strand,
    start: usize,
    end: usize,
    /// Bases in the feature.
    len: usize,
    /// `codon_start - 1`: bases skipped before the first whole codon.
    offset: usize,
    /// False if the coding length isn't a multiple of three, i.e. the feature
    /// has been clipped and we can't tell where its codons begin.
    frame_known: bool,
}

impl Cds {
    fn new(f: &Feature, n: usize, circular: bool) -> Cds {
        let offset = f
            .qualifiers
            .iter()
            .find(|(k, _)| k == "codon_start")
            .and_then(|(_, v)| v.trim().parse::<usize>().ok())
            .map(|v| v.saturating_sub(1).min(2))
            .unwrap_or(0);
        let len = region_len(n, circular, f.start, f.end);
        Cds {
            label: f.label.clone(),
            strand: f.strand,
            start: f.start,
            end: f.end,
            len,
            offset,
            frame_known: len.saturating_sub(offset) % 3 == 0,
        }
    }

    /// Reading-frame index of a top-strand base: how far into the coding
    /// sequence it sits, counting from the CDS's own 5' end.
    fn reading_index(&self, pos: usize, n: usize) -> Option<usize> {
        let i = match self.strand {
            // The last top-strand base of a reverse CDS is the first it reads.
            Strand::Reverse => (self.end + n - 1 - pos) % n,
            _ => (pos + n - self.start) % n,
        };
        (i < self.len).then_some(i)
    }

    /// `(codon number, base within the codon)`, or None outside the whole codons.
    fn codon_at(&self, pos: usize, n: usize) -> Option<(usize, usize)> {
        let r = self.reading_index(pos, n)?.checked_sub(self.offset)?;
        // A trailing partial codon isn't translated, so it isn't constrained.
        (r / 3 < (self.len - self.offset) / 3).then_some((r / 3, r % 3))
    }

    /// Top-strand positions of codon `k`, in the order the CDS reads them.
    fn codon_positions(&self, k: usize, n: usize) -> [usize; 3] {
        std::array::from_fn(|j| {
            let i = self.offset + 3 * k + j;
            match self.strand {
                Strand::Reverse => (self.end + n - 1 - i) % n,
                _ => (self.start + i) % n,
            }
        })
    }

    /// The base at a top-strand position as this CDS reads it.
    fn read(&self, seq: &[u8], pos: usize) -> u8 {
        self.orient(seq[pos])
    }

    fn orient(&self, base: u8) -> u8 {
        if self.strand == Strand::Reverse { dna::complement(base) } else { base }
    }
}

fn show(seq: &[u8]) -> String {
    String::from_utf8_lossy(seq).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    fn bsai() -> &'static Enzyme {
        Enzyme::by_name("BsaI").unwrap()
    }

    fn cds(label: &str, start: usize, end: usize, strand: Strand) -> Feature {
        Feature {
            kind: "CDS".into(),
            label: label.into(),
            start,
            end,
            strand,
            qualifiers: vec![],
        }
    }

    /// Deterministic pseudo-random DNA.
    fn dna_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// A coding sequence of `codons`, built so it has no BsaI site of its own.
    fn coding(codons: &[&[u8]]) -> Vec<u8> {
        codons.concat()
    }

    #[test]
    fn clears_a_site_in_bare_dna() {
        let mut seq = dna_seq(300, 11);
        seq.splice(100..106, *b"GGTCTC");
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean() && p.changes.len() == 1, "{:?}", p);
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        // Substitution only: same length, one base different, inside the site.
        assert_eq!(p.seq.len(), seq.len());
        let c = &p.changes[0];
        assert!((100..106).contains(&c.pos));
        assert_eq!((c.from, p.seq[c.pos]), (seq[c.pos], c.to));
        assert_eq!(p.seq.iter().zip(&seq).filter(|(a, b)| a != b).count(), 1);
        // Nothing is annotated there, so it's the free choice.
        assert!(c.reason.is_bare(), "{:?}", c.reason);
    }

    #[test]
    fn a_site_in_a_cds_is_mutated_silently() {
        // GGT CTC = Gly Leu, in frame from 0. Both have synonyms, so this is fixable.
        let seq = coding(&[b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TTT", b"TAA"]);
        let f = vec![cds("gfp", 0, seq.len(), Strand::Forward)];
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 1);

        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(p.changes.len(), 1);
        // The protein is identical, which is the whole point.
        assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
        assert_eq!(dna::translate(&p.seq), "MKGLEF*");

        let Reason::Silent { cds, codon, aa, from, to } = &p.changes[0].reason else {
            panic!("expected a silent change, got {:?}", p.changes[0].reason);
        };
        // The site spans Gly and Leu. Either wobble base can go, and both land
        // on their amino acid's preferred codon, so the tie falls to the bigger
        // gain in codon usage: Leu's CTC → CTG.
        assert_eq!((cds.as_str(), *aa as char, *codon), ("gfp", 'L', 3));
        assert_eq!((show(from), show(to)), ("CTC".to_string(), "CTG".to_string()));
        assert_eq!(p.silent(), 1);
    }

    #[test]
    fn prefers_the_codon_e_coli_uses() {
        // CGT CTC is a BsmBI site spanning Arg and Leu. Arg's wobble can go to
        // CGA, CGC or CGG, all silent and all killing the site; only CGC is a
        // codon E. coli actually uses, and a domesticated gene that picked CGA
        // would express worse than the one ordered.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let seq = coding(&[b"ATG", b"CGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];
        assert_eq!(sites(&seq, false, &[bsmbi]).len(), 1);

        let p = plan(&seq, false, &f, &[bsmbi], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(dna::translate(&p.seq), dna::translate(&seq));
        let Reason::Silent { from, to, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        assert_eq!(dna::relative_codon_usage(to), 1.0, "{} → {} isn't the preferred synonym", show(from), show(to));
        assert!(matches!(show(to).as_str(), "CGC" | "CTG"), "picked {}", show(to));
    }

    #[test]
    fn handles_a_site_on_the_reverse_strand_of_a_reverse_cds() {
        // The CDS reads the bottom strand; on the top strand the site shows as
        // GAGACC, which find_sites reports as a reverse-strand BsaI site.
        let coding_seq = coding(&[b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TTT", b"TAA"]);
        let seq = dna::revcomp(&coding_seq);
        let f = vec![cds("rev", 0, seq.len(), Strand::Reverse)];
        let found = sites(&seq, false, &[bsai()]);
        assert_eq!(found.len(), 1);
        assert!(found[0].reverse);

        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        // The protein the CDS codes for is unchanged.
        assert_eq!(dna::translate(&dna::revcomp(&p.seq)), dna::translate(&coding_seq));
        // The same choice as on the forward strand: the ranking is symmetric.
        let Reason::Silent { cds, aa, codon, from, to } = &p.changes[0].reason else {
            panic!("{:?}", p.changes[0])
        };
        assert_eq!((cds.as_str(), *aa as char, *codon), ("rev", 'L', 3));
        assert_eq!((show(from), show(to)), ("CTC".to_string(), "CTG".to_string()));
    }

    #[test]
    fn honours_codon_start() {
        // Two extra bases in front, so the frame begins at the third base.
        let seq = coding(&[b"CC", b"ATG", b"AAA", b"GGT", b"CTC", b"GAA", b"TAA"]);
        let mut f = cds("shifted", 0, seq.len(), Strand::Forward);
        f.qualifiers.push(("codon_start".into(), "3".into()));
        let p = plan(&seq, false, &[f], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(dna::translate(&p.seq[2..]), dna::translate(&seq[2..]));
        let Reason::Silent { codon, aa, .. } = &p.changes[0].reason else { panic!("{:?}", p.changes[0]) };
        // Leu is the 4th codon once the two extra bases are skipped. Read in
        // the wrong frame the same base would look like a Gly wobble, and the
        // change would not have been silent.
        assert_eq!((*codon, *aa as char), (3, 'L'));
    }

    #[test]
    fn refuses_to_change_an_amino_acid() {
        // GGT CTC = Gly Leu. Both have synonyms, but only through their third
        // bases; freezing those two leaves nothing silent to do, and changing
        // any of the other four would change the protein.
        let seq = coding(&[b"ATG", b"GGT", b"CTC", b"AAA", b"TAA"]);
        let f = vec![cds("x", 0, seq.len(), Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[(5, 6), (8, 9)]);
        assert!(!p.is_clean());
        assert!(p.changes.is_empty());
        assert_eq!(p.seq, seq, "an unfixable site must leave the sequence alone");
        assert_eq!(p.unfixable.len(), 1);
        let why = &p.unfixable[0].reason;
        assert!(why.contains("would change G2") && why.contains("must stay"), "{why}");

        // Unfreeze the wobble bases and the same site becomes fixable.
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean() && p.silent() == 1, "{:?}", p);
    }

    #[test]
    fn refuses_a_clipped_cds_whose_frame_is_unknown() {
        let seq = coding(&[b"ATG", b"GGT", b"CTC", b"AAA", b"TA"]);
        // 14 bases: not a multiple of three, so the frame can't be trusted.
        let f = vec![cds("clipped", 0, seq.len(), Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(!p.is_clean(), "{:?}", p);
        assert_eq!(p.seq, seq);
        assert!(p.unfixable[0].reason.contains("reading frame is unknown"), "{:?}", p.unfixable);
    }

    #[test]
    fn a_change_in_a_non_coding_feature_is_reported_as_risky() {
        let mut seq = dna_seq(200, 3);
        seq.splice(50..56, *b"GGTCTC");
        let f = vec![Feature {
            kind: "promoter".into(),
            label: "lac promoter".into(),
            start: 40,
            end: 70,
            strand: Strand::None,
            qualifiers: vec![],
        }];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert_eq!(p.risky(), 1);
        let Reason::Neutral { inside } = &p.changes[0].reason else { panic!() };
        assert_eq!(inside, &vec!["lac promoter".to_string()]);
    }

    #[test]
    fn bare_dna_beats_a_feature_and_a_cds() {
        // The site straddles the end of a CDS: three bases coding, three not.
        let mut seq = coding(&[b"ATG", b"AAA", b"GGT"]);
        seq.extend_from_slice(b"CTC");
        seq.extend_from_slice(&dna_seq(100, 5));
        let f = vec![cds("short", 0, 9, Strand::Forward)];
        let p = plan(&seq, false, &f, &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        // Bases 9..12 (CTC) are outside the CDS, so that's where it cuts.
        assert!((9..12).contains(&p.changes[0].pos), "{:?}", p.changes[0]);
        assert!(p.changes[0].reason.is_bare());
    }

    #[test]
    fn clears_several_sites_including_overlapping_ones() {
        let mut seq = dna_seq(400, 7);
        seq.splice(50..56, *b"GGTCTC");
        seq.splice(200..206, *b"GGTCTC");
        // GGTCTCTCTC... no: overlap BsaI with its own reverse complement so one
        // stretch holds two sites that share bases.
        seq.splice(300..312, *b"GGTCTCGAGACC");
        assert_eq!(sites(&seq, false, &[bsai()]).len(), 4);

        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, false, &[bsai()]).is_empty());
        // One change per site at worst, and never more changes than sites.
        assert!(p.changes.len() <= 4, "{} changes", p.changes.len());
        assert_eq!(p.seq.len(), seq.len());
    }

    #[test]
    fn never_creates_a_new_site_for_another_target() {
        // Domesticating for two enzymes at once must not trade one for the other.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let mut seq = dna_seq(300, 9);
        // GGTCTC with a C in front: changing the first G to C gives CGTCTC = BsmBI.
        seq.splice(100..107, *b"CGGTCTC");
        let targets = [bsai(), bsmbi];
        let p = plan(&seq, false, &[], &targets, &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, false, &targets).is_empty());
    }

    #[test]
    fn works_through_the_origin_of_a_circular_plasmid() {
        let mut seq = dna_seq(300, 13);
        // GGTCTC written across the origin: CTC at the start, GGT at the end.
        seq[..3].copy_from_slice(b"CTC");
        let n = seq.len();
        seq[n - 3..].copy_from_slice(b"GGT");
        let found = sites(&seq, true, &[bsai()]);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].site_start, n - 3);

        let p = plan(&seq, true, &[], &[bsai()], &[]);
        assert!(p.is_clean(), "{:?}", p);
        assert!(sites(&p.seq, true, &[bsai()]).is_empty());
        assert_eq!(p.seq.len(), n);
    }

    #[test]
    fn a_real_cds_keeps_its_protein() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        // BsmBI cuts pBR322; domesticating the whole plasmid must leave both
        // resistance proteins exactly as they were.
        let bsmbi = Enzyme::by_name("BsmBI").unwrap();
        let bsai = bsai();
        let targets = [bsai, bsmbi];
        let before = sites(&p.seq, true, &targets).len();
        assert!(before > 0, "pBR322 should have a type IIS site to clean up");

        let dom = plan(&p.seq, true, &p.features, &targets, &[]);
        assert!(dom.is_clean(), "{:?}", dom.unfixable);
        assert!(sites(&dom.seq, true, &targets).is_empty());
        assert_eq!(dom.seq.len(), p.len());

        let after = Plasmid { seq: dom.seq.clone(), ..p.clone() };
        for f in p.features.iter().filter(|f| f.kind == "CDS") {
            assert_eq!(
                dna::translate(&p.feature_seq(f)),
                dna::translate(&after.feature_seq(f)),
                "{} changed",
                f.label
            );
        }
        // And the changes are all accounted for.
        assert_eq!(
            dom.seq.iter().zip(&p.seq).filter(|(a, b)| a != b).count(),
            dom.changes.len()
        );
    }

    #[test]
    fn nothing_to_do_is_an_empty_plan() {
        let seq = dna_seq(200, 21);
        assert!(sites(&seq, false, &[bsai()]).is_empty());
        let p = plan(&seq, false, &[], &[bsai()], &[]);
        assert!(p.is_empty() && p.is_clean());
        assert_eq!(p.seq, seq);
        assert_eq!(p.summary(), "");
    }
}
