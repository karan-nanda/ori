//! Primer melting temperature, PCR primer design and binding-site search.
//!
//! Tm uses the SantaLucia (1998) unified nearest-neighbour parameters with
//! the SantaLucia monovalent salt correction (Primer3's classic model).
//! Expect agreement with other calculators within ~1-3 °C; they differ in
//! salt/Mg2+ corrections and default concentrations.

use crate::dna;
use crate::plasmid::{Plasmid, Strand};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TmConditions {
    /// Monovalent cation (Na+/K+) concentration, mM.
    pub na_mm: f64,
    /// Primer concentration, nM.
    pub primer_nm: f64,
}

impl Default for TmConditions {
    fn default() -> Self {
        Self { na_mm: 50.0, primer_nm: 250.0 }
    }
}

/// (ΔH kcal/mol, ΔS cal/K·mol) for a 5'->3' dinucleotide on the top strand.
fn nn_params(a: u8, b: u8) -> Option<(f64, f64)> {
    // Each entry also covers its reverse complement (e.g. AA/TT).
    Some(match (a, b) {
        (b'A', b'A') | (b'T', b'T') => (-7.9, -22.2),
        (b'A', b'T') => (-7.2, -20.4),
        (b'T', b'A') => (-7.2, -21.3),
        (b'C', b'A') | (b'T', b'G') => (-8.5, -22.7),
        (b'G', b'T') | (b'A', b'C') => (-8.4, -22.4),
        (b'C', b'T') | (b'A', b'G') => (-7.8, -21.0),
        (b'G', b'A') | (b'T', b'C') => (-8.2, -22.2),
        (b'C', b'G') => (-10.6, -27.2),
        (b'G', b'C') => (-9.8, -24.4),
        (b'G', b'G') | (b'C', b'C') => (-8.0, -19.9),
        _ => return None,
    })
}

/// The measured (ΔH kcal/mol, ΔS cal/(mol·K)) of one Watson–Crick step,
/// from the SantaLucia (1998) parameters [`tm`] uses — and so from the table
/// `tools/tm_check.py` holds to 5e-7 °C of Biopython.
///
/// Exposed so [`crate::thermo`] reads the same ten numbers rather than
/// carrying a second copy of them. `None` for any step with a non-ACGT base.
pub fn stack(a: u8, b: u8) -> Option<(f64, f64)> {
    nn_params(a.to_ascii_uppercase(), b.to_ascii_uppercase())
}

/// The (ΔH, ΔS) penalty for the base pair at one end of a duplex. Shared
/// with [`crate::thermo`] so a duplex holding a mismatch is closed off the
/// same way a perfect one is.
pub(crate) fn terminal(b: u8) -> (f64, f64) {
    if matches!(b, b'G' | b'C') { (0.1, -2.8) } else { (2.3, 4.1) }
}

/// Melting temperature in °C, or None for sequences with non-ACGT bases or < 2 nt.
pub fn tm(seq: &[u8], cond: TmConditions) -> Option<f64> {
    let seq = dna::clean(seq);
    if seq.len() < 2 {
        return None;
    }
    let (mut dh, mut ds) = (0.0, 0.0);
    for w in seq.windows(2) {
        let (h, s) = nn_params(w[0], w[1])?;
        dh += h;
        ds += s;
    }
    for b in [seq[0], seq[seq.len() - 1]] {
        let (h, s) = terminal(b);
        dh += h;
        ds += s;
    }
    tm_from(dh, ds, seq.len(), &seq, cond)
}

/// The melting temperature of two strands meeting, from their (ΔH, ΔS).
///
/// Split out of [`tm`] so a duplex holding a mismatch melts by exactly the
/// same equation a perfect one does — salt correction, symmetry term and
/// strand-concentration convention all included, rather than a second copy
/// of them drifting apart. `n` is the length in base pairs and `seq` the top
/// strand, needed only to ask whether the duplex is its own reverse
/// complement.
pub fn tm_from(dh: f64, mut ds: f64, n: usize, seq: &[u8], cond: TmConditions) -> Option<f64> {
    if n < 2 {
        return None;
    }
    let self_comp = dna::revcomp(seq) == seq;
    let x = if self_comp {
        ds += -1.4;
        1.0
    } else {
        4.0
    };
    // Salt correction on entropy (SantaLucia 1998).
    ds += 0.368 * (n - 1) as f64 * (cond.na_mm / 1000.0).ln();
    let ct = cond.primer_nm * 1e-9;
    const R: f64 = 1.987;
    let tm = dh * 1000.0 / (ds + R * (ct / x).ln()) - 273.15;
    tm.is_finite().then_some(tm)
}

#[derive(Debug, Clone, PartialEq)]
pub struct Primer {
    pub seq: Vec<u8>,
    pub tm: f64,
    pub gc: f64,
    /// Ends in G or C (helps the polymerase grip the 3' end).
    pub gc_clamp: bool,
}

impl Primer {
    /// Measure a primer someone already has, rather than growing a new one.
    /// `None` if its Tm can't be computed — anything but A/C/G/T in it.
    pub fn measure(seq: Vec<u8>, cond: TmConditions) -> Option<Self> {
        Self::new(seq, cond)
    }

    fn new(seq: Vec<u8>, cond: TmConditions) -> Option<Self> {
        let tm = tm(&seq, cond)?;
        let gc = dna::gc_fraction(&seq);
        let gc_clamp = matches!(seq.last(), Some(b'G' | b'C'));
        Some(Self { seq, tm, gc, gc_clamp })
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct PcrDesign {
    pub forward: Primer,
    pub reverse: Primer,
    pub product_len: usize,
}

/// Shortest primer (15..=35 nt) starting at the 5' end of `template` whose Tm reaches `target`.
pub fn grow_primer(template: &[u8], target: f64, cond: TmConditions) -> Option<Primer> {
    const MIN: usize = 15;
    const MAX: usize = 35;
    let mut best: Option<Primer> = None;
    for len in MIN..=MAX.min(template.len()) {
        let p = Primer::new(template[..len].to_vec(), cond)?;
        let reached = p.tm >= target;
        if best.as_ref().is_none_or(|b| (p.tm - target).abs() < (b.tm - target).abs()) {
            best = Some(p);
        }
        if reached {
            break;
        }
    }
    best
}

/// Design a primer pair that amplifies exactly `[start, end)` of the plasmid.
pub fn design_pcr(p: &Plasmid, start: usize, end: usize, target_tm: f64, cond: TmConditions) -> Option<PcrDesign> {
    let region = p.subseq(start, end);
    if region.len() < 40 {
        return None;
    }
    let forward = grow_primer(&region, target_tm, cond)?;
    let reverse = grow_primer(&dna::revcomp(&region), target_tm, cond)?;
    Some(PcrDesign { forward, reverse, product_len: region.len() })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BindingSite {
    /// Top-strand position of the primer footprint, half-open; may wrap.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    pub mismatches: usize,
}

/// Where does this primer anneal? The 3'-most `anchor` bases must match
/// exactly (polymerase needs a matched 3' end); the rest may have up to
/// `max_mismatches` mismatches.
pub fn find_binding_sites(p: &Plasmid, primer: &[u8], anchor: usize, max_mismatches: usize) -> Vec<BindingSite> {
    let primer = dna::clean(primer);
    let n = p.len();
    let m = primer.len();
    if m == 0 || m > n {
        return vec![];
    }
    let anchor = anchor.min(m);
    let last = if p.circular { n } else { n - m + 1 };
    let at = |i: usize| p.seq[i % n];
    let mut out = Vec::new();

    let rc = dna::revcomp(&primer);
    for pos in 0..last {
        // Forward: primer reads 5'->3' along the top strand; 3' end at pos+m-1.
        let mm_fwd = (0..m).filter(|&i| at(pos + i) != primer[i]).count();
        let anchor_ok_fwd = (m - anchor..m).all(|i| at(pos + i) == primer[i]);
        if anchor_ok_fwd && mm_fwd <= max_mismatches {
            out.push(BindingSite { start: pos, end: (pos + m) % n, strand: Strand::Forward, mismatches: mm_fwd });
        }
        // Reverse: primer anneals to the top strand, so the top strand reads revcomp(primer);
        // the primer's 3' end corresponds to the *left* end of the footprint.
        let mm_rev = (0..m).filter(|&i| at(pos + i) != rc[i]).count();
        let anchor_ok_rev = (0..anchor).all(|i| at(pos + i) == rc[i]);
        if anchor_ok_rev && mm_rev <= max_mismatches {
            out.push(BindingSite { start: pos, end: (pos + m) % n, strand: Strand::Reverse, mismatches: mm_rev });
        }
    }
    // Keep end in 1..=n (end <= start means wrapped), consistent with features.
    for s in &mut out {
        if s.end == 0 {
            s.end = n;
        }
    }
    out
}

/// Where a primer anneals when its 5' end need not match — a tailed primer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AnnealedSite {
    /// Top-strand position of the *annealed* footprint, half-open; may wrap.
    /// The tail is not part of it, because the tail is not on the template.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// How many 5' bases hang off the template. 0 means the whole primer sits
    /// down, which is what [`find_binding_sites`] finds.
    pub tail: usize,
}

/// SnapGene's own threshold for calling a stretch annealed
/// (`minContinuousMatchLen`), and a sensible floor: ten exact bases at the 3'
/// end is where a primer starts behaving like one.
pub const MIN_ANNEAL: usize = 10;

/// Where does this primer anneal, allowing a 5' tail?
///
/// A cloning primer usually carries bases that are *not* on the template — a
/// restriction site, a Gibson arm, a His tag — and anneals by its 3' end only.
/// [`find_binding_sites`] cannot express that: its footprint is always the
/// primer's whole length, so a tailed primer simply has no site. This walks the
/// 3' end back instead, and reports the longest exact match of at least
/// `min_anneal` bases at each position, with the footprint being the part that
/// is actually on the template.
///
/// Exact matches only. A mismatched base inside the annealed stretch ends it;
/// that is what "continuous match" means, and it keeps the answer something a
/// reader can trust rather than a guess about what might still prime.
pub fn find_annealed_sites(p: &Plasmid, primer: &[u8], min_anneal: usize) -> Vec<AnnealedSite> {
    let primer = dna::clean(primer);
    let (n, m) = (p.len(), primer.len());
    if m == 0 || n == 0 || min_anneal == 0 || min_anneal > m {
        return vec![];
    }
    let at = |i: usize| p.seq[i % n];
    let rc = dna::revcomp(&primer);
    let mut out: Vec<AnnealedSite> = Vec::new();

    // Both strands are walked from the primer's 3' end — the end that has to
    // match — until a base disagrees. That run is the annealed footprint, and
    // whatever is left over at the 5' end is the tail.
    for pos in 0..n {
        // Forward: the 3' end sits at the *right* of the footprint, so the run
        // grows leftwards from `pos` and the footprint is [pos-len+1, pos+1).
        // On a linear molecule it may not run off the left end.
        let room = if p.circular { m.min(n) } else { pos + 1 };
        let mut len = 0;
        while len < m.min(room) && at(pos + n - len) == primer[m - 1 - len] {
            len += 1;
        }
        if len >= min_anneal {
            out.push(AnnealedSite {
                start: (pos + n + 1 - len) % n,
                end: (pos + 1) % n,
                strand: Strand::Forward,
                tail: m - len,
            });
        }

        // Reverse: the primer anneals to the bottom strand, so the top strand
        // reads its reverse complement and the 3' end sits at the *left* of the
        // footprint: the run grows rightwards from `pos`, matching `rc`.
        let room = if p.circular { m.min(n) } else { n - pos };
        let mut len = 0;
        while len < m.min(room) && at(pos + len) == rc[len] {
            len += 1;
        }
        if len >= min_anneal {
            out.push(AnnealedSite {
                start: pos,
                end: (pos + len) % n,
                strand: Strand::Reverse,
                tail: m - len,
            });
        }
    }

    // Keep `end` in 1..=n, as features and `find_binding_sites` do.
    for s in &mut out {
        if s.end == 0 {
            s.end = n;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    /// A plasmid with no repeats, so every site below is the only one.
    fn tailed_template() -> Plasmid {
        Plasmid {
            name: "x".into(),
            description: String::new(),
            seq: b"ATGGCAACTTTCAGGTACCGATCCAAGTGCTTACGGACATCTGAGCCTTTGACAGTCCATG".to_vec(),
            circular: true,
            features: vec![],
        }
    }

    /// The point of the whole function: a primer carrying bases that are not
    /// on the template still has a site, and the site is the part that is.
    #[test]
    fn a_tailed_primer_anneals_by_its_three_prime_end() {
        let p = tailed_template();
        let anneal = p.seq[20..40].to_vec(); // 20 bases that are really there
        let tailed = [b"GCGGAATTCGC".as_slice(), &anneal].concat(); // + an EcoRI arm

        let plain = find_annealed_sites(&p, &anneal, MIN_ANNEAL);
        assert_eq!(plain.len(), 1, "{plain:?}");
        assert_eq!((plain[0].start, plain[0].end, plain[0].tail), (20, 40, 0));

        let hits = find_annealed_sites(&p, &tailed, MIN_ANNEAL);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = hits[0];
        assert_eq!(h.strand, Strand::Forward);
        // The footprint is the annealed 20, not the 31 bases of primer, and
        // the 11 that hang off are reported rather than silently included.
        assert_eq!((h.start, h.end, h.tail), (20, 40, 11));
        // And the old full-length search still finds nothing for it, which is
        // the gap this fills.
        assert!(find_binding_sites(&p, &tailed, tailed.len(), 0).is_empty());
    }

    /// The same primer on the other strand: the 3' end is the *left* end of
    /// the footprint there, which is the easiest thing to get backwards.
    #[test]
    fn a_tailed_reverse_primer_puts_its_tail_on_the_right_side() {
        let p = tailed_template();
        let anneal = dna::revcomp(&p.seq[20..40]);
        let tailed = [b"GCGGAATTCGC".as_slice(), &anneal].concat();

        let hits = find_annealed_sites(&p, &tailed, MIN_ANNEAL);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = hits[0];
        assert_eq!(h.strand, Strand::Reverse);
        assert_eq!((h.start, h.end, h.tail), (20, 40, 11));

        // Confirmed against the bases rather than the arithmetic: the
        // footprint read back off the template is what the primer's 3' end
        // anneals to.
        let footprint = &p.seq[h.start..h.end];
        assert_eq!(dna::revcomp(footprint), tailed[h.tail..]);
    }

    /// A mismatch inside the annealed stretch ends it — "continuous match"
    /// means continuous.
    #[test]
    fn a_mismatch_shortens_the_footprint_to_the_matching_end() {
        let p = tailed_template();
        let mut primer = p.seq[20..40].to_vec();
        // Break base 5 from the 5' end: the 3'-most 14 still match.
        primer[5] ^= 0b0000_0100;
        let hits = find_annealed_sites(&p, &primer, MIN_ANNEAL);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!((hits[0].start, hits[0].end, hits[0].tail), (26, 40, 6));

        // Break the 3'-most base instead and the site goes entirely: a primer
        // that cannot prime is not a site.
        let mut dead = p.seq[20..40].to_vec();
        let last = dead.len() - 1;
        dead[last] ^= 0b0000_0100;
        assert!(find_annealed_sites(&p, &dead, MIN_ANNEAL).is_empty());
    }

    /// Short of the threshold, nothing is claimed: ten bases of coincidence
    /// in a plasmid is not a binding site.
    #[test]
    fn a_run_shorter_than_the_threshold_is_not_a_site() {
        let p = tailed_template();
        // The filler must not match the template base just before the run, or
        // it extends it: `T` here did, and the nine-base case found a site.
        assert_eq!(p.seq[30], b'T');
        let nine = [b"GGGGGGGGGGGG".as_slice(), &p.seq[31..40]].concat();
        assert!(find_annealed_sites(&p, &nine, MIN_ANNEAL).is_empty());
        let ten = [b"GGGGGGGGGGGG".as_slice(), &p.seq[30..40]].concat();
        let hits = find_annealed_sites(&p, &ten, MIN_ANNEAL);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!((hits[0].start, hits[0].end, hits[0].tail), (30, 40, 12));
    }

    /// A linear molecule has no bases before its start or past its end, so a
    /// footprint can't run off either edge; a circular one wraps.
    #[test]
    fn the_ends_of_a_linear_molecule_are_ends() {
        let mut p = tailed_template();
        let over_origin = [&p.seq[55..], &p.seq[..6]].concat(); // 12 bases, wrapping

        let circular = find_annealed_sites(&p, &over_origin, MIN_ANNEAL);
        assert_eq!(circular.len(), 1, "{circular:?}");
        assert_eq!((circular[0].start, circular[0].end, circular[0].tail), (55, 6, 0));

        p.circular = false;
        assert!(
            find_annealed_sites(&p, &over_origin, MIN_ANNEAL).is_empty(),
            "a linear molecule has no sequence across its ends"
        );
    }

    /// Everything the exact full-length search finds, this finds too, with no
    /// tail — the new search is a superset, so nothing that worked is lost.
    #[test]
    fn it_finds_everything_the_exact_search_does() {
        let p = tailed_template();
        for (start, end) in [(0, 20), (12, 32), (41, 61), (55, 6)] {
            let seq: Vec<u8> = if start < end {
                p.seq[start..end].to_vec()
            } else {
                [&p.seq[start..], &p.seq[..end]].concat()
            };
            for seq in [seq.clone(), dna::revcomp(&seq)] {
                let exact = find_binding_sites(&p, &seq, seq.len(), 0);
                let annealed = find_annealed_sites(&p, &seq, MIN_ANNEAL);
                for e in &exact {
                    assert!(
                        annealed.iter().any(|a| a.start == e.start && a.end == e.end
                            && a.strand == e.strand && a.tail == 0),
                        "exact site {e:?} missing from {annealed:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn tm_reference_values() {
        // Independent reference: Biopython 1.88
        //   Tm_NN(s, nn_table=DNA_NN3, Na=50, K=0, Tris=0, Mg=0, dNTPs=0,
        //         dnac1=125, dnac2=125, saltcorr=5)
        // = SantaLucia 1998 table + salt correction, effective [strand] 62.5 nM (= 250 nM / 4).
        let c = TmConditions::default();
        for (s, want) in [
            ("GTAAAACGACGGCCAGT", 51.67),    // M13 fwd (-20)
            ("TAATACGACTCACTATAGGG", 46.78), // T7 promoter
            ("CAGGAAACAGCTATGAC", 46.09),    // M13 rev
            ("ATGCGTACGTTAGC", 43.68),
        ] {
            let got = tm(s.as_bytes(), c).unwrap();
            assert!(close(got, want, 0.05), "{s}: got {got:.2}, Biopython {want}");
        }
        let m13f = tm(b"GTAAAACGACGGCCAGT", c).unwrap();
        // Longer / more GC => hotter.
        assert!(tm(b"GCGCGCGCGCGCGCGCGCGC", c).unwrap() > tm(b"ATATATATATATATATATAT", c).unwrap() + 30.0);
        // More salt stabilises the duplex.
        let hi = TmConditions { na_mm: 200.0, ..c };
        assert!(tm(b"GTAAAACGACGGCCAGT", hi).unwrap() > m13f);
        assert_eq!(tm(b"ACGN", c), None);
    }

    #[test]
    fn pcr_design_brackets_region() {
        let data = include_bytes!("../../samples/pUC19.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        let d = design_pcr(&p, 100, 900, 60.0, TmConditions::default()).unwrap();
        assert_eq!(d.product_len, 800);
        assert!(d.forward.seq.len() >= 15 && d.reverse.seq.len() >= 15);
        assert!(close(d.forward.tm, 60.0, 4.0) && close(d.reverse.tm, 60.0, 4.0), "{d:?}");
        // The designed primers must bind where we designed them.
        let f = find_binding_sites(&p, &d.forward.seq, 15, 0);
        let r = find_binding_sites(&p, &d.reverse.seq, 15, 0);
        assert!(f.iter().any(|s| s.start == 100 && s.strand == Strand::Forward));
        assert!(r.iter().any(|s| s.end == 900 && s.strand == Strand::Reverse));
    }

    #[test]
    fn m13_primers_bind_puc19() {
        let data = include_bytes!("../../samples/pUC19.gb");
        let p = Plasmid::parse(data, "x").unwrap();
        // Classic sequencing primers flanking the pUC19 MCS: each binds once, on opposite strands.
        let f = find_binding_sites(&p, b"GTAAAACGACGGCCAGT", 15, 0);
        let r = find_binding_sites(&p, b"CAGGAAACAGCTATGAC", 15, 0);
        assert_eq!(f.len(), 1);
        assert_eq!(r.len(), 1);
        assert_ne!(f[0].strand, r[0].strand);
    }
}
