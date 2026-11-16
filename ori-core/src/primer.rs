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

fn terminal(b: u8) -> (f64, f64) {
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
    let self_comp = dna::revcomp(&seq) == seq;
    let x = if self_comp {
        ds += -1.4;
        1.0
    } else {
        4.0
    };
    // Salt correction on entropy (SantaLucia 1998).
    ds += 0.368 * (seq.len() - 1) as f64 * (cond.na_mm / 1000.0).ln();
    let ct = cond.primer_nm * 1e-9;
    const R: f64 = 1.987;
    Some(dh * 1000.0 / (ds + R * (ct / x).ln()) - 273.15)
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

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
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
