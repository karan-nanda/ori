//! Restriction enzymes and site finding.
//!
//! Cut positions follow REBASE convention: `cut_top` / `cut_bottom` are
//! offsets from the 5' end of the recognition site, on the top strand
//! coordinate axis. EcoRI G^AATTC_G => top 1, bottom 5 (4 nt 5' overhang).
//! Type IIS enzymes cut outside their site: BsaI GGTCTC(1/5) => 7 / 11.

use crate::dna;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Enzyme {
    pub name: &'static str,
    pub site: &'static str,
    pub cut_top: i32,
    pub cut_bottom: i32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Overhang {
    Blunt,
    FivePrime(u32),
    ThreePrime(u32),
}

impl Enzyme {
    pub fn overhang(&self) -> Overhang {
        match self.cut_bottom - self.cut_top {
            0 => Overhang::Blunt,
            d if d > 0 => Overhang::FivePrime(d as u32),
            d => Overhang::ThreePrime((-d) as u32),
        }
    }

    pub fn is_palindromic(&self) -> bool {
        dna::revcomp(self.site.as_bytes()) == self.site.as_bytes()
    }

    pub fn by_name(name: &str) -> Option<&'static Enzyme> {
        ENZYMES.iter().find(|e| e.name.eq_ignore_ascii_case(name))
    }
}

const fn e(name: &'static str, site: &'static str, cut_top: i32, cut_bottom: i32) -> Enzyme {
    Enzyme { name, site, cut_top, cut_bottom }
}

/// Commonly used commercial enzymes (NEB catalogue staples).
pub static ENZYMES: &[Enzyme] = &[
    e("AatII", "GACGTC", 5, 1),
    // The 5' half of the GTAC pair: Acc65I and KpnI read the same site and
    // leave the same four letters at opposite ends of the strands, so their
    // fragments look compatible on paper and will not ligate.
    e("Acc65I", "GGTACC", 1, 5),
    e("AgeI", "ACCGGT", 1, 5),
    e("ApaI", "GGGCCC", 5, 1),
    e("AscI", "GGCGCGCC", 2, 6),
    e("AvrII", "CCTAGG", 1, 5),
    e("BamHI", "GGATCC", 1, 5),
    e("BbsI", "GAAGAC", 8, 12),
    e("BglII", "AGATCT", 1, 5),
    e("BsaI", "GGTCTC", 7, 11),
    e("BsiWI", "CGTACG", 1, 5),
    e("BsmBI", "CGTCTC", 7, 11),
    e("BspHI", "TCATGA", 1, 5),
    e("BsrGI", "TGTACA", 1, 5),
    e("BstBI", "TTCGAA", 2, 4),
    e("ClaI", "ATCGAT", 2, 4),
    e("DraI", "TTTAAA", 3, 3),
    e("EcoRI", "GAATTC", 1, 5),
    e("EcoRV", "GATATC", 3, 3),
    e("FseI", "GGCCGGCC", 6, 2),
    e("HindIII", "AAGCTT", 1, 5),
    e("HpaI", "GTTAAC", 3, 3),
    e("KpnI", "GGTACC", 5, 1),
    e("MfeI", "CAATTG", 1, 5),
    e("MluI", "ACGCGT", 1, 5),
    e("MscI", "TGGCCA", 3, 3),
    e("NcoI", "CCATGG", 1, 5),
    e("NdeI", "CATATG", 2, 4),
    e("NheI", "GCTAGC", 1, 5),
    e("NotI", "GCGGCCGC", 2, 6),
    e("NruI", "TCGCGA", 3, 3),
    e("NsiI", "ATGCAT", 5, 1),
    e("PacI", "TTAATTAA", 5, 3),
    e("PmeI", "GTTTAAAC", 4, 4),
    e("PstI", "CTGCAG", 5, 1),
    e("PvuI", "CGATCG", 4, 2),
    e("PvuII", "CAGCTG", 3, 3),
    e("SacI", "GAGCTC", 5, 1),
    e("SacII", "CCGCGG", 4, 2),
    e("SalI", "GTCGAC", 1, 5),
    e("SapI", "GCTCTTC", 8, 11),
    e("SbfI", "CCTGCAGG", 6, 2),
    e("ScaI", "AGTACT", 3, 3),
    e("SfiI", "GGCCNNNNNGGCC", 8, 5),
    e("SmaI", "CCCGGG", 3, 3),
    e("SpeI", "ACTAGT", 1, 5),
    e("SphI", "GCATGC", 5, 1),
    e("StuI", "AGGCCT", 3, 3),
    e("SwaI", "ATTTAAAT", 4, 4),
    e("XbaI", "TCTAGA", 1, 5),
    e("XhoI", "CTCGAG", 1, 5),
    e("XmaI", "CCCGGG", 1, 5),
    e("XmnI", "GAANNNNTTC", 5, 5),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CutSite {
    pub enzyme: &'static Enzyme,
    /// Start of the recognition site on the top strand.
    pub site_start: usize,
    /// Top-strand cut position (a gap between bases, 0..len).
    pub cut: usize,
    /// True if the site was found on the bottom strand (non-palindromic only).
    pub reverse: bool,
}

fn matches_at(seq: &[u8], n: usize, pos: usize, pattern: &[u8]) -> bool {
    pattern.iter().enumerate().all(|(i, &p)| dna::iupac_matches(p, seq[(pos + i) % n]))
}

/// Find every site of `enzyme`. Circular sequences are searched through the
/// origin, and cut positions outside the sequence wrap (circular) or are
/// dropped (linear).
pub fn find_sites(seq: &[u8], circular: bool, enzyme: &'static Enzyme) -> Vec<CutSite> {
    let n = seq.len();
    let site = enzyme.site.as_bytes();
    let m = site.len();
    if n < m {
        return vec![];
    }
    let last_start = if circular { n } else { n - m + 1 };
    let rc_site = dna::revcomp(site);
    let palindromic = rc_site == site;

    let place = |cut: i64| -> Option<usize> {
        if circular {
            Some(cut.rem_euclid(n as i64) as usize)
        } else if (0..=n as i64).contains(&cut) {
            Some(cut as usize)
        } else {
            None
        }
    };

    let mut out = Vec::new();
    for pos in 0..last_start {
        if matches_at(seq, n, pos, site)
            && let Some(cut) = place(pos as i64 + enzyme.cut_top as i64) {
                out.push(CutSite { enzyme, site_start: pos, cut, reverse: false });
            }
        if !palindromic && matches_at(seq, n, pos, &rc_site) {
            // Mirror the cut: bottom-strand enzyme's top cut is at site_end - cut_bottom.
            if let Some(cut) = place(pos as i64 + m as i64 - enzyme.cut_bottom as i64) {
                out.push(CutSite { enzyme, site_start: pos, cut, reverse: true });
            }
        }
    }
    out
}

/// Sites for every enzyme in the catalogue, grouped by enzyme.
pub fn find_all(seq: &[u8], circular: bool) -> Vec<(&'static Enzyme, Vec<CutSite>)> {
    ENZYMES.iter().map(|e| (e, find_sites(seq, circular, e))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalogue_is_consistent() {
        for e in ENZYMES {
            assert!(e.site.bytes().all(|b| b"ACGTN".contains(&b)), "{}", e.name);
            assert!(Enzyme::by_name(e.name).is_some());
        }
        assert_eq!(Enzyme::by_name("ecori").unwrap().overhang(), Overhang::FivePrime(4));
        assert_eq!(Enzyme::by_name("PstI").unwrap().overhang(), Overhang::ThreePrime(4));
        assert_eq!(Enzyme::by_name("EcoRV").unwrap().overhang(), Overhang::Blunt);
        assert!(!Enzyme::by_name("BsaI").unwrap().is_palindromic());
    }

    #[test]
    fn ecori_linear() {
        let ecori = Enzyme::by_name("EcoRI").unwrap();
        let s = find_sites(b"AAGAATTCAAGAATTC", false, ecori);
        assert_eq!(s.iter().map(|c| c.cut).collect::<Vec<_>>(), vec![3, 11]);
    }

    #[test]
    fn site_across_origin() {
        let ecori = Enzyme::by_name("EcoRI").unwrap();
        // "TTC....GAA" circularly reads GAATTC across the origin.
        let seq = b"TTCAAAAAAAGAA";
        assert!(find_sites(seq, false, ecori).is_empty());
        let s = find_sites(seq, true, ecori);
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].site_start, s[0].cut), (10, 11));
    }

    #[test]
    fn type_iis_both_orientations() {
        let bsai = Enzyme::by_name("BsaI").unwrap();
        // Forward site at 0: GGTCTC N ^NNNN  -> cut at 7.
        let fwd = b"GGTCTCAGCTAAAAAAAAAAAAAAAAAA";
        let s = find_sites(fwd, false, bsai);
        assert_eq!((s.len(), s[0].cut, s[0].reverse), (1, 7, false));

        // Reverse complement of the same DNA: site appears as GAGACC. Its
        // top strand is the old bottom strand, so the top cut is the mirror
        // of the old *bottom* cut (11), i.e. len - 11.
        let rc = dna::revcomp(fwd);
        let s = find_sites(&rc, false, bsai);
        assert_eq!((s.len(), s[0].reverse), (1, true));
        assert_eq!(s[0].cut, rc.len() - 11);
    }

    #[test]
    fn iupac_site() {
        let sfi = Enzyme::by_name("SfiI").unwrap();
        let s = find_sites(b"TTGGCCAAAAAGGCCTT", false, sfi);
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].cut, 2 + 8);
    }

    #[test]
    fn puc19_unique_mcs_cutters() {
        // pUC19 MCS: HindIII-SphI-PstI-SalI-XbaI-BamHI-SmaI-KpnI-SacI-EcoRI, each a single cutter.
        let data = include_bytes!("../../samples/pUC19.gb");
        let p = crate::plasmid::Plasmid::parse(data, "x").unwrap();
        for name in ["HindIII", "SphI", "PstI", "SalI", "XbaI", "BamHI", "SmaI", "KpnI", "SacI", "EcoRI"] {
            let n = find_sites(&p.seq, p.circular, Enzyme::by_name(name).unwrap()).len();
            assert_eq!(n, 1, "{name} should cut pUC19 once, cut {n} times");
        }
    }
}
