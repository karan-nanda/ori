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
    /// The one enzyme of its cut behaviour that Ori *offers*.
    ///
    /// Most enzymes are interchangeable with another: 611 names cover 249
    /// distinct behaviours, and GATC is read by eight of them. A ranked
    /// suggestion that listed all eight would be giving the same answer
    /// eight times, which is worse than a short catalogue. So suggestions
    /// iterate [`prototypes`], while every name stays in [`ENZYMES`] and
    /// findable by [`Enzyme::by_name`] — somebody who owns DpnII and not
    /// MboI still has to be able to see where it cuts.
    pub prototype: bool,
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

    /// Would these two leave exactly the same cut, in the same place, with
    /// the same ends? Then owning either one does the same job.
    ///
    /// Compared on the site and both offsets rather than on a list of
    /// isoschizomers, so KpnI and Acc65I come out *different* — they read the
    /// same six bases and leave the same four letters at opposite ends of the
    /// strands, which is the trap `ligate.rs` exists to catch.
    pub fn same_cut(&self, other: &Enzyme) -> bool {
        self.site == other.site
            && self.cut_top == other.cut_top
            && self.cut_bottom == other.cut_bottom
    }
}

/// One enzyme per cut behaviour: what to iterate when *offering* enzymes.
///
/// 249 of the 611, so a ranked list says each thing once. Use [`ENZYMES`]
/// when the question is "where does this cut", and this when the question is
/// "what should I use".
pub fn prototypes() -> impl Iterator<Item = &'static Enzyme> {
    ENZYMES.iter().filter(|e| e.prototype)
}

/// The other enzymes that would do exactly the same job as this one.
///
/// What a suggestion shows beside its prototype, so somebody who has BstI in
/// the freezer and not BamHI can see that it serves.
pub fn alternatives(enzyme: &Enzyme) -> Vec<&'static Enzyme> {
    ENZYMES.iter().filter(|e| e.name != enzyme.name && e.same_cut(enzyme)).collect()
}

pub(crate) const fn e(
    name: &'static str,
    site: &'static str,
    cut_top: i32,
    cut_bottom: i32,
    prototype: bool,
) -> Enzyme {
    Enzyme { name, site, cut_top, cut_bottom, prototype }
}

/// Every enzyme Ori knows, from REBASE — see [`crate::enzyme_table`], which
/// is generated. 611 of them: the commercially available ones with a single
/// pair of cut positions.
pub use crate::enzyme_table::ENZYMES;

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
///
/// Searched once per *behaviour* rather than once per name: 611 enzymes are
/// 249 distinct site-and-offset combinations, so two in three of the searches
/// would be repeats of one already done. The result is the same list, with
/// every name in it.
pub fn find_all(seq: &[u8], circular: bool) -> Vec<(&'static Enzyme, Vec<CutSite>)> {
    let mut done: Vec<(&'static Enzyme, Vec<CutSite>)> = Vec::with_capacity(256);
    let mut out = Vec::with_capacity(ENZYMES.len());
    for enzyme in ENZYMES {
        match done.iter().find(|(d, _)| d.same_cut(enzyme)) {
            // The same cut, so the same positions — but each site has to name
            // the enzyme it was found for, or a caller cannot tell them apart.
            Some((_, sites)) => {
                out.push((enzyme, sites.iter().map(|s| CutSite { enzyme, ..*s }).collect()));
            }
            None => {
                let sites = find_sites(seq, circular, enzyme);
                done.push((enzyme, sites.clone()));
                out.push((enzyme, sites));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every site has to be in the alphabet [`dna::iupac_matches`] knows, or
    /// the enzyme silently never cuts: an unknown symbol masks to zero and
    /// matches no base at all. 52 of the sites use a code beyond N (CASTG,
    /// ACRYGT), which is the whole reason this is not a check for `ACGTN`.
    #[test]
    fn catalogue_is_consistent() {
        for e in ENZYMES {
            assert!(
                e.site.bytes().all(|b| b"ACGTRYSWKMBDHVN".contains(&b)),
                "{} has {} outside the IUPAC alphabet",
                e.name,
                e.site
            );
            assert!(Enzyme::by_name(e.name).is_some());
            // An offset outside the site plus its reach would place cuts
            // nowhere near the enzyme, and is the shape a transcription error
            // takes. The widest real reach is ~20 bases past the site.
            assert!(
                e.cut_top >= 0 && e.cut_top <= e.site.len() as i32 + 25,
                "{} cuts at {}, which is not near its site",
                e.name,
                e.cut_top
            );
        }
        assert!(ENZYMES.len() > 600, "the generated table is {} long", ENZYMES.len());
        assert_eq!(Enzyme::by_name("ecori").unwrap().overhang(), Overhang::FivePrime(4));
        assert_eq!(Enzyme::by_name("PstI").unwrap().overhang(), Overhang::ThreePrime(4));
        assert_eq!(Enzyme::by_name("EcoRV").unwrap().overhang(), Overhang::Blunt);
        assert!(!Enzyme::by_name("BsaI").unwrap().is_palindromic());
    }

    /// Exactly one enzyme per cut behaviour is offered — no behaviour with
    /// none (an enzyme that exists but is never suggested) and none with two
    /// (the same answer given twice).
    #[test]
    fn every_cut_behaviour_is_offered_exactly_once() {
        let mut behaviours: Vec<&'static Enzyme> = Vec::new();
        for e in ENZYMES {
            if !behaviours.iter().any(|b| b.same_cut(e)) {
                behaviours.push(e);
            }
        }
        for b in &behaviours {
            let protos = ENZYMES.iter().filter(|e| e.same_cut(b) && e.prototype).count();
            assert_eq!(protos, 1, "{} ({}) has {protos} prototypes", b.name, b.site);
        }
        assert_eq!(prototypes().count(), behaviours.len());
        assert!(prototypes().count() < ENZYMES.len(), "nothing is being de-duplicated");
    }

    /// The names people have on the bench are the ones offered, not whichever
    /// isoschizomer sorts first.
    #[test]
    fn the_everyday_enzymes_are_the_ones_offered() {
        for name in ["EcoRI", "BamHI", "HindIII", "BsaI", "NotI", "XhoI", "MboI", "ClaI"] {
            let e = Enzyme::by_name(name).unwrap();
            assert!(e.prototype, "{name} is not the one offered for {}", e.site);
        }
        // And the ones it stands in for are still findable, which is the
        // point of keeping them: somebody owns DpnII and not MboI. (Not every
        // staple has an isoschizomer that anybody sells — BamHI has none in
        // here — so this is asked of one that does.)
        let mbo = Enzyme::by_name("MboI").unwrap();
        let others = alternatives(mbo);
        assert!(others.len() >= 2, "MboI stands in for DpnII and Sau3AI at least");
        assert!(others.iter().all(|e| e.same_cut(mbo) && !e.prototype));
        assert!(!others.iter().any(|e| e.name == "MboI"), "never itself");
        for name in ["DpnII", "Sau3AI"] {
            let e = Enzyme::by_name(name).expect("still in the catalogue");
            assert!(others.iter().any(|o| o.name == name), "{name} is not offered as an option");
            // Findable by name, with sites of its own, which is what somebody
            // holding that tube needs.
            assert!(e.same_cut(mbo));
        }
    }

    /// The GTAC trap, as a property of the data rather than a comment: these
    /// two read the same six bases and are *not* interchangeable, so neither
    /// stands in for the other and both are offered.
    #[test]
    fn kpni_and_acc65i_are_two_behaviours_not_one() {
        let kpn = Enzyme::by_name("KpnI").unwrap();
        let acc = Enzyme::by_name("Acc65I").unwrap();
        assert_eq!(kpn.site, acc.site);
        assert!(!kpn.same_cut(acc));
        assert!(kpn.prototype && acc.prototype);
        assert!(!alternatives(kpn).iter().any(|e| e.name == "Acc65I"));
    }

    /// `find_all` searches once per behaviour and copies the result to the
    /// other names. That is only sound if it gives what searching each
    /// enzyme separately would, every site named for its own enzyme.
    #[test]
    fn searching_once_per_behaviour_gives_what_searching_each_would() {
        let data = include_bytes!("../../samples/pBR322.gb");
        let p = crate::plasmid::Plasmid::parse(data, "x").unwrap();
        let all = find_all(&p.seq, p.circular);
        assert_eq!(all.len(), ENZYMES.len());
        let mut shared = 0;
        for (e, sites) in &all {
            assert_eq!(*sites, find_sites(&p.seq, p.circular, e), "{}", e.name);
            assert!(sites.iter().all(|s| s.enzyme.name == e.name), "{} named wrongly", e.name);
            if !e.prototype && !sites.is_empty() {
                shared += 1;
            }
        }
        assert!(shared > 0, "no result was shared, so the grouping proved nothing");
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
