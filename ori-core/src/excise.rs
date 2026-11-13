//! "How do I cut this out?" — the digest that releases a region intact.
//!
//! The question every subcloning session opens with. You have a gene on a
//! plasmid and you want it on a fragment: which enzymes cut either side of it
//! and nowhere inside it, and how much extra DNA comes along?
//!
//! An [`Excision`] is deliberately a *two-cut* digest: either two enzymes
//! cutting once each, or one enzyme cutting twice. That is what makes the
//! answer usable without further thought — the digest gives exactly two
//! fragments, one of them is the one you want, and the gel tells you which.
//! An enzyme that would cut a third time somewhere is not offered, because
//! then "take the big band" stops being instructions.
//!
//! A cut exactly on the region's boundary is allowed, and is the ideal: it
//! means no extra bases on that side.

use crate::enzymes::{CutSite, Enzyme};
use crate::plasmid::{Plasmid, region_len};

/// How many to return. Beyond a couple of dozen this is a catalogue, not an
/// answer.
pub const MAX_EXCISIONS: usize = 24;

/// A digest that releases `[start, end)` on a single fragment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Excision {
    /// The enzyme cutting at the released fragment's start.
    pub left: &'static Enzyme,
    /// The enzyme cutting at its end. The same enzyme when one cuts twice.
    pub right: &'static Enzyme,
    pub left_cut: usize,
    pub right_cut: usize,
    /// Length of the released fragment, `[left_cut, right_cut)`.
    pub len: usize,
    /// Extra bases carried along before the region...
    pub left_pad: usize,
    /// ...and after it.
    pub right_pad: usize,
}

impl Excision {
    /// Bases carried along that you didn't ask for.
    pub fn pad(&self) -> usize {
        self.left_pad + self.right_pad
    }

    /// One enzyme cutting twice, so a single digest does it.
    pub fn single_enzyme(&self) -> bool {
        self.left.name == self.right.name
    }

    /// The enzymes to digest with, for a chip or a digest set.
    pub fn enzymes(&self) -> Vec<&'static str> {
        if self.single_enzyme() { vec![self.left.name] } else { vec![self.left.name, self.right.name] }
    }
}

/// Every two-cut digest that releases `[start, end)` whole, tightest first.
///
/// `sites` is the enzyme/cut-site table the caller already has — Ori's app
/// memoises one — so nothing is searched for twice.
///
/// On a linear molecule the sequence's own ends are not treated as cuts, so a
/// region running to an end needs an enzyme beyond it like any other.
pub fn excisions(
    p: &Plasmid,
    sites: &[(&'static Enzyme, Vec<CutSite>)],
    start: usize,
    end: usize,
) -> Vec<Excision> {
    let n = p.len();
    let len = p.region_len(start, end);
    if n == 0 || len == 0 || len >= n {
        return vec![];
    }
    // A cut strictly inside the region would go through what we're releasing.
    let offset = |cut: usize| (cut + n - start % n.max(1)) % n;
    let inside = |cut: usize| {
        let off = offset(cut);
        off > 0 && off < len
    };

    // Enzymes that can take part: one or two cuts in the whole molecule, none
    // of them inside the region.
    let usable: Vec<(&'static Enzyme, Vec<usize>)> = sites
        .iter()
        .filter_map(|(e, cuts)| {
            let mut pos: Vec<usize> = cuts.iter().map(|c| c.cut).collect();
            pos.sort_unstable();
            pos.dedup();
            (matches!(pos.len(), 1 | 2) && !pos.iter().any(|&c| inside(c))).then_some((*e, pos))
        })
        .collect();

    // The released fragment runs from one cut to the other; which way round
    // depends on where the region sits, so both are tried and at most one fits.
    let mut out = Vec::new();
    let mut consider = |a: (&'static Enzyme, usize), b: (&'static Enzyme, usize)| {
        for ((le, lc), (re, rc)) in [(a, b), (b, a)] {
            if lc == rc {
                continue;
            }
            let frag_len = if p.circular {
                region_len(n, true, lc, rc)
            } else if lc < rc {
                rc - lc
            } else {
                continue;
            };
            let off = if p.circular { (start + n - lc) % n } else { start.saturating_sub(lc) };
            if !p.circular && start < lc {
                continue;
            }
            if off + len > frag_len {
                continue; // the region doesn't fit in this arc
            }
            out.push(Excision {
                left: le,
                right: re,
                left_cut: lc,
                right_cut: rc,
                len: frag_len,
                left_pad: off,
                right_pad: frag_len - off - len,
            });
        }
    };

    for (i, (e, cuts)) in usable.iter().enumerate() {
        // One enzyme cutting twice does it on its own.
        if cuts.len() == 2 {
            consider((e, cuts[0]), (e, cuts[1]));
        }
        // Two single-cutters, one either side.
        if cuts.len() == 1 {
            for (f, other) in usable.iter().skip(i + 1) {
                if other.len() == 1 {
                    consider((e, cuts[0]), (f, other[0]));
                }
            }
        }
    }

    // Tightest first; a single-enzyme digest breaks a tie, then names, so the
    // same question always gets the same answer in the same order.
    out.sort_by(|x, y| {
        x.pad()
            .cmp(&y.pad())
            .then_with(|| y.single_enzyme().cmp(&x.single_enzyme()))
            .then_with(|| (x.left.name, x.right.name).cmp(&(y.left.name, y.right.name)))
    });
    out.truncate(MAX_EXCISIONS);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::digest;
    use crate::enzymes;

    fn load(data: &[u8]) -> Plasmid {
        Plasmid::parse(data, "x").unwrap()
    }

    /// Every excision really is a two-fragment digest with the region on one
    /// of them — checked against the digest code, not against this module's
    /// own arithmetic.
    fn check(p: &Plasmid, start: usize, end: usize, x: &Excision) {
        let d = digest::digest(p, &x.enzymes().iter().filter_map(|n| Enzyme::by_name(n)).collect::<Vec<_>>());
        assert_eq!(d.fragments.len(), 2, "{x:?} gave {:?}", d.fragments);
        let frag = d
            .fragments
            .iter()
            .find(|f| f.start == x.left_cut && f.end == x.right_cut)
            .unwrap_or_else(|| panic!("{x:?} not among {:?}", d.fragments));
        assert_eq!(frag.len, x.len);
        // The region, with its pads, is exactly the fragment.
        assert_eq!(x.left_pad + p.region_len(start, end) + x.right_pad, x.len);
        // And the region's bases really are on it.
        let on_fragment = p.subseq(frag.start, frag.end);
        let region = p.subseq(start, end);
        assert!(
            on_fragment.windows(region.len()).any(|w| w == region.as_slice()),
            "{x:?}: region not on the released fragment"
        );
    }

    #[test]
    fn the_puc19_mcs_comes_out_between_its_flanking_cutters() {
        let p = load(include_bytes!("../../samples/pUC19.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        // A stretch inside the MCS: the classic EcoRI/HindIII drop-out.
        let lacz = p.features.iter().find(|f| f.label.contains("lacZ")).map(|f| (f.start, f.end));
        let (start, end) = lacz.unwrap_or((400, 450));
        let out = excisions(&p, &sites, start, end);
        assert!(!out.is_empty());
        for x in &out {
            check(&p, start, end, x);
        }
        // Tightest first.
        assert!(out.windows(2).all(|w| w[0].pad() <= w[1].pad()));
        // The MCS is flanked by ten unique cutters, so several pairs work.
        assert!(out.len() > 3, "{out:?}");
    }

    #[test]
    fn a_region_with_a_site_in_it_rules_that_enzyme_out() {
        let p = load(include_bytes!("../../samples/pUC19.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        let ecori = enzymes::find_sites(&p.seq, p.circular, Enzyme::by_name("EcoRI").unwrap());
        assert_eq!(ecori.len(), 1);
        let cut = ecori[0].cut;
        // A region that contains EcoRI's only cut, well inside it.
        let (start, end) = (cut - 100, cut + 100);
        let out = excisions(&p, &sites, start, end);
        assert!(out.iter().all(|x| x.left.name != "EcoRI" && x.right.name != "EcoRI"), "{out:?}");
        for x in &out {
            check(&p, start, end, x);
            // Nothing offered cuts inside the region.
            for name in x.enzymes() {
                let e = Enzyme::by_name(name).unwrap();
                for s in enzymes::find_sites(&p.seq, p.circular, e) {
                    let off = (s.cut + p.len() - start) % p.len();
                    assert!(off == 0 || off >= 200, "{name} cuts inside the region");
                }
            }
        }
    }

    #[test]
    fn a_boundary_cut_is_the_ideal_and_reads_as_no_padding() {
        let p = load(include_bytes!("../../samples/pUC19.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        let ecori = enzymes::find_sites(&p.seq, p.circular, Enzyme::by_name("EcoRI").unwrap())[0].cut;
        let hindiii = enzymes::find_sites(&p.seq, p.circular, Enzyme::by_name("HindIII").unwrap())[0].cut;
        // Ask for exactly the stretch between the two cuts.
        let (start, end) = (hindiii.min(ecori), hindiii.max(ecori));
        let out = excisions(&p, &sites, start, end);
        let exact = out.iter().find(|x| x.pad() == 0).expect("an exact excision exists");
        assert_eq!(exact.len, end - start);
        assert_eq!((exact.left_pad, exact.right_pad), (0, 0));
        check(&p, start, end, exact);
        // It is first, being the tightest possible.
        assert_eq!(out[0].pad(), 0);
    }

    #[test]
    fn excising_a_gene_from_pbr322() {
        let p = load(include_bytes!("../../samples/pBR322.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        let tet = p.features.iter().find(|f| f.kind == "CDS" && f.label == "tet").unwrap();
        let out = excisions(&p, &sites, tet.start, tet.end);
        assert!(!out.is_empty(), "nothing releases tet");
        for x in &out {
            check(&p, tet.start, tet.end, x);
            assert!(x.len >= p.region_len(tet.start, tet.end));
        }
        // A single enzyme cutting twice is reported as one enzyme, not a pair.
        for x in out.iter().filter(|x| x.single_enzyme()) {
            assert_eq!(x.enzymes().len(), 1);
        }
    }

    #[test]
    fn nothing_silly_is_returned() {
        let p = load(include_bytes!("../../samples/pUC19.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        // A region that is the whole molecule, or none of it.
        assert!(excisions(&p, &sites, 0, 0).is_empty());
        assert!(excisions(&p, &sites, 10, 10).is_empty());
        // A linear molecule with one site each side, and one with none.
        let lin = Plasmid {
            name: "lin".into(),
            description: String::new(),
            seq: b"AAGAATTCAAAAAAAAAAAAAAAAAAGGATCCAA".to_vec(),
            circular: false,
            features: vec![],
        };
        let lsites = enzymes::find_all(&lin.seq, false);
        let out = excisions(&lin, &lsites, 12, 20);
        assert_eq!(out.len(), 1);
        // `left` is the enzyme at the fragment's start, so EcoRI (cutting at
        // 3) leads and BamHI (at 27) closes.
        assert_eq!((out[0].left.name, out[0].right.name), ("EcoRI", "BamHI"));
        // EcoRI cuts at 3, BamHI at 27: the fragment is [3, 27).
        assert_eq!((out[0].left_cut, out[0].right_cut, out[0].len), (3, 27, 24));
        assert_eq!((out[0].left_pad, out[0].right_pad), (9, 7));
        // A region beyond the last site has nothing to its right.
        assert!(excisions(&lin, &lsites, 30, 34).is_empty());
    }
}
