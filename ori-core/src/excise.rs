//! "How do I cut this out?" — the digest that releases a region intact.
//!
//! The question every subcloning session opens with. You have a gene on a
//! plasmid and you want it on a fragment: which enzymes cut either side of it
//! and nowhere inside it, and how much extra DNA comes along?
//!
//! The test an [`Excision`] has to pass is not "two cuts" but **you can tell
//! which band is yours**. Two cuts is the easy way to pass it: two fragments,
//! one of them the one you want, and the bigger or smaller of two bands is
//! never in doubt. Only offering those, though, threw away digests that are
//! perfectly usable at the bench — a third cut somewhere in the backbone
//! leaves the region whole on its own fragment, and that band is as easy to
//! cut out of the gel as any other *provided nothing else runs beside it*.
//!
//! So an extra cut is allowed, and what is checked instead is the gel: every
//! other fragment in the digest must differ in size by at least
//! [`GEL_RESOLUTION`]. [`Excision::fragments`] says how many bands there will
//! be and [`Excision::nearest_other`] what the closest one is, so the caller
//! can say so rather than implying every answer is equally simple.
//!
//! A cut exactly on the region's boundary is allowed, and is the ideal: it
//! means no extra bases on that side.

use crate::enzymes::{CutSite, Enzyme};
use crate::plasmid::{Plasmid, region_len};

/// How many to return. Beyond a couple of dozen this is a catalogue, not an
/// answer.
pub const MAX_EXCISIONS: usize = 24;

/// How far apart two bands must be to be told apart, as a fraction of the
/// larger. A 1% agarose gel resolves roughly a tenth over its useful range —
/// 1000 bp against 1100 is a judgement call, 1000 against 2000 is not.
///
/// Deliberately a fraction rather than a number of bases: 50 bp is the
/// difference between seeing two bands and seeing one at 300 bp, and invisible
/// at 8 kb.
pub const GEL_RESOLUTION: f64 = 0.10;

/// Most cuts an enzyme may make and still be offered. Past this the digest is
/// a smear of backbone fragments even when the arithmetic works.
const MAX_CUTS_EACH: usize = 3;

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
    /// How many bands this digest gives in total. Two is the simple case.
    pub fragments: usize,
    /// The closest other fragment in size: the band yours could be mistaken
    /// for. `None` only when the digest gives no other fragment at all.
    pub nearest_other: Option<usize>,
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

    /// Two bands, so the one you want is simply the bigger or the smaller.
    pub fn two_bands(&self) -> bool {
        self.fragments == 2
    }

    /// Is the band far enough from its nearest neighbour to cut out?
    ///
    /// Always true of a two-fragment digest with sizes this far apart, and
    /// the whole question for any other.
    pub fn band_is_clear(&self) -> bool {
        match self.nearest_other {
            None => true,
            Some(other) => {
                let (a, b) = (self.len as f64, other as f64);
                (a - b).abs() >= GEL_RESOLUTION * a.max(b)
            }
        }
    }

    /// The enzymes to digest with, for a chip or a digest set.
    pub fn enzymes(&self) -> Vec<&'static str> {
        if self.single_enzyme() { vec![self.left.name] } else { vec![self.left.name, self.right.name] }
    }
}

/// Every digest that releases `[start, end)` whole on a band you can pick
/// out, tightest first.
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

    // Enzymes that can take part: they cut, not too often, and never inside
    // the region. A cut in the backbone is fine — the gel decides later.
    //
    // Prototypes only. Eight enzymes read GATC and cut it identically, so
    // offering every name would be offering one digest eight times, pushing
    // the genuinely different options off the end of the list. Each answer
    // carries its interchangeable names through `enzymes::alternatives`.
    let usable: Vec<(&'static Enzyme, Vec<usize>)> = sites
        .iter()
        .filter(|(e, _)| e.prototype)
        .filter_map(|(e, cuts)| {
            let mut pos: Vec<usize> = cuts.iter().map(|c| c.cut).collect();
            pos.sort_unstable();
            pos.dedup();
            let ok = (1..=MAX_CUTS_EACH).contains(&pos.len()) && !pos.iter().any(|&c| inside(c));
            ok.then_some((*e, pos))
        })
        .collect();

    // The released fragment runs from one cut to the other; which way round
    // depends on where the region sits, so both are tried and at most one fits.
    let mut out = Vec::new();
    type End<'a> = (&'a &'static Enzyme, &'a [usize], usize);
    let mut consider = |a: End, b: End| {
        // Digesting with an enzyme makes *all* of its cuts, not the one
        // picked out here, so both ends bring their whole set along.
        let all = cut_set(a, b);
        for ((le, _, lc), (re, _, rc)) in [(a, b), (b, a)] {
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
            // What this digest really gives. A further cut of either enzyme
            // may fall inside the arc just measured, and then the fragment
            // does not exist: a fragment starting at the same place but
            // ending short of `rc` is a different fragment, so the length has
            // to match as well as the start.
            let lens = fragment_lens(n, p.circular, &all);
            if !lens.iter().any(|&(s, l)| s == lc && l == frag_len) {
                continue;
            }
            let others: Vec<usize> = lens.iter().filter(|&&(s, _)| s != lc).map(|&(_, l)| l).collect();
            let nearest_other = others.iter().copied().min_by_key(|&o| o.abs_diff(frag_len));
            let x = Excision {
                left: le,
                right: re,
                left_cut: lc,
                right_cut: rc,
                len: frag_len,
                left_pad: off,
                right_pad: frag_len - off - len,
                fragments: lens.len(),
                nearest_other,
            };
            // A band you cannot tell from the one beside it is not an answer
            // to "how do I cut this out".
            if x.band_is_clear() {
                out.push(x);
            }
        }
    };

    for (i, (e, cuts)) in usable.iter().enumerate() {
        // One enzyme on its own, between any two of its own cuts.
        for i in 0..cuts.len() {
            for j in i + 1..cuts.len() {
                consider((e, cuts, cuts[i]), (e, cuts, cuts[j]));
            }
        }
        // Or two enzymes, a cut of each.
        for (f, theirs) in usable.iter().skip(i + 1) {
            for &a in cuts {
                for &b in theirs {
                    consider((e, cuts, a), (f, theirs, b));
                }
            }
        }
    }

    // Tightest first; a single-enzyme digest breaks a tie, then names, so the
    // same question always gets the same answer in the same order.
    out.sort_by(|x, y| {
        x.pad()
            .cmp(&y.pad())
            .then_with(|| x.fragments.cmp(&y.fragments))
            .then_with(|| y.single_enzyme().cmp(&x.single_enzyme()))
            .then_with(|| (x.left.name, x.right.name).cmp(&(y.left.name, y.right.name)))
    });
    // The cap must not hide a *kind* of answer, which is a real risk with the
    // full catalogue: there are easily two dozen three-band digests a base or
    // two tighter than the best clean two-band one, and they would fill every
    // slot. A two-band digest is the one somebody can run and read off a gel
    // without counting, and a single enzyme is one tube rather than two — so
    // the simplest answer of each kind keeps its place, and rank fills the
    // rest. Before 603 enzymes this never bit, because there were not enough
    // options to reach the cap.
    if out.len() > MAX_EXCISIONS {
        let mut keep: Vec<usize> = (0..MAX_EXCISIONS).collect();
        for wanted in [
            out.iter().position(|x| x.two_bands()),
            out.iter().position(|x| x.single_enzyme()),
        ]
        .into_iter()
        .flatten()
        {
            if !keep.contains(&wanted) {
                keep.pop(); // room for it, at the expense of the weakest kept
                keep.push(wanted);
            }
        }
        keep.sort_unstable();
        let mut i = 0;
        out.retain(|_| {
            let k = keep.binary_search(&i).is_ok();
            i += 1;
            k
        });
    }
    out
}

/// Every cut the two enzymes make between them, in order and deduplicated —
/// two enzymes cutting at the same base make one cut, as the digest does.
fn cut_set(a: (&&'static Enzyme, &[usize], usize), b: (&&'static Enzyme, &[usize], usize)) -> Vec<usize> {
    let mut all: Vec<usize> = a.1.to_vec();
    if a.0.name != b.0.name {
        all.extend_from_slice(b.1);
    }
    all.sort_unstable();
    all.dedup();
    all
}

/// The fragments a set of cuts gives, as `(start, length)`.
///
/// The same arithmetic [`crate::digest::digest`] does, over cut positions the
/// caller already has rather than over the sequence again: this runs once per
/// candidate pair, and searching the DNA afresh each time would be the
/// slowest thing in Ori.
fn fragment_lens(n: usize, circular: bool, cuts: &[usize]) -> Vec<(usize, usize)> {
    if circular {
        if cuts.is_empty() {
            return vec![(0, n)];
        }
        if cuts.len() == 1 {
            return vec![(cuts[0], n)];
        }
        return (0..cuts.len())
            .map(|i| (cuts[i], region_len(n, true, cuts[i], cuts[(i + 1) % cuts.len()])))
            .collect();
    }
    let mut out = Vec::new();
    let mut prev = 0;
    for &c in cuts.iter().filter(|&&c| c > 0 && c < n) {
        out.push((prev, c - prev));
        prev = c;
    }
    out.push((prev, n - prev));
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

    /// Every excision really is a digest that puts the region whole on one
    /// fragment, on a band you can tell from the others — checked against the
    /// digest code, not against this module's own arithmetic.
    fn check(p: &Plasmid, start: usize, end: usize, x: &Excision) {
        let d = digest::digest(p, &x.enzymes().iter().filter_map(|n| Enzyme::by_name(n)).collect::<Vec<_>>());
        assert_eq!(d.fragments.len(), x.fragments, "{x:?} gave {:?}", d.fragments);
        // Every other band is far enough away to cut the right one out.
        for f in d.fragments.iter().filter(|f| f.start != x.left_cut) {
            let (a, b) = (x.len as f64, f.len as f64);
            assert!(
                (a - b).abs() >= GEL_RESOLUTION * a.max(b),
                "{x:?}: {} bp band sits beside a {} bp one",
                x.len,
                f.len
            );
        }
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

    /// The point of the change: a third cut in the backbone no longer rules
    /// a digest out. On pUC19's lacZα, EcoRI + PvuII is exactly that — PvuII
    /// cuts twice — and it is a real answer, which the two-cut rule refused.
    #[test]
    fn a_digest_with_a_spare_cut_in_the_backbone_is_offered() {
        let p = load(include_bytes!("../../samples/pUC19.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        // A stretch of the MCS. (This sample carries no annotations, which is
        // why the region is given as numbers.)
        let (start, end) = (400, 450);
        let out = excisions(&p, &sites, start, end);
        let extra: Vec<&Excision> = out.iter().filter(|x| x.fragments > 2).collect();
        assert!(!extra.is_empty(), "no three-band digests offered at all");
        // Each is a genuine digest with the region whole on one band.
        for x in &extra {
            check(&p, start, end, x);
        }
        // And the simple ones are still there and still preferred at equal
        // padding: the extra cut is a concession, not the new default.
        assert!(out.iter().any(|x| x.two_bands()));
        for w in out.windows(2) {
            if w[0].pad() == w[1].pad() {
                assert!(w[0].fragments <= w[1].fragments, "{:?} before {:?}", w[0], w[1]);
            }
        }
    }

    /// The rule that replaced "exactly two cuts": you have to be able to tell
    /// which band is yours. A fragment that would run beside another of
    /// nearly the same size is not offered however neat its arithmetic.
    #[test]
    fn a_band_that_would_run_beside_another_is_not_offered() {
        let p = load(include_bytes!("../../samples/pBR322.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        for (s, e) in [(100usize, 900usize), (1500, 2600), (3000, 3400)] {
            for x in excisions(&p, &sites, s, e) {
                let other = x.nearest_other.unwrap_or(0);
                assert!(
                    x.band_is_clear(),
                    "{s}..{e}: offered a {} bp band next to a {other} bp one",
                    x.len
                );
                // Said from the outside too, by the digest itself.
                check(&p, s, e, &x);
            }
        }
    }

    /// A cut of a chosen enzyme landing inside the arc means the fragment
    /// being described does not exist. Starting in the right place is not
    /// enough — it has to end in the right place as well.
    #[test]
    fn a_fragment_cut_short_by_a_third_site_is_not_reported_at_its_full_length() {
        let p = load(include_bytes!("../../samples/pBR322.gb"));
        let sites = enzymes::find_all(&p.seq, p.circular);
        for (s, e) in [(100usize, 900usize), (2000, 2400), (3900, 200)] {
            for x in excisions(&p, &sites, s, e) {
                let names: Vec<&'static Enzyme> = x.enzymes().iter().filter_map(|n| Enzyme::by_name(n)).collect();
                let d = digest::digest(&p, &names);
                let f = d
                    .fragments
                    .iter()
                    .find(|f| f.start == x.left_cut)
                    .unwrap_or_else(|| panic!("{x:?} claims a fragment the digest doesn't make"));
                assert_eq!((f.len, f.end), (x.len, x.right_cut), "{x:?} is not the fragment at {}", x.left_cut);
            }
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
        // This sequence was written with "a site each side" in mind, and with
        // 53 enzymes EcoRI + BamHI was the only answer. With 603 it is one of
        // many real ones — AcsI reads RAATTY, which GAATTC matches, and Sse9I
        // reads AATT — so what is asserted is that the answer is *there* and
        // that every answer offered is a real digest, not that there is one.
        assert!(!out.is_empty());
        let eco_bam = out
            .iter()
            .find(|x| (x.left.name, x.right.name) == ("EcoRI", "BamHI"))
            .expect("EcoRI + BamHI is still one of the answers");
        // EcoRI cuts at 3, BamHI at 27: the fragment is [3, 27).
        assert_eq!((eco_bam.left_cut, eco_bam.right_cut, eco_bam.len), (3, 27, 24));
        assert_eq!((eco_bam.left_pad, eco_bam.right_pad), (9, 7));
        // Tightest first, and nothing offered that does not release the region.
        for x in &out {
            check(&lin, 12, 20, x);
        }
        for w in out.windows(2) {
            assert!(w[0].pad() <= w[1].pad(), "{:?} before {:?}", w[0], w[1]);
        }
        // A region beyond the last site has nothing to its right.
        assert!(excisions(&lin, &lsites, 30, 34).is_empty());
    }
}
