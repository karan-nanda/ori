//! What this DNA is made of: base counts, GC, molecular weight, and where
//! along the molecule the GC content is extreme.
//!
//! Ambiguity codes are counted separately rather than being folded into one
//! of the four bases or quietly dropped. A sequence with `N` in it has a GC
//! content nobody knows, and the honest report is four counts plus "and 12
//! bases that are none of these" — which is also why the molecular weight is
//! an `Option` rather than a number with a silent assumption inside it.

/// Base counts for a stretch of DNA.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Composition {
    pub len: usize,
    pub a: usize,
    pub c: usize,
    pub g: usize,
    pub t: usize,
    /// Bases that are none of A/C/G/T: IUPAC ambiguity codes, and the `U` of
    /// an RNA sequence.
    pub other: usize,
}

/// Per-nucleotide monoisotopic-free-acid weights, g/mol, and the terminal
/// correction that turns a string of nucleotides into an oligo with a 5'-OH.
/// These are the constants behind OligoCalc's "anhydrous" molecular weight,
/// which is what most oligo datasheets quote.
const MW_A: f64 = 313.21;
const MW_T: f64 = 304.20;
const MW_C: f64 = 289.18;
const MW_G: f64 = 329.21;
const MW_END: f64 = -61.96;

pub fn composition(seq: &[u8]) -> Composition {
    let mut c = Composition { len: seq.len(), ..Default::default() };
    for &b in seq {
        match b.to_ascii_uppercase() {
            b'A' => c.a += 1,
            b'C' => c.c += 1,
            b'G' => c.g += 1,
            b'T' => c.t += 1,
            _ => c.other += 1,
        }
    }
    c
}

impl Composition {
    /// Fraction of the sequence that is G or C. Ambiguity codes count as
    /// neither, so a sequence with many of them reads lower here than its
    /// true GC content — [`Composition::other`] is what says so.
    pub fn gc(&self) -> f64 {
        self.fraction(self.g + self.c)
    }

    pub fn at(&self) -> f64 {
        self.fraction(self.a + self.t)
    }

    fn fraction(&self, k: usize) -> f64 {
        if self.len == 0 { 0.0 } else { k as f64 / self.len as f64 }
    }

    /// `(G - C) / (G + C)`: positive where the top strand is the leading one.
    ///
    /// Bacterial replication flips its sign at the origin and again at the
    /// terminus, which is what makes it worth reporting over a window rather
    /// than only for a whole molecule. None when there is no G or C at all.
    pub fn gc_skew(&self) -> Option<f64> {
        let gc = self.g + self.c;
        (gc > 0).then(|| (self.g as f64 - self.c as f64) / gc as f64)
    }

    /// Nothing but A, C, G and T.
    pub fn is_unambiguous(&self) -> bool {
        self.other == 0
    }

    /// Molecular weight in g/mol, or None if any base isn't A/C/G/T — an
    /// ambiguity code has no weight, and averaging over the bases it might be
    /// would be inventing a number.
    ///
    /// Double-stranded adds the complementary strand, which has the same
    /// composition with A and T, and C and G, exchanged. This is the anhydrous
    /// free acid; the familiar "650 g/mol per base pair" is the sodium salt
    /// rounded up, and runs about 5% above this.
    pub fn molecular_weight(&self, double_stranded: bool) -> Option<f64> {
        if !self.is_unambiguous() {
            return None;
        }
        let top = self.a as f64 * MW_A
            + self.t as f64 * MW_T
            + self.c as f64 * MW_C
            + self.g as f64 * MW_G
            + MW_END;
        if !double_stranded {
            return Some(top);
        }
        // The bottom strand's A count is the top's T count, and so on.
        let bottom = self.t as f64 * MW_A
            + self.a as f64 * MW_T
            + self.g as f64 * MW_C
            + self.c as f64 * MW_G
            + MW_END;
        Some(top + bottom)
    }
}

/// A window of the sequence and its GC content.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GcWindow {
    pub start: usize,
    /// Half-open, in `1..=n`; `end <= start` means the window wraps the origin.
    pub end: usize,
    pub gc: f64,
}

/// The least and most GC-rich windows of `window` bases, lowest first.
///
/// Useful for the things that hide at the extremes: an AT-rich origin or
/// promoter region, a GC-rich structural element that will fight a
/// polymerase. Circular sequences are scanned through the origin. None when
/// the sequence is shorter than one window.
pub fn gc_extremes(seq: &[u8], circular: bool, window: usize) -> Option<(GcWindow, GcWindow)> {
    let n = seq.len();
    if window == 0 || n < window {
        return None;
    }
    let is_gc = |b: u8| matches!(b.to_ascii_uppercase(), b'G' | b'C');
    let at = |i: usize| seq[i % n];
    // One rolling count, so this is linear in the sequence however wide the window.
    let mut gc = (0..window).filter(|&i| is_gc(at(i))).count();
    let last = if circular { n } else { n - window + 1 };
    let make = |start: usize, gc: usize| {
        let end = (start + window) % n;
        GcWindow { start, end: if end == 0 { n } else { end }, gc: gc as f64 / window as f64 }
    };
    let (mut lo, mut hi) = (make(0, gc), make(0, gc));
    for start in 1..last {
        if is_gc(at(start - 1)) {
            gc -= 1;
        }
        if is_gc(at(start + window - 1)) {
            gc += 1;
        }
        let w = make(start, gc);
        // Strictly, so ties keep the first window: the earliest position is
        // the least surprising one to report.
        if w.gc < lo.gc {
            lo = w;
        }
        if w.gc > hi.gc {
            hi = w;
        }
    }
    Some((lo, hi))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plasmid::Plasmid;

    #[test]
    fn counts_every_base_including_the_ones_that_are_not_bases() {
        let c = composition(b"AACCCGGGGTTTTTNNS");
        assert_eq!((c.len, c.a, c.c, c.g, c.t, c.other), (17, 2, 3, 4, 5, 3));
        // Every base is in exactly one bucket.
        assert_eq!(c.a + c.c + c.g + c.t + c.other, c.len);
        assert!(!c.is_unambiguous());
        assert!((c.gc() - 7.0 / 17.0).abs() < 1e-12);
        assert!((c.at() - 7.0 / 17.0).abs() < 1e-12);
        // Lower case counts the same.
        assert_eq!(composition(b"acgt"), composition(b"ACGT"));

        let empty = composition(b"");
        assert_eq!((empty.gc(), empty.at(), empty.gc_skew()), (0.0, 0.0, None));
    }

    #[test]
    fn gc_skew_has_a_sign() {
        assert_eq!(composition(b"GGGG").gc_skew(), Some(1.0));
        assert_eq!(composition(b"CCCC").gc_skew(), Some(-1.0));
        assert_eq!(composition(b"GGCC").gc_skew(), Some(0.0));
        assert_eq!(composition(b"AAAA").gc_skew(), None);
    }

    #[test]
    fn molecular_weight_matches_the_published_formula() {
        // One of each: 313.21 + 289.18 + 329.21 + 304.20 - 61.96.
        let mw = composition(b"ACGT").molecular_weight(false).unwrap();
        assert!((mw - 1173.84).abs() < 0.005, "{mw}");

        // M13 forward (-20), 17 nt: OligoCalc's anhydrous ssDNA weight.
        let m13 = composition(b"GTAAAACGACGGCCAGT").molecular_weight(false).unwrap();
        assert!((m13 - 5228.47).abs() < 0.005, "{m13}");

        // ACGT is its own reverse complement, so the duplex is exactly twice it.
        let ds = composition(b"ACGT").molecular_weight(true).unwrap();
        assert!((ds - 2.0 * 1173.84).abs() < 0.005, "{ds}");
        // In general the duplex is the two strands, each weighed on its own.
        let seq = b"GTAAAACGACGGCCAGT";
        let both = composition(seq).molecular_weight(true).unwrap();
        let sum = composition(seq).molecular_weight(false).unwrap()
            + composition(&crate::dna::revcomp(seq)).molecular_weight(false).unwrap();
        assert!((both - sum).abs() < 1e-9, "{both} vs {sum}");

        // An ambiguity code has no weight, and no number is invented for it.
        assert_eq!(composition(b"ACGTN").molecular_weight(false), None);
        assert_eq!(composition(b"ACGU").molecular_weight(true), None);

        // A real plasmid: ~618 g/mol per base pair, under the 650 rule of
        // thumb because that one is the sodium salt.
        let p = Plasmid::parse(include_bytes!("../../samples/pBR322.gb"), "x").unwrap();
        let per_bp = composition(&p.seq).molecular_weight(true).unwrap() / p.len() as f64;
        assert!((610.0..625.0).contains(&per_bp), "{per_bp} g/mol per bp");
    }

    #[test]
    fn gc_extremes_find_the_ends_of_the_scale() {
        let seq: Vec<u8> = [vec![b'A'; 100], vec![b'G'; 100]].concat();
        let (lo, hi) = gc_extremes(&seq, false, 50).unwrap();
        assert_eq!((lo.start, lo.end, lo.gc), (0, 50, 0.0));
        assert_eq!((hi.start, hi.end, hi.gc), (100, 150, 1.0));

        // Too short for a window, and a degenerate window.
        assert!(gc_extremes(b"ACGT", false, 5).is_none());
        assert!(gc_extremes(b"ACGT", false, 0).is_none());
        // Exactly one window: the lowest and the highest are the same one.
        let (lo, hi) = gc_extremes(b"ACGT", false, 4).unwrap();
        assert_eq!((lo, hi), (GcWindow { start: 0, end: 4, gc: 0.5 }, GcWindow { start: 0, end: 4, gc: 0.5 }));
    }

    #[test]
    fn a_gc_rich_window_through_the_origin() {
        // GC-rich at both ends, so the richest window only exists as one that
        // wraps: 10 G/C at the end, 10 at the start, 40 A in between.
        let seq: Vec<u8> = [vec![b'G'; 10], vec![b'A'; 40], vec![b'C'; 10]].concat();
        let n = seq.len();
        // Linearly the best 20 bp window is half G, half A.
        let (_, hi) = gc_extremes(&seq, false, 20).unwrap();
        assert_eq!(hi.gc, 0.5);
        // Circularly it is the 20 bases spanning the origin, all of them G or C.
        let (lo, hi) = gc_extremes(&seq, true, 20).unwrap();
        assert_eq!((hi.start, hi.end, hi.gc), (50, 10, 1.0));
        assert_eq!(hi.start, n - 10);
        assert_eq!(lo.gc, 0.0);

        // The reported window really is that GC-rich when read off the plasmid.
        let p = Plasmid {
            name: "t".into(),
            description: String::new(),
            seq,
            circular: true,
            features: vec![],
        };
        let w = p.subseq(hi.start, hi.end);
        assert_eq!(w.len(), 20);
        assert_eq!(composition(&w).gc(), 1.0);
    }
}
