//! Folding a single strand back on itself: the hairpin search.
//!
//! A primer with a stable hairpin over its 3′ end cannot be extended, and
//! that failure is invisible in its melting temperature. This finds the most
//! stable structure the strand can make with itself, out of the parameters
//! in [`crate::thermo`].
//!
//! # What it searches
//!
//! The standard recursion for nucleic-acid folding, over every pair `(i, j)`
//! that could close a structure:
//!
//! ```text
//! V(i,j) = the best of
//!            closing a hairpin loop between i and j
//!            stacking straight onto V(i+1, j-1)
//!            a bulge or internal loop out to some inner pair V(k,l)
//! ```
//!
//! and then the best `V(i,j)` over the whole strand, with the dangling bases
//! either side of it accounted for.
//!
//! **Multibranch loops are not searched** — structures where one stem opens
//! into two. In a primer of twenty-odd bases there is rarely room for one,
//! and leaving them out can only make Ori read a structure as *less* stable
//! than it is. That is the direction that reads as "this primer is fine", so
//! it is measured rather than assumed harmless: see `tools/oligo_check.py`.
//!
//! The sequence-specific triloop and tetraloop bonuses are missing for the
//! same reason — they are in supplementary material the paper does not
//! carry — and they have the same direction of error. Also measured.
//!
//! # Why it minimises free energy but reports a temperature
//!
//! Stability at 37 °C is what picks the structure; what a user needs to know
//! is whether it is still folded when the primer is trying to anneal, which
//! is a temperature. Both come out of the same (ΔH, ΔS), and a hairpin melts
//! by [`crate::thermo::unimolecular_tm`] — no concentration term, because
//! nothing has to find a partner.

use crate::dna;
use crate::thermo::{self, Loop};

/// Where a fold is worth speaking up about, °C.
///
/// **Calibrated, not chosen.** `tools/oligo_check.py` folds 6,641 primers
/// out of the sample plasmids and compares every one with Primer3, then
/// sweeps this threshold. At 40 °C Ori would flag the lacZ reverse primer,
/// which people run every day and which Primer3 finds no hairpin in at all;
/// a screen that fires on those gets switched off. 45 °C is the lowest
/// threshold at which none of the everyday primers is flagged. At that
/// setting Ori stays quiet on 12% of the hairpins Primer3 puts above 40 °C,
/// and speaks up on 4.9% of primers where Primer3 finds nothing hot.
///
/// That 12% is affordable only because **Ori never tells anybody a primer
/// is clean.** It reports folds it finds and says nothing otherwise, so
/// missing one costs silence rather than a wrong answer. Nothing built on
/// this may turn that silence into "this primer is fine".
pub const WORTH_WARNING_C: f64 = 45.0;

/// The largest loop searched. Longer ones are possible but vanishingly
/// unlikely to be the most stable thing a primer does, and bounding this is
/// what keeps the search quick.
const MAX_LOOP: usize = 30;

/// A hairpin: the stem that holds it together and the loop it turns round.
#[derive(Debug, Clone, PartialEq)]
pub struct Hairpin {
    /// Paired positions, outermost first: `(i, j)` means `i` pairs with `j`.
    pub pairs: Vec<(usize, usize)>,
    /// ΔH kcal/mol and ΔS cal/(mol·K) of the whole structure.
    pub dh: f64,
    pub ds: f64,
    /// Free energy at 37 °C, kcal/mol. Negative is stable.
    pub dg37: f64,
    /// Where it melts, °C, by the unimolecular equation.
    pub tm: f64,
}

impl Hairpin {
    /// The outermost pair, which is what holds the whole thing shut.
    pub fn closing(&self) -> Option<(usize, usize)> {
        self.pairs.first().copied()
    }

    /// The innermost pair, against the loop.
    pub fn innermost(&self) -> Option<(usize, usize)> {
        self.pairs.last().copied()
    }

    /// Does this structure hold down the last `reach` bases of the strand —
    /// the 3′ end a polymerase has to start from?
    pub fn covers_three_prime(&self, len: usize, reach: usize) -> bool {
        let from = len.saturating_sub(reach);
        self.pairs.iter().any(|&(i, j)| i >= from || j >= from)
    }
}

fn can_pair(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'T') | (b'T', b'A') | (b'G', b'C') | (b'C', b'G') | (b'G', b'T') | (b'T', b'G')
    )
}

/// Energy of closing a hairpin loop between `i` and `j`.
fn hairpin_loop(s: &[u8], i: usize, j: usize) -> Option<(f64, f64)> {
    let n = j - i - 1;
    if n < 3 {
        return None;
    }
    let (mut dh, mut ds) = thermo::loop_hs(Loop::Hairpin, n)?;
    if n == 3 && matches!((s[i], s[j]), (b'A', b'T') | (b'T', b'A')) {
        // Equation 8: a loop of three closed by an A–T pair costs more. The
        // penalty is a free energy, and loops carry no enthalpy, so it goes
        // in as entropy at 37 °C like the rest of the loop.
        ds += -thermo::CLOSING_AT_PENALTY * 1000.0 / thermo::T37;
    }
    // The first unpaired base on each side stacks against the closing pair.
    //
    // **Including at a loop of three**, which is a deliberate departure from
    // Equation 8, where the terminal mismatch appears only from four bases
    // up. Primer3 applies it to triloops, and the difference is not small:
    // for CCCATGAAGACGGTACGC it finds the same two-pair stem round the same
    // three-base loop and gets ΔH -15.8 where leaving the stack out gives
    // -10.6, which is 68 °C against 2 °C — and that primer is one of
    // hundreds reading cold the same way. The paper's own triloop bonuses,
    // which are in supplementary material it does not carry, point the same
    // way: triloops are more stable than their length alone says.
    if let Some((h, sdelta)) = thermo::terminal_mismatch([s[i], s[i + 1]], [s[j], s[j - 1]]) {
        dh += h;
        ds += sdelta;
    }
    Some((dh, ds))
}

/// Energy of going from the pair `(i, j)` in to the pair `(k, l)`, with
/// whatever unpaired bases lie between them on each side.
fn between(s: &[u8], i: usize, j: usize, k: usize, l: usize) -> Option<(f64, f64)> {
    let left = k - i - 1;
    let right = j - l - 1;
    match (left, right) {
        // Straight stack, no unpaired bases.
        (0, 0) => thermo::step([s[i], s[k]], [s[j], s[l]]),
        // A bulge on one side only.
        (0, n) | (n, 0) => {
            let (mut dh, mut ds) = thermo::loop_hs(Loop::Bulge, n)?;
            if n == 1 {
                // The paper is explicit: across a bulge of one, the pairs
                // either side still stack as though it were not there.
                let (h, sd) = thermo::step([s[i], s[k]], [s[j], s[l]])?;
                dh += h;
                ds += sd;
            }
            Some((dh, ds))
        }
        // An internal loop on both sides.
        (1, 1) => {
            // The paper: an internal loop of two is a single mismatch, and
            // is taken from the mismatch parameters rather than the loop
            // table. Both steps across it are mismatched.
            let (h1, s1) = thermo::step([s[i], s[i + 1]], [s[j], s[j - 1]])?;
            let (h2, s2) = thermo::step([s[k - 1], s[k]], [s[l + 1], s[l]])?;
            Some((h1 + h2, s1 + s2))
        }
        (a, b) => {
            let (mut dh, mut ds) = thermo::loop_hs(Loop::Internal, a + b)?;
            // Asymmetric loops are less stable than symmetric ones of the
            // same size, by a flat amount per base of difference.
            let asym = thermo::ASYMMETRY_PER_BASE * a.abs_diff(b) as f64;
            ds += -asym * 1000.0 / thermo::T37;
            // Each closing pair stacks against the first unpaired base.
            if let Some((h, sd)) = thermo::terminal_mismatch([s[i], s[i + 1]], [s[j], s[j - 1]]) {
                dh += h;
                ds += sd;
            }
            if let Some((h, sd)) = thermo::terminal_mismatch([s[l], s[l + 1]], [s[k], s[k - 1]]) {
                dh += h;
                ds += sd;
            }
            Some((dh, ds))
        }
    }
}

/// The most stable hairpin this strand can make, or `None` if it can make
/// none at all.
///
/// The index arithmetic below is the point rather than an accident: `v` is a
/// triangular table over *pairs* of positions, and iterating it by value
/// would mean giving up the only thing that makes the recursion work, which
/// is that `v[k][l]` for a shorter span is already solved.
#[allow(clippy::needless_range_loop)]
pub fn hairpin(seq: &[u8]) -> Option<Hairpin> {
    let s = dna::clean(seq);
    let n = s.len();
    if n < 5 {
        return None;
    }

    // v[i][j] = (ΔH, ΔS, how it was reached) for the best structure closed
    // by i pairing with j. `None` where that pair closes nothing.
    #[derive(Clone, Copy)]
    enum From {
        Loop,
        Inner(usize, usize),
    }
    let mut v: Vec<Vec<Option<(f64, f64, From)>>> = vec![vec![None; n]; n];

    // Shortest spans first, so the inner pair is always already solved.
    for span in 4..n {
        for i in 0..n - span {
            let j = i + span;
            if !can_pair(s[i], s[j]) {
                continue;
            }
            let mut best: Option<(f64, f64, From)> = None;
            let consider = |dh: f64, ds: f64, how: From, best: &mut Option<(f64, f64, From)>| {
                let dg = thermo::dg37(dh, ds);
                if best.is_none_or(|(bh, bs, _)| dg < thermo::dg37(bh, bs)) {
                    *best = Some((dh, ds, how));
                }
            };

            if let Some((dh, ds)) = hairpin_loop(&s, i, j) {
                consider(dh, ds, From::Loop, &mut best);
            }
            // Every inner pair within reach, which covers stacking (k = i+1,
            // l = j-1), bulges and internal loops in one sweep.
            for k in i + 1..j {
                if k - i - 1 > MAX_LOOP {
                    break;
                }
                for l in (k + 4..j).rev() {
                    if (k - i - 1) + (j - l - 1) > MAX_LOOP {
                        continue;
                    }
                    let Some((idh, ids, _)) = v[k][l] else { continue };
                    let Some((bdh, bds)) = between(&s, i, j, k, l) else { continue };
                    consider(idh + bdh, ids + bds, From::Inner(k, l), &mut best);
                }
            }
            v[i][j] = best;
        }
    }

    // The best structure anywhere in the strand, by free energy at 37 °C.
    //
    // Not by melting temperature, although that is the number reported:
    // Tm is ΔH/ΔS, so a structure whose entropy happens to come out near
    // zero reports an enormous one. Choosing on it put a fold at 35,000 °C
    // at the top of the list. Free energy is what the recursion adds up and
    // what stays finite.
    //
    // The bases just outside the outermost pair stack onto it — a dangling
    // end is worth real stability, sometimes most of a base pair — so they
    // are counted here, where it is known which pair is outermost.
    let mut found: Option<(f64, f64, usize, usize)> = None;
    for i in 0..n {
        for j in i + 4..n {
            let Some((dh, ds, _)) = v[i][j] else { continue };
            let (mut dh, mut ds) = (dh, ds);
            // With a base on both sides the two do not act independently:
            // they face each other across the helix end, which is a terminal
            // stack and is measured as one thing. Adding two separate
            // dangles instead over-rated the end and pushed Ori 5 °C above
            // Primer3 on the median, flagging primers people run every day.
            let flank = match (i > 0, j + 1 < n) {
                (true, true) => thermo::terminal_mismatch([s[i - 1], s[i]], [s[j + 1], s[j]]),
                (true, false) => thermo::dangling([s[i - 1], s[i]], [b'.', s[j]]),
                (false, true) => thermo::dangling([s[i], s[j + 1]], [s[j], b'.']),
                (false, false) => None,
            };
            if let Some((h, sd)) = flank {
                dh += h;
                ds += sd;
            }
            let dg = thermo::dg37(dh, ds);
            if found.is_none_or(|(bh, bs, _, _)| dg < thermo::dg37(bh, bs)) {
                found = Some((dh, ds, i, j));
            }
        }
    }
    let (dh, ds, i0, j0) = found?;
    // A structure whose free energy is unfavourable at 37 °C is still a
    // structure, and still has a melting temperature: ΔG°37 and Tm rank
    // structures differently, because Tm is ΔH/ΔS and does not care how the
    // two trade off at one particular temperature. Refusing these was worth
    // 641 of the hairpins Primer3 finds above 40 °C that Ori was reporting
    // as nothing at all — Primer3 itself reports hairpins at ΔG +0.19 with
    // a melting temperature of 35 °C. Whether a structure is worth warning
    // about is a question for the caller, with the temperature in hand.

    // Walk the choices back out into the list of pairs.
    let mut pairs = Vec::new();
    let (mut i, mut j) = (i0, j0);
    loop {
        pairs.push((i, j));
        match v[i][j] {
            Some((_, _, From::Inner(k, l))) => {
                i = k;
                j = l;
            }
            _ => break,
        }
    }

    Some(Hairpin {
        pairs,
        dh,
        ds,
        dg37: thermo::dg37(dh, ds),
        tm: thermo::unimolecular_tm(dh, ds)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A strand written to fold: two arms that are each other's reverse
    /// complement with a loop between them.
    #[test]
    fn a_strand_built_to_fold_folds() {
        let h = hairpin(b"GCGCGCATTTTTGCGCGC").expect("this folds");
        assert!(h.dg37 < -3.0, "a six-pair GC stem is stable: {}", h.dg37);
        assert!(h.tm > 40.0, "and holds together warm: {} °C", h.tm);
        assert!(h.pairs.len() >= 5, "{:?}", h.pairs);
        // Every reported pair really is a pair.
        let s = b"GCGCGCATTTTTGCGCGC";
        for &(i, j) in &h.pairs {
            assert!(can_pair(s[i], s[j]), "{i}/{j} is not a pair");
            assert!(i < j);
        }
    }

    /// The pairs have to nest: a structure where one pair crosses another is
    /// not something DNA does, and a search that returned one would be
    /// reporting an impossible shape.
    #[test]
    fn the_pairs_nest() {
        for seq in [
            &b"GCGCGCATTTTTGCGCGC"[..],
            &b"ATGACCATGATTACGCCAAGC"[..],
            &b"GGGGCCTTTTGGCCCCAAAAAAGCGCTTTTTTGCGC"[..],
            &b"AGGCCGCCTCGGCCTCTGAGCTATT"[..],
        ] {
            let Some(h) = hairpin(seq) else { continue };
            for w in h.pairs.windows(2) {
                let ((i, j), (k, l)) = (w[0], w[1]);
                assert!(i < k && k < l && l < j, "{:?} does not nest in {:?}", w[1], w[0]);
            }
        }
    }

    /// A strand with no way to pair with itself has no hairpin, and saying
    /// it has one would be inventing a structure.
    #[test]
    fn a_strand_that_cannot_pair_has_no_hairpin() {
        assert!(hairpin(b"AAAAAAAAAAAAAAAAAAAA").is_none());
        assert!(hairpin(b"ACACACAC").is_none() || hairpin(b"ACACACAC").unwrap().dg37 < 0.0);
        // Too short to turn at all.
        assert!(hairpin(b"GCGC").is_none());
    }

    /// A loop of three is the tightest turn there is; nothing may be
    /// reported that turns in less.
    #[test]
    fn no_loop_is_tighter_than_three() {
        for seq in [
            &b"GCGCGCATTTTTGCGCGC"[..],
            &b"GGGGCCTTTTGGCCCCAAAAAAGCGCTTTTTTGCGC"[..],
            &b"CCCCCCAAACCCCCC"[..],
            &b"AGGCCGCCTCGGCCTCTGAGCTATT"[..],
        ] {
            let Some(h) = hairpin(seq) else { continue };
            let (i, j) = h.innermost().unwrap();
            let loop_len = j - i - 1;
            assert!(loop_len >= 3, "{seq:?} turns in {loop_len} bases");
        }
    }

    /// Stability and melting temperature have to tell the same story: the
    /// more stable of two structures is the one still folded when it is warm.
    #[test]
    fn the_stabler_hairpin_is_the_one_that_survives_heating() {
        let strong = hairpin(b"GCGCGCATTTTTGCGCGC").expect("strong");
        let weak = hairpin(b"ATATATATTTTTATATAT").expect("weak");
        assert!(strong.dg37 < weak.dg37, "{} vs {}", strong.dg37, weak.dg37);
        assert!(strong.tm > weak.tm, "{} vs {}", strong.tm, weak.tm);
    }

    /// Whether the 3′ end is held down is the question the whole thing is
    /// for, so it is asked of a case built to answer it either way.
    #[test]
    fn a_fold_over_the_three_prime_end_is_recognised_as_one() {
        // The last bases are in the stem.
        let over = hairpin(b"AAAAAAAAAAGCGCGCTTTTTGCGCGC").expect("folds at the 3′ end");
        assert!(over.covers_three_prime(27, 3), "{:?}", over.pairs);
        // And one whose stem is nowhere near it.
        let away = hairpin(b"GCGCGCTTTTTGCGCGCAAAAAAAAAAAAAAAA").expect("folds at the 5′ end");
        assert!(!away.covers_three_prime(33, 3), "{:?}", away.pairs);
    }
}
