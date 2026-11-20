//! Looking up the thermodynamics of DNA that is not a perfect duplex.
//!
//! [`crate::thermo_table`] holds the numbers and says where each came from;
//! this is how they are read. Three things are needed to work out whether a
//! primer folds back on itself, and none of them is in the Watson–Crick
//! stacks [`crate::primer`] already has: what a mismatched pair costs, what
//! an unpaired base hanging off an end is worth, and what it costs to close
//! a loop of a given size.
//!
//! Everything here is (ΔH kcal/mol, ΔS cal/(mol·K)), which is the form the
//! measurements come in and the form both melting-temperature equations
//! want. Free energy at 37 °C is [`dg37`].

use crate::thermo_table as t;

/// Gas constant, cal/(mol·K) — the value SantaLucia's equations are written
/// with, and the one [`crate::primer::tm`] already uses.
pub const R: f64 = 1.987;

/// 37 °C in kelvin, the temperature every ΔG°37 in the tables refers to.
pub const T37: f64 = 310.15;

/// ΔG at 37 °C, kcal/mol, from a (ΔH, ΔS) pair.
pub fn dg37(dh: f64, ds: f64) -> f64 {
    dh - T37 * ds / 1000.0
}

fn look(table: &[t::Nn], top: [u8; 2], bottom: [u8; 2]) -> Option<(f64, f64)> {
    let find = |top: [u8; 2], bottom: [u8; 2]| {
        table
            .iter()
            .find(|(a, b, _, _)| **a == top && **b == bottom)
            .map(|&(_, _, dh, ds)| (dh, ds))
    };
    // A step read from the other strand is the same measurement, so it is
    // tabulated once: turn the step end for end and the two strands swap.
    // Without this most mismatches look unmeasured when they are not —
    // `thermo_check.py` found exactly that, 2,430 duplexes Biopython could
    // score and Ori could not.
    find(top, bottom).or_else(|| find([bottom[1], bottom[0]], [top[1], top[0]]))
}

/// The step from one base pair to the next, whatever the pairs are.
///
/// `top` is the two bases of the top strand 5′→3′; `bottom` is the two they
/// sit against, written 3′→5′ so that `(b"AG", b"TC")` is the ordinary
/// Watson–Crick step and anything else is a mismatch. Perfect steps come
/// from [`crate::primer`]'s table, so there is one copy of those ten
/// numbers and `tm_check.py` keeps checking it.
///
/// `None` when the step is in no table: an ambiguous base, or a pair of
/// mismatches back to back, which nobody has measured.
pub fn step(top: [u8; 2], bottom: [u8; 2]) -> Option<(f64, f64)> {
    let wc = |a: u8, b: u8| {
        matches!((a, b), (b'A', b'T') | (b'T', b'A') | (b'G', b'C') | (b'C', b'G'))
    };
    if wc(top[0], bottom[0]) && wc(top[1], bottom[1]) {
        return crate::primer::stack(top[0], top[1]);
    }
    look(t::MISMATCH, top, bottom)
}

/// An unpaired base hanging off the end of a duplex, where `.` marks the
/// strand that stops. Worth real stability: a dangling purine can be worth
/// most of a base pair.
pub fn dangling(top: [u8; 2], bottom: [u8; 2]) -> Option<(f64, f64)> {
    look(t::DANGLING, top, bottom)
}

/// The pair closing the end of a duplex when it is not Watson–Crick, which
/// is what sits against a hairpin loop.
pub fn terminal_mismatch(top: [u8; 2], bottom: [u8; 2]) -> Option<(f64, f64)> {
    look(t::TERMINAL_MISMATCH, top, bottom)
}

/// A hairpin loop of three closed by an A–T pair costs this much more,
/// kcal/mol (SantaLucia & Hicks 2004, Equation 8).
pub const CLOSING_AT_PENALTY: f64 = t::CLOSING_AT_PENALTY;

/// An internal loop with unequal sides costs this much per base of
/// difference, kcal/mol (Equation 12).
pub const ASYMMETRY_PER_BASE: f64 = t::ASYMMETRY_PER_BASE;


/// The (ΔH, ΔS) of a duplex that may hold mismatches, as the sum of its
/// steps plus the penalty for each end.
///
/// `top` runs 5′→3′ and `bottom` is what it sits against, written 3′→5′, so
/// the two are the same length and position `i` of one faces position `i` of
/// the other. A perfect duplex gives exactly what [`crate::primer::tm`]
/// works from; this exists for the ones that are not perfect.
///
/// `None` if any step is in no table — an ambiguous base, or two mismatches
/// in a row, which nobody has measured.
pub fn duplex(top: &[u8], bottom: &[u8]) -> Option<(f64, f64)> {
    if top.len() != bottom.len() || top.len() < 2 {
        return None;
    }
    let (mut dh, mut ds) = (0.0, 0.0);
    for i in 0..top.len() - 1 {
        let (h, s) = step([top[i], top[i + 1]], [bottom[i], bottom[i + 1]])?;
        dh += h;
        ds += s;
    }
    for b in [top[0], top[top.len() - 1]] {
        let (h, s) = crate::primer::terminal(b.to_ascii_uppercase());
        dh += h;
        ds += s;
    }
    Some((dh, ds))
}

/// Which column of [`crate::thermo_table::LOOP_DG37`] to read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Loop {
    /// Unpaired bases on both strands, between two pairs.
    Internal,
    /// Unpaired bases on one strand only.
    Bulge,
    /// The turn at the end of a hairpin.
    Hairpin,
}

fn column(row: &t::LoopRow, kind: Loop) -> Option<f64> {
    match kind {
        Loop::Internal => row.1,
        Loop::Bulge => row.2,
        Loop::Hairpin => row.3,
    }
}

/// What it costs to close a loop of `n` unpaired bases, ΔG°37 in kcal/mol.
///
/// The table gives 3 to 10 and then every other size up to 30. For anything
/// between or beyond, the paper's Jacobson–Stockmayer extrapolation from the
/// nearest tabulated size below:
///
/// ```text
/// ΔG37(n) = ΔG37(x) + 2.44 × R × 310.15 × ln(n / x)
/// ```
///
/// `None` for a size the paper marks as impossible — a hairpin cannot turn
/// in fewer than three bases, and there is no such thing as an internal loop
/// of one.
pub fn loop_dg37(kind: Loop, n: usize) -> Option<f64> {
    if n == 0 {
        return None;
    }
    // Exactly tabulated?
    if let Some(row) = t::LOOP_DG37.iter().find(|r| r.0 == n)
        && let Some(dg) = column(row, kind)
    {
        return Some(dg);
    }
    // Otherwise extrapolate from the largest tabulated size below it that
    // this kind of loop is allowed at.
    let below = t::LOOP_DG37.iter().rfind(|r| r.0 < n && column(r, kind).is_some())?;
    let dg_x = column(below, kind)?;
    Some(dg_x + t::JACOBSON_STOCKMAYER * R * T37 / 1000.0 * (n as f64 / below.0 as f64).ln())
}

/// A loop's (ΔH, ΔS), which is the form the folding arithmetic adds up.
///
/// The paper states that **every loop ΔH is zero**, so the whole cost is
/// entropic and ΔS follows from ΔG°37 alone.
pub fn loop_hs(kind: Loop, n: usize) -> Option<(f64, f64)> {
    let dg = loop_dg37(kind, n)?;
    Some((0.0, -dg * 1000.0 / T37))
}

/// The melting temperature of a structure that forms within one molecule —
/// a hairpin — in °C.
///
/// Equation 11 of the paper: `Tm = ΔH × 1000 / ΔS − 273.15`, with **no
/// concentration term at all**, because nothing has to find a partner. This
/// is the difference that matters when a hairpin is compared with a duplex:
/// [`crate::primer::tm`] is for two strands meeting and carries the
/// concentration that implies, and using it for a hairpin is not a small
/// error. A six-base stem read as a duplex at 250 nM melts tens of degrees
/// away from where the same stem melts folded back on itself.
pub fn unimolecular_tm(dh: f64, ds: f64) -> Option<f64> {
    if ds == 0.0 {
        return None;
    }
    let tm = dh * 1000.0 / ds - 273.15;
    tm.is_finite().then_some(tm)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A Watson–Crick step must come back the same whichever way it is
    /// asked for, because there is one table behind it and not two.
    #[test]
    fn a_perfect_step_comes_from_the_one_table_that_is_already_checked() {
        let (dh, ds) = step(*b"AG", *b"TC").expect("AG/TC is an ordinary step");
        let direct = crate::primer::stack(b'A', b'G').unwrap();
        assert_eq!((dh, ds), direct);
        // And it is the SantaLucia value, not something re-derived.
        assert!((dh - -7.8).abs() < 1e-9, "{dh}");
    }

    /// A step read from the other strand is the same measurement, and the
    /// tables hold it once. Asking for it the other way round has to find
    /// it — without this, most mismatches look unmeasured, and
    /// `thermo_check.py` caught exactly that: 2,430 duplexes Biopython could
    /// score and Ori could not.
    #[test]
    fn a_step_turned_end_for_end_is_the_same_step() {
        for (top, bottom) in [
            (*b"AG", *b"TT"),
            (*b"CG", *b"GT"),
            (*b"GG", *b"CT"),
            (*b"AC", *b"TT"),
        ] {
            let straight = step(top, bottom).expect("a measured mismatch");
            let turned = step([bottom[1], bottom[0]], [top[1], top[0]])
                .expect("the same step, read from the other strand");
            assert_eq!(straight, turned, "{:?}", std::str::from_utf8(&top));
        }
    }

    #[test]
    fn a_mismatch_costs_more_than_the_pair_it_replaces() {
        // AG/TT: the G sits against a T.
        let (mdh, mds) = step(*b"AG", *b"TT").expect("a measured mismatch");
        let (pdh, pds) = step(*b"AG", *b"TC").expect("the matched version");
        assert!(
            dg37(mdh, mds) > dg37(pdh, pds),
            "a mismatch must be less stable: {} vs {}",
            dg37(mdh, mds),
            dg37(pdh, pds)
        );
    }

    /// Past the comfortable sizes, a longer loop never costs less — and
    /// the extrapolation past the table keeps that going.
    ///
    /// Only from 6 upwards, because the published hairpin column genuinely
    /// dips: 3.5 at three bases, 3.5 at four, **3.3 at five**, 4.0 at six. A
    /// five-base loop really is the easiest turn for DNA to make, and the
    /// internal column plateaus at 4.9 for both nine and ten. A test that
    /// demanded a smooth increase would be asserting against the
    /// measurement, so it asks only what is true.
    ///
    /// The tolerance is there for a second wrinkle in the published data:
    /// filling a gap with Equation 7 from the size below can land slightly
    /// above the next tabulated size. Between hairpin loops of 12 (5.0) and
    /// 14 (5.1) the formula gives 5.12 at 13, so the table and its own
    /// extrapolation are not quite consistent. It is 0.02 kcal/mol, far
    /// under what the model is good for, and the paper's method is followed
    /// rather than quietly smoothed to make a test pass.
    #[test]
    fn past_the_comfortable_sizes_a_longer_loop_never_costs_less() {
        const WRINKLE: f64 = 0.05;
        for kind in [Loop::Internal, Loop::Bulge, Loop::Hairpin] {
            let mut last = f64::NEG_INFINITY;
            for n in 6..=60 {
                let Some(dg) = loop_dg37(kind, n) else { continue };
                assert!(dg >= last - WRINKLE, "{kind:?} at {n} is {dg}, was {last}");
                last = dg;
            }
            // Past the table it is still answered, by extrapolation.
            assert!(loop_dg37(kind, 45).is_some(), "{kind:?} has no answer at 45");
        }
        // The dip is real and is kept, not smoothed away.
        assert!(loop_dg37(Loop::Hairpin, 5) < loop_dg37(Loop::Hairpin, 4));
    }

    /// The tabulated values are the ones used where they exist, rather than
    /// being smoothed over by the extrapolation.
    #[test]
    fn the_tabulated_sizes_are_used_as_given() {
        assert_eq!(loop_dg37(Loop::Hairpin, 3), Some(3.5));
        assert_eq!(loop_dg37(Loop::Hairpin, 4), Some(3.5));
        assert_eq!(loop_dg37(Loop::Hairpin, 5), Some(3.3));
        assert_eq!(loop_dg37(Loop::Internal, 6), Some(4.4));
        assert_eq!(loop_dg37(Loop::Bulge, 1), Some(4.0));
    }

    /// Sizes the paper marks as impossible stay impossible: a hairpin cannot
    /// turn in two bases, however much the arithmetic would like to.
    #[test]
    fn impossible_loops_have_no_price() {
        assert_eq!(loop_dg37(Loop::Hairpin, 1), None);
        assert_eq!(loop_dg37(Loop::Hairpin, 2), None);
        assert_eq!(loop_dg37(Loop::Internal, 1), None);
        assert_eq!(loop_dg37(Loop::Internal, 2), None);
        assert_eq!(loop_dg37(Loop::Bulge, 0), None);
    }

    /// Loops are pure entropy, so ΔG at 37 °C has to come back out of the
    /// (ΔH, ΔS) pair unchanged.
    #[test]
    fn a_loop_is_all_entropy_and_round_trips() {
        for n in [3usize, 4, 7, 15, 22, 40] {
            let Some((dh, ds)) = loop_hs(Loop::Hairpin, n) else { continue };
            assert_eq!(dh, 0.0);
            let back = dg37(dh, ds);
            assert!(
                (back - loop_dg37(Loop::Hairpin, n).unwrap()).abs() < 1e-9,
                "{n}: {back}"
            );
        }
    }

    /// The hairpin equation carries no concentration, and that is the whole
    /// point of it being a different equation.
    #[test]
    fn a_hairpin_melts_without_reference_to_how_much_there_is() {
        // A stem of six GC pairs, roughly.
        let (dh, ds) = (-48.0, -130.0);
        let folded = unimolecular_tm(dh, ds).unwrap();
        assert!((20.0..120.0).contains(&folded), "{folded}");
        // Nothing in the call says how concentrated the sample is, so there
        // is no knob here that could change the answer.
        assert_eq!(unimolecular_tm(dh, ds), Some(folded));
        assert_eq!(unimolecular_tm(1.0, 0.0), None);
    }
}
