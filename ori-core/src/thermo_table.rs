//! Thermodynamics of DNA that is not a perfect duplex —
//! **generated, do not edit by hand**.
//!
//! Written by `tools/gen_thermo.py`. To change anything here, change the
//! generator and run it, then check it:
//!
//! ```sh
//! uv run --no-project --with biopython python tools/gen_thermo.py
//! uv run --no-project --with biopython python tools/thermo_check.py
//! ```
//!
//! [`crate::primer`] holds the ten Watson-Crick stacks, which is all a
//! melting temperature needs. Asking whether a primer folds back on itself
//! needs what a mismatch costs, what an unpaired base hanging off an end is
//! worth, and what it costs to close a loop. That is what is here.
//!
//! # Where these came from
//!
//! Not from Primer3, although its `thal` does this job and its parameter
//! files are a `pip install` away. Primer3 is GPL-2.0, and building on it
//! would oblige Ori to hand its source to everyone it is sold to. It is used
//! only as an oracle — `tools/oligo_check.py` asks it the same questions and
//! compares the answers — which is testing against a program rather than
//! building on one.
//!
//! - Mismatches, dangling ends and terminal mismatches come through
//!   Biopython's `Bio.SeqUtils.MeltingTemp` (`DNA_IMM1`, `DNA_DE1`,
//!   `DNA_TMM1`), under the permissive Biopython License Agreement. The
//!   measurements are Allawi & SantaLucia's and Bommarito et al. (2000).
//! - The loop penalties are SantaLucia & Hicks (2004), *The Thermodynamics
//!   of DNA Structural Motifs*, Annu. Rev. Biophys. Biomol. Struct.
//!   33:415–440, Table 4 and the equations around it.
//!
//! # What is missing, and what that does
//!
//! The paper gives sequence-specific **triloop and tetraloop bonuses** in
//! supplementary material that is not in the paper itself. They make certain
//! three- and four-base loops (GNRA and friends) considerably *more* stable
//! than the length penalty alone says. Without them Ori under-rates exactly
//! those hairpins, and under-rating a hairpin is the error that reads as
//! "this primer is fine". Anything built on this has to account for that
//! rather than assume it away.

/// (top 5′→3′, bottom 3′→5′, ΔH kcal/mol, ΔS cal/(mol·K)).
pub type Nn = (&'static [u8; 2], &'static [u8; 2], f64, f64);

/// A row of [`LOOP_DG37`]: the loop size, then ΔG°37 for an internal loop,
/// a bulge and a hairpin of that size, each `None` where the paper marks
/// that length as not allowed.
pub type LoopRow = (usize, Option<f64>, Option<f64>, Option<f64>);

/// A pair that is not Watson–Crick, inside a duplex.
pub static MISMATCH: &[Nn] = &[
    (b"AA", b"TA", 1.2, 1.7),
    (b"AA", b"TC", 2.3, 4.6),
    (b"AA", b"TG", -0.6, -2.3),
    (b"AC", b"TA", 5.3, 14.6),
    (b"AC", b"TC", 0.0, -4.4),
    (b"AC", b"TT", 0.7, 0.2),
    (b"AG", b"TA", -0.7, -2.3),
    (b"AG", b"TG", -3.1, -9.5),
    (b"AG", b"TT", 1.0, 0.9),
    (b"AT", b"TC", -1.2, -6.2),
    (b"AT", b"TG", -2.5, -8.3),
    (b"AT", b"TT", -2.7, -10.8),
    (b"CA", b"GA", -0.9, -4.2),
    (b"CA", b"GC", 1.9, 3.7),
    (b"CA", b"GG", -0.7, -2.3),
    (b"CC", b"GA", 0.6, -0.6),
    (b"CC", b"GC", -1.5, -7.2),
    (b"CC", b"GT", -0.8, -4.5),
    (b"CG", b"GA", -4.0, -13.2),
    (b"CG", b"GG", -4.9, -15.3),
    (b"CG", b"GT", -4.1, -11.7),
    (b"CT", b"GC", -1.5, -6.1),
    (b"CT", b"GG", -2.8, -8.0),
    (b"CT", b"GT", -5.0, -15.8),
    (b"GA", b"CA", -2.9, -9.8),
    (b"GA", b"CC", 5.2, 14.2),
    (b"GA", b"CG", -0.6, -1.0),
    (b"GC", b"CA", -0.7, -3.8),
    (b"GC", b"CC", 3.6, 8.9),
    (b"GC", b"CT", 2.3, 5.4),
    (b"GG", b"CA", 0.5, 3.2),
    (b"GG", b"CG", -6.0, -15.8),
    (b"GG", b"CT", 3.3, 10.4),
    (b"GG", b"TT", 5.8, 16.3),
    (b"GT", b"CC", 5.2, 13.5),
    (b"GT", b"CG", -4.4, -12.3),
    (b"GT", b"CT", -2.2, -8.4),
    (b"GT", b"TG", 4.1, 9.5),
    (b"TA", b"AA", 4.7, 12.9),
    (b"TA", b"AC", 3.4, 8.0),
    (b"TA", b"AG", 0.7, 0.7),
    (b"TC", b"AA", 7.6, 20.2),
    (b"TC", b"AC", 6.1, 16.4),
    (b"TC", b"AT", 1.2, 0.7),
    (b"TG", b"AA", 3.0, 7.4),
    (b"TG", b"AG", 1.6, 3.6),
    (b"TG", b"AT", -0.1, -1.7),
    (b"TG", b"GT", -1.4, -6.2),
    (b"TT", b"AC", 1.0, 0.7),
    (b"TT", b"AG", -1.3, -5.3),
    (b"TT", b"AT", 0.2, -1.5),
];

/// An unpaired base hanging off the end of a duplex; `.` is the gap.
pub static DANGLING: &[Nn] = &[
    (b".A", b"AT", -0.7, -0.8),
    (b".A", b"CT", 4.4, 14.9),
    (b".A", b"GT", -1.6, -3.6),
    (b".A", b"TT", 2.9, 10.4),
    (b".C", b"AG", -2.1, -3.9),
    (b".C", b"CG", -0.2, -0.1),
    (b".C", b"GG", -3.9, -11.2),
    (b".C", b"TG", -4.4, -13.1),
    (b".G", b"AC", -5.9, -16.5),
    (b".G", b"CC", -2.6, -7.4),
    (b".G", b"GC", -3.2, -10.4),
    (b".G", b"TC", -5.2, -15.0),
    (b".T", b"AA", -0.5, -1.1),
    (b".T", b"CA", 4.7, 14.2),
    (b".T", b"GA", -4.1, -13.1),
    (b".T", b"TA", -3.8, -12.6),
    (b"AA", b".T", 0.2, 2.3),
    (b"AC", b".G", -6.3, -17.1),
    (b"AG", b".C", -3.7, -10.0),
    (b"AT", b".A", -2.9, -7.6),
    (b"CA", b".T", 0.6, 3.3),
    (b"CC", b".G", -4.4, -12.6),
    (b"CG", b".C", -4.0, -11.9),
    (b"CT", b".A", -4.1, -13.0),
    (b"GA", b".T", -1.1, -1.6),
    (b"GC", b".G", -5.1, -14.0),
    (b"GG", b".C", -3.9, -10.9),
    (b"GT", b".A", -4.2, -15.0),
    (b"TA", b".T", -6.9, -20.0),
    (b"TC", b".G", -4.0, -10.9),
    (b"TG", b".C", -4.9, -13.8),
    (b"TT", b".A", -0.2, -0.5),
];

/// The pair at the very end of a duplex, where it is not Watson–Crick.
pub static TERMINAL_MISMATCH: &[Nn] = &[
    (b"AA", b"TA", -3.1, -7.8),
    (b"AA", b"TC", -1.6, -4.0),
    (b"AA", b"TG", -1.9, -4.4),
    (b"AC", b"TA", -1.8, -3.8),
    (b"AC", b"TC", -0.1, 0.5),
    (b"AC", b"TT", -0.9, -1.7),
    (b"AG", b"TA", -2.5, -5.9),
    (b"AG", b"TG", -1.1, -2.1),
    (b"AG", b"TT", -3.2, -8.7),
    (b"AT", b"TC", -2.3, -6.3),
    (b"AT", b"TG", -3.5, -9.4),
    (b"AT", b"TT", -2.4, -6.5),
    (b"CA", b"GA", -4.3, -10.7),
    (b"CA", b"GC", -2.6, -5.9),
    (b"CA", b"GG", -3.9, -9.6),
    (b"CC", b"GA", -2.7, -6.0),
    (b"CC", b"GC", -2.1, -5.1),
    (b"CC", b"GT", -3.2, -8.0),
    (b"CG", b"GA", -6.0, -15.5),
    (b"CG", b"GG", -3.8, -9.5),
    (b"CG", b"GT", -3.8, -9.0),
    (b"CT", b"GC", -3.9, -10.6),
    (b"CT", b"GG", -6.6, -18.7),
    (b"CT", b"GT", -6.1, -16.9),
    (b"GA", b"CA", -8.0, -22.5),
    (b"GA", b"CC", -5.0, -13.8),
    (b"GA", b"CG", -4.3, -11.1),
    (b"GC", b"CA", -3.2, -7.1),
    (b"GC", b"CC", -3.9, -10.6),
    (b"GC", b"CT", -4.9, -13.5),
    (b"GG", b"CA", -4.6, -11.4),
    (b"GG", b"CG", -0.7, -19.2),
    (b"GG", b"CT", -5.7, -15.9),
    (b"GT", b"CC", -3.0, -7.8),
    (b"GT", b"CG", -5.9, -16.1),
    (b"GT", b"CT", -7.4, -21.2),
    (b"TA", b"AA", -2.5, -6.3),
    (b"TA", b"AC", -2.3, -5.9),
    (b"TA", b"AG", -2.0, -4.7),
    (b"TC", b"AA", -2.7, -7.0),
    (b"TC", b"AC", -0.7, -1.3),
    (b"TC", b"AT", -2.5, -6.3),
    (b"TG", b"AA", -2.4, -5.8),
    (b"TG", b"AG", -1.1, -2.7),
    (b"TG", b"AT", -3.9, -10.5),
    (b"TT", b"AC", -0.7, -1.2),
    (b"TT", b"AG", -3.6, -9.8),
    (b"TT", b"AT", -3.2, -8.9),
];

/// SantaLucia & Hicks (2004) Table 4: ΔG°37 increments in kcal/mol for
/// closing a loop, in 1 M NaCl, as `(size, internal, bulge, hairpin)`.
///
/// `None` is a length the paper marks as not allowed. An internal loop of
/// two is absent because it is a single mismatch, and is taken from
/// [`MISMATCH`] instead.
///
/// **Every loop ΔH is zero**, which the paper states outright, so ΔS follows
/// from ΔG°37 alone: ΔG = ΔH − TΔS with ΔH = 0 gives ΔS = −ΔG°37 × 1000/310.15
/// in cal/(mol·K).
pub static LOOP_DG37: &[LoopRow] = &[
    (1, None, Some(4.0), None),
    (2, None, Some(2.9), None),
    (3, Some(3.2), Some(3.1), Some(3.5)),
    (4, Some(3.6), Some(3.2), Some(3.5)),
    (5, Some(4.0), Some(3.3), Some(3.3)),
    (6, Some(4.4), Some(3.5), Some(4.0)),
    (7, Some(4.6), Some(3.7), Some(4.2)),
    (8, Some(4.8), Some(3.9), Some(4.3)),
    (9, Some(4.9), Some(4.1), Some(4.5)),
    (10, Some(4.9), Some(4.3), Some(4.6)),
    (12, Some(5.2), Some(4.5), Some(5.0)),
    (14, Some(5.4), Some(4.8), Some(5.1)),
    (16, Some(5.6), Some(5.0), Some(5.3)),
    (18, Some(5.8), Some(5.2), Some(5.5)),
    (20, Some(5.9), Some(5.3), Some(5.7)),
    (25, Some(6.3), Some(5.6), Some(6.1)),
    (30, Some(6.6), Some(5.9), Some(6.3)),
];

/// A hairpin loop of three closed by an A–T pair costs this much more
/// (Equation 8), kcal/mol.
pub const CLOSING_AT_PENALTY: f64 = 0.5;

/// An internal loop with unequal sides costs this much per base of
/// difference (Equation 12), kcal/mol.
pub const ASYMMETRY_PER_BASE: f64 = 0.3;

/// The Jacobson–Stockmayer coefficient for loop lengths between and beyond
/// the tabulated ones (Equation 7):
/// `ΔG37(n) = ΔG37(x) + 2.44 × R × 310.15 × ln(n / x)`.
pub const JACOBSON_STOCKMAYER: f64 = 2.44;
