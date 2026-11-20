"""Generate `ori-core/src/thermo_table.rs`: the thermodynamics of DNA that
is not a perfect duplex.

`primer.rs` has the ten Watson-Crick nearest-neighbour stacks, which is all
a melting temperature needs. Working out whether a primer folds back on
itself needs the rest of the picture: what a mismatched pair costs, what an
unpaired base hanging off the end is worth, and what it costs to close a
loop. Those are the parameters this writes out.

# Where the numbers come from, and why not from the obvious place

The obvious place is Primer3, whose `thal` does exactly this job and whose
parameter files sit in the `primer3-py` package. **They are not used, and
neither is its code.** Primer3 is GPL-2.0: copying from it would oblige Ori
to hand its source to everyone it is sold to. Primer3 is used here only as
an oracle at the bench -- `tools/oligo_check.py` asks it the same questions
and compares -- which is testing against a program, not building on it.

So, two sources, both usable:

* **Biopython's `Bio.SeqUtils.MeltingTemp`** for internal mismatches
  (`DNA_IMM1`), dangling ends (`DNA_DE1`) and terminal mismatches
  (`DNA_TMM1`). Biopython is under the permissive Biopython License
  Agreement. The values themselves are from Allawi & SantaLucia's mismatch
  papers and Bommarito et al. (2000) on dangling ends.
* **SantaLucia & Hicks (2004)**, *The Thermodynamics of DNA Structural
  Motifs*, Annu. Rev. Biophys. Biomol. Struct. 33:415-440, for the loop
  initiation penalties -- its Table 4 and the equations around it. Those are
  transcribed below, with the paper's own notes kept beside them, because
  a number with its caveat removed is a number waiting to be misused.

    uv run --no-project --with biopython python tools/gen_thermo.py
    uv run --no-project --with biopython python tools/thermo_check.py
"""
import sys
from pathlib import Path

from Bio.SeqUtils import MeltingTemp as mt

root = Path(__file__).resolve().parent.parent
out_path = root / "ori-core" / "src" / "thermo_table.rs"

# ---------------------------------------------------------------------------
# SantaLucia & Hicks (2004) Table 4: dG37 increments, kcal/mol, in 1 M NaCl,
# for the length dependence of loop motifs. A `None` means the paper marks
# that length as not allowed.
#
# The paper's own footnotes, which travel with the numbers:
#   - "All loop dH parameters are assumed to equal zero." dS follows from
#     dG37, which is why only one column per motif is needed.
#   - Internal loops of two are not in this table at all: they are single
#     mismatches, and are calculated from the mismatch parameters instead.
#   - A bulge of one nucleotide keeps the stack across it.
#   - Hairpin loops of 3 and 4 take sequence-specific triloop and tetraloop
#     bonuses from the paper's supplementary material. Those are NOT here;
#     see the note in the generated file.
LOOPS = {
    #  n: (internal, bulge, hairpin)
    1: (None, 4.0, None),
    2: (None, 2.9, None),
    3: (3.2, 3.1, 3.5),
    4: (3.6, 3.2, 3.5),
    5: (4.0, 3.3, 3.3),
    6: (4.4, 3.5, 4.0),
    7: (4.6, 3.7, 4.2),
    8: (4.8, 3.9, 4.3),
    9: (4.9, 4.1, 4.5),
    10: (4.9, 4.3, 4.6),
    12: (5.2, 4.5, 5.0),
    14: (5.4, 4.8, 5.1),
    16: (5.6, 5.0, 5.3),
    18: (5.8, 5.2, 5.5),
    20: (5.9, 5.3, 5.7),
    25: (6.3, 5.6, 6.1),
    30: (6.6, 5.9, 6.3),
}

# Equation 8: a hairpin of three closed by an A-T pair costs this much more.
CLOSING_AT_PENALTY = 0.5
# Equation 12: asymmetric internal loops are less stable than symmetric ones
# of the same length, by this much per base of difference.
ASYMMETRY_PER_BASE = 0.3
# Equation 7, the Jacobson-Stockmayer extrapolation for lengths not tabulated:
#   dG37(loop-n) = dG37(loop-x) + 2.44 * R * 310.15 * ln(n / x)
JACOBSON_STOCKMAYER = 2.44


def quad(key):
    """Biopython keys look like 'AG/TT': top 5'->3' over bottom 3'->5'."""
    top, bottom = key.split("/")
    return top, bottom


def table_entries(table, skip_prefixes=()):
    rows = []
    for key, (dh, ds) in sorted(table.items()):
        if "/" not in key or key.startswith(skip_prefixes):
            continue
        top, bottom = quad(key)
        if len(top) != 2 or len(bottom) != 2:
            continue
        # Inosine is in Biopython's table and is not a base Ori reads, so an
        # entry naming it could never be looked up and would only be noise.
        if not set(top + bottom) <= set("ACGT."):
            continue
        rows.append((top, bottom, dh, ds))
    return rows


imm = table_entries(mt.DNA_IMM1)
de = table_entries(mt.DNA_DE1)
tmm = table_entries(mt.DNA_TMM1)
if not imm or not de or not tmm:
    sys.exit("Biopython's mismatch/dangling-end tables did not come through")


def rust_rows(rows):
    return "\n".join(
        f'    (b"{t}", b"{b}", {dh:.1f}, {ds:.1f}),' for t, b, dh, ds in rows
    )


def loop_rows():
    out = []
    for n, (internal, bulge, hairpin) in sorted(LOOPS.items()):
        def f(x):
            return "None" if x is None else f"Some({x:.1f})"
        out.append(f"    ({n}, {f(internal)}, {f(bulge)}, {f(hairpin)}),")
    return "\n".join(out)


header = f'''//! Thermodynamics of DNA that is not a perfect duplex —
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
{rust_rows(imm)}
];

/// An unpaired base hanging off the end of a duplex; `.` is the gap.
pub static DANGLING: &[Nn] = &[
{rust_rows(de)}
];

/// The pair at the very end of a duplex, where it is not Watson–Crick.
pub static TERMINAL_MISMATCH: &[Nn] = &[
{rust_rows(tmm)}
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
{loop_rows()}
];

/// A hairpin loop of three closed by an A–T pair costs this much more
/// (Equation 8), kcal/mol.
pub const CLOSING_AT_PENALTY: f64 = {CLOSING_AT_PENALTY};

/// An internal loop with unequal sides costs this much per base of
/// difference (Equation 12), kcal/mol.
pub const ASYMMETRY_PER_BASE: f64 = {ASYMMETRY_PER_BASE};

/// The Jacobson–Stockmayer coefficient for loop lengths between and beyond
/// the tabulated ones (Equation 7):
/// `ΔG37(n) = ΔG37(x) + 2.44 × R × 310.15 × ln(n / x)`.
pub const JACOBSON_STOCKMAYER: f64 = {JACOBSON_STOCKMAYER};
'''

out_path.write_text(header, encoding="utf-8", newline="\n")
print(f"wrote {out_path.relative_to(root)}")
print(f"  {len(imm)} mismatch, {len(de)} dangling-end, {len(tmm)} terminal-mismatch entries")
print(f"  {len(LOOPS)} tabulated loop lengths from SantaLucia & Hicks (2004) Table 4")
