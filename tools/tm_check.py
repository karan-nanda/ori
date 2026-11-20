"""Check Ori's melting temperatures against Biopython's.

`ori-core/src/primer.rs` names its model: the SantaLucia (1998) unified
nearest-neighbour parameters with that paper's salt correction. The ten
dinucleotide entries and the two terminal penalties were transcribed by hand,
and the unit tests only check that Tm rises with GC content and length --
true of almost any wrong table. A single mistyped entry would shift the Tm of
every primer containing that dinucleotide, which is the sort of error nobody
notices until a PCR does not work.

Biopython carries the same parameters as `DNA_NN3` with `saltcorr=5`, so it is
the independent answer.

**The one thing that has to be lined up first** is the strand-concentration
term, where the two tools use different conventions rather than different
numbers. Both compute

    Tm = dH / (dS + R ln k)

and differ in what `k` is: Ori uses `CT / 4` with `CT` the primer
concentration, while Biopython uses `dnac1 - dnac2 / 2`. Passing Biopython
equal strand concentrations of `CT / 2` makes its `k` equal Ori's, so what is
left to disagree about is the table and the salt correction -- which is what
this is for. The convention difference itself is then reported separately,
as the offset between each tool's own defaults, so it stays visible instead
of being absorbed into a tolerance.

Ori's convention is Primer3's, checked against `primer3/src/oligotm.c`
itself rather than against anybody's description of it. In its
`salt_corrections == santalucia` branch, a non-self-complementary oligo gets
`log(DNA_nM/4000000000.0)` ("Equation B") and a self-complementary one
`log(DNA_nM/1000000000.0)` ("Equation A"), both after
`delta_S += 0.368 * (len - 1) * log(K_mM / 1000.0)`, with R as 1.987 and
`ds += 14` before `delta_S = ds * -0.1` for the symmetric case -- which is
the -1.4 Ori adds. Every one of those is what `primer.rs` does, so the
numbers Ori reports are the numbers Primer3 reports, and a user checking a
primer against Primer3 or a tool built on it will see them agree. Biopython
under its own defaults is the one using a different convention, and its
1-2 °C is not a tolerance to widen.

Needs Biopython, nothing else, and writes nothing:

    uv run --no-project --with biopython python tools/tm_check.py [files...]

With no arguments it takes windows out of `samples/pBR322.gb`.
"""
import subprocess
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

root = Path(__file__).resolve().parent.parent

NA_MM = 50.0
PRIMER_NM = 250.0
# Ori's k is CT/4; Biopython's is dnac1 - dnac2/2, so equal strands at CT/2
# give (CT/2 - CT/4) = CT/4.
EQUIV = PRIMER_NM / 2

args = sys.argv[1:]
paths = [Path(a) for a in args] if args else [root / "samples" / "pBR322.gb"]
paths = [p for p in paths if p.exists()]
if not paths:
    sys.exit("no files to check")

run = subprocess.run(
    [
        "cargo", "run", "-q", "-p", "ori-core", "--example", "tmdump", "--",
        str(NA_MM), str(PRIMER_NM), *[str(p) for p in paths],
    ],
    cwd=root,
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the tmdump example failed")

rows = []
for line in run.stdout.splitlines():
    if line.startswith("!!"):
        print(line)
        continue
    seq, t = line.split("\t")
    rows.append((seq, float(t)))
if not rows:
    sys.exit("the tmdump example printed nothing")


def theirs(seq, dnac1, dnac2):
    return mt.Tm_NN(
        Seq(seq),
        nn_table=mt.DNA_NN3,   # SantaLucia (1998) unified
        saltcorr=5,            # SantaLucia (1998)
        Na=NA_MM,
        Mg=0,
        dNTPs=0,
        dnac1=dnac1,
        dnac2=dnac2,
    )


worst = (0.0, None)
offsets = []
for seq, mine in rows:
    t = theirs(seq, EQUIV, EQUIV)
    d = abs(mine - t)
    if d > worst[0]:
        worst = (d, (seq, mine, t))
    # Biopython's own defaults, for the convention note below.
    offsets.append(mine - theirs(seq, 250, 25))

print(f"{len(rows)} sequences from {len(paths)} file(s), 16-30 nt")
print(f"salt {NA_MM:g} mM; Ori's primer {PRIMER_NM:g} nM, Biopython given {EQUIV:g}/{EQUIV:g} nM to match it")
print()

TOL = 0.01
if worst[0] > TOL:
    seq, mine, t = worst[1]
    print(f"the tables disagree. Worst: {seq}")
    print(f"  Ori {mine:.4f} °C, Biopython {t:.4f} °C, a difference of {worst[0]:.4f}")
    print()
    print("A difference that is nearly constant across every sequence is the")
    print("salt correction or the terminal penalties; one that tracks a single")
    print("dinucleotide is that entry in the table.")
    sys.exit(1)

print(f"every sequence agrees within {worst[0]:.2e} °C — the table and the salt correction match.")
lo, hi = min(offsets), max(offsets)
print()
print("Against each tool's own defaults (Ori 250 nM primer; Biopython 250/25 nM),")
print(f"Ori reads {lo:+.2f} to {hi:+.2f} °C of Biopython. That is the strand-concentration")
print("convention, and Ori's is Primer3's — Equation B of oligotm.c, checked against")
print("the source. See the note at the top of this file.")
