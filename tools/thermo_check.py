"""Check the mismatch tables against Biopython, on duplexes that hold one.

`tools/tm_check.py` holds Ori's perfect-duplex melting to 5e-7 °C of
Biopython, which covers the ten Watson-Crick stacks. It says nothing about
the 51 mismatch parameters `tools/gen_thermo.py` wrote out, and those are
the ones a folding calculation leans on: a hairpin or a self-dimer is mostly
*not* a perfect duplex, which is the whole reason the naive perfect-stem
version of this missed 43% of Primer3's hairpins.

So: build duplexes out of real plasmid sequence, put a single mismatch in
each at every interior position and in every wrong base, and compare Ori's
melting temperature with Biopython's `Tm_NN` reading its own `DNA_IMM1`.

Only interior mismatches are used. Biopython handles a mismatched *end*
with a terminal-mismatch and dangling-end treatment that Ori does not claim
to reproduce yet, and comparing those would be comparing two different
models rather than the same model's numbers.

Needs Biopython:

    uv run --no-project --with biopython python tools/thermo_check.py
"""
import subprocess
import sys
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

NA_MM = 50.0
PRIMER_NM = 250.0
LENGTH = 20
TOL = 0.01  # °C


def complement(b):
    return {"A": "T", "T": "A", "G": "C", "C": "G"}[b]


# ---- the duplexes to ask about --------------------------------------------
cases = []  # (top 5'->3', bottom 3'->5')
files = sorted((root / "samples").glob("*.gb"))
for path in files:
    for rec in SeqIO.parse(str(path), "genbank"):
        seq = str(rec.seq).upper()
        for start in range(0, min(len(seq) - LENGTH, 4000), 211):
            top = seq[start : start + LENGTH]
            if set(top) - set("ACGT"):
                continue
            perfect = "".join(complement(b) for b in top)
            cases.append((top, perfect))
            # One mismatch at a time, never at either end.
            for i in range(1, LENGTH - 1):
                for wrong in "ACGT":
                    if wrong == perfect[i]:
                        continue
                    bottom = perfect[:i] + wrong + perfect[i + 1 :]
                    cases.append((top, bottom))

cases = list(dict.fromkeys(cases))
if not cases:
    sys.exit("no duplexes could be built")

# ---- what Ori says ---------------------------------------------------------
run = subprocess.run(
    ["cargo", "run", "-q", "--release", "-p", "ori-core", "--example", "thermodump"],
    cwd=root,
    input="\n".join(f"{t}\t{b}" for t, b in cases),
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the thermodump example failed")

mine = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if len(bits) != 5:
        continue
    top, bottom, dh, ds, tm = bits
    mine[(top, bottom)] = None if tm == "-" else float(tm)

# ---- what Biopython says ---------------------------------------------------
# Biopython wants the complementary strand written 5'->3'.
worst = (0.0, None)
compared = only_ori = both_refuse = 0
only_them = []
problems = []
for top, bottom in cases:
    got = mine.get((top, bottom))
    try:
        theirs = mt.Tm_NN(
            Seq(top),
            c_seq=Seq(bottom),
            nn_table=mt.DNA_NN3,
            imm_table=mt.DNA_IMM1,
            saltcorr=5,
            Na=NA_MM,
            Mg=0,
            dNTPs=0,
            dnac1=PRIMER_NM / 2,
            dnac2=PRIMER_NM / 2,
        )
    except ValueError:
        # Biopython has no parameter for that neighbourhood either. Ori
        # answering where Biopython will not is worth knowing about, so it
        # is counted rather than passed over.
        theirs = None
    # Four cases, and only two of them are interesting.
    if got is None and theirs is None:
        both_refuse += 1
        continue
    if got is None:
        only_them.append((top, bottom, theirs))
        continue
    if theirs is None:
        only_ori += 1
        continue
    compared += 1
    d = abs(got - theirs)
    if d > worst[0]:
        worst = (d, (top, bottom, got, theirs))

mismatched = sum(1 for t, b in cases if any(x != y for x, y in zip(b, "".join({"A": "T", "T": "A", "G": "C", "C": "G"}[c] for c in t))))
print(f"{len(cases)} duplexes of {LENGTH} bp from {len(files)} files")
print(f"  {mismatched} of them hold a mismatch")
print(f"  {compared} both answered and compared")
print(f"  {both_refuse} neither would answer — the measured mismatch set is small, and"
      f" agreeing about what is unmeasured is as important as agreeing about what is not")
print(f"  {only_ori} answered by Ori where Biopython has no data")
print(f"  {len(only_them)} answered by Biopython where Ori has none")

if only_them:
    problems.append(
        f"{len(only_them)} duplexes Biopython can score and Ori refuses, e.g."
        f" {only_them[0][0]}/{only_them[0][1]}"
    )
if compared < 50:
    problems.append(f"only {compared} duplexes could be compared — too few to mean anything")
if worst[0] > TOL:
    top, bottom, got, theirs = worst[1]
    problems.append(
        f"worst disagreement {worst[0]:.4f} °C\n"
        f"     top    5'-{top}-3'\n"
        f"     bottom 3'-{bottom}-5'\n"
        f"     Ori {got:.4f} °C, Biopython {theirs:.4f} °C"
    )
else:
    print(f"  every one agrees within {worst[0]:.2e} °C")

print()
if problems:
    for p in problems:
        print(f"  !! {p}")
    sys.exit(1)
print("the mismatch parameters and the duplex arithmetic match Biopython.")
