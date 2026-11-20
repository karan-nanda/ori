"""Check Ori's restriction enzyme catalogue against REBASE's own.

The 59 entries in `ori-core/src/enzymes.rs` were transcribed by hand from
catalogue pages. Ori's unit tests prove the table is self-consistent and that
ten named enzymes each cut pUC19 once -- neither of which would notice a cut
offset that is wrong by one, or right for the top strand and mirrored wrongly
onto the bottom. A wrong offset is the worst kind of error here, because the
fragment sizes on the gel stay plausible while the overhang Ori reports for a
ligation is not the one in the tube.

Biopython's `Bio.Restriction` carries REBASE's table, so it is the independent
answer. Two things are compared:

* **The table.** Site and both cut offsets, read out of Biopython's
  `elucidate()` string (`G^AATT_C`) rather than its `fst5`/`fst3`, which are
  relative to different ends and are easy to misread in the same way the
  catalogue pages are.
* **Where the cuts land.** Every position `find_sites` returns for each file
  given, against `search()`. This is the half the table cannot cover: an
  offset can be transcribed correctly and still be applied the wrong way
  round on the bottom strand, or dropped at the origin.

Needs Biopython, nothing else, and writes nothing:

    uv run --no-project --with biopython python tools/enzyme_check.py [files...]

With no arguments it checks against `samples/pBR322.gb` and `samples/pUC19.gb`.
"""
import subprocess
import sys
from collections import Counter
from pathlib import Path

from Bio import Restriction, SeqIO

root = Path(__file__).resolve().parent.parent

args = sys.argv[1:]
paths = [Path(a) for a in args] if args else [
    root / "samples" / "pBR322.gb",
    root / "samples" / "pUC19.gb",
]
paths = [p for p in paths if p.exists()]

# ---- what Ori holds -------------------------------------------------------
run = subprocess.run(
    ["cargo", "run", "-q", "-p", "ori-core", "--example", "enz", "--", *[str(p) for p in paths]],
    cwd=root,
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the enz example failed")

table = {}
cuts = {}
seqs = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if bits[0] == "enzyme":
        table[bits[1]] = (bits[2], int(bits[3]), int(bits[4]))
    elif bits[0] == "seq":
        seqs[bits[1]] = (int(bits[2]), bits[3] == "circular")
    elif bits[0] == "cut":
        cuts.setdefault((bits[1], bits[2]), []).append(int(bits[4]))
    elif bits[0] == "!!":
        print(line)

if not table:
    sys.exit("the enz example printed no catalogue")


def offsets(enzyme):
    """(site, cut_top, cut_bottom) from Biopython, in Ori's convention.

    `elucidate()` marks the top-strand cut with `^` and the bottom with `_`,
    both inside the site as written with N padding where the enzyme cuts
    outside it. Ori's offsets are counts of bases before each mark, so the
    marks are simply located after the other one is removed.
    """
    s = enzyme.elucidate()
    top = s.replace("_", "").index("^")
    bottom = s.replace("^", "").index("_")
    return enzyme.site.upper(), top, bottom


print(f"{len(table)} enzymes in Ori's catalogue\n")
problems = []
unknown = []
checked = 0
for name, (site, top, bottom) in sorted(table.items()):
    enzyme = getattr(Restriction, name, None)
    if enzyme is None:
        unknown.append(name)
        continue
    checked += 1
    their_site, their_top, their_bottom = offsets(enzyme)
    if site != their_site:
        problems.append(f"{name}: site {site}, REBASE says {their_site}")
    elif (top, bottom) != (their_top, their_bottom):
        problems.append(
            f"{name} {site}: cuts {top}/{bottom}, REBASE says {their_top}/{their_bottom}"
            f" ({enzyme.elucidate()})"
        )

# ---- where the cuts land --------------------------------------------------
placed = 0
for path in paths:
    key = str(path)
    if key not in seqs:
        continue
    n, circular = seqs[key]
    rec = next(SeqIO.parse(str(path), "genbank"))
    if len(rec.seq) != n:
        problems.append(f"{path.name}: Ori read {n} bases, Biopython {len(rec.seq)}")
        continue
    for name in sorted(table):
        enzyme = getattr(Restriction, name, None)
        if enzyme is None:
            continue
        # Biopython gives 1-based positions of the base after the cut; Ori's
        # `cut` is the 0-based gap before it.
        theirs = Counter(p - 1 for p in enzyme.search(rec.seq, linear=not circular))
        mine = Counter(cuts.get((key, name), []))
        placed += 1
        if mine != theirs:
            extra = sorted((mine - theirs).elements())
            missing = sorted((theirs - mine).elements())
            bits = []
            if extra:
                bits.append(f"cuts at {extra} that REBASE does not")
            if missing:
                bits.append(f"misses cuts at {missing}")
            problems.append(f"{path.name} {name} ({table[name][0]}): " + ", and ".join(bits))

print(f"{checked} of them are in REBASE under that name; "
      f"{placed} enzyme/sequence pairs searched over {len(paths)} file(s).")
if unknown:
    print(f"\nnot in Biopython's REBASE table under that name: {', '.join(unknown)}")
    print("  (check the spelling against the supplier's catalogue -- a name a")
    print("   buyer types has to be the name on the tube)")
print()
if problems:
    print(f"{len(problems)} disagreement(s):")
    for p in problems:
        print(f"  !! {p}")
    sys.exit(1)
print("every enzyme agrees with REBASE, site, offsets and cut positions.")
