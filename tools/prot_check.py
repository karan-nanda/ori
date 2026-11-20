"""Check what Ori reads out of a CDS against what the depositor wrote.

Ori's own tests translate sequences it also built, so they prove `translate`
agrees with `CODON_TABLE` -- not that Ori reads a *feature* correctly. Getting
a protein out of a CDS needs four things right at once: the feature's bounds,
its strand, `/codon_start`, and the reverse complement. A GenBank CDS usually
carries the depositor's own `/translation`, which is the answer independent of
every one of those.

So: for each CDS, compare Ori's residues with the file's `/translation`,
residue for residue, and report the first position that differs.

Two differences are expected and are not failures:

* **The trailing stop.** Ori translates the whole coding region, so a CDS
  that includes its stop codon ends in `*`; `/translation` never does.
* **An alternative initiation codon.** Under translation table 11 (bacteria,
  the `/transl_table` of every file here) a CDS may begin GTG or TTG and the
  depositor still writes `M`, because that is what the ribosome puts there.
  Ori translates the codon as itself, which is right for a residue in the
  middle of a protein and wrong for the first one. Reported as `start:`.

Anything else is a real disagreement.

Needs Biopython, and the network only if a file is named that is not on disk:

    uv run --no-project --with biopython python tools/prot_check.py [files...]

With no arguments it checks `samples/` and `tools/refs/`.
"""
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

args = sys.argv[1:]
if args:
    paths = [Path(a) for a in args]
else:
    paths = sorted(root.joinpath("samples").glob("*.gb")) + sorted(
        root.joinpath("tools", "refs").glob("*.gb")
    )
paths = [p for p in paths if p.exists()]
if not paths:
    sys.exit("no files to check")

# ---- what the depositor wrote ---------------------------------------------
# Keyed by (file, 0-based start, end, strand) so a file with several CDSs is
# matched up by position rather than by the order they come out.
wrote = {}
for path in paths:
    for rec in SeqIO.parse(str(path), "genbank"):
        for f in rec.features:
            if f.type != "CDS" or "translation" not in f.qualifiers:
                continue
            start = int(f.location.start)
            end = int(f.location.end)
            strand = "-" if f.location.strand == -1 else "+"
            wrote[(path.name, start, end, strand)] = {
                "aa": f.qualifiers["translation"][0].upper(),
                "codon_start": int(f.qualifiers.get("codon_start", ["1"])[0]),
                "name": f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0],
                "table": f.qualifiers.get("transl_table", ["1"])[0],
            }

if not wrote:
    sys.exit("none of those files has a CDS with a /translation")

# ---- what Ori reads -------------------------------------------------------
run = subprocess.run(
    ["cargo", "run", "-q", "-p", "ori-core", "--example", "prot", "--", *[str(p) for p in paths]],
    cwd=root,
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the prot example failed")

read = {}
for line in run.stdout.splitlines():
    if line.startswith("!!"):
        print(line)
        continue
    path, _name, start, end, strand, codon_start, aa = line.split("\t")
    read[(Path(path).name, int(start), int(end), strand)] = {
        "aa": aa,
        "codon_start": int(codon_start),
    }

# ---- compare --------------------------------------------------------------
problems = []
checked = 0
for key, theirs in sorted(wrote.items()):
    fname, start, end, strand = key
    mine = read.get(key)
    if mine is None:
        # Not a translation disagreement: Ori placed the feature elsewhere, or
        # dropped it. Either way the bounds are the finding.
        near = [k for k in read if k[0] == fname]
        problems.append(f"{fname} {theirs['name']} {start}..{end}{strand}: Ori has no such CDS; it has {sorted(near)}")
        continue

    checked += 1
    a, b = mine["aa"], theirs["aa"]
    notes = []
    if mine["codon_start"] != theirs["codon_start"]:
        problems.append(
            f"{fname} {theirs['name']}: /codon_start is {theirs['codon_start']}, Ori used {mine['codon_start']}"
        )
    if a.endswith("*"):
        a = a[:-1]
        notes.append("dropped the stop")
    elif "*" not in a:
        notes.append("no stop codon in the feature")
    if "*" in a:
        problems.append(
            f"{fname} {theirs['name']}: a stop codon {a.index('*') + 1} residues in, mid-protein"
        )
    if len(a) == len(b) and a[:1] != b[:1] and a[1:] == b[1:]:
        notes.append(f"start: {a[0]} vs {b[0]} (table {theirs['table']} initiation)")
        a = b[:1] + a[1:]

    if a != b:
        if len(a) != len(b):
            problems.append(
                f"{fname} {theirs['name']} {start}..{end}{strand}: {len(a)} residues, the file says {len(b)}"
            )
        else:
            i = next(i for i in range(len(a)) if a[i] != b[i])
            problems.append(
                f"{fname} {theirs['name']} {start}..{end}{strand}: residue {i + 1} is {a[i]}, the file says {b[i]}"
                f" ({a[max(0, i - 3):i + 4]} vs {b[max(0, i - 3):i + 4]})"
            )
    else:
        print(f"ok   {fname:22} {theirs['name']:12} {start:>6}..{end:<6}{strand} {len(b):>4} aa"
              + (f"  [{'; '.join(notes)}]" if notes else ""))

print()
if problems:
    print(f"{len(problems)} disagreement(s) over {checked} CDS:")
    for p in problems:
        print(f"  !! {p}")
    sys.exit(1)
print(f"every one of {checked} CDS translates to the protein its depositor wrote.")
