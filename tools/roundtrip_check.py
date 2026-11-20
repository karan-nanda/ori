"""Hand a file to Ori, take the GenBank back, and have somebody else read it.

"It has to hand files back" is the first thing a team buys on, and the claim
is about other people's software, so it is checked against other people's
software. Ori's own `pbr322_round_trips` test reads what Ori wrote with Ori's
own reader, which cannot notice a file that is wrong in the same way at both
ends -- and that is not hypothetical here: Biopython could not read a single
GenBank file Ori had ever written until the LOCUS line was fixed to reach
the columns a reader indexes into, and Ori's tests were green throughout.

So for each file: parse it with Biopython, write it out through Ori, parse
*that* with Biopython, and compare the two readings. What has to survive:

* every base, exactly, and the topology
* every feature that is not `source`, by kind, bounds and strand -- Ori drops
  `source` on purpose, and that is the only kind allowed to go missing
* the label a feature is known by, since a feature whose name is gone is a
  feature nobody can find again

Positions are compared as Biopython reports them from both files, so no
coordinate convention of Ori's is taken on trust.

Needs Biopython. Writes only into `scratch/roundtrip/` on D:, never C::

    uv run --no-project --with biopython python tools/roundtrip_check.py [files...]

With no arguments it checks `samples/` and `tools/refs/`.
"""
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

out_dir = root.parent / "scratch" / "roundtrip"
if str(out_dir.resolve()).upper().startswith("C:"):
    sys.exit(f"refusing to write onto C: ({out_dir}) -- see CLAUDE.md")
out_dir.mkdir(parents=True, exist_ok=True)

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


def label_of(f):
    """What a feature is known by, however the file says it."""
    for key in ("label", "gene", "product", "note"):
        if key in f.qualifiers:
            return f.qualifiers[key][0]
    return ""


def features_of(rec):
    out = {}
    for f in rec.features:
        if f.type == "source":
            continue
        key = (f.type, int(f.location.start), int(f.location.end), f.location.strand)
        out.setdefault(key, []).append(label_of(f))
    return out


problems = []
for path in paths:
    try:
        before = next(SeqIO.parse(str(path), "genbank"))
    except StopIteration:
        problems.append(f"{path.name}: Biopython found no record in the original")
        continue

    run = subprocess.run(
        ["cargo", "run", "-q", "-p", "ori-core", "--example", "gbout", "--", str(path)],
        cwd=root,
        capture_output=True,
        text=True,
    )
    if run.returncode != 0:
        problems.append(f"{path.name}: Ori would not write it back -- {run.stderr.strip()}")
        continue

    written = out_dir / f"{path.stem}.ori.gb"
    written.write_text(run.stdout, encoding="utf-8", newline="")

    try:
        after = next(SeqIO.parse(str(written), "genbank"))
    except (StopIteration, ValueError) as e:
        problems.append(f"{path.name}: Biopython cannot read what Ori wrote -- {e}")
        continue

    # ---- the bases ----
    if str(before.seq).upper() != str(after.seq).upper():
        if len(before.seq) != len(after.seq):
            problems.append(
                f"{path.name}: {len(after.seq)} bases came back, {len(before.seq)} went in"
            )
        else:
            i = next(i for i in range(len(before.seq))
                     if str(before.seq)[i].upper() != str(after.seq)[i].upper())
            problems.append(f"{path.name}: base {i + 1} came back as {after.seq[i]}, was {before.seq[i]}")

    # ---- the topology ----
    was = before.annotations.get("topology")
    now = after.annotations.get("topology")
    if was != now:
        problems.append(f"{path.name}: topology came back as {now!r}, was {was!r}")

    # ---- the features ----
    fb, fa = features_of(before), features_of(after)
    for key in sorted(fb, key=str):
        if key not in fa:
            kind, start, end, strand = key
            problems.append(
                f"{path.name}: the {kind} at {start}..{end}"
                f"{'(-)' if strand == -1 else ''} did not come back"
                f" ({', '.join(x for x in fb[key] if x) or 'unlabelled'})"
            )
        else:
            lost = [x for x in fb[key] if x and x not in fa[key]]
            if lost:
                problems.append(
                    f"{path.name}: the {key[0]} at {key[1]}..{key[2]} came back unnamed,"
                    f" was {lost[0]!r}"
                )
    extra = [k for k in fa if k not in fb]
    if extra:
        problems.append(
            f"{path.name}: {len(extra)} feature(s) came back that did not go in, e.g. {sorted(extra, key=str)[0]}"
        )

    if not any(p.startswith(path.name + ":") for p in problems):
        print(f"ok   {path.name:22} {len(after.seq):>6} bp  {now or '?':8} "
              f"{len(fb):>3} features, all of them back with their names")

print()
print(f"{len(paths)} file(s) through Ori and back, read at both ends by Biopython.")
print(f"what Ori wrote is in {out_dir}")
if problems:
    print(f"\n{len(problems)} thing(s) did not survive:")
    for p in problems:
        print(f"  !! {p}")
    sys.exit(1)
print("\neverything survived: bases, topology, and every feature with its name.")
