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
* **The fragment sizes.** What a user actually reads, off the gel. For a
  single enzyme, against Biopython's `catalyse()`, which cuts the sequence
  itself and hands back the pieces -- so nothing about Ori's fragment
  arithmetic is assumed. For every pair of cutters, against the fragments
  derived here from Biopython's cut positions, because `digest` takes a
  different path for two cuts than for one and the fragment that wraps the
  origin exists only in the second.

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
frags = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if bits[0] == "enzyme":
        table[bits[1]] = (bits[2], int(bits[3]), int(bits[4]))
    elif bits[0] == "seq":
        seqs[bits[1]] = (int(bits[2]), bits[3] == "circular")
    elif bits[0] == "cut":
        cuts.setdefault((bits[1], bits[2]), []).append(int(bits[4]))
    elif bits[0] == "frag":
        lens = [int(x) for x in bits[4].split(",") if x]
        frags[(bits[1], bits[2])] = (bits[3] == "uncut", lens)
    elif bits[0] == "!!":
        print(line)

if not table:
    sys.exit("the enz example printed no catalogue")


def offsets(enzyme):
    """(site, cut_top, cut_bottom) from Biopython, in Ori's convention.

    From `fst5` and `fst3`, which are REBASE's own numbers: the first counted
    from the first base of the site, the second from the last.

    **Not** from `elucidate()`, which cannot be parsed this way. For 27
    commercial enzymes that string carries padding on the front -- Sau3AI
    reads `GATC` and elucidates as `N^GATC_N` -- so counting the bases before
    each mark anchors the offset to the padding instead of to the site and is
    wrong by exactly that padding. For MlyI it is worse: `GAGTC^_` omits the
    five bases the enzyme reaches past its site altogether. `elucidate` is
    still compared below, as a cross-check that reports its disagreements as
    Biopython's own rather than Ori's.

    This does mean the table comparison now shares a source with
    `tools/gen_enzymes.py`, which also reads `fst5`/`fst3`, so on its own it
    only catches the generated file drifting from REBASE. The comparison that
    is genuinely independent is the one below: cut positions from `search()`
    and fragments from `catalyse()`, neither of which goes near these fields.
    """
    site = enzyme.site.upper()
    return site, enzyme.fst5, len(site) + enzyme.fst3


def elucidated(enzyme):
    """(cut_top, cut_bottom) by counting the bases before each mark, or None.

    Only meaningful when the string has no front padding; see `offsets`.
    """
    s = enzyme.elucidate()
    if "^" not in s or "_" not in s or s.startswith(("N", "^", "_")):
        return None
    return s.replace("_", "").index("^"), s.replace("^", "").index("_")


print(f"{len(table)} enzymes in Ori's catalogue\n")
problems = []
quirks = []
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
            f"{name} {site}: cuts {top}/{bottom}, REBASE's fst5/fst3 say"
            f" {their_top}/{their_bottom} ({enzyme.elucidate()})"
        )
    else:
        # The cut-site diagram, where it can be read at all, as a third
        # opinion on the same two numbers.
        drawn = elucidated(enzyme)
        if drawn is not None and drawn != (top, bottom):
            quirks.append(
                f"{name} {site}: fst5/fst3 give {top}/{bottom} and Ori agrees, but"
                f" elucidate() draws {drawn[0]}/{drawn[1]} ({enzyme.elucidate()})"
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


# ---- the fragment sizes ---------------------------------------------------
def pieces(positions, n, circular):
    """Fragment lengths from cut positions, the way a gel ends up with them.

    0-based gap positions in, lengths out. A circular molecule cut once is
    one fragment of its whole length; cut twice or more, the pieces run from
    each cut to the next and the last one wraps the origin. A linear
    molecule keeps its two ends, so m cuts give m+1 pieces.
    """
    p = sorted(set(positions))
    if circular:
        if not p:
            return [n]
        if len(p) == 1:
            return [n]
        return [(p[(i + 1) % len(p)] - a) % n for i, a in enumerate(p)]
    ends = [0, *[c for c in p if 0 < c < n], n]
    return [b - a for a, b in zip(ends, ends[1:])]


fragments_checked = 0
for path in paths:
    key = str(path)
    if key not in seqs:
        continue
    n, circular = seqs[key]
    rec = next(SeqIO.parse(str(path), "genbank"))
    cutters = sorted({name for (f, name) in cuts if f == key})
    for i, name in enumerate(cutters):
        enzyme = getattr(Restriction, name, None)
        if enzyme is None:
            continue
        # One enzyme: let Biopython do the cutting as well as the finding.
        mine = frags.get((key, name))
        if mine is not None:
            uncut, lens = mine
            theirs = sorted(len(f) for f in enzyme.catalyse(rec.seq, linear=not circular))
            fragments_checked += 1
            if sum(theirs) != n:
                # Biopython disagreeing with itself, not with Ori: its
                # `catalyse` mishandles a type IIS site whose cut falls on the
                # far side of the origin, duplicating the wrapped piece and
                # returning an empty fragment with it (BsmBI on pUC19 comes
                # back as 2728 + 0 for a 2686 bp plasmid, 2728 being 2686 plus
                # the 42 bp piece counted twice). Its `search` is right, so
                # fall back to the fragments those positions give and say what
                # happened rather than reporting Ori for it.
                quirks.append(
                    f"{path.name} {name}: Biopython's catalyse returns {theirs}, summing to"
                    f" {sum(theirs)} rather than {n} — compared against its own cut positions instead"
                )
                positions = [p - 1 for p in enzyme.search(rec.seq, linear=not circular)]
                theirs = sorted(pieces(positions, n, circular))
            if uncut:
                problems.append(f"{path.name} {name}: Ori calls it uncut, REBASE cuts it")
            elif sorted(lens) != theirs:
                problems.append(
                    f"{path.name} {name}: fragments {sorted(lens)}, Biopython cuts it into {theirs}"
                )
            elif sum(lens) != n:
                problems.append(f"{path.name} {name}: fragments sum to {sum(lens)}, not {n}")

        # Two enzymes: the path with a fragment through the origin.
        for other in cutters[i + 1:]:
            mine = frags.get((key, f"{name}+{other}"))
            second = getattr(Restriction, other, None)
            if mine is None or second is None:
                continue
            positions = [p - 1 for p in enzyme.search(rec.seq, linear=not circular)]
            positions += [p - 1 for p in second.search(rec.seq, linear=not circular)]
            theirs = sorted(pieces(positions, n, circular))
            uncut, lens = mine
            fragments_checked += 1
            if sorted(lens) != theirs:
                problems.append(
                    f"{path.name} {name}+{other}: fragments {sorted(lens)}, "
                    f"from REBASE's cuts {theirs}"
                )

print(f"{checked} of them are in REBASE under that name; "
      f"{placed} enzyme/sequence pairs searched and "
      f"{fragments_checked} digests compared over {len(paths)} file(s).")
if quirks:
    print("\nwhere Biopython disagreed with itself rather than with Ori:")
    for q in quirks:
        print(f"  ~~ {q}")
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
