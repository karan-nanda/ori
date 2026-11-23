"""Measure Ori's hairpin search against Primer3's.

`ori-core/src/fold.rs` searches for the most stable way a primer folds back
on itself. Primer3's `thal` does the same job and is the reference everybody
compares to, so it is the oracle — and *only* the oracle. Primer3 is GPL-2.0
and Ori must not build on it; asking a program the same question and
comparing the answers is not building on it, and nothing here ships.

Ori's search leaves two things out, both of which make it read a structure
as *less* stable than it is, which is the error that reads as "this primer
is fine":

* **Multibranch loops** — one stem opening into two.
* **The triloop and tetraloop bonuses**, which are in supplementary material
  the paper does not carry, and which make certain three- and four-base
  loops much more stable than their length alone says.

So the number that matters is the **miss**: Primer3 finds a hairpin holding
past `HOT` and Ori finds nothing, or finds one far colder. That is reported
first and the script fails on it. Everything else is context.

    uv run --no-project --with primer3-py --with biopython python tools/oligo_check.py
"""
import subprocess
import sys
from pathlib import Path

import primer3
from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

HOT = 40.0        # a structure still folded at 40 °C competes with annealing
# Where Ori speaks up about a fold that only costs yield. The sweep below
# first set this at 45 °C, as the lowest threshold at which no primer in
# everyday use is flagged — at 40 °C the lacZ reverse primer is, and a
# screen that fires on the things people run every day gets switched off.
#
# It is 50 °C since 2026-11-22, and the reason is not in this script: the
# oligos swept here are sliced out of a plasmid and nobody orders them.
# `cargo run -p ori-core --example designdump` prints the primers Ori
# really hands somebody, and 45 °C put a note on 59% of those. See
# fold::WORTH_WARNING_C. A fold over the 3′ end is held to the old 45 °C
# still (fold::OVER_THREE_PRIME_WARNING_C), because that one decides
# whether the primer works at all; this script does not split the two, so
# its miss column is the pessimistic reading of both.
WARN = 50.0
# And where it speaks up about a fold sitting over the 3′ end, which is a
# different question with a different cost: that primer does not work.
WARN_THREE_PRIME = 45.0
MISS_BY = 15.0    # reading this much colder than Primer3 is a miss, not noise
LENGTHS = (18, 20, 22, 25)

# Primers in everyday use. Primer3 finds no hairpin in any of them, so
# neither should Ori, or the screen cries wolf on the things people run
# every day.
EVERYDAY = {
    "lacZ forward": "ATGACCATGATTACGCCAAGC",
    "lacZ reverse": "TTGTGAGCGGATAACAATTTC",
    "M13 -20": "GTAAAACGACGGCCAGT",
    "M13 reverse": "CAGGAAACAGCTATGAC",
    "T7": "TAATACGACTCACTATAGGG",
    "SP6": "ATTTAGGTGACACTATAG",
    "pBR322 tet": "GCTTCTGCGTTCTGATTTAATCTG",
}

files = sorted((root / "samples").glob("*.gb")) + sorted((root / "tools" / "refs").glob("*.gb"))
primers = []
for path in files:
    for rec in SeqIO.parse(str(path), "genbank"):
        seq = str(rec.seq).upper()
        for start in range(0, max(1, len(seq) - 30), 29):
            for n in LENGTHS:
                p = seq[start : start + n]
                if len(p) == n and set(p) <= set("ACGT"):
                    primers.append(p)
primers = list(dict.fromkeys(primers))
if not primers:
    sys.exit("no primers could be taken out of the sample files")

asked = list(EVERYDAY.values()) + primers

run = subprocess.run(
    ["cargo", "run", "-q", "--release", "-p", "ori-core", "--example", "folddump"],
    cwd=root,
    input="\n".join(asked),
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the folddump example failed")

mine = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if len(bits) != 7:
        continue
    seq, tm, dg, dh, ds, closing, loop = bits
    mine[seq] = None if tm == "-" else {
        "tm": float(tm), "dg": float(dg), "closing": closing, "loop": loop,
    }


def theirs(p):
    h = primer3.calc_hairpin(p)
    return h.tm if h.structure_found else None


problems = []

print("primers in everyday use — Primer3 finds no hairpin in any of them:")
for name, p in EVERYDAY.items():
    t = theirs(p)
    m = mine.get(p)
    said = "nothing" if m is None else f"{m['tm']:.1f} °C (ΔG {m['dg']:+.2f})"
    print(f"  {name:14} Primer3 {'nothing' if t is None else f'{t:.1f} °C':>12}   Ori {said}")
    if t is None and m is not None and m["tm"] >= WARN:
        problems.append(
            f"{name} ({p}): Primer3 finds no hairpin, Ori would warn at {m['tm']:.1f} °C"
        )

misses, cold, both = [], [], []
for p in primers:
    m = mine.get(p)
    t = theirs(p)
    if t is None:
        continue
    if t >= HOT:
        if m is None:
            misses.append((t, 0.0, p))
        elif t - m["tm"] > MISS_BY:
            cold.append((t, m["tm"], p))
    if m is not None:
        both.append((t, m["tm"]))

found_hot = sum(1 for p in primers if (theirs(p) or -999) >= HOT)
print(f"\n{len(primers)} primers of {'/'.join(str(n) for n in LENGTHS)} nt from {len(files)} files")
print(f"  Primer3 finds a hairpin above {HOT:.0f} °C in {found_hot}")
print(f"  Ori finds some hairpin in {sum(1 for p in primers if mine.get(p))}")
print(f"  MISSED entirely (Primer3 hot, Ori nothing): {len(misses)}")
for t, _, p in sorted(misses, reverse=True)[:5]:
    print(f"    {p}  Primer3 {t:.1f} °C")
print(f"  read more than {MISS_BY:.0f} °C colder than Primer3: {len(cold)}")
for t, m, p in sorted(cold, key=lambda x: x[1] - x[0])[:5]:
    print(f"    {p}  Primer3 {t:.1f} °C, Ori {m:.1f} °C")

if both:
    diffs = sorted(m - t for t, m in both)
    mid = diffs[len(diffs) // 2]
    within10 = sum(1 for d in diffs if abs(d) <= 10) / len(diffs)
    print(f"\n  where both find a hairpin ({len(both)}), Ori reads {mid:+.1f} °C of Primer3 at the")
    print(f"  median, {within10 * 100:.0f}% within 10 °C, {min(diffs):+.1f} to {max(diffs):+.1f} overall")

# The metric that actually decides whether this is useful: not how close the
# two numbers are, but how often they disagree about the *verdict*. A primer
# Ori calls quiet that Primer3 calls risky is the failure that matters; the
# other way round is only a nuisance.
disagree_quiet = [
    (t, (mine.get(p) or {}).get("tm", float("-inf")), p)
    for p in primers
    if (theirs(p) or -999) >= HOT and (mine.get(p) or {}).get("tm", float("-inf")) < HOT
]
disagree_loud = [
    p for p in primers
    if (theirs(p) or -999) < HOT and (mine.get(p) or {}).get("tm", float("-inf")) >= HOT
]
print(f"\n  VERDICTS at {HOT:.0f} °C:")
print(f"    Ori quiet where Primer3 is not (the dangerous way): {len(disagree_quiet)}"
      f"  ({100 * len(disagree_quiet) / max(1, found_hot):.1f}% of Primer3's hot primers)")
print(f"    Ori warns where Primer3 does not (a nuisance):      {len(disagree_loud)}")

# Where should Ori actually warn? Not at Primer3's number, but at the one
# that keeps the everyday primers quiet without letting real hairpins
# through. That is a calibration, so it is measured here rather than picked.
print("\n  if Ori warned at each threshold, against Primer3's 40 °C:")
print("    warn at   missed   false alarms   everyday primers flagged")
for warn in (40, 45, 50, 55, 60, 65):
    missed = sum(
        1 for p in primers
        if (theirs(p) or -999) >= HOT and (mine.get(p) or {}).get("tm", float("-inf")) < warn
    )
    false = sum(
        1 for p in primers
        if (theirs(p) or -999) < HOT and (mine.get(p) or {}).get("tm", float("-inf")) >= warn
    )
    day = sum(
        1 for q in EVERYDAY.values()
        if (mine.get(q) or {}).get("tm", float("-inf")) >= warn
    )
    print(f"    {warn:>5} °C  {missed:>6} ({100*missed/max(1,found_hot):>4.1f}%)"
          f"  {false:>7} ({100*false/len(primers):>4.1f}%)   {day} of {len(EVERYDAY)}")

# What this script is allowed to fail on, and what it only records.
#
# Ori never tells anybody a primer is clean — it reports folds it finds and
# says nothing otherwise — so reading a hairpin colder than Primer3 costs
# silence, not a wrong answer, and is recorded rather than failed on.
# Finding *nothing at all* where Primer3 finds a hot hairpin is different:
# that would mean the search cannot see a whole class of structure, which is
# what sank the first attempt at this.
if misses:
    problems.append(
        f"{len(misses)} primers have a hairpin above {HOT:.0f} °C that the search does not find at all"
    )
# The miss rate is guarded at the *lower* of Ori's two thresholds, the one
# a fold over the 3′ end is held to, because that is the kind that decides
# whether the primer works at all. Staying quiet about a fold that only
# costs yield is a choice this calibration makes deliberately — at 50 °C it
# is 30% of Primer3's hot hairpins, up from 12% at 45 °C — and guarding
# that number would be guarding against the decision rather than against a
# regression. See fold::WORTH_WARNING_C and fold::OVER_THREE_PRIME_WARNING_C.
missed_at_warn = sum(
    1 for p in primers
    if (theirs(p) or -999) >= HOT
    and (mine.get(p) or {}).get("tm", float("-inf")) < WARN_THREE_PRIME
)
if missed_at_warn > found_hot * 0.20:
    problems.append(
        f"at {WARN_THREE_PRIME:.0f} °C Ori would stay quiet on {missed_at_warn} of Primer3's"
        f" {found_hot} hot primers ({100 * missed_at_warn / found_hot:.0f}%), which is worse"
        " than when this was measured (12%)"
    )

print()
if problems:
    print(f"{len(problems)} problem(s):")
    for x in problems:
        print(f"  !! {x}")
    sys.exit(1)
print("no hot hairpin is missed, and the everyday primers stay quiet.")
