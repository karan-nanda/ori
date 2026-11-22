"""Measure Ori's self-dimer search against Primer3's.

`fold::self_dimer` looks for the most stable way two copies of one primer
anneal to each other. Primer3's `calc_homodimer` does the same job, so it is
the oracle — and *only* the oracle. Primer3 is GPL-2.0 and Ori must not build
on it; asking a program the same question and comparing the answers is not
building on it, and nothing here ships. See the licence note in NOTES.md.

Ori's search leaves bulges and internal loops out, which makes it read some
dimers as *less* stable than Primer3 does. That is the error that reads as
"this primer is fine", so it is the number reported first:

* a **miss** is Primer3 finding a dimer holding past `HOT` where Ori finds
  nothing at all, or finds one more than `MISS_BY` colder. Finding nothing
  at all is what the script fails on, because it would mean a whole class of
  structure is invisible to the search.
* the **everyday primers** must stay quiet, or the screen gets switched off.
  This is the harder half for dimers than it was for hairpins: a dimer needs
  no loop to turn round, so any primer with a GC-rich patch has one.

    uv run --no-project --with primer3-py --with biopython python tools/dimer_check.py
"""
import subprocess
import sys
from pathlib import Path

import primer3
from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

HOT = 40.0        # a dimer still annealed at 40 °C competes with the template
# Where Ori speaks up. Taken off the sweep below: the everyday primers stay
# quiet at every threshold down to 30 °C, so what decides it is the
# false-alarm rate — 0.6% here against 3.6% at 30 °C, for 6% more of
# Primer3's hot dimers. See fold::DIMER_WORTH_WARNING_C.
WARN = 35.0
MISS_BY = 15.0    # reading this much colder than Primer3 is a miss, not noise
LENGTHS = (18, 20, 22, 25)

# Primers in everyday use. Whatever Ori warns at has to leave these alone.
EVERYDAY = {
    "lacZ forward": "ATGACCATGATTACGCCAAGC",
    "lacZ reverse": "TTGTGAGCGGATAACAATTTC",
    "M13 -20": "GTAAAACGACGGCCAGT",
    "M13 reverse": "CAGGAAACAGCTATGAC",
    "T7": "TAATACGACTCACTATAGGG",
    "SP6": "ATTTAGGTGACACTATAG",
    "pBR322 tet": "GCTTCTGCGTTCTGATTTAATCTG",
}

# And one that is a known dimer: its own reverse complement, so the two
# copies pair end to end with both 3′ ends in the duplex. If the search
# cannot see this it can see nothing.
KNOWN_DIMER = "GGGGGGGGCCCCCCCC"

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

asked = list(EVERYDAY.values()) + [KNOWN_DIMER] + primers

run = subprocess.run(
    ["cargo", "run", "-q", "--release", "-p", "ori-core", "--example", "dimerdump"],
    cwd=root,
    input="\n".join(asked),
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the dimerdump example failed")

mine = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if len(bits) != 10:
        continue
    seq, tm, dg, dh, ds, paired, helices, top, partner, ext = bits
    mine[seq] = None if tm == "-" else {
        "tm": float(tm), "dg": float(dg), "paired": int(paired),
        "helices": int(helices), "top": top, "partner": partner,
        "extends": ext == "extends",
    }


def theirs(p):
    d = primer3.calc_homodimer(p)
    return d.tm if d.structure_found else None


def my_tm(p):
    return (mine.get(p) or {}).get("tm", float("-inf"))


problems = []

print("the known dimer — its own reverse complement, both 3′ ends paired:")
m = mine.get(KNOWN_DIMER)
t = theirs(KNOWN_DIMER)
if m is None:
    said = "nothing"
else:
    reach = "extends" if m["extends"] else "no 3′ end"
    said = (f"{m['tm']:.1f} °C ({m['paired']} bp in {m['helices']} helix/helices,"
            f" {m['top']} vs {m['partner']}, {reach})")
print(f"  {KNOWN_DIMER}  Primer3 {'nothing' if t is None else f'{t:.1f} °C'}   Ori {said}")
if m is None:
    problems.append("the search finds no dimer in a primer that is its own reverse complement")
elif not m["extends"]:
    problems.append(f"{KNOWN_DIMER} pairs end to end, so both 3′ ends are in the duplex,"
                    " but Ori does not say it extends")

print("\nprimers in everyday use:")
for name, p in EVERYDAY.items():
    t = theirs(p)
    m = mine.get(p)
    said = "nothing" if m is None else (
        f"{m['tm']:.1f} °C (ΔG {m['dg']:+.2f}, {m['paired']} bp in {m['helices']} helices"
        f"{', extends' if m['extends'] else ''})"
    )
    print(f"  {name:14} Primer3 {'nothing' if t is None else f'{t:.1f} °C':>12}   Ori {said}")

misses, cold, both = [], [], []
for p in primers:
    t = theirs(p)
    if t is None:
        continue
    m = mine.get(p)
    if t >= HOT:
        if m is None:
            misses.append((t, 0.0, p))
        elif t - m["tm"] > MISS_BY:
            cold.append((t, m["tm"], p))
    if m is not None:
        both.append((t, m["tm"]))

found_hot = sum(1 for p in primers if (theirs(p) or -999) >= HOT)
print(f"\n{len(primers)} primers of {'/'.join(str(n) for n in LENGTHS)} nt from {len(files)} files")
print(f"  Primer3 finds a homodimer above {HOT:.0f} °C in {found_hot}")
print(f"  Ori finds some dimer in {sum(1 for p in primers if mine.get(p))}")
print(f"  Ori says a 3′ end is in it for"
      f" {sum(1 for p in primers if (mine.get(p) or {}).get('extends'))}")
print(f"  MISSED entirely (Primer3 hot, Ori nothing): {len(misses)}")
for t, _, p in sorted(misses, reverse=True)[:5]:
    print(f"    {p}  Primer3 {t:.1f} °C")
print(f"  read more than {MISS_BY:.0f} °C colder than Primer3: {len(cold)}")
for t, mt, p in sorted(cold, key=lambda x: x[1] - x[0])[:5]:
    print(f"    {p}  Primer3 {t:.1f} °C, Ori {mt:.1f} °C")

if both:
    diffs = sorted(mt - t for t, mt in both)
    mid = diffs[len(diffs) // 2]
    within10 = sum(1 for d in diffs if abs(d) <= 10) / len(diffs)
    print(f"\n  where both find a dimer ({len(both)}), Ori reads {mid:+.1f} °C of Primer3 at the")
    print(f"  median, {within10 * 100:.0f}% within 10 °C, {min(diffs):+.1f} to {max(diffs):+.1f} overall")

# Where should Ori warn? The same rule that set the hairpin threshold: the
# lowest number that leaves the everyday primers alone. It is measured here
# rather than picked, and the column that decides it is the last one.
print("\n  if Ori warned at each threshold, against Primer3's 40 °C:")
print("    warn at   missed   false alarms   everyday primers flagged")
rows = {}
for warn in (30, 35, 40, 45, 50, 55, 60):
    missed = sum(1 for p in primers if (theirs(p) or -999) >= HOT and my_tm(p) < warn)
    false = sum(1 for p in primers if (theirs(p) or -999) < HOT and my_tm(p) >= warn)
    day = [n for n, q in EVERYDAY.items() if my_tm(q) >= warn]
    rows[warn] = (missed, false, day)
    print(f"    {warn:>5} °C  {missed:>6} ({100*missed/max(1,found_hot):>4.1f}%)"
          f"  {false:>7} ({100*false/len(primers):>4.1f}%)   {len(day)} of {len(EVERYDAY)}"
          f"{'  ' + ', '.join(day) if day else ''}")

# And the same sweep for the warning that is actually worth giving: a dimer
# with a 3′ end in it. That is the one that turns into primer-dimer product,
# and it should be rarer and cleaner than "any dimer at all".
print("\n  the same, but only counting dimers with a 3′ end in the duplex:")
print("    warn at   flagged   everyday primers flagged")
for warn in (30, 35, 40, 45, 50, 55, 60):
    flagged = sum(
        1 for p in primers
        if my_tm(p) >= warn and (mine.get(p) or {}).get("extends")
    )
    day = [n for n, q in EVERYDAY.items()
           if my_tm(q) >= warn and (mine.get(q) or {}).get("extends")]
    print(f"    {warn:>5} °C  {flagged:>7} ({100*flagged/len(primers):>4.1f}%)"
          f"   {len(day)} of {len(EVERYDAY)}{'  ' + ', '.join(day) if day else ''}")

# What this script fails on. Reading a dimer colder than Primer3 costs
# silence, because Ori never says a primer is clean; finding nothing at all
# where Primer3 finds a hot dimer means the search is blind to a class of
# structure, which is the thing that sank the first hairpin attempt.
if misses:
    problems.append(
        f"{len(misses)} primers have a homodimer above {HOT:.0f} °C that the search"
        " does not find at all"
    )

# And the calibration itself: if a change to the model makes Ori quiet on a lot
# more of Primer3's hot dimers than it was when the threshold was set, the
# threshold is no longer the measured one and the number in `fold.rs` is a
# claim nobody checked.
missed_at_warn = sum(
    1 for p in primers if (theirs(p) or -999) >= HOT and my_tm(p) < WARN
)
if missed_at_warn > found_hot * 0.15:
    problems.append(
        f"at {WARN:.0f} °C Ori would stay quiet on {missed_at_warn} of Primer3's"
        f" {found_hot} hot dimers ({100 * missed_at_warn / found_hot:.0f}%),"
        " which is worse than when the threshold was set (6%)"
    )
loud = [n for n, q in EVERYDAY.items() if my_tm(q) >= WARN]
if loud:
    problems.append(
        f"at {WARN:.0f} °C Ori would flag primers people run every day: {', '.join(loud)}"
    )

print()
if problems:
    print(f"{len(problems)} problem(s):")
    for x in problems:
        print(f"  !! {x}")
    sys.exit(1)
print("no hot homodimer is missed entirely.")
