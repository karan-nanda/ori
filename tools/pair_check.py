"""Measure Ori's cross-dimer search against Primer3's.

`fold::cross_dimer` looks for the most stable way a forward primer anneals
to its reverse — the structure a PCR pair is most often killed by, and the
one neither primer's own self-dimer can see. Primer3's `calc_heterodimer`
does the same job, so it is the oracle, and *only* the oracle: Primer3 is
GPL-2.0, Ori must not build on it, and nothing here ships. Same rule as
`oligo_check.py` and `dimer_check.py`; see NOTES.md.

The pairs are **real ones**: Ori designs PCR primers across every sample
plasmid and the pairs it hands back are what gets measured, because a pair
of arbitrary 20-mers is not the thing anyone will be warned about. The
everyday pairs — M13, lacZ, T7/SP6 — are in there too and must stay quiet,
since those go in a tube together every day.

    uv run --no-project --with primer3-py --with biopython python tools/pair_check.py
"""
import subprocess
import sys
from pathlib import Path

import primer3
from Bio import SeqIO

root = Path(__file__).resolve().parent.parent

HOT = 40.0        # a pair still annealed at 40 °C competes with the template
WARN = 35.0       # where Ori speaks up (fold::DIMER_WORTH_WARNING_C)
MISS_BY = 15.0    # reading this much colder than Primer3 is a miss, not noise

# Pairs people run every day, in a tube together.
EVERYDAY = {
    "M13": ("GTAAAACGACGGCCAGT", "CAGGAAACAGCTATGAC"),
    "lacZ": ("ATGACCATGATTACGCCAAGC", "TTGTGAGCGGATAACAATTTC"),
    "T7/SP6": ("TAATACGACTCACTATAGGG", "ATTTAGGTGACACTATAG"),
}

# And one built to fail: the reverse primer's 3′ end is the complement of
# the forward's, so the two copy each other. If the search cannot see this
# it can see nothing.
KNOWN = ("ACGTTGCAGGGGGCCCCGG", "TTAACCGGATCCGGGGCCCCC")


def designed_pairs():
    """What Ori would actually hand somebody: PCR pairs across the samples."""
    files = sorted((root / "samples").glob("*.gb")) + sorted(
        (root / "tools" / "refs").glob("*.gb")
    )
    regions = []
    for path in files:
        for rec in SeqIO.parse(str(path), "genbank"):
            n = len(rec.seq)
            if n < 400:
                continue
            for start in range(0, n - 300, 311):
                regions.append((str(path), start, min(start + 600, n)))
    lines = "\n".join(f"{p}\t{s}\t{e}" for p, s, e in regions)
    run = subprocess.run(
        ["cargo", "run", "-q", "--release", "-p", "ori-core", "--example", "pcrdump"],
        cwd=root,
        input=lines,
        capture_output=True,
        text=True,
    )
    if run.returncode != 0:
        sys.exit(run.stderr or "the pcrdump example failed")
    out = []
    for line in run.stdout.splitlines():
        bits = line.split("\t")
        if len(bits) == 2 and all(set(b) <= set("ACGT") for b in bits):
            out.append((bits[0], bits[1]))
    return list(dict.fromkeys(out))


pairs = designed_pairs()
if not pairs:
    sys.exit("no PCR pairs could be designed from the sample files")

# Ori's own designs almost never cross-dimerise hot — Primer3 finds nothing
# above 40 °C in any of them, which is a real finding and also means that
# measuring on those alone cannot fail. A check that cannot fail is not one.
#
# So the range is exercised on **arbitrary oligos** instead: stretches of the
# sample plasmids paired off with each other, the same population
# `dimer_check.py` uses. Nobody would run these as a PCR pair. They are not
# meant to be realistic — they are meant to put hot cross-dimers in front of
# the search, and designed primers do not, because choosing a primer already
# selects against the sequences that do this.
MIXED_CAP = 2000
LENGTHS = (18, 20, 22, 25)


def arbitrary_oligos():
    files = sorted((root / "samples").glob("*.gb")) + sorted(
        (root / "tools" / "refs").glob("*.gb")
    )
    out = []
    for path in files:
        for rec in SeqIO.parse(str(path), "genbank"):
            seq = str(rec.seq).upper()
            for start in range(0, max(1, len(seq) - 30), 29):
                for n in LENGTHS:
                    q = seq[start : start + n]
                    if len(q) == n and set(q) <= set("ACGT"):
                        out.append(q)
    return list(dict.fromkeys(out))


oligos = arbitrary_oligos()
mixed = list(dict.fromkeys(zip(oligos, oligos[1:])))[:MIXED_CAP]

asked = list(EVERYDAY.values()) + [KNOWN] + pairs + mixed

run = subprocess.run(
    ["cargo", "run", "-q", "--release", "-p", "ori-core", "--example", "pairdump"],
    cwd=root,
    input="\n".join(f"{a}\t{b}" for a, b in asked),
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the pairdump example failed")

mine = {}
for line in run.stdout.splitlines():
    bits = line.split("\t")
    if len(bits) != 9:
        continue
    a, b, tm, dg, dh, ds, paired, helices, ext = bits
    mine[(a, b)] = None if tm == "-" else {
        "tm": float(tm), "dg": float(dg), "paired": int(paired),
        "helices": int(helices), "extends": ext == "extends",
    }


def theirs(pair):
    d = primer3.calc_heterodimer(pair[0], pair[1])
    return d.tm if d.structure_found else None


def my_tm(pair):
    return (mine.get(pair) or {}).get("tm", float("-inf"))


problems = []

print("the pair built to copy itself — 3′ end against 3′ end:")
m, t = mine.get(KNOWN), theirs(KNOWN)
if m is None:
    said = "nothing"
else:
    said = (f"{m['tm']:.1f} °C ({m['paired']} bp,"
            f" {'extends' if m['extends'] else 'no 3′ end'})")
print(f"  {KNOWN[0]} / {KNOWN[1]}")
print(f"    Primer3 {'nothing' if t is None else f'{t:.1f} °C'}   Ori {said}")
if m is None:
    problems.append("the search finds no cross-dimer in a pair built to make one")
elif not m["extends"]:
    problems.append("the pair built to anneal 3′ to 3′ is not reported as extending")

print("\npairs people run together every day:")
for name, pair in EVERYDAY.items():
    t = theirs(pair)
    m = mine.get(pair)
    said = "nothing" if m is None else f"{m['tm']:.1f} °C (ΔG {m['dg']:+.2f}, {m['paired']} bp)"
    print(f"  {name:8} Primer3 {'nothing' if t is None else f'{t:.1f} °C':>12}   Ori {said}")
    if my_tm(pair) >= WARN:
        problems.append(f"the {name} pair is run every day and would be flagged")

misses, cold, both = [], [], []
for pair in pairs:
    t = theirs(pair)
    if t is None:
        continue
    m = mine.get(pair)
    if t >= HOT:
        if m is None:
            misses.append((t, pair))
        elif t - m["tm"] > MISS_BY:
            cold.append((t, m["tm"], pair))
    if m is not None:
        both.append((t, m["tm"]))

found_hot = sum(1 for p in pairs if (theirs(p) or -999) >= HOT)
print(f"\n{len(pairs)} PCR pairs Ori designed across the sample plasmids")
print(f"  Primer3 finds a cross-dimer above {HOT:.0f} °C in {found_hot}")
print(f"  Ori finds some cross-dimer in {sum(1 for p in pairs if mine.get(p))}")
print(f"  Ori says a 3′ end is in it for"
      f" {sum(1 for p in pairs if (mine.get(p) or {}).get('extends'))}")
print(f"  MISSED entirely (Primer3 hot, Ori nothing): {len(misses)}")
for t, pair in sorted(misses, reverse=True)[:5]:
    print(f"    {pair[0]} / {pair[1]}  Primer3 {t:.1f} °C")
print(f"  read more than {MISS_BY:.0f} °C colder than Primer3: {len(cold)}")
for t, mt, pair in sorted(cold, key=lambda x: x[1] - x[0])[:5]:
    print(f"    {pair[0]} / {pair[1]}  Primer3 {t:.1f} °C, Ori {mt:.1f} °C")

if both:
    diffs = sorted(mt - t for t, mt in both)
    mid = diffs[len(diffs) // 2]
    within10 = sum(1 for d in diffs if abs(d) <= 10) / len(diffs)
    print(f"\n  where both find one ({len(both)}), Ori reads {mid:+.1f} °C of Primer3 at the")
    print(f"  median, {within10 * 100:.0f}% within 10 °C, {min(diffs):+.1f} to {max(diffs):+.1f} overall")

# The same threshold the self-dimer uses, swept here to see whether it is
# still the right number for pairs — the structures are the same kind, but
# the primers are designed rather than arbitrary, so the rates can differ.
print(f"\n  if Ori warned at each threshold, against Primer3's {HOT:.0f} °C:")
print("    warn at   missed   false alarms   everyday pairs flagged")
for warn in (30, 35, 40, 45, 50):
    missed = sum(1 for p in pairs if (theirs(p) or -999) >= HOT and my_tm(p) < warn)
    false = sum(1 for p in pairs if (theirs(p) or -999) < HOT and my_tm(p) >= warn)
    day = [n for n, q in EVERYDAY.items() if my_tm(q) >= warn]
    print(f"    {warn:>5} °C  {missed:>6} ({100*missed/max(1,found_hot):>4.1f}%)"
          f"  {false:>7} ({100*false/len(pairs):>4.1f}%)   {len(day)} of {len(EVERYDAY)}"
          f"{'  ' + ', '.join(day) if day else ''}")

# And the same measurement over the mixed population, which is where the
# disagreements live.
m_misses = [p for p in mixed if (theirs(p) or -999) >= HOT and mine.get(p) is None]
m_hot = sum(1 for p in mixed if (theirs(p) or -999) >= HOT)
m_both = [(theirs(p), my_tm(p)) for p in mixed if theirs(p) is not None and mine.get(p)]
print(f"\n{len(mixed)} pairings of arbitrary oligos, which nobody would run —"
      f"\n  there to put hot cross-dimers in front of the search, since designed"
      f" primers do not:")
print(f"  Primer3 finds a cross-dimer above {HOT:.0f} °C in {m_hot}")
print(f"  MISSED entirely: {len(m_misses)}")
if m_both:
    d = sorted(mt - t for t, mt in m_both)
    print(f"  Ori reads {d[len(d) // 2]:+.1f} °C of Primer3 at the median,"
          f" {100 * sum(1 for x in d if abs(x) <= 10) / len(d):.0f}% within 10 °C")
print(f"\n  the threshold swept over those {m_hot} hot pairs:")
print("    warn at   missed   false alarms")
for warn in (30, 35, 40, 45, 50):
    missed = sum(1 for p in mixed if (theirs(p) or -999) >= HOT and my_tm(p) < warn)
    false = sum(1 for p in mixed if (theirs(p) or -999) < HOT and my_tm(p) >= warn)
    print(f"    {warn:>5} °C  {missed:>6} ({100*missed/max(1,m_hot):>4.1f}%)"
          f"  {false:>7} ({100*false/len(mixed):>4.1f}%)")
if m_misses:
    problems.append(
        f"{len(m_misses)} of the arbitrary pairings have a cross-dimer above {HOT:.0f} °C"
        " that the search does not find at all"
    )
m_missed_at_warn = sum(
    1 for p in mixed if (theirs(p) or -999) >= HOT and my_tm(p) < WARN
)
if m_hot and m_missed_at_warn > m_hot * 0.20:
    problems.append(
        f"at {WARN:.0f} °C Ori would stay quiet on {m_missed_at_warn} of the"
        f" {m_hot} hot arbitrary pairings ({100 * m_missed_at_warn / m_hot:.0f}%)"
    )
if m_hot == 0:
    problems.append(
        "not one of the arbitrary pairings is hot, so nothing here could fail"
    )

if misses:
    problems.append(
        f"{len(misses)} pairs have a cross-dimer above {HOT:.0f} °C that the search"
        " does not find at all"
    )
missed_at_warn = sum(1 for p in pairs if (theirs(p) or -999) >= HOT and my_tm(p) < WARN)
if found_hot and missed_at_warn > found_hot * 0.20:
    problems.append(
        f"at {WARN:.0f} °C Ori would stay quiet on {missed_at_warn} of Primer3's"
        f" {found_hot} hot pairs ({100 * missed_at_warn / found_hot:.0f}%)"
    )

print()
if problems:
    print(f"{len(problems)} problem(s):")
    for x in problems:
        print(f"  !! {x}")
    sys.exit(1)
print("no hot cross-dimer is missed entirely, and the everyday pairs stay quiet.")
