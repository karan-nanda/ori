"""Check the codon usage tables in dna.rs against Kazusa.

The eight tables in `ori-core/src/dna.rs` were transcribed off the Kazusa codon
usage database once, by hand. The unit tests can only prove each one sums to
1000 and covers every amino acid, which catches a mangled number but not a
plausible wrong one. This re-downloads the source and compares all 64 entries
of each table.

Needs the network, nothing else, and writes nothing:

    python tools/codon_check.py

E. coli is the one entry that can't be compared to itself. Ori's table is the
classic Kazusa *E. coli* K-12 set (4,290 CDSs); what the site serves under that
name today is a 14-CDS stub, so it is checked against W3110 (4,332 CDSs, the
same organism re-counted), which agrees to within half a unit per thousand.
"""
import re
import sys
import urllib.request
from pathlib import Path

URL = "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species={}&aa=1&style=N"

# Rust table name -> (Kazusa species id, tolerance per thousand).
SOURCES = {
    "ECOLI": (316407, 0.6),  # W3110; see the note above
    "YEAST": (4932, 0.05),
    "PICHIA": (4922, 0.05),
    "BSUBTILIS": (1423, 0.05),
    "HUMAN": (9606, 0.05),
    "CHO": (10029, 0.05),
    "SF9": (7108, 0.05),
    "ARABIDOPSIS": (3702, 0.05),
}

ORDER = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
DNA = str.maketrans("U", "T")


def ours(name, text):
    """The 64 values of one `const NAME: &[f64; 64]` in dna.rs, in table order."""
    body = re.search(rf"const {name}: &\[f64; 64\] = &\[(.*?)\];", text, re.S)
    if not body:
        sys.exit(f"{name} is not in dna.rs any more")
    nums = re.findall(r"(?<![\w.])(\d+\.\d+)", re.sub(r"//[^\n]*", "", body.group(1)))
    if len(nums) != 64:
        sys.exit(f"{name} has {len(nums)} values, want 64")
    return [float(x) for x in nums]


def theirs(species):
    page = urllib.request.urlopen(URL.format(species), timeout=60).read().decode("latin-1")
    # Each entry reads "UUU F 0.57 22.2 ( 30462)": codon, amino acid, this
    # codon's share of its amino acid, then the per-thousand figure we want.
    found = {
        c.translate(DNA): float(v)
        for c, v in re.findall(r"\b([ACGU]{3}) [A-Z*] +[\d.]+ +([\d.]+) *\(", page)
    }
    if len(found) != 64:
        sys.exit(f"species {species}: parsed {len(found)} codons, want 64")
    return [found[c] for c in ORDER]


def main():
    text = Path(__file__).resolve().parent.parent.joinpath("ori-core/src/dna.rs").read_text()
    bad = 0
    for name, (species, tol) in SOURCES.items():
        mine, live = ours(name, text), theirs(species)
        off = [(ORDER[i], mine[i], live[i]) for i in range(64) if abs(mine[i] - live[i]) > tol]
        worst = max(abs(a - b) for a, b in zip(mine, live))
        print(f"{name:12} species {species:<7} worst difference {worst:.2f}"
              + (f"  — {len(off)} over {tol}" if off else "  ok"))
        for codon, m, l in off[:8]:
            print(f"               {codon}: dna.rs {m}, Kazusa {l}")
        bad += len(off)
    print("\nevery table matches" if not bad else f"\n{bad} values disagree")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
