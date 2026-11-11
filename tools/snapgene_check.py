"""Check the .dna reader against real SnapGene files.

The unit tests in `ori-core/src/snapgene.rs` build their own .dna files, so they
can only confirm the reader agrees with itself. This script downloads files that
SnapGene actually wrote (the fixtures Biopython uses, which cover the awkward
cases: a feature through the origin, a split CDS, HTML inside qualifiers) and
checks what Ori makes of them.

Needs the network. Nothing is added to the repo:

    python tools/snapgene_check.py [download-dir]
"""
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/biopython/biopython/master/Tests/SnapGene"
FILES = ["pFA-KanMX4", "looped_feature", "linebreak_in_qualifier_text", "sample-d"]

# Substrings that must appear in `cargo run --example dump` for each file.
EXPECTED = {
    "pFA-KanMX4": [
        "pFA-KanMX4 | 3941 bp | circular",
        # A feature SnapGene stores as the descending range 3925-2.
        "SP6 promoter             3924..2      Forward (wraps)",
        # Two segments (2614-3405 and 3406-3474) merge to the outer bounds.
        "AmpR                     2613..3474   Reverse",
        # <i>Ashbya gossypii TEF</i> terminator, flattened.
        '/note="Ashbya gossypii TEF terminator"',
        # No directionality in the file means no arrow, not a forward one.
        "terminator     TEF terminator           1273..1471   None",
        # The comma SnapGene uses to split a translation is dropped.
        '/translation="MSIQHFRVALIPFFAAFCLPVFAHPETLVK',
        # &#946; in the file.
        '/product="β-lactamase"',
        "kanMX selector module",
    ],
    "looped_feature": [
        # Range 3-2 on a 10 bp circle: the whole thing, through the origin.
        "Feature 1                   2..2      None (wraps)",
    ],
    "linebreak_in_qualifier_text": [
        "246 bp | linear",
        '/note="Origin of transference region of RP4 plasmid"',
        # Primers saved in the file.
        "primer AC4_Fragment.REV     TAATTATTGGGGACCCCTGGTATAAACGCAGAAAGGCCCACCC",
        "primer P.SEVA.ORI.F         CGGTGCTCAACGGGAATC",
    ],
    "sample-d": [
        "1000 bp | linear | \"Sample Sequence D\"",
        "misc_binding   FeatureB                  499..700    None",
        '/bound_moiety="Random DNA-Binding Protein 1"',
    ],
}

root = Path(__file__).resolve().parent.parent
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="snapgene-"))
out.mkdir(parents=True, exist_ok=True)

paths = []
for name in FILES:
    path = out / f"{name}.dna"
    if not path.exists():
        print(f"fetching {name}.dna")
        urllib.request.urlretrieve(f"{BASE}/{name}.dna", path)
    paths.append(path)

dump = subprocess.run(
    ["cargo", "run", "-q", "-p", "ori-core", "--example", "dump", "--", *map(str, paths)],
    cwd=root,
    capture_output=True,
    text=True,
    encoding="utf-8",
)
if dump.returncode != 0:
    sys.exit(f"cargo failed:\n{dump.stderr}")

# One block per file, in the order they were passed.
blocks = dict(zip(FILES, dump.stdout.split("=== ")[1:]))
bad = 0
for name, wants in EXPECTED.items():
    block = blocks.get(name, "")
    for want in wants:
        if want in block:
            print(f"  ok   {name}: {want[:60]}")
        else:
            bad += 1
            print(f"  FAIL {name}: {want[:60]}")

print(f"\n{bad} failure(s). Files in {out}")
if bad:
    print(dump.stdout)
sys.exit(1 if bad else 0)
