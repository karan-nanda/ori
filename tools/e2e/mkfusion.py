"""Build three fusion fixtures out of pBR322, for drive55.py.

The question `ori_core::fusion` answers is whether two annotated parts read as
one protein, and the three answers worth seeing in a browser are: they do,
they are out of frame, and a stop codon is in the way. No sample file has a
tagged construct in it, so the fixtures are made — but **only the annotation
is made up**. The bases are pBR322's own, and the parts are carved out of the
`tet` reading frame, which is real, long and stop-free by construction.

That is the same bargain as `mkstuck.py`: real DNA, one extra annotation, so
the residues and the stop codons the browser check reads are the molecule's
rather than mine.

- `inframe.gb`   two parts of tet, abutting, in its own frame → one protein.
- `shifted.gb`   the same two with one base between them → out of frame by 1.
- `stopped.gb`   two parts with a real in-frame stop codon between them, found
                 by searching the sequence rather than chosen.

Each is written with the two parts only; `tet` itself stays annotated, and is
not offered as a fusion because it ends in its own stop codon — which is the
rule under test as much as anything else here.
"""
import re
import sys

STOPS = ("TAA", "TAG", "TGA")
# pBR322's tet CDS, 1-based inclusive as GenBank writes it. Taken from the
# sample file rather than remembered; `build` checks it is still there.
TET = (86, 1276)
PART = 60  # bases per part: 20 codons, long enough to read, short enough to see


def stop_free(seq, start, length):
    """Is this stretch free of stop codons in its own frame? `start` 0-based."""
    return all(seq[i : i + 3].upper() not in STOPS for i in range(start, start + length, 3))


def origin_of(text):
    """The sequence out of a GenBank file, upper case."""
    lines = text.splitlines()
    i = next(n for n, l in enumerate(lines) if l.strip().startswith("ORIGIN"))
    out = []
    for line in lines[i + 1 :]:
        if line.startswith("//"):
            break
        out.append("".join(c for c in line if c.isalpha()))
    return "".join(out).upper()


def with_features(text, features):
    """The same file with `features` added, each a (location, label) pair."""
    lines = []
    for line in text.splitlines(True):
        lines.append(line)
        if line.startswith("FEATURES"):
            for loc, label in features:
                lines.append(f"     CDS             {loc}\n")
                lines.append(f"                     /label={label}\n")
    out = "".join(lines)
    if "/label=" not in out:
        raise SystemExit("no FEATURES line to add to")
    return out


def build(src="../../samples/pBR322.gb", out_dir="."):
    text = open(src, encoding="utf-8").read()
    assert re.search(r"^LOCUS\s+\S+\s+4361 bp", text, re.M), "unexpected LOCUS line"
    assert f"{TET[0]}..{TET[1]}" in text, f"pBR322 no longer has tet at {TET}"
    seq = origin_of(text)
    assert len(seq) == 4361, f"read {len(seq)} bases"

    # Two parts inside tet's frame. tet starts at 1-based 86, so 0-based 85,
    # and a codon boundary is any multiple of 3 from there.
    first = 85 + 3 * 40  # 0-based, on a codon boundary of tet
    second = first + PART
    assert stop_free(seq, first, PART * 2), "tet is not stop-free here, which it should be"

    def loc(start0, length):
        return f"{start0 + 1}..{start0 + length}"

    made = {}
    made["inframe"] = with_features(
        text, [(loc(first, PART), "tagPart"), (loc(second, PART), "insertPart")]
    )
    # One base between them: the junction is no longer a whole number of
    # codons, and the second part's own codons are read a base late.
    made["shifted"] = with_features(
        text, [(loc(first, PART), "tagPart"), (loc(second + 1, PART), "insertPart")]
    )

    # A real stop codon between two in-frame parts, searched for rather than
    # chosen: anywhere in the molecule where a stop sits on a codon boundary
    # with PART stop-free bases on each side of it.
    found = None
    for at in range(PART, len(seq) - PART - 3):
        if seq[at : at + 3] not in STOPS:
            continue
        if stop_free(seq, at - PART, PART) and stop_free(seq, at + 3, PART):
            found = at
            break
    if found is None:
        raise SystemExit("no in-frame stop codon with clean flanks found in pBR322")
    made["stopped"] = with_features(
        text,
        [(loc(found - PART, PART), "insertPart"), (loc(found + 3, PART), "tagPart")],
    )

    paths = {}
    for name, body in made.items():
        path = f"{out_dir}/{name}.gb"
        open(path, "w", encoding="utf-8", newline="\n").write(body)
        paths[name] = path
    # What drive55 needs to know about the stop it will be shown: where it is
    # (1-based, as the app counts) and what it reads.
    paths["stop_at"] = found + 1
    paths["stop_codon"] = seq[found : found + 3]
    paths["part_bp"] = PART
    return paths


if __name__ == "__main__":
    print(build(*sys.argv[1:]))
