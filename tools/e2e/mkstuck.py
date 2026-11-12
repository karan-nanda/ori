"""Build a plasmid whose type IIS site has no silent way out, for drive10.py.

Domesticating a single enzyme site inside a single CDS almost always works:
whatever the frame, one of the codons the site covers has a wobble base inside
it, and changing a wobble is silent. pBR322 is like that — every type IIS site
in it can be mutated away without touching a protein, which is exactly what
`domesticate::tests::a_real_cds_keeps_its_protein` asserts.

The dead end needs a second reading frame over the same bases. Real plasmids
have them (overlapping genes, antisense ORFs, a CDS annotated on top of
another), and then a base that is a harmless wobble in one frame is a first or
second position in the other.

So: pBR322, plus one more CDS. It is a real 14-codon open reading frame on the
forward strand — stop-free and ending in a stop codon — placed over pBR322's
only BsaI site, in the frame that blocks it. With it annotated, that site has
no silent fix at all, and what is left are substitutions that change a protein:
bla's G239 and S240, beside the KSG motif of its catalytic machinery.

The sequence itself is untouched. Everything here is one extra annotation,
which is what makes the fixture honest: the DNA is real, and so are the
residues the model gets asked about.
"""
import re
import sys

# 1-based inclusive, as GenBank writes locations. 0-based 3426..3471, which
# covers the BsaI site at 3432..3438 with (3433 - start) % 3 == 1, i.e. with
# bla's two wobble bases landing on this frame's middle bases.
ORF = (3427, 3471)
LABEL = "orfX"


def build(src="../../samples/pBR322.gb", out="pstuck.gb"):
    text = open(src, encoding="utf-8").read()
    if LABEL in text:
        raise SystemExit(f"{src} already has a feature called {LABEL}")

    lines = []
    for line in text.splitlines(True):
        lines.append(line)
        if line.startswith("FEATURES"):
            lines += [
                f"     CDS             {ORF[0]}..{ORF[1]}\n",
                f"                     /label={LABEL}\n",
                '                     /note="overlapping reading frame"\n',
            ]
    text = "".join(lines)
    if f"/label={LABEL}" not in text:
        raise SystemExit(f"{src} has no FEATURES line to add to")

    # The LOCUS line still says how long the sequence is, and it hasn't changed.
    assert re.search(r"^LOCUS\s+\S+\s+4361 bp", text, re.M), "unexpected LOCUS line"
    open(out, "w", encoding="utf-8", newline="\n").write(text)
    return out


if __name__ == "__main__":
    print(build(*sys.argv[1:]))
