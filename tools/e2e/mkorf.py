"""Build a synthetic gene to paste: one reading frame, one internal BsaI site.

A pasted sequence is the case annotation can't help with. There is no GenBank
file behind it, so nothing says where the coding sequence is — and yet the
thing people paste into an assembly is most often a gene they just had
synthesised. This builds exactly that: ATG, a stretch of ordinary codons, a
single BsaI site sitting in frame on a Gly-Leu pair, more codons, a stop.

Everything about the frame is known here, so a test can say what the right
answer is: the site has a silent way out (GGT and CTC both have a free wobble),
and any change to the first two bases of either codon changes the protein.

`stuck()` is the other half: a pasted gene with no silent way out at all, which
is where the protein model earns its download.
"""
import re
from pathlib import Path

# Ordinary codons, no stops, nothing that builds a type IIS site on its own.
FILLER = ["GCT", "AAG", "ACC", "GTT", "CAT", "TCT", "GAA", "ATC", "CCA", "TTG", "AAC", "CAA"]
SITE = ["GGT", "CTC"]  # GGTCTC = BsaI, Gly-Leu


def build(codons=150, at=40):
    """`codons` codons long, with the BsaI site at codon `at` (0-based)."""
    body = [FILLER[i % len(FILLER)] for i in range(codons)]
    body[at : at + 2] = SITE
    seq = "ATG" + "".join(body) + "TAA"
    # The point of the fixture is that there is one site and we know where.
    assert seq.count("GGTCTC") == 1, seq.count("GGTCTC")
    assert seq.count("GAGACC") == 0, "a BsaI site on the bottom strand too"
    for i in range(3, len(seq) - 3, 3):
        assert seq[i : i + 3] not in ("TAA", "TAG", "TGA"), f"in-frame stop at {i}"
    return seq


def stuck():
    """The pasteable gene whose BsaI site has no silent way out.

    Lives in `ori-core/src/domesticate.rs` as `STUCK_PASTE`, where a unit test
    asserts what makes it a dead end, and is read from there so the browser and
    the unit test can never drift apart. Two reading frames cover the site, so
    every change that is a silent wobble in one is a first or second codon
    position in the other.
    """
    src = Path(__file__).resolve().parents[2] / "ori-core/src/domesticate.rs"
    m = re.search(r'const STUCK_PASTE: &str = "([ACGT]+)";', src.read_text())
    if not m:
        raise SystemExit(f"STUCK_PASTE is not in {src} any more")
    return m.group(1)


def protein(seq):
    """Translate, so a test can check the paste's protein survived."""
    code = {}
    bases = "TCAG"
    aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    for i, a in enumerate(bases):
        for j, b in enumerate(bases):
            for k, c in enumerate(bases):
                code[a + b + c] = aas[i * 16 + j * 4 + k]
    return "".join(code[seq[i : i + 3]] for i in range(0, len(seq) - len(seq) % 3, 3))


if __name__ == "__main__":
    for name, s in (("gene", build()), ("dead end", stuck())):
        print(f"--- {name}: {len(s)} bp")
        print(s)
        print(protein(s))
