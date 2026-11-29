"""Build an attB-flanked expression clone to run a BP reaction against.

The donor is real (`tools/refs/pDONR221.gb`). This writes its partner, and
that is not a shortcut: in a real BP the attB sites arrive on primer tails
somebody designed, so an attB-flanked molecule is made up in the laboratory
too. What matters is that the cores here are **pDONR221's own**, read out of
its `att1_shared` and `att2_shared` features rather than typed in from a
datasheet — so if the vector is ever revised, this fixture follows it.

    uv run --no-project --with biopython python mkgateway.py <outdir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import random
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

HERE = Path(__file__).resolve().parent
REFS = HERE.parent / "refs"
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else ".")


def filler(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def main():
    donor = SeqIO.read(REFS / "pDONR221.gb", "genbank")
    cores = {}
    for f in donor.features:
        for label in f.qualifiers.get("label", []):
            if label in ("att1_shared", "att2_shared"):
                cores[label] = str(f.extract(donor.seq)).upper()
    missing = {"att1_shared", "att2_shared"} - set(cores)
    if missing:
        print(f"FAIL pDONR221.gb no longer annotates {missing}")
        sys.exit(1)

    rng = random.Random(20261129)
    gene = filler(rng, 750)
    parts = [
        ("attB1", "misc_recomb", filler(rng, 5) + cores["att1_shared"] + filler(rng, 5)),
        ("myGene", "CDS", gene),
        ("attB2", "misc_recomb", filler(rng, 5) + cores["att2_shared"] + filler(rng, 5)),
        ("AmpR", "CDS", filler(rng, 850)),
    ]

    seq, features = "", []
    for label, kind, bases in parts:
        at = len(seq)
        seq += bases
        features.append(
            SeqFeature(
                FeatureLocation(at, len(seq), strand=1),
                type=kind,
                qualifiers={"label": [label], "note": ["fixture, see mkgateway.py"]},
            )
        )

    rec = SeqRecord(
        Seq(seq),
        id="pEXP_myGene",
        name="pEXP_myGene",
        description="attB-flanked expression clone, cores taken from pDONR221",
        features=features,
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "pEXP_myGene.gb"
    SeqIO.write(rec, path, "genbank")
    print(f"wrote {path} ({len(seq)} bp, cores {len(cores['att1_shared'])}/{len(cores['att2_shared'])} bp)")


main()
