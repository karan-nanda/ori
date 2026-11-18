"""Read a history file Ori wrote with a reader that isn't Ori.

The whole case for keeping history in a GenBank file is that a colleague can
open it in whatever they already use. That is a claim about other people's
software, so it gets checked against other people's software.

    cargo run -p ori-core --example hist -- history.gb
    uv run --no-project --with biopython python tools/history_check.py history.gb
"""
import sys

from Bio import SeqIO

path = sys.argv[1] if len(sys.argv) > 1 else "history.gb"
records = list(SeqIO.parse(path, "genbank"))

print(f"{path}: Biopython read {len(records)} record(s)")
if not records:
    sys.exit("Biopython found no records — the file is not readable GenBank")

ok = True
for r in records:
    tagged = r.description.startswith("ori-rev|")
    fields = r.description.split("|") if tagged else []
    # marker, when, who, verb, construct, note, description
    shaped = len(fields) >= 7
    topology = r.annotations.get("topology")
    print(f"  {r.name:<16} {len(r.seq):>6} bp  {str(topology):<9} {len(r.features):>3} features")
    if tagged and shaped:
        _, at, who, verb, construct, note, *rest = fields
        print(f"      {construct} · {verb} · {who or 'somebody'} · {at or 'time unknown'}")
        # A first revision has nothing to compare against, and a removal
        # needs no explaining beyond the verb; neither is a missing note.
        print(f"      {note or '(nothing to describe)'}")
    else:
        ok = False
        print(f"      NO USABLE TAG: {r.description[:90]!r}")
    if topology is None:
        ok = False
        print("      topology missing — a reader that indexes the LOCUS columns lost it")

# A revision is only worth keeping if the sequence itself came through.
if len({str(r.seq) for r in records}) == 0:
    ok = False
    print("no sequence survived")

print("OK" if ok else "PROBLEMS FOUND")
sys.exit(0 if ok else 1)
