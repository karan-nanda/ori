"""Read a team file Ori wrote with a reader that isn't Ori.

A team file is a library and its history in one pile of GenBank records, put
on a shared drive. The case for that shape — over a database, or a format of
Ori's own — is that everybody's existing tools can open it. That is a claim
about other people's software, so it is checked against other people's
software rather than asserted.

    cargo run -p ori-core --example team -- team.gb
    uv run --no-project --with biopython python tools/team_check.py team.gb
"""
import sys

from Bio import SeqIO

path = sys.argv[1] if len(sys.argv) > 1 else "team.gb"
records = list(SeqIO.parse(path, "genbank"))
if not records:
    sys.exit("Biopython found no records — the file is not readable GenBank")

ok = True
constructs, revisions = [], []
for r in records:
    (revisions if r.description.startswith("ori-rev|") else constructs).append(r)

print(f"{path}: Biopython read {len(records)} record(s)")
print(f"  {len(constructs)} construct(s), {len(revisions)} revision(s)")

print("\nthe library:")
for r in constructs:
    topology = r.annotations.get("topology")
    print(f"  {r.name:<18} {len(r.seq):>6} bp  {str(topology):<9} {len(r.features):>3} features")
    if topology is None:
        ok = False
        print("      topology missing — a reader that indexes the LOCUS columns lost it")
    if not r.seq:
        ok = False
        print("      no sequence")

print("\nhow it got that way:")
for r in revisions:
    fields = r.description.split("|")
    if len(fields) < 7:
        ok = False
        print(f"  NO USABLE TAG: {r.description[:90]!r}")
        continue
    _, at, who, verb, construct, note, *_ = fields
    print(f"  {at or 'time unknown':<21} {construct:<18} {verb:<9} {who or 'somebody':<8} {note}")
    if r.annotations.get("topology") is None:
        ok = False
        print("      topology missing")

# The point of keeping whole snapshots: anything named in the history can be
# got back out of this file alone, including what is no longer in the library.
present = {r.name for r in constructs}
recoverable = {r.description.split("|")[4] for r in revisions if len(r.description.split("|")) > 4}
gone_but_kept = sorted(recoverable - present)
print(f"\nno longer in the library but still recoverable from this file: {gone_but_kept or 'none'}")

print("\nOK" if ok else "\nPROBLEMS FOUND")
sys.exit(0 if ok else 1)
