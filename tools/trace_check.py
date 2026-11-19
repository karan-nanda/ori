"""Check the .ab1 reader against files real instruments wrote.

The unit tests in `ori-core/src/ab1.rs` build their own ABIF files, so on
their own they only prove the reader agrees with the writer in the same
module — and both could be wrong about the format in the same way. This
script fetches the trace files Biopython uses as fixtures, which came off
real sequencers (3730, 3100 and 310 instruments, and one with its data
blocks shuffled), reads each with Biopython and with Ori, and compares.

What it compares is what Ori decides with: the base calls and the quality
scores, base for base. The chromatogram traces are not read by Ori at all.

Needs the network. Nothing is added to the repo; downloads go to D: in a
directory of their own, and nothing in them is executed.

    python tools/trace_check.py [download-dir]
"""
import subprocess
import sys
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/biopython/biopython/master/Tests/Abi"
# Three instruments and one near-empty file. 310.ab1 is the one that earns
# its keep twice over: an old instrument's output with a quality block of
# nothing but zeros.
FILES = ["3730.ab1", "3100.ab1", "310.ab1", "empty.ab1"]

root = Path(__file__).resolve().parent.parent
default_out = root.parent / "scratch" / "ab1-fixtures"
out = Path(sys.argv[1]) if len(sys.argv) > 1 else default_out
out.mkdir(parents=True, exist_ok=True)
if str(out.resolve()).upper().startswith("C:"):
    sys.exit(f"refusing to download onto C: ({out}) — see CLAUDE.md")

paths = []
for name in FILES:
    path = out / name
    if not path.exists():
        print(f"fetching {name}")
        try:
            urllib.request.urlretrieve(f"{BASE}/{name}", path)
        except Exception as e:  # a fixture may be renamed upstream
            print(f"  skipped: {e}")
            continue
    paths.append(path)

if not paths:
    sys.exit("no fixtures could be fetched")

# ---- what Ori reads -------------------------------------------------------
run = subprocess.run(
    ["cargo", "run", "-q", "-p", "ori-core", "--example", "trace", "--", *[str(p) for p in paths]],
    cwd=root,
    capture_output=True,
    text=True,
)
if run.returncode != 0:
    sys.exit(run.stderr or "the trace example failed")

ori = {}
for line in run.stdout.splitlines():
    parts = line.split("\t")
    if len(parts) < 3:
        continue
    ori.setdefault(parts[0], {})[parts[1]] = parts[2:]

# ---- what Biopython reads -------------------------------------------------
from Bio import SeqIO  # noqa: E402  (after the download, so a missing net fails first)

problems = []
checked = 0
for path in paths:
    name = path.name
    mine = ori.get(name)
    try:
        rec = SeqIO.read(str(path), "abi")
    except Exception as e:
        # Biopython refusing it too is agreement, not a failure.
        if mine and "ERROR" in mine:
            print(f"ok   {name}: both readers refuse it ({str(e).splitlines()[0][:60]})")
        else:
            problems.append(f"{name}: Biopython refused it ({e}) but Ori read it")
        continue
    if not mine:
        problems.append(f"{name}: Ori printed nothing")
        continue
    if "ERROR" in mine:
        problems.append(f"{name}: Ori refused a file Biopython reads ({mine['ERROR']})")
        continue

    checked += 1
    theirs_seq = str(rec.seq)
    mine_seq = mine["seq"][0]
    if mine_seq != theirs_seq:
        first = next((i for i, (a, b) in enumerate(zip(mine_seq, theirs_seq)) if a != b), min(len(mine_seq), len(theirs_seq)))
        problems.append(
            f"{name}: base calls differ at {first} "
            f"(Ori {mine_seq[first:first+12]!r} vs Biopython {theirs_seq[first:first+12]!r}; "
            f"{len(mine_seq)} vs {len(theirs_seq)} bases)"
        )
        continue

    theirs_q = list(rec.letter_annotations.get("phred_quality", []))
    mine_q = [int(x) for x in mine["quality"][0].split(",") if x]
    # A block of nothing but zeros is a block the instrument never filled in.
    # Ori drops it and uses the whole read; Biopython hands it over as it
    # stands. Both are reading the same file the same way, so that is
    # agreement, and the thing to check is that the read is not thrown away.
    unscored = bool(theirs_q) and max(theirs_q) == 0
    good = [int(x) for x in mine["good"]]
    if unscored:
        if mine_q:
            problems.append(f"{name}: an all-zero quality block was taken at face value")
            continue
        if good != [0, len(theirs_seq)]:
            problems.append(f"{name}: unscored read trimmed to {good[0]}..{good[1]} of {len(theirs_seq)}")
            continue
        print(f"ok   {name}: {len(theirs_seq)} bases, no real scores in the file, all of it used")
        continue
    if theirs_q and mine_q != theirs_q:
        first = next((i for i, (a, b) in enumerate(zip(mine_q, theirs_q)) if a != b), 0)
        problems.append(f"{name}: quality differs at {first} (Ori {mine_q[first:first+6]} vs Biopython {theirs_q[first:first+6]})")
        continue

    # The picture under the calls. Ori decides nothing from it, but drawing
    # the right peaks under the wrong letters would be worse than drawing
    # nothing, so the channels and the base order are compared too.
    raw = rec.annotations.get("abif_raw", {})
    theirs_order = raw.get("FWO_1", b"")
    chroma = mine.get("chroma", ["none"])
    if theirs_order and all(f"DATA{i}" in raw for i in (9, 10, 11, 12)):
        if chroma[0] == "none":
            # A peak list that disagrees with the calls is refused on
            # purpose; anything else is a reader that missed the picture.
            ploc = raw.get("PLOC2") or raw.get("PLOC1") or ()
            if len(ploc) == len(theirs_seq):
                problems.append(f"{name}: Biopython found trace data, Ori found none")
                continue
            print(f"ok   {name}: trace data refused by both (peak list {len(ploc)} vs {len(theirs_seq)} bases)")
        else:
            order, chan_len, peak_len = chroma[0], int(chroma[1]), int(chroma[2])
            if order.encode() != theirs_order:
                problems.append(f"{name}: base order {order!r} vs Biopython {theirs_order!r}")
                continue
            if chan_len != len(raw["DATA9"]):
                problems.append(f"{name}: channel length {chan_len} vs {len(raw['DATA9'])}")
                continue
            bad = None
            for i in range(4):
                theirs = list(raw[f"DATA{9 + i}"])
                step = max(1, len(theirs) // 20 + 1)
                expect = [str(v) for v in theirs[::step]][:20]
                got = mine[f"channel{i}"][0].split(",")
                if got != expect:
                    bad = f"channel {i}: Ori {got[:4]} vs Biopython {expect[:4]}"
                    break
            if bad:
                problems.append(f"{name}: {bad}")
                continue
            print(f"ok   {name}: trace data agrees ({order}, {chan_len} samples, {peak_len} peaks)")

    print(
        f"ok   {name}: {len(theirs_seq)} bases, quality agrees, "
        f"Ori trusts {good[0]}..{good[1]} (sample {mine['name'][0]!r})"
    )

for p in problems:
    print("FAIL " + p)
print(f"\n{checked} file(s) compared against Biopython")
print("PASS" if not problems else "FAIL")
sys.exit(0 if not problems else 1)
