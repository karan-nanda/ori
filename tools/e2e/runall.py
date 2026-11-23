"""Run every browser check and say which ones pass.

This exists because of what happened on 2026-11-22: the suite was run
end to end for the first time in a while and **five scripts had been
failing silently** — drive41, 42, 43, 45 and 48 — each broken days
earlier by a commit nobody re-ran them after, while NOTES.md went on
saying they all passed. A check that is not run is not a check, and
fifty-odd scripts with their own arguments is enough friction to stop
anybody running them all.

    uv run --no-project --with playwright --with biopython python runall.py

Some scripts take an output directory; this gives each one its own,
under `--out` (default `D:/RUST BIO/scratch/suite`). Nothing is written
to C:, per CLAUDE.md — run it with the usual TEMP/UV_CACHE_DIR/
PLAYWRIGHT_BROWSERS_PATH set, which `ondrive.py` then enforces for each
script it launches.

**Do not edit any Rust while this runs.** `dx serve` watches the source
and rebuilds, and a rebuild mid-run fails whichever script is in flight
for no reason to do with that script. That mistake was made while
writing this.

Pass `--only drive41,drive42` to run a few, `--timeout 900` to change
the per-script limit.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="D:/RUST BIO/scratch/suite")
ap.add_argument("--only", default="")
ap.add_argument("--timeout", type=int, default=900)
args = ap.parse_args()

out_root = Path(args.out)
out_root.mkdir(parents=True, exist_ok=True)

# drive, drive2, …, drive53 — in that order rather than alphabetically, so
# the output reads the way the scripts were written.
scripts = sorted(HERE.glob("drive*.py"), key=lambda p: (len(p.stem), p.stem))
if args.only:
    want = {s.strip() for s in args.only.split(",")}
    scripts = [s for s in scripts if s.stem in want]
if not scripts:
    sys.exit("no scripts matched")

results = {}
for s in scripts:
    text = s.read_text(encoding="utf-8", errors="replace")
    # Each script's docstring carries the exact line it is meant to be run
    # with, packages and all. Reading that beats guessing from its imports:
    # drive29 needs pywin32 to drive a real Windows dialog, and nothing at
    # the top of the file says so, which is how this runner first reported
    # a check that works as a broken one.
    packages = re.findall(r"--with\s+([A-Za-z0-9_.-]+)", text)
    if "playwright" not in packages:
        packages.insert(0, "playwright")
    cmd = ["uv", "run", "--no-project"]
    for pkg in dict.fromkeys(packages):
        cmd += ["--with", pkg]
    cmd += ["python", s.name]
    # Scripts that write files take a directory to write them into.
    if "sys.argv[1]" in text:
        d = out_root / s.stem
        d.mkdir(exist_ok=True)
        cmd.append(str(d))
    try:
        r = subprocess.run(
            cmd, cwd=str(HERE), capture_output=True, text=True, timeout=args.timeout
        )
        tail = (r.stdout or "")[-6000:]
        # Scripts report in two styles: a `FAILED: …` line, or `ok`/`FAIL`
        # per claim with PASS/FAIL at the end. Both are caught, and so is a
        # non-zero exit, which is what a crash looks like.
        says = re.findall(r"^(?:FAIL\b.*|FAILED:.*|!!.*|XX.*)$", tail, re.M)
        ok = r.returncode == 0 and not says
        why = says[:3] or [l for l in (r.stderr or "").strip().splitlines()[-2:] if l]
        results[s.stem] = {"verdict": "pass" if ok else "FAIL", "rc": r.returncode, "why": why}
    except subprocess.TimeoutExpired:
        results[s.stem] = {"verdict": "TIMEOUT", "rc": None, "why": []}
    print(f"  {s.stem:10} {results[s.stem]['verdict']}", flush=True)

(out_root / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
bad = [k for k, v in results.items() if v["verdict"] != "pass"]
print(f"\n{len(results) - len(bad)} of {len(results)} pass")
for k in bad:
    why = "; ".join(results[k]["why"]) or f"exit {results[k]['rc']}"
    print(f"  {k}: {why}")
sys.exit(1 if bad else 0)
