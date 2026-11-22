"""Run every tools/e2e drive script and report which pass."""
import re, subprocess, sys, json
from pathlib import Path

E2E = Path("D:/RUST BIO/ori/tools/e2e")
OUT = Path("D:/RUST BIO/scratch/suite")
OUT.mkdir(parents=True, exist_ok=True)
scripts = sorted(E2E.glob("drive*.py"), key=lambda p: (len(p.stem), p.stem))
results = {}
for s in scripts:
    text = s.read_text(encoding="utf-8", errors="replace")
    args = []
    if "sys.argv[1]" in text:
        d = OUT / s.stem
        d.mkdir(exist_ok=True)
        args = [str(d)]
    extra = []
    for mod in ("biopython", "numpy", "pillow"):
        if mod.split("-")[0] in text or (mod == "biopython" and "Bio" in text):
            extra += ["--with", mod]
    cmd = ["uv", "run", "--no-project", "--with", "playwright"] + extra + ["python", s.name] + args
    try:
        r = subprocess.run(cmd, cwd=str(E2E), capture_output=True, text=True, timeout=900)
        tail = (r.stdout or "")[-4000:]
        ok = r.returncode == 0 and "FAIL" not in tail.upper().replace("FAILED:", "FAILED:")
        bad = re.findall(r"^(?:FAIL|XX|!!).*$", tail, re.M) or re.findall(r"^FAILED:.*$", tail, re.M)
        results[s.stem] = {
            "rc": r.returncode,
            "verdict": "pass" if r.returncode == 0 and not bad else "FAIL",
            "why": bad[:3] or (r.stderr or "").strip().splitlines()[-1:],
        }
    except subprocess.TimeoutExpired:
        results[s.stem] = {"rc": -1, "verdict": "TIMEOUT", "why": []}
    print(f"{s.stem:10} {results[s.stem]['verdict']}", flush=True)

Path("D:/RUST BIO/scratch/suite_results.json").write_text(json.dumps(results, indent=2))
bad = [k for k, v in results.items() if v["verdict"] != "pass"]
print("\n=== not passing:", bad)
for k in bad:
    print(f"  {k}: {results[k]['why']}")
