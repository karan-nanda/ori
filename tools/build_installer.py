"""Build Ori's Windows installer in one step, and check it before handing it over.

    python tools/build_installer.py

1. The protein model must be fetched and match its pins
   (tools/fetch_protein_model.py --check); without it the installer would
   ship an Ori whose protein scoring says "not installed".
2. `dx bundle --platform desktop --release --package-types msi`, with dx's own
   data (its tools, its stats) kept under D:\\RUST BIO\\scratch\\dx-home.
3. What the installer actually carries is held to the model's pins
   (--check-shipped): dx re-processes some files on a release build, and the
   point of pinning is the bytes a user gets.
4. The MSI is copied to dist/Ori-<version>-x64.msi — dx names its output after
   the program file (OriPlasmid_...), which is not the product's name — and
   its SHA-256 is printed and written beside it, for whoever distributes it.

The installer is not signed; Windows SmartScreen warns on first run until it is.
"""
import hashlib
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
APP = os.path.join(ROOT, "ori-app")
SCRATCH = os.path.normpath(os.path.join(ROOT, "..", "scratch"))
BUNDLE = os.path.join(ROOT, "target", "dx", "ori-plasmid", "bundle", "windows", "msi")
DIST = os.path.join(ROOT, "dist")


def run(cmd, cwd, env=None):
    print("$", " ".join(cmd))
    r = subprocess.run(cmd, cwd=cwd, env=env)
    if r.returncode != 0:
        sys.exit(f"failed: {' '.join(cmd)}")


def version():
    text = open(os.path.join(ROOT, "Cargo.toml"), encoding="utf-8").read()
    m = re.search(r'^\s*version\s*=\s*"([^"]+)"', text, re.M)
    return m.group(1) if m else "0.0.0"


def main():
    py = sys.executable
    run([py, "-I", os.path.join(HERE, "fetch_protein_model.py"), "--check"], ROOT)

    env = dict(os.environ)
    for k, sub in (("DX_HOME", "dx-home"), ("TEMP", "tmp"), ("TMP", "tmp"), ("TMPDIR", "tmp")):
        env.setdefault(k, os.path.join(SCRATCH, sub))
        os.makedirs(env[k], exist_ok=True)
    run(["dx", "bundle", "--platform", "desktop", "--release", "--package-types", "msi"], APP, env)

    msis = [f for f in os.listdir(BUNDLE) if f.endswith(".msi")]
    if len(msis) != 1:
        sys.exit(f"expected one MSI in {BUNDLE}, found {msis}")
    built = os.path.join(BUNDLE, msis[0])
    run([py, "-I", os.path.join(HERE, "fetch_protein_model.py"), "--check-shipped",
         os.path.join(BUNDLE, "_staging", "assets", "protein")], ROOT)

    os.makedirs(DIST, exist_ok=True)
    out = os.path.join(DIST, f"Ori-{version()}-x64.msi")
    shutil.copyfile(built, out)
    with open(out, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    with open(out + ".sha256", "w", encoding="utf-8") as f:
        f.write(f"{digest}  {os.path.basename(out)}\n")
    print(f"\n{out}\n{os.path.getsize(out):,} bytes\nsha256 {digest}")


if __name__ == "__main__":
    main()
