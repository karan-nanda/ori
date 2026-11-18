"""Keep every file a browser check writes on D:, never on C:.

Import this first in a drive script, before Playwright or tempfile are used:

    import ondrive  # noqa: F401  (sets TEMP & co. for this script and its children)

It points TEMP / TMP / TMPDIR, Python's tempfile, the uv cache and the
LOCALAPPDATA a launched desktop app sees (which is where WebView2 keeps its
browser profile) at folders under D:\\RUST BIO\\scratch, so Edge's throwaway
profile, Playwright's downloads, test data folders and the desktop app's
WebView2 data all land there. It then refuses to go on if any of them still
resolves to C: — a check that quietly wrote to C: would be worse than one
that stops. See D:\\RUST BIO\\CLAUDE.md for the rule.
"""
import os
import sys
import tempfile

SCRATCH = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "scratch"))
TMP = os.path.join(SCRATCH, "tmp")
LOCALAPPDATA = os.path.join(SCRATCH, "localappdata")
UV_CACHE = os.path.join(SCRATCH, "uv-cache")

for d in (TMP, LOCALAPPDATA, UV_CACHE):
    os.makedirs(d, exist_ok=True)

for k in ("TEMP", "TMP", "TMPDIR"):
    os.environ[k] = TMP
os.environ["UV_CACHE_DIR"] = UV_CACHE
tempfile.tempdir = TMP

# Playwright's own minimal headless Chromium, installed on D: (once:
#   PLAYWRIGHT_BROWSERS_PATH=<this> uv run --with playwright playwright install chromium-headless-shell).
# Not the system Edge (channel="msedge"): a full desktop browser registers
# itself with Windows as it starts — a jump list in Recent\CustomDestinations,
# an entry in Downloads — which is C:. Measured on 2026-11-18.
BROWSERS = os.path.join(SCRATCH, "ms-playwright")
os.environ["PLAYWRIGHT_BROWSERS_PATH"] = BROWSERS


def desktop_env(**extra):
    """The environment to launch the desktop app with: everything above, plus
    LOCALAPPDATA (and APPDATA, in case anything reaches for it) on D:, so its
    WebView2 profile is not created in C:\\Users\\...\\AppData."""
    env = dict(os.environ, LOCALAPPDATA=LOCALAPPDATA, APPDATA=LOCALAPPDATA)
    env.update(extra)
    _refuse_c({k: env[k] for k in ("TEMP", "TMP", "LOCALAPPDATA", "APPDATA", *extra) if k in env})
    return env


def _refuse_c(paths):
    for k, v in paths.items():
        if isinstance(v, str) and os.path.isabs(v) and os.path.splitdrive(os.path.abspath(v))[0].upper() == "C:":
            sys.exit(f"refusing to run: {k} points at C: ({v}). See D:\\RUST BIO\\CLAUDE.md")


_refuse_c({"SCRATCH": SCRATCH, "TEMP": os.environ["TEMP"], "tempfile": tempfile.gettempdir()})
