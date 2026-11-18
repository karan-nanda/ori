"""Protein scoring works with the network cut off, and asks nothing of it.

Every request to anywhere but the page's own origin is refused at the network
(and recorded), on the RELEASE build served from target/dx (see drive26 for
why the dev server's page is the wrong thing to measure). Then protein scoring
is turned on, and it has to produce the same biology as when it downloaded
its model (drive9): beta-lactamase's catalytic residues — the SXXK serine S68,
the SDN loop S128/D129/N130 and K232 of KSG — come back near-certain, and
G239 stays loose. The model is told nothing about the protein, so those
numbers are the feature working.

Passing means: the model's files came from the page's own origin, nothing
was even attempted elsewhere, the Content-Security-Policy names no outside
host, and nothing was put in the browser's model cache (the files are local;
a cached copy would be 59 MB of duplicate in the profile).

    python tools/fetch_protein_model.py --check    # the model must be installed
    cd ori-app && dx build --release --platform web
    uv run --no-project --with playwright python drive32.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, functools, http.server, json, os, sys, threading
from urllib.parse import urlparse
from playwright.async_api import async_playwright

OUT = sys.argv[1]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..", "target", "dx", "ori-plasmid", "release", "web", "public")
PORT = 8132
BASE = f"http://localhost:{PORT}"


def serve_release(port=PORT, without_model=False):
    """The release build. `without_model` answers 404 for the model folder:
    a copy of Ori built from a fresh clone nobody ran the fetch script on."""
    if not os.path.exists(os.path.join(ROOT, "index.html")):
        sys.exit("no release build: run `dx build --release --platform web` in ori-app first")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map,
                          ".wasm": "application/wasm", ".js": "text/javascript", ".mjs": "text/javascript"}

        def do_GET(self):
            if without_model and "/assets/protein/" in self.path:
                self.send_error(404)
                return
            super().do_GET()

        def log_message(self, *a):
            pass
    srv = http.server.ThreadingHTTPServer(("localhost", port), functools.partial(Quiet, directory=ROOT))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv


EXE = os.path.join(os.path.dirname(__file__), "..", "..", "target", "dx", "ori-plasmid", "debug", "windows", "app", "ori-plasmid.exe")
DESKTOP_PORT = 9340


async def desktop(pw):
    """The same check in the desktop app, whose files come through Dioxus's
    own app protocol rather than a web server. Anything not from the app is
    refused at the network, over WebView2's debugging connection."""
    import socket, subprocess, tempfile, time
    if not os.path.exists(EXE):
        return {"skipped": "no desktop build (dx build --platform desktop)"}
    with socket.socket() as s:
        if s.connect_ex(("localhost", DESKTOP_PORT)) == 0:
            sys.exit(f"port {DESKTOP_PORT} is in use — an earlier ori-plasmid.exe is still running")
    env = ondrive.desktop_env(ORI_DATA_DIR=tempfile.mkdtemp(prefix="ori-drive32-data-"),
                              WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f"--remote-debugging-port={DESKTOP_PORT}")
    proc = subprocess.Popen([os.path.abspath(EXE)], env=env, cwd=os.path.dirname(os.path.abspath(EXE)))
    out = {}
    try:
        b = None
        for _ in range(60):
            try:
                b = await pw.chromium.connect_over_cdp(f"http://localhost:{DESKTOP_PORT}")
                break
            except Exception:
                time.sleep(1)
        ctx = b.contexts[0]
        for _ in range(40):
            if ctx.pages:
                break
            await asyncio.sleep(0.25)
        pg = ctx.pages[0]
        app_origin = urlparse(pg.url).netloc
        refused = []

        async def gate(route):
            if urlparse(route.request.url).netloc == app_origin or route.request.url.startswith(("data:", "blob:")):
                await route.continue_()
            else:
                refused.append(route.request.url)
                await route.abort()
        await pg.route("**/*", gate)
        errors = []
        pg.on("console", lambda m: m.type == "error" and "favicon" not in m.text and errors.append(m.text))
        await pg.wait_for_selector(".welcome h1", timeout=30000)
        await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.get_by_role("button", name="Show which residues are conserved").click()
        await pg.wait_for_function("document.querySelectorAll('.aa-cell').length > 0", timeout=300000)
        await pg.wait_for_timeout(9000)
        out["cells"] = await pg.locator(".aa-cell").count()
        el = pg.locator('.aa-cell[title^="D129 "]').first
        css = await el.evaluate("e => getComputedStyle(e).backgroundColor") if await el.count() else ""
        out["D129"] = round(float(css.rsplit("/", 1)[-1].strip(" )")), 2) if "/" in css else (1.0 if css else None)
        out["refused"] = sorted(set(refused))
        out["errors"] = errors[:5]
        await pg.screenshot(path=f"{OUT}/32-desktop-strip.png")
        await b.close()
    finally:
        proc.kill()
        proc.wait(timeout=15)
    return out


async def main():
    srv = serve_release()
    origin = urlparse(BASE).netloc
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        refused, local = [], []

        async def gate(route):
            u = route.request.url
            if urlparse(u).netloc == origin:
                local.append(u)
                await route.continue_()
            else:
                refused.append(u)
                await route.abort()
        await ctx.route("**/*", gate)

        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto(f"{BASE}/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(1000)
        res["policy"] = await pg.evaluate(
            "document.querySelector('meta[http-equiv=\"Content-Security-Policy\"]')?.content ?? ''")
        res["tooltip"] = await pg.get_by_role("button", name="Show which residues are conserved").get_attribute("title")

        await pg.get_by_role("button", name="Show which residues are conserved").click()
        await pg.wait_for_function("document.querySelectorAll('.aa-cell').length > 0", timeout=300000)
        await pg.wait_for_timeout(9000)
        res["cells"] = await pg.locator(".aa-cell").count()

        async def alpha(label):
            el = pg.locator(f'.aa-cell[title^="{label} "]').first
            if await el.count() == 0:
                return None
            css = await el.evaluate("e => getComputedStyle(e).backgroundColor")
            return round(float(css.rsplit("/", 1)[-1].strip(" )")), 2) if "/" in css else 1.0

        res["catalytic"] = {k: await alpha(k) for k in ("S68", "S128", "D129", "N130", "K232")}
        res["loose_G239"] = await alpha("G239")
        res["model_files_served"] = sorted({urlparse(u).path.split("/assets/protein/")[-1]
                                            for u in local if "/assets/protein/" in u})
        res["browser_cache"] = await pg.evaluate(
            "(async () => { try { return await caches.keys(); } catch (e) { return ['error: ' + e]; } })()")
        await pg.screenshot(path=f"{OUT}/32-offline-strip.png")
        res["refused"] = sorted(set(refused))
        res["errors"] = errors[:5]
        await b.close()
        srv.shutdown()

        # ---- a copy without the model says so -----------------------------
        srv2 = serve_release(PORT + 1, without_model=True)
        b = await pw.chromium.launch(headless=True)
        pg = await b.new_page()
        await pg.goto(f"http://localhost:{PORT + 1}/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.get_by_role("button", name="Show which residues are conserved").click()
        flag = pg.locator(".warn", has_text="Protein model unavailable")
        await flag.first.wait_for(timeout=60000)
        res["missing_says"] = await flag.first.get_attribute("title")
        res["missing_page_still_works"] = await pg.locator("path.feature").count() > 0
        await b.close()
        srv2.shutdown()

        # ---- the desktop app, same cut-off -------------------------------
        res["desktop"] = await desktop(pw)

    print(json.dumps(res, indent=1))
    cat = res["catalytic"]
    checks = {
        "the policy names no outside host": "https://" not in res["policy"] and "connect-src 'self' blob: data:" in res["policy"],
        "the tooltip says nothing is downloaded": "Nothing is downloaded" in (res["tooltip"] or ""),
        "a block per residue of every CDS (tet 396 + bla 286 + ROP 63)": res["cells"] == 745,
        "the catalytic residues are near-certain": all(v is not None and v >= 0.9 for v in cat.values()),
        "G239 stays loose": res["loose_G239"] is not None and res["loose_G239"] < 0.6,
        "the model came from Ori's own files": {"transformers.min.mjs", "ort-wasm-simd-threaded.jsep.wasm",
                                                 "models/Xenova/esm2_t12_35M_UR50D/onnx/model_quantized.onnx"}
            <= set(res["model_files_served"]),
        "nothing outside was even attempted": res["refused"] == [],
        "nothing put in the browser's model cache": res["browser_cache"] == [],
        "no console errors": not res["errors"],
        "without the model: says it isn't installed, and why": "isn't installed" in (res["missing_says"] or "")
            and "fetch_protein_model" in (res["missing_says"] or "") and res["missing_page_still_works"],
        "desktop: scores every residue with nothing outside": res["desktop"].get("cells") == 745
            and res["desktop"].get("refused") == [] and not res["desktop"].get("errors"),
        "desktop: the same biology (D129)": (res["desktop"].get("D129") or 0) >= 0.9,
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
