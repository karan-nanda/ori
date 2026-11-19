"""Dragging the map, in the desktop app rather than in a browser tab.

Every gesture here passed in a browser while the desktop app could not be
dragged by the molecule at all, so this check exists to be run against the
real thing:

- the desktop build reports a *mouse-leave* on the map the moment the pointer
  is over one of the map's own children (an arc, a label), which cancelled any
  drag that began on the plasmid;
- `get_client_rect` on the mounted element never answers there, so the map's
  measured size stayed 1x1 and a single pixel of movement was read as a
  thousand map units — the view slammed into its edge the instant it moved.

What it checks: a plain drag on the DNA still selects and does not pan; Alt-
drag and middle-drag pan from anywhere, the molecule included; the distance
panned matches the pointer, not some multiple of it; and a long drag into the
edge moves in even steps, never reverses, and comes to rest.

    cd ori-app && dx build --platform desktop
    uv run --no-project --with playwright python drive33.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, socket, subprocess, sys, tempfile, time
from playwright.async_api import async_playwright

OUT = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EXE = os.path.join(ROOT, "target", "dx", "ori-plasmid", "debug", "windows", "app", "ori-plasmid.exe")
PORT = 9344
LAUNCHED = []
ON_PATH = """e => { const L = e.getTotalLength(); const p = e.getPointAtLength(L * 0.25);
  const m = e.getScreenCTM(); return {x: p.x * m.a + p.y * m.c + m.e, y: p.x * m.b + p.y * m.d + m.f}; }"""


async def main():
    if not os.path.exists(EXE):
        sys.exit("no desktop build: run `dx build --platform desktop` in ori-app first")
    with socket.socket() as sk:
        if sk.connect_ex(("localhost", PORT)) == 0:
            sys.exit(f"port {PORT} is already in use — an earlier ori-plasmid.exe is still running")
    env = ondrive.desktop_env(ORI_DATA_DIR=tempfile.mkdtemp(prefix="ori-drive33-"),
                              WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f"--remote-debugging-port={PORT}")
    proc = subprocess.Popen([EXE], env=env, cwd=os.path.dirname(EXE))
    LAUNCHED.append(proc)
    res = {}
    async with async_playwright() as pw:
        b = None
        for _ in range(60):
            try:
                b = await pw.chromium.connect_over_cdp(f"http://localhost:{PORT}")
                break
            except Exception:
                time.sleep(1)
        if b is None:
            sys.exit("the desktop app never opened its debugging port")
        ctx = b.contexts[0]
        for _ in range(40):
            if ctx.pages:
                break
            await asyncio.sleep(0.25)
        pg = ctx.pages[0]
        errors = []
        # The desktop window asks for a favicon the app does not serve, and has
        # since long before any of this; it is the one message to let past.
        benign = "status of 404"
        pg.on("console", lambda m: m.type == "error" and benign not in m.text and errors.append(m.text))
        await pg.wait_for_selector(".welcome h1", timeout=30000)
        await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(900)

        async def pan():
            return await pg.evaluate("""() => {
                const g = document.querySelector('svg.map g[style*="transform"]');
                if (!g) return [0, 0];
                const m = /translate\\(([-\\d.]+)px, ([-\\d.]+)px\\)/.exec(g.style.transform);
                return m ? [+m[1], +m[2]] : [0, 0]; }""")

        async def reset():
            await pg.locator(".zoom-controls button").last.click()
            await pg.wait_for_timeout(250)
            await pg.keyboard.press("Escape")
            await pg.wait_for_timeout(200)

        async def drag(x, y, dx, button="left", alt=False, steps=10):
            await reset()
            before = await pan()
            await pg.mouse.move(x, y)
            if alt:
                await pg.keyboard.down("Alt")
            await pg.mouse.down(button=button)
            per, prev = [], before
            for i in range(1, steps + 1):
                await pg.mouse.move(x + dx * i / steps, y)
                await pg.wait_for_timeout(30)
                now = await pan()
                per.append(round(now[0] - prev[0], 1))
                prev = now
            await pg.mouse.up(button=button)
            if alt:
                await pg.keyboard.up("Alt")
            await pg.wait_for_timeout(200)
            return round((await pan())[0] - before[0], 1), per

        box = await pg.locator("svg.map").bounding_box()
        cx, cy = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
        fp = await pg.locator("svg.map path.feature").first.evaluate(ON_PATH)
        # One pointer pixel is this many map units: the viewBox is 1000 wide
        # and the element is however wide the card lets it be.
        per_px = 1000.0 / box["width"]

        res["empty_space"], _ = await drag(cx, cy, -150)
        res["on_dna_plain"], _ = await drag(fp["x"], fp["y"], -150)
        res["selected_after_plain_drag"] = await pg.locator("svg.map .wedge").count() > 0
        res["on_dna_alt"], _ = await drag(fp["x"], fp["y"], -150, alt=True)
        res["on_dna_middle"], _ = await drag(fp["x"], fp["y"], -150, button="middle")
        res["expected_for_150px"] = round(-150 * per_px, 1)

        _, per = await drag(fp["x"], fp["y"], -660, alt=True, steps=30)
        moving = [abs(v) for v in per if abs(v) > 0.5]
        res["long_drag"] = {
            "typical_step": round(sum(moving) / len(moving), 1) if moving else 0,
            "biggest_step": max(abs(v) for v in per),
            "direction_changes": sum(1 for a, c in zip(per, per[1:]) if a * c < 0),
            "ends_at_rest": per[-1] == 0,
        }
        res["dna_on_screen_after"] = await pg.evaluate("""() => {
            const svg = document.querySelector('svg.map');
            const r = svg.getBoundingClientRect();
            return [...svg.querySelectorAll('path.feature, circle.backbone')].some(el => {
              const c = el.getBoundingClientRect();
              return c.right > r.left && c.left < r.right && c.bottom > r.top && c.top < r.bottom; }); }""")
        await pg.screenshot(path=f"{OUT}/33-desktop-drag.png")
        res["errors"] = errors
        await b.close()
    proc.kill()
    proc.wait(timeout=15)

    print(json.dumps(res, indent=1))
    want = res["expected_for_150px"]
    near = lambda v: abs(v - want) < abs(want) * 0.15
    ld = res["long_drag"]
    checks = {
        "a drag on empty space pans by what the pointer moved": near(res["empty_space"]),
        "a plain drag on the DNA selects instead of panning": res["on_dna_plain"] == 0
            and res["selected_after_plain_drag"],
        "Alt-drag pans from the molecule itself": near(res["on_dna_alt"]),
        "middle-drag pans from the molecule itself": near(res["on_dna_middle"]),
        "a long drag moves in even steps": ld["biggest_step"] <= ld["typical_step"] * 1.5 + 1,
        "and never reverses against the pointer": ld["direction_changes"] == 0,
        "and comes to rest at the edge": ld["ends_at_rest"] and res["dna_on_screen_after"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


try:
    asyncio.run(main())
finally:
    for p in LAUNCHED:
        if p.poll() is None:
            p.kill()
