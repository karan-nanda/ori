import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]
FRAME_PROBE = """() => { window.__frames = []; let last = performance.now();
  const tick = (t) => { window.__frames.push(t - last); last = t; if (window.__probe) requestAnimationFrame(tick); };
  window.__probe = true; requestAnimationFrame(tick); }"""
STOP = """() => { window.__probe = false; const f = window.__frames.slice(2); f.sort((a,b)=>a-b);
  const p = q => f[Math.min(f.length-1, Math.floor(q*f.length))];
  return {frames: f.length, median_ms: +p(0.5).toFixed(1), p95_ms: +p(0.95).toFixed(1), max_ms: +f[f.length-1].toFixed(1), over_33ms: f.filter(x=>x>33.4).length}; }"""
ON_PATH = """e => { const L = e.getTotalLength(); const p = e.getPointAtLength(L * 0.2);
  const m = e.getScreenCTM(); return {x: p.x * m.a + p.y * m.c + m.e, y: p.x * m.b + p.y * m.d + m.f}; }"""
async def point_on(loc):
    return await loc.evaluate(ON_PATH)
async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        pg = await b.new_page(viewport={"width": 1600, "height": 1000}, device_scale_factor=1)
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(1200)
        await pg.screenshot(path=f"{OUT}/1-loaded.png")
        n_paths = await pg.locator("svg.map path").count()

        # Hover the tet arrow on the map -> tooltip + list row highlight
        TET = await pg.locator("tr", has_text="tet").first.get_attribute("data-key")
        BLA = await pg.locator("tr", has_text="bla").first.get_attribute("data-key")
        tet = pg.locator(f'path.feature[data-key="{TET}"]')
        pt = await point_on(tet)
        await pg.mouse.move(pt["x"], pt["y"])
        await pg.wait_for_timeout(250)
        tooltip = await pg.locator(".tooltip").inner_text() if await pg.locator(".tooltip").count() else None
        row_bg = await pg.locator(f'tr[data-key="{TET}"]').evaluate("e => getComputedStyle(e).backgroundColor")
        await pg.screenshot(path=f"{OUT}/2-hover.png")

        # Hover a list row -> map arc highlighted
        await pg.locator(f'tr[data-key="{BLA}"]').hover()
        await pg.wait_for_timeout(250)
        arc_filter = await pg.locator(f'path[data-key="{BLA}"]').evaluate("e => getComputedStyle(e).filter")

        # Wheel zoom at the map centre, measuring frames
        svg = await pg.locator("svg.map").bounding_box()
        cx, cy = svg["x"] + svg["width"]*0.62, svg["y"] + svg["height"]*0.32
        await pg.mouse.move(cx, cy)
        await pg.evaluate(FRAME_PROBE)
        for _ in range(12):
            await pg.mouse.wheel(0, -120); await pg.wait_for_timeout(16)
        await pg.wait_for_timeout(400)
        zoom_stats = await pg.evaluate(STOP)
        zoom_label = await pg.locator(".zoom-controls button").last.inner_text()
        await pg.screenshot(path=f"{OUT}/3-zoomed.png")

        # Drag-pan, measuring frames
        await pg.evaluate(FRAME_PROBE)
        await pg.mouse.down()
        for i in range(40):
            await pg.mouse.move(cx - i*6, cy + i*4); await pg.wait_for_timeout(8)
        await pg.mouse.up()
        await pg.wait_for_timeout(200)
        pan_stats = await pg.evaluate(STOP)
        sel_after_pan = await pg.locator(".details h2").count()

        # Reset, then click a feature -> details + wedge
        await pg.locator(".zoom-controls button").last.click()
        await pg.wait_for_timeout(400)
        pt = await point_on(pg.locator(f'path.feature[data-key="{TET}"]'))
        await pg.mouse.click(pt["x"], pt["y"])
        await pg.wait_for_timeout(400)
        details = await pg.locator(".details h2").inner_text()
        wedge = await pg.locator("path.wedge").count()
        await pg.screenshot(path=f"{OUT}/4-selected.png")

        # Digest tab: EcoRI + HindIII on pBR322
        await pg.get_by_role("button", name="Digest", exact=True).click()
        await pg.get_by_role("button", name="EcoRI (1)").click()
        await pg.get_by_role("button", name="HindIII (1)").click()
        await pg.wait_for_timeout(400)
        sizes = await pg.locator(".digest-body table td.num").all_inner_texts()
        await pg.screenshot(path=f"{OUT}/5-digest.png")

        # Primers tab: designs from the selection (tet)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        primers = await pg.locator(".primer-card code").all_inner_texts()
        await pg.screenshot(path=f"{OUT}/6-primers.png")

        # Scrolling into the empty middle of a ring used to leave a blank
        # card: the zoom kept the point under the pointer, and that point was
        # the hole in the middle. Zoom hard at the centre of each view and
        # check there is still DNA on screen — measured from the drawing's own
        # boxes, since a blank map is perfectly valid markup.
        VISIBLE_DNA = """() => {
            const svg = document.querySelector('svg.map');
            const r = svg.getBoundingClientRect();
            const hit = (el) => { const c = el.getBoundingClientRect();
                return c.right > r.left && c.left < r.right && c.bottom > r.top && c.top < r.bottom; };
            const dna = [...svg.querySelectorAll('path.backbone, path.feature, path.site, line.tick')];
            return {total: dna.length, visible: dna.filter(hit).length};
        }"""
        deep_zoom = {}
        for which in ("ring", "line"):
            if which == "line":
                await pg.locator(".zoom-controls button.view-toggle").click()
                await pg.wait_for_timeout(700)
            await pg.locator(".zoom-controls button").last.click()   # reset
            await pg.wait_for_timeout(400)
            box = await pg.locator("svg.map").bounding_box()
            await pg.mouse.move(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
            for _ in range(8):
                await pg.mouse.wheel(0, -200)
                await pg.wait_for_timeout(200)
            deep_zoom[which] = {
                "zoom": " ".join((await pg.locator(".zoom-controls button").last.inner_text()).split()),
                **await pg.evaluate(VISIBLE_DNA),
            }
            await pg.screenshot(path=f"{OUT}/7-zoomed-{which}.png")
        # And panning far away can't throw the molecule off either.
        box = await pg.locator("svg.map").bounding_box()
        await pg.mouse.move(box["x"] + 30, box["y"] + 30)
        await pg.mouse.down()
        await pg.mouse.move(box["x"] + box["width"] - 20, box["y"] + box["height"] - 20, steps=12)
        await pg.mouse.up()
        await pg.wait_for_timeout(400)
        deep_zoom["after_pan"] = await pg.evaluate(VISIBLE_DNA)
        # The invariant, stated: whatever you do with the wheel or the mouse,
        # some of the molecule is still on screen.
        deep_zoom["dna_always_on_screen"] = all(
            v["visible"] > 0 for v in deep_zoom.values() if isinstance(v, dict))
        await pg.locator(".zoom-controls button.view-toggle").click()  # back to the ring
        await pg.wait_for_timeout(500)

        print(json.dumps({"svg_paths": n_paths, "tooltip": tooltip, "row_bg_on_map_hover": row_bg,
            "deep_zoom": deep_zoom,
            "arc_filter_on_row_hover": arc_filter, "zoom_label": zoom_label, "zoom_frames": zoom_stats,
            "pan_frames": pan_stats, "selected_after_pan": sel_after_pan, "details": details, "wedge": wedge,
            "digest_rows": sizes, "primers": primers, "errors": errors}, indent=1))
        await b.close()
asyncio.run(main())
