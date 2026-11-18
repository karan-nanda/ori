import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, math, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]
CX, CY, R = 500.0, 380.0, 185.0
FRAME_PROBE = """() => { window.__frames = []; let last = performance.now();
  const tick = (t) => { window.__frames.push(t - last); last = t; if (window.__probe) requestAnimationFrame(tick); };
  window.__probe = true; requestAnimationFrame(tick); }"""
STOP = """() => { window.__probe = false; const f = window.__frames.slice(2); f.sort((a,b)=>a-b);
  const p = q => f[Math.min(f.length-1, Math.floor(q*f.length))];
  return {frames: f.length, median_ms: +p(0.5).toFixed(1), p95_ms: +p(0.95).toFixed(1), over_33ms: f.filter(x=>x>33.4).length}; }"""
# Map-unit point -> screen px, through the live zoom transform.
TO_SCREEN = """([x, y]) => { const g = document.querySelector('g.zoom-layer'); const m = g.getScreenCTM();
  return [x * m.a + y * m.c + m.e, x * m.b + y * m.d + m.f]; }"""
def ring_pt(bp, n, r=R + 14):
    a = 2 * math.pi * bp / n - math.pi / 2
    return [CX + r * math.cos(a), CY + r * math.sin(a)]

async def drag_select(pg, n, a, b, steps=30, measure=False):
    # Keep the map on screen first: a click lower down the page (the details
    # card's buttons) can scroll it partly above the fold, and then a point
    # computed from the live CTM lands on the sticky topbar instead of the DNA.
    await pg.locator("svg.map").scroll_into_view_if_needed()
    await pg.wait_for_timeout(120)
    """Drag along the ring from bp a to bp b (b may be < a or wrap via values > n)."""
    x, y = await pg.evaluate(TO_SCREEN, ring_pt(a, n))
    await pg.mouse.move(x, y); await pg.mouse.down()
    if measure: await pg.evaluate(FRAME_PROBE)
    for i in range(1, steps + 1):
        bp = a + (b - a) * i / steps
        x, y = await pg.evaluate(TO_SCREEN, ring_pt(bp, n))
        await pg.mouse.move(x, y); await pg.wait_for_timeout(10)
    live_tip = await pg.locator(".tooltip").inner_text() if await pg.locator(".tooltip").count() else None
    stats = await pg.evaluate(STOP) if measure else None
    await pg.mouse.up(); await pg.wait_for_timeout(250)
    head = await pg.locator(".details .muted").first.inner_text() if await pg.locator(".details h2").count() else None
    title = await pg.locator(".details h2").inner_text() if await pg.locator(".details h2").count() else None
    return {"title": title, "info": head, "live_tooltip": live_tip, "frames": stats}

async def label_px(pg):
    return await pg.locator("text.feature-label").first.evaluate("e => +e.getBoundingClientRect().height.toFixed(1)")

async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        pg = await b.new_page(viewport={"width": 1600, "height": 1000})
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(1200)
        n = 4361
        res = {}
        res["label_px_at_100"] = await label_px(pg)

        # 1. Clockwise drag 500 -> 1500
        res["select_cw"] = await drag_select(pg, n, 500, 1500, measure=True)
        await pg.screenshot(path=f"{OUT}/7-select.png")
        # 2. Counter-clockwise drag 3000 -> 2600
        res["select_ccw"] = await drag_select(pg, n, 3000, 2600)
        # 3. Through the origin: 4200 -> 4361+150
        res["select_origin"] = await drag_select(pg, n, 4200, n + 150)
        await pg.screenshot(path=f"{OUT}/8-select-origin.png")

        # 4. Drag in the empty centre pans instead of selecting
        x, y = await pg.evaluate(TO_SCREEN, [CX, CY + 40])
        before = await pg.locator("g.zoom-layer").get_attribute("style")
        await pg.mouse.move(x, y); await pg.mouse.down()
        for i in range(15):
            await pg.mouse.move(x + i * 8, y + i * 3); await pg.wait_for_timeout(10)
        await pg.mouse.up(); await pg.wait_for_timeout(200)
        after = await pg.locator("g.zoom-layer").get_attribute("style")
        res["centre_drag_pans"] = before != after
        await pg.locator(".zoom-controls button").last.click(); await pg.wait_for_timeout(400)

        # 5. Zoom to max at a feature -> labels keep their on-screen size
        x, y = await pg.evaluate(TO_SCREEN, ring_pt(700, n))
        await pg.mouse.move(x, y)
        for _ in range(16):
            await pg.mouse.wheel(0, -120); await pg.wait_for_timeout(16)
        await pg.wait_for_timeout(600)
        res["zoom"] = await pg.locator(".zoom-controls button").last.inner_text()
        res["label_px_zoomed"] = await label_px(pg)
        res["ruler_ticks_zoomed"] = await pg.locator("path.ruler-tick").count()
        await pg.screenshot(path=f"{OUT}/9-zoom-labels.png")
        # 6. Drag-select while zoomed in (precise selection)
        res["select_zoomed"] = await drag_select(pg, n, 650, 760)
        await pg.screenshot(path=f"{OUT}/10-zoom-select.png")
        await pg.locator(".zoom-controls button").last.click(); await pg.wait_for_timeout(400)

        # 7. A plain click clears the highlight, but only a plain click: a
        # drag, a pan and the pointer leaving the map must all keep it.
        async def highlighted():
            return await pg.locator("path.wedge").count(), await pg.locator(".seq-sel").count()

        res["clear"] = {}
        await pg.locator("tr", has_text="tet").first.click(); await pg.wait_for_timeout(400)
        res["clear"]["selected"] = await highlighted()
        cx, cy = await pg.evaluate(TO_SCREEN, [CX, CY])
        await pg.mouse.click(cx, cy); await pg.wait_for_timeout(400)
        res["clear"]["after_click_centre"] = await highlighted()

        # Clicking a feature still selects it, even though the mouse-up
        # clears first and the feature's own onclick runs after.
        spot = await pg.evaluate("""(() => {
            // 10% along the outline is on the arc's outer edge; step inward
            // to land in the band, since an arc's bbox centre is off it.
            const p = document.querySelector('path.feature');
            const a = p.getPointAtLength(p.getTotalLength() * 0.1);
            const dx = 500 - a.x, dy = 380 - a.y, L = Math.hypot(dx, dy);
            const pt = document.querySelector('svg.map').createSVGPoint();
            pt.x = a.x + dx / L * 5.5; pt.y = a.y + dy / L * 5.5;
            const s = pt.matrixTransform(p.getScreenCTM());
            const hit = document.elementFromPoint(s.x, s.y);
            return [s.x, s.y, hit && hit.getAttribute('class')];
        })()""")
        res["clear"]["aim_hits"] = spot[2]
        await pg.mouse.click(spot[0], spot[1]); await pg.wait_for_timeout(400)
        res["clear"]["after_click_feature"] = await highlighted()

        # Panning away from the DNA keeps it.
        await pg.mouse.move(cx, cy); await pg.mouse.down()
        await pg.mouse.move(cx + 60, cy + 40, steps=8); await pg.mouse.up()
        await pg.wait_for_timeout(300)
        res["clear"]["after_pan"] = await highlighted()
        # So does the pointer simply leaving.
        await pg.mouse.move(cx, cy)
        await pg.mouse.move(8, cy, steps=6); await pg.wait_for_timeout(300)
        res["clear"]["after_leave"] = await highlighted()
        # Escape clears it too.
        await pg.keyboard.press("Escape"); await pg.wait_for_timeout(300)
        res["clear"]["after_escape"] = await highlighted()

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()
asyncio.run(main())
