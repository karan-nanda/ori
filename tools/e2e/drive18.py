"""Find hits marked on the map.

Selecting a hit highlights one of them. "Where is this motif?" is a question
about all of them at once, so each hit is marked on the DNA itself. The marks
live outside the memoized geometry because the hits change on every keystroke,
and this checks the consequence: typing changes the marks, clearing removes
them, and the map's own geometry (its feature arcs) never re-renders over it.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1700, "height": 1300})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)
        res = {}

        features_before = await pg.locator("svg.map path.feature").count()
        res["marks_before_searching"] = await pg.locator(".find-mark").count()

        await pg.get_by_role("button", name="Find", exact=True).click()
        await pg.wait_for_timeout(250)
        box = pg.locator(".panel input.mono.wide").first

        # pBR322 has exactly one EcoRI site, so exactly one mark.
        await box.fill("GAATTC")
        await pg.wait_for_timeout(600)
        res["one_site_one_mark"] = await pg.locator(".find-mark").count()
        res["hits_listed"] = await pg.locator(".panel .hit").count()

        # Something commoner: more hits, more marks, capped at the same ceiling
        # the list uses.
        await box.fill("GGATCC")
        await pg.wait_for_timeout(600)
        res["bamhi_marks"] = await pg.locator(".find-mark").count()
        await box.fill("GCGC")
        await pg.wait_for_timeout(800)
        res["gcgc_hits"] = await pg.locator(".panel .hit").count()
        res["gcgc_marks"] = await pg.locator(".find-mark").count()
        res["marks_within_cap"] = await pg.locator(".find-mark").count() <= 200

        # The map's own geometry is untouched by any of it.
        res["features_unchanged"] = await pg.locator("svg.map path.feature").count() == features_before

        # Clicking a mark selects that hit.
        await box.fill("GAATTC")
        await pg.wait_for_timeout(600)
        mark = pg.locator(".find-mark").first
        bb = await mark.bounding_box()
        # An arc's bounding-box centre falls off the arc (see drive2), so aim at
        # a point actually on the path.
        pt = await pg.evaluate(
            """() => { const p = document.querySelector('.find-mark');
                       const l = p.getTotalLength();
                       const q = p.getPointAtLength(l * 0.25);
                       const r = p.ownerSVGElement.getBoundingClientRect();
                       const vb = p.ownerSVGElement.viewBox.baseVal;
                       const s = Math.min(r.width / vb.width, r.height / vb.height);
                       return { x: r.left + (q.x - vb.x) * s + (r.width - vb.width * s) / 2,
                                y: r.top + (q.y - vb.y) * s + (r.height - vb.height * s) / 2 }; }"""
        )
        await pg.mouse.click(pt["x"], pt["y"])
        await pg.wait_for_timeout(600)
        res["clicked_selection"] = " ".join((await pg.locator(".details h2").first.inner_text()).split())
        res["clicked_summary"] = " ".join((await pg.locator(".details .muted").first.inner_text()).split())
        res["mark_had_box"] = bb is not None

        # Emptying the query takes the marks away again.
        await box.fill("")
        await pg.wait_for_timeout(600)
        res["marks_after_clearing"] = await pg.locator(".find-mark").count()

        # The line view marks them too.
        await box.fill("GAATTC")
        await pg.wait_for_timeout(500)
        await pg.locator(".zoom-controls button.view-toggle").click()
        await pg.wait_for_timeout(900)
        res["line_view"] = await pg.locator("svg.map.line").count() == 1
        res["line_marks"] = await pg.locator(".find-mark").count()

        res["console_errors"] = errors
        await pg.screenshot(path=f"{OUT}/drive18.png", full_page=True)
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
