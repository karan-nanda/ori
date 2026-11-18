"""Base-level sequence view: layout, click/shift-click/drag selection, sync with map, edit."""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]


async def base_xy(pg, row, col):
    """Screen point at the middle of base `col` in sequence row `row` (top strand)."""
    return await pg.evaluate("""([row, col]) => {
        const r = document.getElementById('seq-row-' + row).querySelector('.dna').getBoundingClientRect();
        const cw = parseFloat(getComputedStyle(document.querySelector('.seqview')).getPropertyValue('--cw'));
        return [r.left + (col + 0.5) * cw, r.top + 5];
    }""", [row, col])


async def summary(pg):
    if not await pg.locator(".details h2").count():
        return None
    return " ".join((await pg.locator(".details .muted").first.inner_text()).split())


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seq-row", timeout=30000)
        await pg.wait_for_timeout(800)
        res = {}

        rows = pg.locator(".seq-row")
        res["rows"] = await rows.count()
        first = await pg.locator("#seq-row-0 .strand").first.inner_text()
        res["per_line"] = len(first)
        res["row0_top"] = first[:20]
        res["row0_bottom"] = (await pg.locator("#seq-row-0 .strand.bottom").inner_text())[:20]
        res["second_pos"] = await pg.locator("#seq-row-1 .seq-pos").inner_text()
        res["aa_lines"] = await pg.locator(".aa").count()
        res["bars"] = await pg.locator(".seq-bar").count()
        res["cut_labels"] = await pg.locator(".cut").count()
        # --cw must equal the real rendered character width, or bars/selection drift off the bases.
        res["cw_vs_text"] = await pg.evaluate("""(() => {
            const s = document.querySelector('#seq-row-0 .strand');
            const cw = parseFloat(getComputedStyle(document.querySelector('.seqview')).getPropertyValue('--cw'));
            return [cw, s.getBoundingClientRect().width / s.textContent.length]; })()""")
        res["no_hscroll"] = await pg.evaluate("(() => { const c = document.querySelector('.seq-scroll'); return c.scrollWidth <= c.clientWidth; })()")

        # The panel sits under the map; raw mouse clicks need it on screen.
        await pg.evaluate("document.querySelector('.seqview').scrollIntoView()")
        await pg.wait_for_timeout(200)

        # 1. Click a single base.
        x, y = await base_xy(pg, 0, 5)
        await pg.mouse.click(x, y); await pg.wait_for_timeout(200)
        res["click"] = await summary(pg)

        # 2. Shift-click into the next row.
        x, y = await base_xy(pg, 1, 9)
        await pg.keyboard.down("Shift"); await pg.mouse.click(x, y); await pg.keyboard.up("Shift")
        await pg.wait_for_timeout(200)
        res["shift_click"] = await summary(pg)
        res["highlighted_rows"] = await pg.locator(".seq-sel").count()
        res["map_wedge"] = await pg.locator("path.wedge").count()

        # 3. Drag backwards across bases in row 2.
        x0, y0 = await base_xy(pg, 2, 30)
        x1, y1 = await base_xy(pg, 2, 20)
        await pg.mouse.move(x0, y0); await pg.mouse.down()
        for i in range(1, 11):
            await pg.mouse.move(x0 + (x1 - x0) * i / 10, y0); await pg.wait_for_timeout(10)
        await pg.mouse.up(); await pg.wait_for_timeout(200)
        res["drag"] = await summary(pg)
        await pg.screenshot(path=f"{OUT}/20-seqview-drag.png")

        # 4. Click a feature bar.
        await pg.locator(".seq-bar").first.click(); await pg.wait_for_timeout(200)
        res["bar_click"] = await pg.locator(".details h2").inner_text()

        # 5. Selecting on the map scrolls the sequence view.
        top_before = await pg.evaluate("document.querySelector('.seq-scroll').scrollTop")
        await pg.locator("text.feature-label", has_text="rop").first.click()
        await pg.wait_for_timeout(900)
        res["map_select_scrolls"] = (top_before, await pg.evaluate("document.querySelector('.seq-scroll').scrollTop"))
        res["sel_visible"] = await pg.evaluate("""(() => {
            const c = document.querySelector('.seq-scroll').getBoundingClientRect();
            const s = document.querySelector('.seq-sel'); if (!s) return false;
            const r = s.getBoundingClientRect(); return r.top >= c.top && r.bottom <= c.bottom; })()""")

        # 6. Select exactly 3 bases and delete them.
        await pg.evaluate("document.querySelector('.seq-scroll').scrollTop = 0")
        await pg.wait_for_timeout(200)
        x, y = await base_xy(pg, 0, 10)
        await pg.mouse.click(x, y)
        x, y = await base_xy(pg, 0, 12)
        await pg.keyboard.down("Shift"); await pg.mouse.click(x, y); await pg.keyboard.up("Shift")
        await pg.wait_for_timeout(200)
        res["three"] = await summary(pg)
        before = (await pg.locator("#seq-row-0 .strand").first.inner_text())[:20]
        await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator(".editbox button.danger").first.click(); await pg.wait_for_timeout(300)
        res["after_delete_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        res["row0_change"] = (before, (await pg.locator("#seq-row-0 .strand").first.inner_text())[:20])

        # 7. Narrow window: rows re-wrap.
        await pg.set_viewport_size({"width": 900, "height": 1000}); await pg.wait_for_timeout(500)
        res["narrow_per_line"] = len(await pg.locator("#seq-row-0 .strand").first.inner_text())
        res["narrow_no_hscroll"] = await pg.evaluate("(() => { const c = document.querySelector('.seq-scroll'); return c.scrollWidth <= c.clientWidth; })()")
        await pg.screenshot(path=f"{OUT}/21-seqview-narrow.png", full_page=True)

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
