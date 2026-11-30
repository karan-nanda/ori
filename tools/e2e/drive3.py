import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, math, sys, re
from playwright.async_api import async_playwright
OUT = sys.argv[1]
CX, CY, R = 500.0, 380.0, 185.0
TO_SCREEN = """([x, y]) => { const g = document.querySelector('g.zoom-layer'); const m = g.getScreenCTM();
  return [x * m.a + y * m.c + m.e, x * m.b + y * m.d + m.f]; }"""


def ring_pt(bp, n, r=R + 14):
    a = 2 * math.pi * bp / n - math.pi / 2
    return [CX + r * math.cos(a), CY + r * math.sin(a)]


async def drag_select(pg, n, a, b, steps=25):
    # Keep the map on screen first: a click lower down the page (the details
    # card's buttons) can scroll it partly above the fold, and then a point
    # computed from the live CTM lands on the sticky topbar instead of the DNA.
    await pg.locator("svg.map").scroll_into_view_if_needed()
    await pg.wait_for_timeout(120)
    x, y = await pg.evaluate(TO_SCREEN, ring_pt(a, n))
    await pg.mouse.move(x, y); await pg.mouse.down()
    for i in range(1, steps + 1):
        x, y = await pg.evaluate(TO_SCREEN, ring_pt(a + (b - a) * i / steps, n))
        await pg.mouse.move(x, y); await pg.wait_for_timeout(8)
    await pg.mouse.up(); await pg.wait_for_timeout(250)


async def state(pg):
    info = await pg.locator(".seqinfo").inner_text()
    notice = await pg.locator(".notice span").inner_text() if await pg.locator(".notice").count() else None
    title = await pg.locator(".details h2").inner_text() if await pg.locator(".details h2").count() else None
    summ = await pg.locator(".details .muted").first.inner_text() if title else None
    return {"header": " ".join(info.split()), "notice": notice, "selected": title, "summary": summ}


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(1000)
        n = 4361
        res = {"start": await state(pg)}

        # Zoom in a bit so we can check edits keep the view.
        await pg.locator(".zoom-controls button", has_text="+").click()
        await pg.wait_for_timeout(300)
        zoom_before = await pg.locator(".zoom-controls button").last.inner_text()

        # 1. Select a region and insert an EcoRI site before it.
        await drag_select(pg, n, 600, 700)
        await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator("textarea.bases").fill("gaattc")
        await pg.get_by_role("button", name="Insert before").click()
        await pg.wait_for_timeout(300)
        res["after_insert"] = await state(pg)
        res["zoom_kept"] = (zoom_before, await pg.locator(".zoom-controls button").last.inner_text())
        await pg.get_by_role("tab", name="Enzymes").click() if await pg.get_by_role("tab", name="Enzymes").count() else await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_timeout(200)
        res["ecori_row"] = " ".join((await pg.locator("tr", has_text="EcoRI").first.inner_text()).split())
        await pg.screenshot(path=f"{OUT}/10-insert.png")

        # 2. Undo (button), redo (keyboard).
        await pg.get_by_title("Undo (Ctrl+Z)").click(); await pg.wait_for_timeout(200)
        res["after_undo"] = await state(pg)
        await pg.locator("body").click(position={"x": 5, "y": 5})
        await pg.keyboard.press("Control+Shift+Z"); await pg.wait_for_timeout(200)
        res["after_redo"] = (await state(pg))["header"]

        # 2b. "Edited" is a position in the history, not a latch. Undoing back
        # to what was loaded leaves nothing to save, so the tab shouldn't warn
        # about work that no longer exists.
        res["redo_is_edited"] = "●" in res["after_redo"]
        await pg.get_by_title("Undo (Ctrl+Z)").click(); await pg.wait_for_timeout(300)
        res["undone_to_load"] = (await state(pg))["header"]
        res["undone_to_load_is_clean"] = "●" not in res["undone_to_load"]
        await pg.locator("body").click(position={"x": 5, "y": 5})
        await pg.keyboard.press("Control+Shift+Z"); await pg.wait_for_timeout(300)
        res["edited_again"] = "●" in (await state(pg))["header"]

        # 3. Delete a region overlapping the end of tet (tet = 86..1276).
        await drag_select(pg, n, 1200, 1400)
        if not await pg.locator("textarea.bases").count():
            await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator(".editbox button.danger").first.click(); await pg.wait_for_timeout(300)
        res["after_delete"] = await state(pg)

        # 4. Annotate a new feature.
        await drag_select(pg, n, 2900, 3100)
        if not await pg.locator("textarea.bases").count():
            await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator(".annotate input").fill("my insert")
        await pg.locator(".annotate select").first.select_option("promoter")
        await pg.get_by_role("button", name="Add feature").click(); await pg.wait_for_timeout(300)
        res["after_annotate"] = await state(pg)
        res["map_has_label"] = await pg.locator("text.feature-label", has_text="my insert").count()
        await pg.screenshot(path=f"{OUT}/11-annotate.png")

        # 5. Save GenBank and re-open it.
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Save .gb").click()
        d = await dl.value
        path = f"{OUT}/saved.gb"
        await d.save_as(path)
        text = open(path).read()
        res["saved_name"] = d.suggested_filename
        res["saved_locus"] = text.splitlines()[0]
        res["saved_has_feature"] = '/label="my insert"' in text
        res["dirty_after_save"] = await pg.locator(".dirty").count()
        # The saved point moves with the save: stepping back off it is an
        # unsaved change again, and stepping forward onto it is not.
        await pg.locator("body").click(position={"x": 5, "y": 5})
        await pg.keyboard.press("Control+z"); await pg.wait_for_timeout(300)
        res["dirty_after_undoing_past_save"] = await pg.locator(".dirty").count()
        await pg.keyboard.press("Control+Shift+Z"); await pg.wait_for_timeout(300)
        res["dirty_back_at_save"] = await pg.locator(".dirty").count()
        # Named exactly: since tabs, the toolbar also holds the "+" input
        # that opens a construct *beside* this one, and a bare
        # input[type=file] now matches both.
        await pg.locator(".open-file input[type=file]").set_input_files(path)
        await pg.wait_for_timeout(800)
        res["reopened"] = await state(pg)
        res["reopened_label"] = await pg.locator("text.feature-label", has_text="my insert").count()
        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
