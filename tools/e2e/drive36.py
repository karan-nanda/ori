""""Edited" has to mean the molecule differs from the one that was saved.

It used to mean "the undo history is at a different depth than when it was
saved", which is the same thing right up until it isn't: undo once, make some
*other* edit, and the depth matches again while the molecule does not. Ori
then called it saved, the close guard let it go, and the work went with it.

The sequence below is exactly that, and the states in between are checked
too, since a marker that is simply always on would also pass the last step.

    uv run --no-project --with playwright python drive36.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1500, "height": 1000}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(700)

        async def edited():
            return "●" in await pg.locator(".seqinfo").inner_text()

        async def info():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def pick(menu, item):
            await pg.locator(".menu-title", has_text=menu).click()
            await pg.wait_for_timeout(200)
            await pg.locator(".menu-item", has_text=item).first.click()
            await pg.wait_for_timeout(600)

        res["fresh"] = await edited()

        # 1. an edit, then saved: not edited any more.
        await pg.locator(".seqinfo .topology").click()      # circular -> linear
        await pg.wait_for_timeout(400)
        res["after_edit"] = await edited()
        async with pg.expect_download() as dl:
            await pick("File", "Save as GenBank")
        await dl.value
        res["after_save"] = await edited()

        # 2. undo: the molecule is no longer the one on disk.
        await pick("Edit", "Undo")
        res["after_undo"] = await edited()
        res["info_after_undo"] = await info()

        # 3. a *different* edit, which lands at the same depth in the history
        #    as the saved one. This is the step that used to read as saved.
        await pick("Edit", "Reverse-complement the whole molecule")
        res["after_other_edit"] = await edited()
        res["info_after_other_edit"] = await info()

        # 4. undoing back to exactly what was saved is clean again.
        await pick("Edit", "Undo")      # back to original
        await pg.locator(".seqinfo .topology").click()   # linear again = the saved molecule
        await pg.wait_for_timeout(500)
        res["back_at_the_saved_molecule"] = await edited()
        await pg.screenshot(path=f"{OUT}/36-edited-marker.png")
        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))
    checks = {
        "a freshly opened file is not edited": not res["fresh"],
        "an edit marks it edited": res["after_edit"],
        "saving clears the mark": not res["after_save"],
        "undoing away from the saved molecule marks it again": res["after_undo"],
        "a different edit at the same history depth still counts as edited": res["after_other_edit"],
        "and arriving back at the saved molecule clears it": not res["back_at_the_saved_molecule"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
