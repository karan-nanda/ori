"""The menu bar: File, Edit, View, Help.

Every item is pressed, and what it claims to do is checked against the
molecule afterwards — a menu whose entries look right and do nothing is the
easy thing to build by accident. Also the two behaviours that are easy to get
wrong in a bar of menus: clicking straight from one open menu to its
neighbour (a pointer enters a button before it clicks it, which can open and
then immediately close the next menu), and Escape putting everything away.

    uv run --no-project --with playwright python drive34.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        pg = await b.new_page(viewport={"width": 1500, "height": 1100})
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".menubar", timeout=60000)
        await pg.wait_for_timeout(500)

        async def items(name):
            await pg.locator(".menu-title", has_text=name).click()
            await pg.wait_for_timeout(250)
            return await pg.evaluate("""() => [...document.querySelectorAll('.menu-list .menu-item')]
                .map(b => ({label: b.innerText.replace(/\\s+/g, ' ').trim(), off: b.disabled}))""")

        async def pick(menu, item):
            await pg.locator(".menu-title", has_text=menu).click()
            await pg.wait_for_timeout(200)
            await pg.locator(".menu-item", has_text=item).first.click()
            await pg.wait_for_timeout(500)

        # With nothing open, only opening a file and the Help sheets can do
        # anything, and the menus say so rather than offering dead entries.
        res["welcome"] = {}
        for name in ("File", "Edit", "View", "Help"):
            res["welcome"][name] = await items(name)
            await pg.keyboard.press("Escape")
            await pg.wait_for_timeout(150)
        res["escape_closes"] = await pg.locator(".menu-list").count() == 0

        # Clicking from one open menu straight to the next must land on the
        # next, not close everything.
        await pg.locator(".menu-title", has_text="File").click()
        await pg.wait_for_timeout(200)
        await pg.locator(".menu-title", has_text="Edit").click()
        await pg.wait_for_timeout(250)
        res["switching_menus"] = await pg.locator(".menu-list .menu-item").count() > 0
        await pg.keyboard.press("Escape")

        await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(600)

        # Edit: a real change, then undone, both from the menu.
        await pick("Edit", "Make it linear")
        res["after_make_linear"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        await pick("Edit", "Undo")
        res["after_undo"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())

        await pick("Edit", "Select the whole molecule")
        res["selection"] = " ".join((await pg.locator(".seqview-head").first.inner_text()).split())[:40] \
            if await pg.locator(".seqview-head").count() else ""
        await pick("Edit", "Copy the selected bases")
        res["copy_notice"] = " ".join((await pg.locator(".notice span").first.inner_text()).split())
        await pick("Edit", "Clear the selection")
        res["wedge_after_clear"] = await pg.locator("svg.map .wedge").count()

        # View: a tab, the shape, and the reset.
        await pick("View", "Enzymes")
        res["tab"] = " ".join((await pg.locator(".tabs .tab.active").first.inner_text()).split())
        await pick("View", "Draw it as a line")
        res["shape_after_view_menu"] = "line" if "line" in (
            await pg.locator(".map-frame").first.get_attribute("class")) else "ring"
        box = await pg.locator("svg.map").bounding_box()
        await pg.mouse.move(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
        for _ in range(3):
            await pg.mouse.wheel(0, -200)
            await pg.wait_for_timeout(120)
        res["zoom_before_reset"] = (await pg.locator(".zoom-controls button").last.inner_text()).strip()
        await pick("View", "Back to the whole plasmid")
        res["after_reset"] = {
            "zoom": (await pg.locator(".zoom-controls button").last.inner_text()).strip(),
            "shape": "line" if "line" in (await pg.locator(".map-frame").first.get_attribute("class")) else "ring",
        }

        # File: saving really produces a file.
        async with pg.expect_download() as dl:
            await pick("File", "Save as GenBank")
        res["saved"] = (await dl.value).suggested_filename
        await pick("File", "Add to library")
        res["library_notice"] = " ".join((await pg.locator(".notice span").first.inner_text()).split())

        # Help: both sheets open and close.
        await pick("Help", "Keyboard shortcuts")
        res["shortcuts_rows"] = await pg.locator(".sheet .list tbody tr").count()
        await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(250)
        await pick("Help", "About Ori")
        res["about"] = " ".join((await pg.locator(".sheet").inner_text()).split())
        await pg.locator(".sheet-actions button").click()
        await pg.wait_for_timeout(250)
        res["sheet_closed"] = await pg.locator(".sheet").count() == 0
        await pg.screenshot(path=f"{OUT}/34-menus.png")
        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))
    w = res["welcome"]
    labels = lambda name: [i["label"] for i in w[name]]
    checks = {
        "all four menus have entries": all(len(w[n]) > 0 for n in ("File", "Edit", "View", "Help")),
        # The two ways a molecule gets into Ori when there is none — opening
        # a file and joining sequencing reads — are the two File items that
        # work with nothing open. Everything else in File, Edit and View
        # acts on a construct and has none to act on.
        "with nothing open, only the two ways in (and Help) are live": (
            not w["File"][0]["off"] and not w["File"][1]["off"]
            and all(i["off"] for i in w["File"][2:])
            and all(i["off"] for i in w["Edit"]) and all(i["off"] for i in w["View"])
            and not any(i["off"] for i in w["Help"])),
        "and the second of them is joining reads": "Join sequencing reads" in labels("File")[1],
        "shortcuts are shown beside their items": any("Ctrl+S" in l for l in labels("File")),
        "Escape closes an open menu": res["escape_closes"],
        "one open menu can be swapped for its neighbour": res["switching_menus"],
        "Edit changes the molecule": "linear" in res["after_make_linear"] and "edited" in res["after_make_linear"],
        "and Edit undoes it": "circular" in res["after_undo"] and "edited" not in res["after_undo"],
        "Edit copies the selection": res["copy_notice"].startswith("Copied 4361 bp"),
        "Edit clears the selection": res["wedge_after_clear"] == 0,
        "View switches tab": res["tab"] == "Enzymes",
        "View redraws it as a line": res["shape_after_view_menu"] == "line",
        "View puts it back": res["after_reset"] == {"zoom": "100%", "shape": "ring"},
        "File saves a file": res["saved"].endswith(".gb"),
        "File adds to the library": "library" in res["library_notice"].lower(),
        "Help lists the shortcuts": res["shortcuts_rows"] >= 8,
        "About says what Ori is and where data goes": "MIT" in res["about"] and "leaves this computer" in res["about"],
        "sheets close": res["sheet_closed"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
