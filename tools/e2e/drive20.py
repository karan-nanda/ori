"""Taking a fragment out of another file without opening it.

Staged fragments already survived opening another file, so combining pieces of
two plasmids was possible — but only by replacing what you were looking at and
losing your place. This reads the donor file for its parts alone.

The claim worth checking is that the file is *read, not opened*: pUC19 stays
on screen throughout, while pBR322's tet gene ends up in the staged list with
its annotations intact and on the finished product.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
SAMPLES = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "samples"))


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def staged(pg):
    """The fragments table is the first table.list in the panel."""
    return await rows(pg, ".panel table.list >> nth=0 >> tbody tr")


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1300})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=puc19")
        # pUC19 carries no features of its own (only `source`, which the parser
        # drops), so there are no feature arcs to wait on — and the ring draws
        # its backbone as a circle, not a path.
        await pg.wait_for_selector("svg.map", timeout=60000)
        await pg.wait_for_timeout(600)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(400)
        res = {"open_before": " ".join((await pg.locator(".seqinfo").inner_text()).split())}

        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(200)
        await pg.locator(".file-fragment input[type=file]").set_input_files(
            os.path.join(SAMPLES, "pBR322.gb"))
        await pg.wait_for_timeout(900)

        # The donor is described without being opened.
        res["donor_line"] = " ".join((await pg.locator(".file-fragment .stats").inner_text()).split())
        res["open_after_reading"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        res["still_showing_puc19"] = res["open_after_reading"] == res["open_before"]
        options = await pg.locator(".file-fragment select option").all_inner_texts()
        res["options"] = [" ".join(o.split()) for o in options]
        res["first_option_is_whole"] = options[0].strip().startswith("Whole molecule")

        # Take a named feature out of it.
        target = next((o for o in options if "tet" in o), options[1] if len(options) > 1 else None)
        res["picked"] = " ".join(target.split()) if target else None
        await pg.locator(".file-fragment select").select_option(label=target)
        await pg.wait_for_timeout(300)
        await pg.locator(".file-fragment").get_by_role("button", name="Add fragment").click()
        await pg.wait_for_timeout(600)

        res["staged_after_feature"] = await staged(pg)
        res["open_after_adding"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        res["never_opened_the_donor"] = res["open_after_adding"] == res["open_before"]
        # The staged size matches what the option advertised.
        want_bp = int(re.search(r"(\d+) bp", target).group(1)) if target else 0
        res["sizes_match"] = any(f"{want_bp} bp" in r for r in res["staged_after_feature"])

        # And the whole molecule, as a backbone.
        await pg.locator(".file-fragment select").select_option("whole")
        await pg.wait_for_timeout(200)
        await pg.locator(".file-fragment").get_by_role("button", name="Add fragment").click()
        await pg.wait_for_timeout(600)
        res["staged_after_whole"] = await staged(pg)
        res["two_fragments"] = len(res["staged_after_whole"]) == 2

        # Build it: the donor's annotations should be on the product.
        await pg.get_by_text("Gibson", exact=True).click()
        await pg.wait_for_timeout(900)
        res["product"] = " ".join((await pg.locator(".panel .stats", has_text="junction").first.inner_text()).split())
        build = pg.get_by_role("button", name=re.compile("Open assembled plasmid"))
        res["can_build"] = await build.count() > 0
        if res["can_build"]:
            await build.first.click()
            await pg.wait_for_timeout(1200)
            res["after_build_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(400)
            feats = await rows(pg, ".panel table.list >> nth=0 >> tbody tr")
            res["product_features"] = feats
            res["donor_annotation_survived"] = any("tet" in f for f in feats)

        res["console_errors"] = errors
        await pg.screenshot(path=f"{OUT}/drive20.png", full_page=True)
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
