"""Domestication: remove internal type IIS sites from staged fragments.

Stages the pBR322 backbone (which carries a BsaI site inside bla) plus a
pasted insert with a BsaI site of its own, then checks that Golden Gate offers
to mutate both away, that the fix is silent where it lands in a CDS, and that
the assembly's internal-site warning goes away afterwards.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, random, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]

random.seed(23)
INSERT = "".join(random.choice("ACGT") for _ in range(500))
# A BsaI site in the middle of the insert, which has no annotations at all.
INSERT = INSERT[:200] + "GGTCTC" + INSERT[206:]


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(800)
        res = {}

        # Open the vector at tet's start, so bla stays whole and in frame.
        await pg.locator("tr", has_text="tet").first.click()
        await pg.wait_for_timeout(200)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="+ Vector opened here").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".paste-fragment summary").click()
        await pg.locator(".paste-fragment input").fill("gfp")
        await pg.locator(".paste-fragment textarea").fill(INSERT)
        await pg.get_by_role("button", name="Add fragment").click()
        await pg.wait_for_timeout(400)
        # The junctions table shares the .list class, so keep the fragment rows.
        frags = lambda rs: [r for r in rs if " bp " in r]
        before = frags(await rows(pg, ".panel table.list tbody tr"))
        res["fragments"] = before

        # Gibson doesn't care about enzyme sites, so nothing should be offered.
        res["no_domestication_under_gibson"] = await pg.locator(".dom-card").count() == 0

        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(500)
        res["warned_before"] = [w for w in await rows(pg, "ul.warnings li") if "internal BsaI" in w]
        res["cards"] = await rows(pg, ".dom-card .primer-title")
        res["changes"] = await rows(pg, ".dom-card ul.warnings li")
        res["has_all_button"] = await pg.get_by_role("button", name="Domesticate all").count() == 1
        await pg.screenshot(path=f"{OUT}/50-domestication.png", full_page=True)

        # A silent change must name the CDS and the amino acid it preserves.
        res["silent_in_bla"] = [c for c in res["changes"] if "silent in bla" in c]

        await pg.get_by_role("button", name="Domesticate all").click()
        await pg.wait_for_timeout(600)
        res["cards_after"] = await pg.locator(".dom-card").count()
        res["warned_after"] = [w for w in await rows(pg, "ul.warnings li") if "internal BsaI" in w]
        # Substitutions only: the staged fragments keep their names and lengths.
        res["fragments_after"] = frags(await rows(pg, ".panel table.list tbody tr"))
        res["lengths_unchanged"] = res["fragments_after"] == before
        res["product"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        await pg.screenshot(path=f"{OUT}/51-domesticated.png", full_page=True)

        # The product still builds and round-trips.
        await pg.get_by_role("button", name="Open assembled plasmid").click()
        await pg.wait_for_timeout(1200)
        res["after_build_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Save .gb").click()
        path = f"{OUT}/domesticated.gb"
        await (await dl.value).save_as(path)
        gb = open(path).read()
        res["bla_in_product"] = "bla" in gb
        await pg.locator("input[type=file]").first.set_input_files(path)
        await pg.wait_for_timeout(1000)
        res["reopened_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
