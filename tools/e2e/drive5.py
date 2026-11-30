"""Assembly panel: stage fragments, design Gibson/Golden Gate, open the product."""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, random, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]

random.seed(11)
INSERT = "".join(random.choice("ACGT") for _ in range(500))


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

        # Select the tet CDS from the Features list, then stage the backbone.
        await pg.locator("tr", has_text="tet").first.click()
        await pg.wait_for_timeout(200)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        res["empty_hint"] = await pg.locator(".panel p.muted").last.inner_text()

        await pg.get_by_role("button", name="+ Vector opened here").click()
        await pg.wait_for_timeout(300)

        # Paste a synthetic insert.
        await pg.locator(".paste-fragment summary").click()
        await pg.locator(".paste-fragment input").fill("gfp")
        await pg.locator(".paste-fragment textarea").fill(INSERT)
        await pg.get_by_role("button", name="Add fragment").click()
        await pg.wait_for_timeout(400)

        res["fragments"] = await rows(pg, ".panel table.list tbody tr")
        res["product"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        res["primer_names"] = [await e.inner_text() for e in await pg.locator(".primer-title").all()]
        res["tails"] = [await e.inner_text() for e in await pg.locator("code .tail").all()]
        res["gibson_warnings"] = await rows(pg, "ul.warnings li")
        await pg.screenshot(path=f"{OUT}/30-gibson.png", full_page=True)

        # The forward primer of the backbone must start with the end of the insert.
        first_primer = await pg.locator(".primer-card code").first.inner_text()
        res["backbone_F_tail_matches_insert_end"] = INSERT[-25:] in first_primer

        # Golden Gate: pBR322 has an internal BsaI site, so it must warn.
        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(500)
        res["gg_enzyme_options"] = await pg.locator(".panel .form-row select").first.locator("option").count()
        res["gg_warnings"] = await rows(pg, "ul.warnings li")
        res["gg_junctions"] = [r for r in await rows(pg, ".panel table.list tbody tr") if len(r.split()) > 2][-2:]
        res["gg_tails"] = [await e.inner_text() for e in await pg.locator("code .tail").all()]
        # The dropdown must show the enzyme actually used in the tails.
        res["gg_shown_enzyme"] = await pg.locator(".panel .form-row select").first.input_value()
        await pg.screenshot(path=f"{OUT}/31-goldengate.png", full_page=True)

        # Switching enzyme must change the site in the tails.
        await pg.locator(".panel .form-row select").first.select_option("BsmBI")
        await pg.wait_for_timeout(400)
        res["bsmbi"] = {
            "shown": await pg.locator(".panel .form-row select").first.input_value(),
            "tail": await pg.locator("code .tail").first.inner_text(),
        }
        await pg.locator(".panel .form-row select").first.select_option("BsaI")
        await pg.wait_for_timeout(300)

        # Back to Gibson and build it.
        await pg.get_by_text("Gibson", exact=True).click()
        await pg.wait_for_timeout(400)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Download primers").click()
        sheet = await (await dl.value).path()
        res["primer_sheet_lines"] = len(open(sheet).read().strip().splitlines())

        await pg.get_by_role("button", name="Open assembled plasmid").click()
        await pg.wait_for_timeout(1200)
        res["after_build_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        res["after_build_notice"] = await pg.locator(".notice span").inner_text()
        # SVG text nodes aren't HTMLElements, so inner_text() doesn't work on them.
        res["map_labels"] = [await e.text_content() for e in await pg.locator("text.feature-label").all()]
        res["parts_kept"] = await pg.locator(".panel table.list tbody tr").count() > 0
        await pg.screenshot(path=f"{OUT}/32-built.png", full_page=True)

        # The product must round-trip through GenBank.
        async with pg.expect_download() as dl2:
            await pg.get_by_role("button", name="Save .gb").click()
        path = f"{OUT}/assembled.gb"
        await (await dl2.value).save_as(path)
        # The Assembly panel has a file input of its own now (take a fragment
        # from another file), so this has to name the one in the title bar.
        # The Open button's own input: the toolbar also holds the "+"
        # one since tabs, which opens beside rather than replacing.
        await pg.locator(".topbar .open-file input[type=file]").set_input_files(path)
        await pg.wait_for_timeout(1000)
        res["reopened_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
