"""Codon usage host: the same site, domesticated for a different organism.

Which synonymous codons clear a type IIS site is fixed by the genetic code, so
every host clears it. Which one is *worth* picking is not. This stages pBR322's
backbone, reads the silent change Ori proposes for each host in turn, and
checks that the choice actually tracks the host rather than being E. coli's
answer with a different label on it.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(600)
        res = {}

        # The whole plasmid as the backbone: it carries bla, which holds the
        # only BsaI site, and that site sits inside the coding sequence.
        await pg.locator("tr", has_text="tet").first.click()
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="+ Vector opened here").click()
        await pg.wait_for_timeout(300)
        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(700)

        host_select = pg.locator(".panel .form-row select").last
        res["hosts"] = await host_select.locator("option").all_inner_texts()
        res["default_host"] = await host_select.input_value()

        # One pass per host: the proposed silent change, and the note saying
        # how much evidence that host's table rests on.
        picks = {}
        for h in res["hosts"]:
            await host_select.select_option(h)
            await pg.wait_for_timeout(500)
            changes = [r for r in await rows(pg, ".dom-card ul.warnings li") if "silent in bla" in r]
            picks[h] = changes[0] if changes else None
        res["picks"] = picks
        res["evidence_note"] = (await pg.locator(".panel .form-row span.muted").last.inner_text()).strip()
        await pg.screenshot(path=f"{OUT}/50-host.png", full_page=True)

        # Back to E. coli and apply, to be sure the picker didn't break the
        # button it feeds.
        await host_select.select_option("E. coli")
        await pg.wait_for_timeout(500)
        await pg.get_by_role("button", name="Domesticate", exact=False).first.click()
        await pg.wait_for_timeout(600)
        res["cards_after"] = await pg.locator(".dom-card").count()
        res["warned_after"] = [w for w in await rows(pg, "ul.warnings li") if "internal BsaI" in w]

        # What is actually being checked.
        codon = lambda r: r.split("→")[-1].strip() if r else None
        res["all_hosts_offer_a_fix"] = all(v is not None for v in picks.values())
        res["all_silent_in_bla"] = all(v and "silent in bla" in v for v in picks.values())
        res["codons"] = {h: codon(v) for h, v in picks.items()}
        res["host_changes_the_codon"] = len(set(res["codons"].values())) > 1
        res["ecoli_picks_ggc"] = res["codons"].get("E. coli") == "GGC"
        res["evidence_shown"] = "codons counted" in res["evidence_note"]
        res["site_cleared_after_apply"] = res["cards_after"] == 0 and not res["warned_after"]
        res["errors"] = errors

        print(json.dumps(res, indent=1))
        await b.close()


asyncio.run(main())
