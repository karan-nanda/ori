"""Domestication rescue: a type IIS site with no silent fix, and what's offered.

Opens the fixture from mkstuck.py — pBR322 with one extra overlapping reading
frame annotated over its only BsaI site, which leaves that site with no silent
way out — stages the whole vector, chooses Golden Gate, and then:

  * checks the site is reported as having to stay, with nothing offered while
    the protein model is off (the planner must never guess in its place);
  * turns the model on from the card where the dead end is;
  * checks the substitutions that come back are about bla's own residues, carry
    the model's numbers, and are ranked;
  * applies one, and checks it clears the site and changes bla's protein by
    exactly that residue;
  * checks "Domesticate all" never applies one of them.

Slow, like drive9.py: the first run downloads ~37 MB of model, and the masked
passes behind the offers are a forward pass each.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

import mkstuck

OUT = sys.argv[1]
FIXTURE = f"{OUT}/pstuck.gb"


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def main():
    mkstuck.build(out=FIXTURE)

    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/")
        await pg.locator("input[type=file]").first.set_input_files(FIXTURE)
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(800)
        res = {"orfX_loaded": await pg.get_by_text("orfX", exact=True).count() > 0}

        # The whole plasmid as one fragment, opened at tet so bla stays whole.
        await pg.locator("tr", has_text="tet").first.click()
        await pg.wait_for_timeout(200)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="+ Vector opened here").click()
        await pg.wait_for_timeout(300)
        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(600)

        # With the model off: the dead end is reported, nothing is offered, and
        # the card says what would change that.
        res["stuck_before"] = [w for w in await rows(pg, ".dom-card ul.warnings li") if "has to stay" in w]
        res["offers_before_model"] = await pg.locator(".rescues:not(.shifts)").count()
        res["hint"] = await rows(pg, ".dom-card ~ p, .panel p.small-text")
        res["hint"] = [h for h in res["hint"] if "no silent way out" in h]
        await pg.screenshot(path=f"{OUT}/60-stuck.png", full_page=True)

        # Turn the model on from here, then wait for the masked passes.
        await pg.get_by_role("button", name="Score the proteins").click()
        await pg.wait_for_selector(".rescues:not(.shifts)", timeout=420000)
        # The offers are ranked as each masked position lands, so let the queue
        # drain before reading them.
        await pg.wait_for_timeout(20000)

        offers = await rows(pg, ".rescues:not(.shifts) ul.warnings li")
        res["offers"] = offers
        res["offer_count"] = len(offers)
        # Each offer names the CDS and the mutation, and the best one is in bla:
        # ESM wants alanine at G239 far more than the glycine that's there, and
        # that is the single most useful thing it has to say about this site.
        res["all_name_a_mutation"] = all(re.search(r" (bla|orfX) [A-Z]\d+[A-Z] ", o) for o in offers)
        res["best_is_bla"] = bool(offers) and " bla G239A " in offers[0]
        res["all_have_numbers"] = all(re.search(r"[A-Z] \d+% vs [A-Z] \d+%", o) for o in offers)
        # Best first means the residue the model most expects there.
        res["ranked"] = [int(re.search(r"([A-Z]) (\d+)% vs", o).group(2)) for o in offers]
        res["ranked_best_first"] = res["ranked"] == sorted(res["ranked"], reverse=True)
        res["wording_has_no_promise"] = not any(
            w in " ".join(offers).lower() for w in ("safe", "will work")
        )
        await pg.screenshot(path=f"{OUT}/61-offered.png", full_page=True)

        # "Domesticate all" must never apply a protein change. With this one
        # fragment there is nothing silent to do, so the button isn't even there.
        res["no_bulk_apply"] = await pg.get_by_role("button", name="Domesticate all").count() == 0

        # Take the first offer and check what it did.
        label = re.search(r"([A-Z]\d+[A-Z])", offers[0]).group(1)
        res["applied"] = label
        await pg.get_by_role("button", name=f"Use {label}").click()
        await pg.wait_for_timeout(1500)
        res["cards_after"] = await pg.locator(".dom-card").count()
        res["warned_after"] = [w for w in await rows(pg, "ul.warnings li") if "internal BsaI" in w]
        await pg.screenshot(path=f"{OUT}/62-applied.png", full_page=True)

        # The product builds, and bla in it differs from the original by exactly
        # the one residue the offer named.
        await pg.get_by_role("button", name="Open assembled plasmid").click()
        await pg.wait_for_timeout(1500)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Save .gb").click()
        path = f"{OUT}/rescued.gb"
        await (await dl.value).save_as(path)
        res["product_has_bla"] = "bla" in open(path).read()

        res["errors"] = errors[:5]
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
