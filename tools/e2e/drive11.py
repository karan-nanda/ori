"""Junction shifting: two fragments that share an overhang, and the offer to move the join.

Two pasted fragments starting with the same four bases give both Golden Gate
junctions the same sticky end, which is the classic misassembly. Ori should say
so and offer the nearest positions the junction could sit at instead. Moving it
must leave the product the same length (the core tests pin that it is the same
sequence) and must clear the warning.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, random, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


def frag(seed, start):
    """400 bp with no BsaI site either way round, beginning with `start`."""
    r = random.Random(seed)
    while True:
        s = start + "".join(r.choice("ACGT") for _ in range(396))
        if "GGTCTC" not in s and "GAGACC" not in s:
            return s


# The same four bases at the start of both: junction 1 (vec → ins) and
# junction 2 (ins → vec) then carry the identical overhang ACGG.
A, B = frag(1, "ACGG"), frag(2, "ACGG")


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def checklist(pg):
    """The "Check before you order" list only: the shifts block restates the
    clash next to its buttons and shares the `ul.warnings` styling."""
    return await rows(pg, "h3:text('Check before you order') + ul.warnings li")


async def junctions(pg):
    return await rows(pg, "table.list:below(h3:text('Junctions')) tbody tr")


async def lengths(pg):
    return [r.split()[2] for r in await rows(pg, "table.list >> nth=0 >> tbody tr")]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1400})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        res = {}

        # Two synthetic fragments, so nothing from pBR322 is in play.
        # <details> toggles, so open it once rather than per fragment.
        await pg.locator(".paste-fragment summary").click()
        for name, seq in [("vec", A), ("ins", B)]:
            await pg.locator(".paste-fragment input").fill(name)
            await pg.locator(".paste-fragment textarea").fill(seq)
            await pg.get_by_role("button", name="Add fragment").click()
            await pg.wait_for_timeout(300)

        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(600)

        res["warnings_before"] = await checklist(pg)
        res["junctions_before"] = await junctions(pg)
        res["lengths_before"] = await lengths(pg)
        res["product_before"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        await pg.screenshot(path=f"{OUT}/40-clash.png", full_page=True)

        # The shifts block is a `.rescues.shifts`, distinct from the
        # domestication rescue block that shares the `.rescues` styling.
        await pg.wait_for_selector(".shifts", timeout=5000)
        res["offers"] = await rows(pg, ".shifts ul.warnings li")
        res["offer_buttons"] = await pg.locator(".shifts button").count()

        await pg.locator(".shifts button").first.click()
        await pg.wait_for_timeout(700)

        res["warnings_after"] = await checklist(pg)
        res["junctions_after"] = await junctions(pg)
        res["lengths_after"] = await lengths(pg)
        res["product_after"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        res["shifts_block_gone"] = await pg.locator(".shifts").count() == 0
        await pg.screenshot(path=f"{OUT}/41-moved.png", full_page=True)

        # What is actually being checked.
        oh = lambda r: r.split()[2]
        res["shared_overhang_warned"] = any("is also" in w for w in res["warnings_before"])
        res["both_junctions_warned"] = sum("is also" in w for w in res["warnings_before"]) == 2
        res["overhangs_were_equal"] = oh(res["junctions_before"][0]) == oh(res["junctions_before"][1])
        res["overhangs_now_differ"] = oh(res["junctions_after"][0]) != oh(res["junctions_after"][1])
        res["product_unchanged"] = res["product_before"] == res["product_after"]
        res["lengths_traded"] = res["lengths_before"] != res["lengths_after"] and sum(
            int(x.split()[0]) for x in res["lengths_before"]
        ) == sum(int(x.split()[0]) for x in res["lengths_after"])
        res["no_overhang_warning_left"] = not any("overhang" in w for w in res["warnings_after"])
        res["errors"] = errors

        print(json.dumps(res, indent=1))
        await b.close()


asyncio.run(main())
