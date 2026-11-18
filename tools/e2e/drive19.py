"""Fixing a whole set of clashing Golden Gate overhangs in one step.

Three fragments all starting with the same four bases: every junction carries
the identical sticky end, so each one's clash is with two others. Fixing them
one at a time is a dead end rather than merely slow — whichever junction moves
first, the other two still share theirs — which is what `assembly::clean_set`
is for.

The claim to check is that one click leaves no overhang warning at all, and
that the finished plasmid is the same length it was, since moving a boundary
only trades bases between neighbours.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, random, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


def frag(seed, start):
    """400 bp with no BsaI site either way round, beginning with `start`.

    Copied from drive11.py — these scripts call asyncio.run at import, so one
    can't import a helper from another.
    """
    r = random.Random(seed)
    while True:
        s = start + "".join(r.choice("ACGT") for _ in range(396))
        if "GGTCTC" not in s and "GAGACC" not in s:
            return s


# The same four bases at the start of all three, so all three junctions carry
# the overhang ACGG and every one of them clashes with the other two.
PARTS = [("vec", frag(1, "ACGG")), ("ins", frag(2, "ACGG")), ("term", frag(3, "ACGG"))]


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def checklist(pg):
    return await rows(pg, "h3:text('Check before you order') + ul.warnings li")


async def junctions(pg):
    return await rows(pg, "table.list:below(h3:text('Junctions')) tbody tr")


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1500})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(400)
        res = {}

        await pg.locator(".paste-fragment summary").click()
        for name, seq in PARTS:
            await pg.locator(".paste-fragment input").fill(name)
            await pg.locator(".paste-fragment textarea").fill(seq)
            await pg.get_by_role("button", name="Add fragment").click()
            await pg.wait_for_timeout(300)

        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(800)

        res["warnings_before"] = await checklist(pg)
        res["junctions_before"] = await junctions(pg)
        res["product_before"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        res["overhang_warnings_before"] = len([w for w in res["warnings_before"] if "overhang" in w])

        # The whole-set offer, and what it says it will do.
        whole = pg.get_by_role("button", name="Fix the whole set")
        res["offer_present"] = await whole.count() == 1
        res["offer_text"] = " ".join(
            (await pg.locator("li", has=pg.get_by_role("button", name="Fix the whole set")).first.inner_text()).split()
        )
        # Per-junction moves are still offered alongside it.
        res["single_moves_too"] = await pg.get_by_role("button", name="Move junction").count()

        await whole.click()
        await pg.wait_for_timeout(1000)

        res["warnings_after"] = await checklist(pg)
        res["overhang_warnings_after"] = len([w for w in res["warnings_after"] if "overhang" in w])
        res["junctions_after"] = await junctions(pg)
        res["product_after"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        res["offer_gone"] = await pg.get_by_role("button", name="Fix the whole set").count() == 0

        # The overhangs are now all different from one another.
        ohs = [r.split()[2] for r in res["junctions_after"]]
        res["overhangs_after"] = ohs
        res["overhangs_distinct"] = len(set(ohs)) == len(ohs)

        res["console_errors"] = errors
        await pg.screenshot(path=f"{OUT}/drive19.png", full_page=True)
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
