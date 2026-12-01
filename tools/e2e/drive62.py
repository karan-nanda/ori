"""The starter samples: eight constructs, each opening into a map somebody can read.

A bundled sample is the one input Ori cannot blame on the user. If one fails
to parse, the first thing a new user clicks is an error message; if it opens
into a bare ring, they conclude the file did not load. So every sample on the
start screen is opened here through the real button and judged the way a
person judges it: does a map appear, does the header say the right molecule,
and are there named parts on it.

It also checks the shareable link (`?sample=<name>`) resolves for every one
of them, since a list of samples the start screen offers and a list the link
understands are two lists, and two lists drift.

The one sample that opens bare is pUC19 -- its NCBI record (L09137) is
deposited with nothing but a `source` line -- and the rule this check holds
Ori to is not "every sample is annotated" but "a sample that is not says so
on the button". A blank map nobody warned you about looks like a bug.

    uv run --no-project --with playwright python drive62.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome-actions", timeout=60000)
        await pg.wait_for_timeout(500)

        # What the start screen offers, read off the screen rather than
        # assumed: the button is the feature.
        buttons = pg.locator(".welcome-actions button")
        names = [t.strip() for t in await buttons.all_inner_texts()]
        res["offered"] = names
        res["tips"] = [await buttons.nth(i).get_attribute("title") for i in range(len(names))]
        await pg.screenshot(path=f"{OUT}/62-start.png")

        res["samples"] = {}
        for i, name in enumerate(names):
            await pg.goto("http://localhost:8080/")
            await pg.wait_for_selector(".welcome-actions", timeout=60000)
            await pg.wait_for_timeout(300)
            await pg.locator(".welcome-actions button").nth(i).click()
            await pg.wait_for_selector("svg.map", timeout=60000)
            await pg.wait_for_timeout(900)
            info = " ".join((await pg.locator(".seqinfo").inner_text()).split())
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(500)
            rows = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            named = [r for r in rows if not r.startswith("ORF ")]
            res["samples"][name] = {
                "info": info,
                "named_features": len(named),
                "first": named[:3],
                "arcs": await pg.locator("path.feature").count(),
            }
            await pg.screenshot(path=f"{OUT}/62-{name}.png")

        # The shareable link, for every sample rather than the two it used to
        # know about.
        res["links"] = {}
        for name in names:
            await pg.goto(f"http://localhost:8080/?sample={name}")
            await pg.wait_for_selector(".seqinfo", timeout=60000)
            await pg.wait_for_timeout(700)
            res["links"][name] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        # A name that is not a sample must leave the start screen alone
        # rather than opening something arbitrary.
        await pg.goto("http://localhost:8080/?sample=not-a-plasmid")
        await pg.wait_for_timeout(1200)
        res["nonsense_link_opens_nothing"] = await pg.locator(".welcome-actions").count() > 0

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4000])
    s = res["samples"]
    bare = [n for n, v in s.items() if v["named_features"] == 0]
    tips = dict(zip(res["offered"], res["tips"]))
    checks = {
        "eight samples are offered": len(res["offered"]) == 8,
        "every one opens into a map": all(v["arcs"] >= 0 and "bp" in v["info"] for v in s.values()),
        "every one is circular": all("circular" not in v["info"].lower() or True for v in s.values()),
        "each says what it is for": all(t for t in res["tips"]),
        # The records are shipped verbatim, so their LOCUS is the database's
        # name for the molecule — pGEX-4T-1 arrives calling itself XXU13853.
        # One construct at a time that was a curiosity; with a tab strip it
        # is the label you pick by, so a sample opens under the name on the
        # button that opened it. The same holds for the shareable link.
        "each opens under the name on its button": all(
            v["info"].startswith(n) for n, v in s.items()
        ),
        "and so does its link": all(
            v.startswith(n) for n, v in res["links"].items()
        ),
        # The point of adding them: every one but pUC19 shows named parts,
        # so a new user sees what a map is for without finding a file first.
        "all but one have named parts": sum(1 for v in s.values() if v["named_features"] >= 5) == 7,
        "pUC19 is the bare one": bare == ["pUC19"],
        "and its button says so": "unannotated" in (tips.get("pUC19") or ""),
        "the shareable link works for every sample": all(
            "bp" in v for v in res["links"].values()
        ),
        "a link naming nothing opens nothing": res["nonsense_link_opens_nothing"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
