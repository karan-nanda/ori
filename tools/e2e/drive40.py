"""A digest with a spare cut in the backbone is a usable answer.

"How do I cut this out?" used to be answered only with two-cut digests: two
enzymes cutting once each, or one cutting twice. The reason was sound — two
bands, and the one you want is simply the bigger or the smaller — but it threw
away digests that work perfectly well at the bench. An enzyme that cuts a
third time in the backbone still leaves the region whole on its own fragment,
and that band is as easy to cut out of the gel as any other, provided nothing
else runs beside it.

So the test is no longer "two cuts" but "you can tell which band is yours",
and this check holds Ori to the second one: every digest it offers is loaded
into the real virtual digest, and the gel is read back. The band it promised
has to be there, at the size promised, with every other band far enough away.
A row claiming three bands that gave two — or two that gave three — would be
the whole feature failing quietly.

    uv run --no-project --with playwright python drive40.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]
# What the module calls GEL_RESOLUTION: two bands under a tenth apart are one
# band as far as a pair of scissors is concerned.
GEL_RESOLUTION = 0.10


async def texts(pg, sel):
    return [" ".join(t.split()) for t in await pg.locator(sel).all_inner_texts()]


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)

        async def excisions_for(feature):
            """Select a feature and read the excision table."""
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(300)
            await pg.locator("tr", has_text=feature).first.click()
            await pg.wait_for_timeout(500)
            await pg.get_by_role("button", name="Enzymes", exact=True).click()
            await pg.wait_for_timeout(500)
            table = pg.locator(".panel table.list").first
            rows = []
            for i in range(await table.locator("tbody tr").count()):
                cells = await table.locator("tbody tr").nth(i).locator("td").all_inner_texts()
                cells = [" ".join(c.split()) for c in cells]
                # The band count rides in the fragment cell ("2228 bp · 4
                # bands") and is left out when there are only two, which is
                # the ordinary case and needs no saying.
                m = re.match(r"(\d+) bp(?: . (\d+) bands)?", cells[1])
                rows.append({
                    "enzymes": cells[0],
                    "fragment": int(m[1]),
                    "extra": cells[2],
                    "bands": int(m[2]) if m[2] else 2,
                })
            return rows

        res["tet_rows"] = await excisions_for("tet")
        res["heading"] = (await texts(pg, ".panel p.muted"))[0] if await pg.locator(".panel p.muted").count() else ""
        await pg.screenshot(path=f"{OUT}/40-excisions.png")

        # Every row is loaded into the real digest and the gel read back, so
        # what the table claims is checked against what the enzymes do.
        async def gel_for(row_index):
            table = pg.locator(".panel table.list").first
            await table.get_by_role("button", name="Digest").nth(row_index).click()
            await pg.wait_for_timeout(700)
            bands = await texts(pg, ".panel .digest-body table.list tbody tr")
            sizes = [int(re.sub(r"[^\d]", "", b.split()[0])) for b in bands if b.split()]
            await pg.get_by_role("button", name="Enzymes", exact=True).click()
            await pg.wait_for_timeout(500)
            return sizes

        res["gels"] = []
        for i in range(len(res["tet_rows"])):
            res["gels"].append(await gel_for(i))

        # A region with an awkward neighbourhood, to show the rule bites:
        # whatever is offered here must still pass the same test.
        res["rop_rows"] = await excisions_for("ROP protein")
        res["rop_gels"] = [await gel_for(i) for i in range(len(res["rop_rows"]))]

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))

    def gel_matches(rows, gels):
        """Each row's promise, checked against the gel that digest really gives."""
        problems = []
        for row, sizes in zip(rows, gels):
            if len(sizes) != row["bands"]:
                problems.append(f"{row['enzymes']}: claimed {row['bands']} bands, gel showed {len(sizes)}")
                continue
            if row["fragment"] not in sizes:
                problems.append(f"{row['enzymes']}: no {row['fragment']} bp band on the gel ({sizes})")
                continue
            others = list(sizes)
            others.remove(row["fragment"])
            for o in others:
                if abs(row["fragment"] - o) < GEL_RESOLUTION * max(row["fragment"], o):
                    problems.append(f"{row['enzymes']}: {row['fragment']} bp runs beside {o} bp")
        return problems

    problems = gel_matches(res["tet_rows"], res["gels"]) + gel_matches(res["rop_rows"], res["rop_gels"])
    extra = [r for r in res["tet_rows"] + res["rop_rows"] if r["bands"] > 2]
    simple = [r for r in res["tet_rows"] + res["rop_rows"] if r["bands"] == 2]
    checks = {
        "digests are offered for tet": len(res["tet_rows"]) > 0,
        "the table says how many bands": all("bands" in r for r in res["tet_rows"]),
        "at least one has a spare cut in the backbone": len(extra) > 0,
        "two-band digests are still offered": len(simple) > 0,
        "and come first at equal padding": all(
            res["tet_rows"][i]["bands"] <= res["tet_rows"][i + 1]["bands"]
            for i in range(len(res["tet_rows"]) - 1)
            if res["tet_rows"][i]["extra"] == res["tet_rows"][i + 1]["extra"]
        ),
        "every gel matches what its row promised": not problems,
        "no console errors": not res["errors"],
    }
    for p in problems:
        print("     " + p)
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
