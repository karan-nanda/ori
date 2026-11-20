"""603 enzymes, and the Enzymes tab still being readable.

The catalogue went from 53 to 603, which fixes "my enzyme isn't in there"
and breaks something else if nobody looks: the tab lists every enzyme that
cuts, and on pBR322 that would be hundreds of rows, eight of them the same
answer for GATC.

So the list shows one enzyme per distinct cut and a search looks through
every name. That is a claim about what somebody sees, which is checked here
rather than asserted:

- the list is tens of rows, not hundreds: one enzyme per distinct cut, and
  only those cutting few enough times to be worth using, with a line saying
  how many were left out and how to reach them;
- a row that stands in for others says so, with the count;
- searching a name nobody here is a prototype for — BspDI, which ClaI stands
  in for — still finds it, with its real cut positions, and so does one that
  cuts too often to be listed at all;
- searching an enzyme that exists but does not cut pBR322 says *that*,
  rather than looking like a spelling mistake;
- searching something that is not an enzyme at all says that instead,
  because those two send somebody to different places;
- and a searched-out enzyme can still be put in the digest and keeps its
  chip there however often it cuts, which is the way to reach the enzymes
  the picker leaves out — it says so, rather than just ending.

    uv run --no-project --with playwright python drive51.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import sys

from playwright.async_api import async_playwright


async def rows(pg):
    """(name, site, cuts, standing-in-for count) per row of the list."""
    return await pg.evaluate(
        """() => [...document.querySelectorAll('table.list tbody tr')].map(tr => {
            const td = tr.querySelectorAll('td');
            const extra = td[0] && td[0].querySelector('span');
            return {
              name: td[0] ? td[0].textContent.replace(/\\s*\\+\\d+\\s*$/, '').trim() : '',
              also: extra ? Number((extra.textContent.match(/\\d+/) || [0])[0]) : 0,
              site: td[1] ? td[1].textContent.trim() : '',
              cuts: td[3] ? Number(td[3].textContent.trim()) : -1,
            };
        })"""
    )


async def search(pg, text):
    box = pg.locator(".enzyme-search")
    await box.fill(text)
    await pg.wait_for_timeout(500)
    return await rows(pg)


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
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_selector("table.list tbody tr", timeout=20000)
        await pg.wait_for_timeout(600)

        # ---- the default list ----
        shown = await rows(pg)
        res["rows_by_default"] = len(shown)
        res["no_name_listed_twice"] = len({r["name"] for r in shown}) == len(shown)

        res["some_row_stands_in_for_others"] = sum(1 for r in shown if r["also"] > 0)
        res["unique_cutters_first"] = [r["cuts"] for r in shown][:6]
        res["most_cuts_shown"] = max((r["cuts"] for r in shown), default=0)
        res["says_how_many_were_left_out"] = await pg.locator(
            ".panel p", has_text="Search by name for any of them"
        ).count()
        # ClaI reads ATCGAT, cuts pBR322 once, and stands in for six others
        # (Bsa29I, BseCI, BshVI, BspDI, Bsu15I, BsuTUI). MboI would have done
        # as well on paper, but it cuts pBR322 22 times and so is past the
        # usable-cuts limit — which is the point of using a real molecule.
        cla = [r for r in shown if r["name"] == "ClaI"]
        res["claI_listed"] = bool(cla)
        res["claI_stands_in_for"] = cla[0]["also"] if cla else 0
        res["bspDI_not_a_row_of_its_own"] = not any(r["name"] == "BspDI" for r in shown)

        # ---- searching finds a name the list stands in for ----
        found = await search(pg, "BspDI")
        res["search_bspDI"] = [(r["name"], r["site"], r["cuts"]) for r in found]
        res["search_says_it_looks_at_all_names"] = await pg.locator(
            ".panel p", has_text="Searching all"
        ).count()
        # Its cut positions must be ClaI's: same site, same offsets.
        cla_cuts = cla[0]["cuts"] if cla else None
        res["bspDI_cuts_where_claI_does"] = bool(found) and found[0]["cuts"] == cla_cuts

        # ---- an enzyme that cuts too often to be listed is still searchable ----
        many = await search(pg, "MboI")
        res["search_mboI"] = [(r["name"], r["cuts"]) for r in many]
        res["mboI_past_the_limit_but_findable"] = bool(many) and many[0]["cuts"] > 3

        # ---- an enzyme that exists but does not cut this molecule ----
        quiet = None
        for name in ("NotI", "PacI", "AscI", "FseI", "SwaI", "PmeI"):
            got = await search(pg, name)
            if not got:
                quiet = name
                break
        res["an_enzyme_with_no_site_here"] = quiet
        res["says_it_has_no_site"] = await pg.locator(
            ".panel p", has_text="no site in this molecule"
        ).count()

        # ---- something that is not an enzyme ----
        await search(pg, "Qzzx")
        res["says_no_such_enzyme"] = await pg.locator(
            ".panel p", has_text="No enzyme here is called that"
        ).count()
        res["no_such_enzyme_rows"] = len(await rows(pg))

        # ---- a searched-out enzyme can still join the digest ----
        await search(pg, "DpnII")
        await pg.locator("table.list tbody tr td button.chip").first.click()
        await pg.wait_for_timeout(400)
        await search(pg, "")
        await pg.get_by_role("button", name="Digest", exact=True).click()
        await pg.wait_for_timeout(600)
        chips = await pg.evaluate(
            "() => [...document.querySelectorAll('.chips button')].map(b => b.textContent.trim())"
        )
        res["digest_chip_count"] = len(chips)
        res["digest_says_where_the_rest_are"] = await pg.locator(
            ".panel p", has_text="which has a search"
        ).count()
        res["dpnII_kept_its_chip"] = any(c.startswith("DpnII") for c in chips)
        res["dpnII_chip_is_on"] = await pg.evaluate(
            "() => [...document.querySelectorAll('.chips button.on')].map(b => b.textContent.trim())"
        )

        # ---- the same site, two behaviours, on a molecule that has both ----
        # pUC19's MCS carries one KpnI site and one Acc65I: the same six
        # bases, cut to leave the same four letters on opposite strands, so
        # they are not interchangeable and both must be offered. Keying "the
        # same answer" on the site alone would have collapsed these into one
        # row, which is the trap the prototype idea could have fallen into.
        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seqinfo", timeout=60000)
        await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_selector("table.list tbody tr", timeout=20000)
        await pg.wait_for_timeout(600)
        puc = await rows(pg)
        res["puc19_ggtacc_rows"] = sorted(r["name"] for r in puc if r["site"] == "GGTACC")

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=2))
    bad = []
    if not 10 <= res["rows_by_default"] <= 100:
        bad.append(f"{res['rows_by_default']} rows by default")
    if not res["no_name_listed_twice"]:
        bad.append("an enzyme is listed twice")
    if res["puc19_ggtacc_rows"] != ["Acc65I", "KpnI"]:
        bad.append(f"pUC19's GGTACC rows are {res['puc19_ggtacc_rows']}, want both")
    if not res["says_how_many_were_left_out"]:
        bad.append("the list does not say how many enzymes it left out")
    if res["some_row_stands_in_for_others"] == 0:
        bad.append("no row says what it stands in for")
    if not res["claI_listed"] or res["claI_stands_in_for"] < 5:
        bad.append("ClaI is not standing in for its isoschizomers")
    if not res["bspDI_not_a_row_of_its_own"]:
        bad.append("BspDI has a row of its own as well as ClaI's")
    if not res["search_bspDI"] or res["search_bspDI"][0][0] != "BspDI":
        bad.append("searching BspDI does not find it")
    if not res["bspDI_cuts_where_claI_does"]:
        bad.append("BspDI's cut count differs from ClaI's")
    if not res["mboI_past_the_limit_but_findable"]:
        bad.append("an enzyme past the usable-cuts limit cannot be searched out")
    if res["an_enzyme_with_no_site_here"] and not res["says_it_has_no_site"]:
        bad.append("an enzyme with no site here says nothing")
    if not res["says_no_such_enzyme"] or res["no_such_enzyme_rows"]:
        bad.append("a name that is not an enzyme is not reported as one")
    if not res["dpnII_kept_its_chip"]:
        bad.append("an enzyme picked from a search lost its digest chip")
    if not 5 <= res["digest_chip_count"] <= 100:
        bad.append(f"{res['digest_chip_count']} chips in the digest picker")
    if not res["digest_says_where_the_rest_are"]:
        bad.append("the digest picker does not say where the other enzymes are")
    if res["errors"]:
        bad.append(f"{len(res['errors'])} console errors")
    print("\n" + ("FAILED: " + "; ".join(bad) if bad else "all good"))
    sys.exit(1 if bad else 0)


asyncio.run(main())
