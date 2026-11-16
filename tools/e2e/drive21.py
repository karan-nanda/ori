"""The sequencing walk on both strands.

The forward walk was already covered by drive15; this is about the second set
and the claim it makes. Three things are checked that the unit tests can't:

1. The two buttons give different sets — roughly twice as many primers, named
   _F and _R, and a summary that says "both ways" rather than "once".
2. A reverse primer really is a reverse primer *according to a different part
   of the app*. The script takes one off the order sheet, pastes it into the
   Primer check box, and asserts Ori's own binding search reports exactly one
   site, on the reverse strand, with no mismatches. That path shares no code
   with the walk beyond `find_binding_sites`, so a sign error in the mirror
   would show up here as a forward hit, two hits, or none.
3. Clicking a reverse row selects the stretch it says it reads, and the
   selection is as long as the row claims — so the coordinates mean on screen
   what they mean in the table.

Then pBR322 is made linear, where the honest answer is "every base is read,
but the ends are read one way only", and the script asserts Ori says that
rather than claiming confirmation.
"""
import asyncio, json, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


async def texts(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def summary(pg):
    """The walk's own summary line.

    The Primer check box has a `.stats` block too, so pick the walk's by the
    one span that is always in it — the read length. Filtering on "primers" or
    "base" instead silently matched nothing once the summary started saying
    "64 forward · 64 reverse" and "169 bp on one strand only", which made three
    assertions vacuously true.
    """
    return next((s for s in await texts(pg, ".panel .stats") if "discarded" in s), "")


async def clear_walk(pg):
    """The details card has a Clear of its own, so say which pane."""
    await pg.locator(".panel").get_by_role("button", name="Clear", exact=True).click()
    await pg.wait_for_timeout(300)


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(channel="msedge", headless=True)
        ctx = await b.new_context(viewport={"width": 1700, "height": 1300})
        await ctx.grant_permissions(["clipboard-read", "clipboard-write"])
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(700)
        res = {}

        rows = lambda: pg.locator(".panel table.list").last.locator("tbody tr")
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)

        # ---- 1. one strand, for something to compare against ------------
        await pg.get_by_role("button", name="Design a sequencing walk").click()
        await pg.wait_for_timeout(3000)
        res["forward_primers"] = await rows().count()
        res["forward_summary"] = await summary(pg)
        res["forward_says_once"] = "every base read once" in res["forward_summary"]
        res["forward_offers_both"] = "Both strands designs that set" in " ".join(
            await texts(pg, ".panel")
        )
        await clear_walk(pg)

        # ---- 2. both strands -------------------------------------------
        await pg.get_by_role("button", name="Both strands").click()
        await pg.wait_for_timeout(6000)
        res["both_primers"] = await rows().count()
        res["both_summary"] = await summary(pg)
        res["both_confirmed"] = "every base read both ways" in res["both_summary"]
        # Twice the work, give or take where the primers can sit.
        res["roughly_twice"] = 1.5 <= res["both_primers"] / max(res["forward_primers"], 1) <= 2.5
        names = [t for t in await texts(pg, ".panel table.list tbody td.name")]
        res["forward_named"] = sum(1 for t in names if "_F" in t)
        res["reverse_named"] = sum(1 for t in names if "_R" in t)
        res["both_sets_present"] = res["forward_named"] > 0 and res["reverse_named"] > 0
        res["counts_match_summary"] = (
            f"{res['forward_named']} forward" in res["both_summary"]
            and f"{res['reverse_named']} reverse" in res["both_summary"]
        )
        # Every reverse row says its trace runs down the molecule.
        reads = [t for t in await texts(pg, ".panel table.list tbody tr td:last-child")]
        res["arrows"] = {"back": sum("←" in t for t in reads), "on": sum("→" in t for t in reads)}
        res["arrows_match_names"] = (
            res["arrows"]["back"] == res["reverse_named"]
            and res["arrows"]["on"] == res["forward_named"]
        )

        # ---- 3. the order sheet ----------------------------------------
        await pg.get_by_role("button", name="Copy order sheet").click()
        await pg.wait_for_timeout(500)
        sheet = [l for l in (await pg.evaluate("navigator.clipboard.readText()")).splitlines() if l.strip()]
        res["sheet_lines"] = len(sheet)
        res["sheet_matches_table"] = len(sheet) == res["both_primers"]
        res["sheet_has_reverse"] = sum(1 for l in sheet if re.match(r"\S+_R\d+\t", l))
        # Every primer on the sheet is a distinct oligo worth ordering.
        oligos = [l.split("\t")[1] for l in sheet if "\t" in l]
        res["sheet_oligos_unique"] = len(set(oligos)) == len(oligos)
        res["sheet_oligos_are_dna"] = all(re.fullmatch(r"[ACGT]{15,35}", o) for o in oligos)

        # ---- 4. Ori's own binding search on a reverse primer -----------
        back = next(l for l in sheet if re.match(r"\S+_R\d+\t", l))
        res["checked_primer"] = back
        await pg.locator(".panel input.mono.wide").first.fill(back.split("\t")[1])
        await pg.wait_for_timeout(1200)
        hits = await texts(pg, ".panel .hit")
        res["binding_sites"] = hits
        res["binds_once_reverse"] = (
            len(hits) == 1 and hits[0].startswith("←") and "perfect match" in hits[0]
        )

        # ---- 5. a reverse row selects what it says it reads -------------
        row = pg.locator(".panel table.list tbody tr").filter(has_text="_R").first
        claimed = " ".join((await row.inner_text()).split())
        res["clicked_row"] = claimed
        await row.click()
        await pg.wait_for_timeout(600)
        card = " ".join((await texts(pg, ".details"))[0].split()) if await pg.locator(".details").count() else ""
        res["selection_card"] = card[:160]
        res["selection_is_a_read"] = "sequencing read" in card
        want = re.search(r"(\d[\d,]*)\s*bp", card)
        res["selected_bp"] = int(want.group(1).replace(",", "")) if want else None
        # 800 bp reads minus the 40 bp dead zone.
        res["selected_is_one_read"] = res["selected_bp"] == 760

        await pg.screenshot(path=f"{OUT}/21-both-strands.png", full_page=True)

        # ---- 6. linear: read everywhere, confirmed nowhere near the ends -
        await clear_walk(pg)
        await pg.get_by_role("button", name=re.compile("circular", re.I)).first.click()
        await pg.wait_for_timeout(1200)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Both strands").click()
        await pg.wait_for_timeout(6000)
        res["linear_topology"] = "linear" in " ".join(await texts(pg, ".topbar"))
        res["linear_primers"] = await rows().count()
        res["linear_summary"] = await summary(pg)
        # The bug the first run of this script found: a linear walk wrapped
        # onto bases nothing forward can reach and re-placed primers until the
        # MAX_PRIMERS cap, giving 128 for 4.4 kb with the coverage still right.
        res["linear_set_is_small"] = res["linear_primers"] <= 2 * (4361 // 760 + 2)
        res["linear_reads_everything"] = "bp unread" not in res["linear_summary"]
        one_strand = re.search(r"(\d+) bp on one strand only", res["linear_summary"])
        res["linear_one_strand_bp"] = int(one_strand.group(1)) if one_strand else 0
        # The two ends a forward and a reverse primer can't reach between them.
        res["linear_ends_are_plausible"] = 0 < res["linear_one_strand_bp"] < 400
        res["linear_explains_the_ends"] = "read from one direction only" in " ".join(
            await texts(pg, ".panel")
        )
        res["linear_not_confirmed"] = "both ways" not in res["linear_summary"]
        await pg.screenshot(path=f"{OUT}/21-linear.png", full_page=True)

        res["console_errors"] = errors
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
