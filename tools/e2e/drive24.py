"""Version history: what changed, who says they did it, and getting it back.

The three things unit tests cannot reach are all here: that a revision is
recorded with the browser's clock and the name the user typed, that the
history survives a reload (it is in localStorage, not in a signal), and that
Restore actually puts a deleted construct back. The fourth is that the list
fits the side pane, which clips rather than scrolls.

    uv run --no-project --with playwright --with biopython python drive24.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]


async def text_of(pg, sel):
    return " ".join((await pg.locator(sel).first.inner_text()).split())


async def open_library(pg):
    await pg.get_by_role("button", name="Library", exact=True).click()
    await pg.wait_for_timeout(350)


async def show(pg, which):
    await pg.locator(".view-switch button", has_text=which).click()
    await pg.wait_for_timeout(350)


async def revisions(pg):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(".history-list .rev").all()]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        res = {}

        # A browser that has never seen Ori.
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome", timeout=30000)
        await pg.evaluate("localStorage.clear()")

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(900)

        await open_library(pg)
        await show(pg, "History")
        res["empty_lede"] = await text_of(pg, ".history .lede")

        # ---- who is working -------------------------------------------
        await pg.locator(".history .who input").fill("kim")
        await pg.locator(".history .who input").blur()
        await pg.wait_for_timeout(300)

        # ---- a first revision ------------------------------------------
        await show(pg, "Constructs")
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(500)
        await show(pg, "History")
        res["after_add"] = await revisions(pg)
        # The browser's clock, not a blank: the date must be today's.
        today = await pg.evaluate("new Date().toISOString().slice(0,10)")
        res["dated_today"] = bool(res["after_add"]) and today in res["after_add"][0]
        res["names_the_author"] = bool(res["after_add"]) and "kim" in res["after_add"][0]

        # Adding the same thing again records nothing.
        await show(pg, "Constructs")
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(500)
        await show(pg, "History")
        res["unchanged_is_not_an_event"] = len(await revisions(pg)) == 1

        # ---- an edit, described --------------------------------------
        # `add` never overwrites, so an edited construct would go in beside
        # the old one rather than over it. The panel has to notice that and
        # offer to update instead — without that there is no way to record
        # an edit at all, which is what this check first caught.
        await pg.locator(".seqinfo .topology").click()   # topology is the simplest edit
        await pg.wait_for_timeout(500)
        await open_library(pg)
        await show(pg, "Constructs")
        res["offers_update"] = await pg.get_by_role("button", name="Update it in the library").count() == 1
        await pg.get_by_role("button", name="Update it in the library").click()
        await pg.wait_for_timeout(700)
        res["update_notice"] = await text_of(pg, ".notice span")
        res["still_one_construct"] = await pg.locator(".library-list tbody tr").count() == 1
        await show(pg, "History")
        res["after_edit"] = await revisions(pg)
        res["describes_the_change"] = any("linear" in r or "circular" in r for r in res["after_edit"])

        # ---- it survives a reload --------------------------------------
        await pg.reload()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(1500)
        await open_library(pg)
        await show(pg, "History")
        res["after_reload"] = await revisions(pg)
        res["survived_reload"] = res["after_reload"] == res["after_edit"]
        res["author_survived"] = await pg.locator(".history .who input").input_value()
        res["stored_bytes"] = await pg.evaluate("(localStorage.getItem('ori.history.v1') || '').length")

        # ---- remove, then get it back ---------------------------------
        await show(pg, "Constructs")
        rows = await pg.locator(".library-list tbody tr").all()
        name = " ".join((await rows[0].locator("td.name").inner_text()).split())
        await rows[0].locator("button.danger").click()
        await pg.wait_for_timeout(600)
        res["removed"] = name
        res["library_now_empty"] = await pg.locator(".library-list tbody tr").count() == 0

        await show(pg, "History")
        marked = await pg.locator(".history-list .rev.gone").count()
        res["removal_is_marked"] = marked == 1
        res["after_removal"] = await revisions(pg)

        # Restore the revision *before* the removal — the one that still has
        # the construct in it.
        await pg.locator(".history-list .rev").nth(1).locator("button").click()
        await pg.wait_for_timeout(900)
        res["restore_notice"] = await text_of(pg, ".notice span")
        await open_library(pg)
        await show(pg, "Constructs")
        back = [" ".join((await r.inner_text()).split()) for r in await pg.locator(".library-list tbody tr").all()]
        res["back_in_the_library"] = back
        res["restored"] = len(back) == 1 and name.split()[0] in back[0]

        await pg.screenshot(path=f"{OUT}/44-history.png", full_page=True)

        # ---- the file it travels in ------------------------------------
        # One file holds both: the tagged records are the history, the rest
        # are the library as it stands. drive25 is where two people pass it
        # between them; here it only has to be well formed.
        await show(pg, "History")
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Export for the team").click()
        got = await dl.value
        path = f"{OUT}/ori-team.gb"
        await got.save_as(path)
        text = open(path, encoding="utf-8").read()
        res["export_name"] = got.suggested_filename
        res["export_records"] = len(re.findall(r"^LOCUS", text, re.M))
        res["revision_records"] = len(re.findall(r"^DEFINITION  ori-rev\|", text, re.M))
        res["construct_records"] = res["export_records"] - res["revision_records"]
        res["holds_history_and_library"] = res["revision_records"] == 4 and res["construct_records"] == 1

        try:
            from Bio import SeqIO
            import warnings
            warnings.simplefilter("ignore")
            recs = list(SeqIO.parse(path, "genbank"))
            res["biopython"] = [
                (r.name, len(r.seq), r.annotations.get("topology"),
                 r.description.split("|")[3] if r.description.startswith("ori-rev|") else "in the library")
                for r in recs
            ]
        except ImportError:
            res["biopython"] = "not installed"

        # ---- syncing with your own file says nothing --------------------
        before = len(await revisions(pg))
        await pg.locator(".history-import input[type=file]").set_input_files(path)
        await pg.wait_for_timeout(900)
        res["merge_notice"] = await text_of(pg, ".notice span")
        res["merge_added_nothing"] = len(await revisions(pg)) == before
        res["merge_is_quiet"] = "Already in step" in res["merge_notice"]

        # ---- it fits the pane ------------------------------------------
        res["fit"] = await pg.evaluate(
            """() => { const p = document.querySelector('.panel');
                 const l = document.querySelector('.history-list');
                 if (!p || !l) return null;
                 const wide = [...l.querySelectorAll('.rev')]
                     .filter(r => r.scrollWidth > r.clientWidth + 1).length;
                 return { panel: p.clientWidth, overflow: p.scrollWidth - p.clientWidth,
                          scrolled: p.scrollLeft, rows_overflowing: wide }; }"""
        )
        res["nothing_clipped"] = (
            res["fit"] is not None
            and res["fit"]["overflow"] <= 0
            and res["fit"]["scrolled"] == 0
            and res["fit"]["rows_overflowing"] == 0
        )

        # The numbers above say it fits; this is for looking at it, which is
        # how the construct table's clipping was caught in the first place.
        await pg.screenshot(path=f"{OUT}/45-history-list.png", full_page=True)

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
