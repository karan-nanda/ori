"""Two people, one library, through the real buttons.

Two browser contexts have separate localStorage, so they are genuinely two
people with two libraries — not one page pretending. Everything here goes
through the file a team would put on their drive: nothing is passed in
memory, and neither side is told anything the file does not carry.

The unit tests prove convergence on generated histories. This proves the
buttons are wired to it, that the file survives a round trip through a
download and an upload, and that the thing the user is told afterwards is
true.

    uv run --no-project --with playwright python drive25.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]


async def focus(pg):
    """Bring the page being driven to the front.

    Two people means two contexts, and only one of their pages is visible at
    a time. Playwright will drive a hidden page, but a screenshot of one is
    not what the other person sees, and nothing here should depend on how a
    background page is scheduled.
    """
    await pg.bring_to_front()


async def text_of(pg, sel):
    return " ".join((await pg.locator(sel).first.inner_text()).split())


async def open_library(pg):
    await focus(pg)
    await pg.get_by_role("button", name="Library", exact=True).click()
    await pg.wait_for_timeout(350)


async def show(pg, which):
    await focus(pg)
    await pg.locator(".view-switch button", has_text=which).click()
    await pg.wait_for_timeout(350)


async def constructs(pg):
    await show(pg, "Constructs")
    return [" ".join((await r.locator("td.name").inner_text()).split())
            for r in await pg.locator(".library-list tbody tr").all()]


async def revisions(pg):
    await show(pg, "History")
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(".history-list .rev").all()]


async def person(browser, errors, name, sample):
    """A fresh browser context: their own storage, their own library."""
    ctx = await browser.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
    pg = await ctx.new_page()
    pg.on("pageerror", lambda e: errors.append(f"{name}: {e}"))
    pg.on("console", lambda m: m.type == "error" and errors.append(f"{name}: {m.text}"))
    # Clear storage from a page with no sample on it, then navigate: a
    # reload that races the app's own first write to localStorage is a worse
    # way to start from nothing.
    await focus(pg)
    await pg.goto("http://localhost:8080/")
    await pg.wait_for_selector(".welcome", timeout=30000)
    await pg.evaluate("localStorage.clear()")
    await pg.goto(f"http://localhost:8080/?sample={sample}")
    await focus(pg)
    # `.seqinfo`, not a drawn feature: the pUC19 sample carries no
    # annotations at all beyond `source`, so it renders a perfectly correct
    # map with nothing on it, and waiting for `path.feature` there times out
    # on a page where nothing is wrong.
    await pg.wait_for_selector(".seqinfo", timeout=30000)
    await pg.wait_for_timeout(1500)
    await open_library(pg)
    await show(pg, "History")
    await pg.locator(".history .who input").fill(name)
    await pg.locator(".history .who input").blur()
    await pg.wait_for_timeout(300)
    return pg


async def export_team(pg, path):
    await show(pg, "History")
    async with pg.expect_download() as dl:
        await pg.get_by_role("button", name="Export for the team").click()
    got = await dl.value
    await got.save_as(path)
    return got.suggested_filename


async def sync_with(pg, path):
    await show(pg, "History")
    await pg.locator(".history-import input[type=file]").set_input_files(path)
    await pg.wait_for_timeout(1000)
    return await text_of(pg, ".notice span")


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        errors = []
        res = {}

        # Kim works on pBR322, Sam on pUC19. Separate storage entirely.
        kim = await person(b, errors, "kim", "pbr322")
        sam = await person(b, errors, "sam", "puc19")

        # ---- each saves their own -------------------------------------
        for pg in (kim, sam):
            await show(pg, "Constructs")
            await focus(pg)
            await pg.get_by_role("button", name="Add the one on screen").click()
            await pg.wait_for_timeout(500)
        res["kim_alone"] = await constructs(kim)
        res["sam_alone"] = await constructs(sam)
        res["started_apart"] = res["kim_alone"] != res["sam_alone"]

        # ---- Kim puts a team file on the drive; Sam picks it up --------
        drive = f"{OUT}/ori-team.gb"
        res["export_name"] = await export_team(kim, drive)
        res["sam_sync_notice"] = await sync_with(sam, drive)
        res["sam_after_sync"] = await constructs(sam)
        res["sam_got_kims"] = len(res["sam_after_sync"]) == 2
        # Sam also has Kim's history, not just Kim's construct.
        res["sam_sees_kims_revision"] = any("kim" in r for r in await revisions(sam))

        # ---- Sam sends theirs back; now both have both ----------------
        back = f"{OUT}/ori-team-sam.gb"
        await export_team(sam, back)
        res["kim_sync_notice"] = await sync_with(kim, back)
        res["kim_after_sync"] = await constructs(kim)
        res["in_step"] = res["kim_after_sync"] == res["sam_after_sync"]

        # The files on both machines are the same, which is what makes
        # "are we in step?" answerable by looking at the drive.
        a, c = f"{OUT}/kim-final.gb", f"{OUT}/sam-final.gb"
        await export_team(kim, a)
        await export_team(sam, c)
        res["same_file_both_machines"] = open(a, encoding="utf-8").read() == open(c, encoding="utf-8").read()

        # ---- syncing again says nothing ------------------------------
        res["second_sync_notice"] = await sync_with(kim, c)
        res["second_sync_is_quiet"] = "Already in step" in res["second_sync_notice"]
        res["kim_unchanged"] = await constructs(kim) == res["kim_after_sync"]

        # ---- Sam edits; the later edit is the one they both keep ------
        await show(sam, "Constructs")
        rows = await sam.locator(".library-list tbody tr").all()
        # Open Kim's construct on Sam's bench, change it, and update.
        await focus(sam)
        await rows[0].locator("td.name").click()
        await sam.wait_for_timeout(900)
        edited = await text_of(sam, ".seqinfo")
        await sam.locator(".seqinfo .topology").click()
        await sam.wait_for_timeout(500)
        await open_library(sam)
        await show(sam, "Constructs")
        await sam.get_by_role("button", name="Update it in the library").click()
        await sam.wait_for_timeout(700)
        res["sam_edited"] = edited.split()[0]

        edit_file = f"{OUT}/ori-team-edit.gb"
        await export_team(sam, edit_file)
        res["kim_gets_edit_notice"] = await sync_with(kim, edit_file)
        res["kim_took_the_edit"] = "updated" in res["kim_gets_edit_notice"]
        # A sync leaves the History view showing, so ask for the other list
        # before reading rows out of it.
        await show(kim, "Constructs")
        kim_rows = [" ".join((await r.inner_text()).split()) for r in await kim.locator(".library-list tbody tr").all()]
        res["kim_rows"] = kim_rows
        res["kim_sees_sams_edit"] = any("linear" in r for r in kim_rows)
        # And the version that lost is still on Kim's bench: two revisions
        # of that construct, the second being Sam's.
        kim_revs = await revisions(kim)
        res["kim_revisions"] = kim_revs
        mine = [r for r in kim_revs if res["sam_edited"] in r]
        res["kim_can_restore_the_loser"] = len(mine) >= 2 and any("by sam" in r for r in mine)

        # ---- a deletion travels, instead of coming straight back ------
        await show(sam, "Constructs")
        rows = await sam.locator(".library-list tbody tr").all()
        doomed = " ".join((await rows[1].locator("td.name").inner_text()).split())
        await focus(sam)
        await rows[1].locator("button.danger").click()
        await sam.wait_for_timeout(700)
        res["sam_deleted"] = doomed

        del_file = f"{OUT}/ori-team-del.gb"
        await export_team(sam, del_file)
        res["kim_del_notice"] = await sync_with(kim, del_file)
        res["kim_after_delete"] = await constructs(kim)
        res["deletion_travelled"] = doomed not in res["kim_after_delete"]
        # The deleted construct is still recoverable on Kim's bench.
        res["still_in_kims_history"] = any(doomed in r for r in await revisions(kim))

        # And Kim syncing back does not resurrect it on Sam's bench.
        kim_file = f"{OUT}/kim-after-del.gb"
        await export_team(kim, kim_file)
        await sync_with(sam, kim_file)
        res["sam_after_roundtrip"] = await constructs(sam)
        res["stayed_deleted"] = doomed not in res["sam_after_roundtrip"]

        # ---- and it all survives a reload -----------------------------
        await focus(kim)
        await kim.reload()
        await kim.wait_for_timeout(1800)
        await open_library(kim)
        res["kim_after_reload"] = await constructs(kim)
        res["survived_reload"] = res["kim_after_reload"] == res["kim_after_delete"]

        await show(kim, "History")
        await kim.screenshot(path=f"{OUT}/46-team.png", full_page=True)

        res["fit"] = await kim.evaluate(
            """() => { const p = document.querySelector('.panel');
                 return { overflow: p.scrollWidth - p.clientWidth, scrolled: p.scrollLeft }; }"""
        )
        res["nothing_clipped"] = res["fit"]["overflow"] <= 0 and res["fit"]["scrolled"] == 0

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
