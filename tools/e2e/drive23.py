"""The library: keeping constructs in the browser, and the file they travel in.

The two things worth proving here can't be proved by unit tests, because they
are about the browser rather than about the data: that a library survives a
reload (it is in localStorage, not in a signal), and that the file the Export
button produces really holds every construct.

    uv run --no-project --with playwright --with biopython python drive23.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]

# Two constructs in one file, which is what a library file looks like.
PAIR = """LOCUS       teamA                     12 bp    DNA     circular SYN
DEFINITION  first of a pair.
FEATURES             Location/Qualifiers
     misc_feature    1..6
                     /label="bitA"
ORIGIN
        1 acgtacgtacgt
//
LOCUS       teamB                     16 bp    DNA     linear   SYN
DEFINITION  second of a pair.
ORIGIN
        1 ggggccccggggcccc
//
"""


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def text_of(pg, sel):
    return " ".join((await pg.locator(sel).first.inner_text()).split())


async def library_rows(pg):
    return await rows(pg, ".library-list tbody tr")


async def open_library(pg):
    await pg.get_by_role("button", name="Library", exact=True).click()
    await pg.wait_for_timeout(350)


def locus_names(text):
    return [ln.split()[1] for ln in text.splitlines() if ln.startswith("LOCUS")]


async def main():
    pair_path = f"{OUT}/pair.gb"
    with open(pair_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(PAIR)

    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        res = {}

        # Start from a browser that has never seen Ori.
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome", timeout=30000)
        await pg.evaluate("localStorage.clear()")

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(900)

        await open_library(pg)
        res["empty_lede"] = await text_of(pg, ".library .lede")
        res["empty_rows"] = await library_rows(pg)

        # ---- add the construct on screen -------------------------------
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(400)
        res["after_add_notice"] = await text_of(pg, ".notice span")
        res["after_add_rows"] = await library_rows(pg)
        res["after_add_stats"] = await text_of(pg, ".library .stats")
        # The construct on screen is marked as such.
        res["row_is_active"] = await pg.locator(".library-list tbody tr.active").count()

        # The same thing again is not a second copy.
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(400)
        res["second_add_notice"] = await text_of(pg, ".notice span")
        res["second_add_rows"] = await library_rows(pg)

        # ---- a different construct under a name already taken ----------
        # Edit the sequence, keeping the name, then add: the one already in
        # the library must not be overwritten. Once the open construct is a
        # changed version of one the library holds, the panel splits the
        # choice in two — "Update it in the library" overwrites on purpose
        # (drive24), "Add as a copy" is this, the one that never does.
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(200)
        await pg.get_by_title("Undo (Ctrl+Z)").is_visible()
        await pg.evaluate("window.scrollTo(0, 0)")
        # A deletion is the simplest edit that needs no map maths.
        await pg.locator(".seqinfo .topology").click()  # topology counts as an edit
        await pg.wait_for_timeout(400)
        await open_library(pg)
        res["plain_add_is_gone"] = await pg.get_by_role("button", name="Add the one on screen").count() == 0
        await pg.get_by_role("button", name="Add as a copy").click()
        await pg.wait_for_timeout(400)
        res["clash_notice"] = await text_of(pg, ".notice span")
        res["clash_rows"] = await library_rows(pg)

        # ---- it survives a reload --------------------------------------
        await pg.reload()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(1200)
        await open_library(pg)
        res["after_reload_rows"] = await library_rows(pg)
        res["survived_reload"] = res["after_reload_rows"] == res["clash_rows"]
        res["stored_bytes"] = await pg.evaluate("(localStorage.getItem('ori.library.v1') || '').length")

        # ---- read a library file somebody else exported ----------------
        await pg.locator(".library-import input[type=file]").set_input_files(pair_path)
        await pg.wait_for_timeout(700)
        res["import_notice"] = await text_of(pg, ".notice span")
        res["after_import_rows"] = await library_rows(pg)

        # ---- search ----------------------------------------------------
        await pg.locator(".library-search").fill("teamB")
        await pg.wait_for_timeout(300)
        res["search_rows"] = await library_rows(pg)
        await pg.locator(".library-search").fill("nothing matches this")
        await pg.wait_for_timeout(300)
        res["search_miss"] = await text_of(pg, ".library .muted")
        await pg.locator(".library-search").fill("")
        await pg.wait_for_timeout(300)

        # ---- open one from the library ---------------------------------
        # The row itself opens the construct; only the remove button is a
        # button, so that the table fits the side pane (which clips).
        row = pg.locator(".library-list tbody tr", has_text="teamA").first
        await row.locator("td.name").click()
        await pg.wait_for_timeout(900)
        res["opened_header"] = await text_of(pg, ".seqinfo")
        res["opened_is_clean"] = "●" not in res["opened_header"]
        await pg.screenshot(path=f"{OUT}/43-library.png", full_page=True)

        # ---- export the whole library ----------------------------------
        await open_library(pg)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Export library").click()
        got = await dl.value
        path = f"{OUT}/ori-library.gb"
        await got.save_as(path)
        text = open(path, encoding="utf-8").read()
        res["export_name"] = got.suggested_filename
        res["export_locus_names"] = locus_names(text)
        res["export_record_count"] = text.count("\n//\n")
        # Every construct in the panel is in the file.
        res["export_holds_all"] = len(res["export_locus_names"]) == len(await library_rows(pg))

        try:
            from Bio import SeqIO
            import warnings
            warnings.simplefilter("ignore")
            recs = list(SeqIO.parse(path, "genbank"))
            res["biopython"] = [(r.name, len(r.seq), r.annotations.get("topology")) for r in recs]
        except ImportError:
            res["biopython"] = "not installed"

        # ---- remove one ------------------------------------------------
        row = pg.locator(".library-list tbody tr", has_text="teamB").first
        await row.locator("button.danger").click()
        await pg.wait_for_timeout(500)
        res["after_remove_notice"] = await text_of(pg, ".notice span")
        res["after_remove_rows"] = await library_rows(pg)
        # Removing from the library leaves the open construct alone.
        res["still_open"] = await text_of(pg, ".seqinfo")

        await pg.reload()
        await pg.wait_for_timeout(1500)
        await open_library(pg)
        res["removal_persisted"] = await library_rows(pg) == res["after_remove_rows"]

        # The pane clips rather than scrolls, so a table that does not fit
        # loses its leftmost column silently — the first version of this panel
        # did exactly that. Measure it rather than look at it.
        res["fit"] = await pg.evaluate(
            """() => { const t = document.querySelector('.library-list');
                 const p = document.querySelector('.panel');
                 if (!t || !p) return null;
                 return { table: Math.round(t.getBoundingClientRect().width),
                          panel: p.clientWidth,
                          overflow: p.scrollWidth - p.clientWidth,
                          scrolled: p.scrollLeft }; }"""
        )
        # Seven tabs in a pane that clips: the last one must be whole.
        res["tabs_fit"] = await pg.evaluate(
            """() => { const n = document.querySelector('.tabs');
                 const last = n.lastElementChild;
                 const a = last.getBoundingClientRect(), b = n.getBoundingClientRect();
                 return { label: last.textContent, right_gap: Math.round(b.right - a.right),
                          cut: a.right > b.right + 0.5 }; }"""
        )
        res["nothing_clipped"] = res["fit"] is not None and res["fit"]["overflow"] <= 0 and res["fit"]["scrolled"] == 0

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
