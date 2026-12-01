"""The keys people arrive with, and a contig that does not cost you your tabs.

Two changes that only matter in use. Somebody who has used any editor
presses Ctrl+F to search and Ctrl+A to select everything, and a tool where
those do the browser's thing instead feels broken before anything has been
read. And joining sequencing reads — the one way into Ori that starts with
no file — was reachable only from the start screen, which, now that several
constructs can be open, meant closing all of them to get there.

What it holds Ori to:

- **Ctrl+F opens Find and puts the cursor in the box**, so the next thing
  typed is the search and not a lost keystroke.
- **Ctrl+A selects the molecule, not the page**, and what it selects is a
  real region: the details card names it and Copy works on it.
- **Ctrl+C copies the selected bases** — and only when nothing is
  highlighted in the page itself, because a copy of highlighted text is
  what the key is for.
- **Alt+2 shows the second construct.** Not Ctrl+Tab or Ctrl+W: a browser
  takes those before the page sees them, so binding them would work in the
  desktop window and close somebody's browser tab on the web.
- **Typing is not shortcut territory.** Ctrl+A in the paste box selects the
  text in the box.
- **Joining reads keeps what is open.** The contig arrives in a tab of its
  own, beside the construct that was there, and nothing is asked — the same
  as a file arriving.

    uv run --no-project --with playwright python drive64.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces64"
SAMPLES = Path(__file__).resolve().parent.parent.parent / "samples"


def bases_of(path):
    """The ORIGIN block of a GenBank file, as plain bases."""
    text = path.read_text(encoding="utf-8")
    body = text.split("ORIGIN", 1)[1]
    return "".join(c for c in body if c in "acgtACGT").upper().encode()


def traces():
    """Three overlapping reads off pBR322, the way a walk comes back."""
    TRACES.mkdir(parents=True, exist_ok=True)
    seq = bases_of(SAMPLES / "pBR322.gb")
    made = []
    for i, (start, length) in enumerate([(0, 800), (600, 800), (1200, 800)]):
        bases = mkab1.read_from(seq, start, length)
        q = mkab1.trace_quality(len(bases))
        path = TRACES / f"tube9_{'abc'[i]}.ab1"
        mkab1.write(str(path), bases, q, f"tube9_{'abc'[i]}")
        made.append(str(path))
    return made


async def main():
    res = {}
    reads = traces()
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1500, "height": 1000})
        await ctx.grant_permissions(["clipboard-read", "clipboard-write"])
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        pg.on("dialog", lambda d: asyncio.ensure_future(d.dismiss()))

        async def info():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def tabs():
            return [" ".join(t.split()) for t in await pg.locator(".tabstrip .tab").all_inner_texts()]

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)

        # ---- Ctrl+F -------------------------------------------------------
        await pg.keyboard.press("Control+f")
        await pg.wait_for_timeout(800)
        res["find_focused"] = await pg.evaluate(
            "() => (document.activeElement && document.activeElement.id) || ''")
        await pg.keyboard.type("GAATTC")
        await pg.wait_for_timeout(1200)
        res["typed_into_find"] = " ".join((await pg.locator(".panel").inner_text()).split())[-160:]
        await pg.screenshot(path=f"{OUT}/64-ctrl-f.png")

        # Escape leaves the field rather than being swallowed by it.
        await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(400)
        res["escape_left_the_field"] = await pg.evaluate(
            "() => (document.activeElement && document.activeElement.id) || ''")

        # ---- Ctrl+A, then Ctrl+C ------------------------------------------
        await pg.keyboard.press("Control+a")
        await pg.wait_for_timeout(900)
        res["selected_all"] = (" ".join((await pg.locator(".details").inner_text()).split())[:120]
                               if await pg.locator(".details").count() else None)
        await pg.evaluate("() => navigator.clipboard.writeText('')")
        await pg.keyboard.press("Control+c")
        await pg.wait_for_timeout(900)
        clip = await pg.evaluate("() => navigator.clipboard.readText()")
        res["copied"] = {"len": len(clip), "head": clip[:12]}

        # ---- typing is not shortcut territory ------------------------------
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)
        opener = pg.locator(".panel summary, .panel button", has_text="Paste a fragment").first
        await opener.click()
        await pg.wait_for_timeout(300)
        box = pg.locator(".panel textarea:visible").first
        await box.fill("ATGCATGCATGC")
        await box.press("Control+a")
        await pg.wait_for_timeout(500)
        res["ctrl_a_in_a_box_stays_there"] = await pg.evaluate(
            "() => { const t = document.activeElement;"
            "        return t && t.tagName === 'TEXTAREA' && t.selectionEnd - t.selectionStart === 12; }")

        # ---- Alt+2 switches construct --------------------------------------
        await pg.locator(".open-beside input[type=file]").set_input_files(str(SAMPLES / "pUC19.gb"))
        await pg.wait_for_timeout(2500)
        res["two_open"] = await tabs()
        await pg.locator("h1, .seqinfo").first.click()
        await pg.keyboard.press("Alt+1")
        await pg.wait_for_timeout(1000)
        res["alt_1"] = await info()
        await pg.keyboard.press("Alt+2")
        await pg.wait_for_timeout(1000)
        res["alt_2"] = await info()

        # ---- reads join into a tab of their own ----------------------------
        before = await tabs()
        await pg.locator(".join-reads input[type=file]").set_input_files(reads)
        await pg.wait_for_timeout(4000)
        res["after_join"] = {
            "tabs": await tabs(),
            "before": before,
            "info": await info(),
            "notice": " ".join((await pg.locator(".notice").first.inner_text()).split())
            if await pg.locator(".notice").count() else None,
        }
        await pg.screenshot(path=f"{OUT}/64-contig-beside.png")

        # The File menu reaches it from here, with constructs open.
        await pg.get_by_role("button", name="File", exact=True).click()
        await pg.wait_for_timeout(400)
        res["menu_offers_it"] = await pg.get_by_text("Join sequencing reads…").count() > 0
        await pg.keyboard.press("Escape")

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4000])

    checks = {
        "Ctrl+F puts the cursor in the search box": res["find_focused"] == "find-query",
        "and what is typed next is the search": "1 match" in res["typed_into_find"],
        "Escape gets out of the field": res["escape_left_the_field"] != "find-query",
        "Ctrl+A selects the molecule": "whole molecule" in (res["selected_all"] or ""),
        "Ctrl+C copies its bases": res["copied"]["len"] == 4361,
        "Ctrl+A inside a box stays inside the box": res["ctrl_a_in_a_box_stays_there"],
        "Alt+1 and Alt+2 show the two constructs": "pBR322" in res["alt_1"]
        and "SYNPUC19CV" in res["alt_2"],
        # The point: a contig is a molecule arriving, so it arrives like one.
        "joining reads opens a new tab": len(res["after_join"]["tabs"])
        == len(res["after_join"]["before"]) + 1,
        "the contig is the one on screen": "tube9" in res["after_join"]["info"],
        "and the constructs that were open still are": any(
            "pBR322" in t for t in res["after_join"]["tabs"]
        )
        and any("SYNPUC19CV" in t for t in res["after_join"]["tabs"]),
        "the File menu offers it with a construct open": res["menu_offers_it"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
