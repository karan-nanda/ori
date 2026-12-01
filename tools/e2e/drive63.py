"""Several constructs open at once, and the edits that must survive it.

Tabs are cheap to demonstrate and easy to get wrong in the one way that
matters: losing somebody's work. A document in Ori is not just a molecule —
it is the selection, the undo stack, what counts as saved, the file it came
from and the searches in the side panel — and switching tabs copies all of
that out and back. Anything left out of that copy disappears silently, which
is why this check does not test "the tab strip appears" but "the work is
still there when you come back".

What it holds Ori to:

- **Two constructs, two molecules.** Switching changes the map, the length,
  the topology and the panels together. A tab strip that changes the name
  and nothing else is worse than no tabs at all.
- **An edit in one tab does not touch the other**, and is still there after
  going away and coming back — with its undo history, so the edit can still
  be taken back.
- **Closing a tab with unsaved edits asks**, and answering no keeps it.
- **An edited tab nobody is looking at still guards the window.** This is
  the one that loses work: `onbeforeunload` used to be set from the live
  document alone, so an edit in a background tab left the browser free to
  close without a word.
- **Opening another file keeps the first one.** The ordinary cloning case is
  a vector and a donor, open together.

    uv run --no-project --with playwright python drive63.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
SAMPLES = Path(__file__).resolve().parent.parent.parent / "samples"


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        asked = []

        async def answer(dialog, say):
            asked.append(dialog.message)
            await (dialog.accept() if say else dialog.dismiss())

        # Default: refuse anything that would throw work away, so a guard
        # that fires when it should not shows up as work not done rather
        # than as work lost.
        say_yes = {"v": False}
        pg.on("dialog", lambda d: asyncio.ensure_future(answer(d, say_yes["v"])))

        async def info():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def tabs():
            return [" ".join(t.split()) for t in await pg.locator(".tabstrip .tab").all_inner_texts()]

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)
        res["one_open_has_no_strip"] = await pg.locator(".tabstrip").count() == 0
        res["first"] = await info()

        # ---- A second construct, beside the first ------------------------
        await pg.locator(".open-beside input[type=file]").set_input_files(
            str(SAMPLES / "pGEX-4T-1.gb")
        )
        await pg.wait_for_timeout(2500)
        res["after_second"] = await info()
        res["tabs"] = await tabs()
        await pg.screenshot(path=f"{OUT}/63-two-open.png")

        # ---- Edit the second, then go back to the first ------------------
        # Changing the topology is a real edit with a real undo step (it is
        # the one drive36 uses), and it changes something visible in the
        # header without depending on where a click lands in the sequence.
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(900)
        res["edited"] = await info()
        res["edited_tabs"] = await tabs()

        # Back to the first: its own length, and not edited.
        await pg.locator(".tabstrip .tab-name").first.click()
        await pg.wait_for_timeout(1200)
        res["back_on_first"] = await info()
        res["first_tabs"] = await tabs()

        # And forward again: the edit is still there, and still undoable.
        await pg.locator(".tabstrip .tab-name").nth(1).click()
        await pg.wait_for_timeout(1200)
        res["back_on_second"] = await info()
        undo = pg.locator("button[title^='Undo']")
        res["undo_survives"] = not await undo.first.is_disabled()
        await undo.first.click()
        await pg.wait_for_timeout(900)
        res["after_undo"] = await info()

        # ---- The guard on a tab nobody is looking at ---------------------
        # Edit the second again, switch away, and ask the page whether it
        # would warn about closing. This is the one that silently loses work.
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(900)
        await pg.locator(".tabstrip .tab-name").first.click()
        await pg.wait_for_timeout(1200)
        res["looking_at"] = await info()
        res["background_tab_guards_the_window"] = await pg.evaluate(
            "() => typeof window.onbeforeunload === 'function'"
        )

        # ---- Closing a tab with unsaved edits asks -----------------------
        asked.clear()
        say_yes["v"] = False
        await pg.locator(".tabstrip .tab").nth(1).locator(".tab-close").click()
        await pg.wait_for_timeout(1200)
        res["refused_close"] = {"asked": list(asked), "tabs": await tabs()}

        asked.clear()
        say_yes["v"] = True
        await pg.locator(".tabstrip .tab").nth(1).locator(".tab-close").click()
        await pg.wait_for_timeout(1500)
        res["accepted_close"] = {
            "asked": list(asked),
            "strip": await pg.locator(".tabstrip").count(),
            "info": await info(),
        }
        res["guard_gone_after_close"] = await pg.evaluate(
            "() => typeof window.onbeforeunload === 'function'"
        )

        # ---- The same file twice is one tab, not two ---------------------
        # Two tabs on one construct are indistinguishable: same label, same
        # molecule, same suggested filename, and on the desktop the same
        # remembered path, so saving both loses one of them. Opening it
        # again has to mean "show me that one".
        async def beside(name):
            # Clear the input first: picking the file it already holds fires
            # no change event, so the app never hears about it and the check
            # would be measuring the browser rather than Ori.
            await pg.locator(".open-beside input[type=file]").set_input_files([])
            await pg.wait_for_timeout(200)
            await pg.locator(".open-beside input[type=file]").set_input_files(str(SAMPLES / name))
            await pg.wait_for_timeout(2500)

        await beside("pGEX-4T-1.gb")
        before = await tabs()
        await pg.locator(".tabstrip .tab-name").first.click()   # look at the other one
        await pg.wait_for_timeout(1200)
        await beside("pGEX-4T-1.gb")
        res["reopened_same_file"] = {
            "before": before,
            "after": await tabs(),
            "info": await info(),
            "notice": " ".join((await pg.locator(".notice").first.inner_text()).split())
            if await pg.locator(".notice").count() else None,
        }
        await pg.screenshot(path=f"{OUT}/63-same-file-again.png")
        # Back to one construct for the clean-close check below.
        await pg.locator(".tabstrip .tab").nth(1).locator(".tab-close").click()
        await pg.wait_for_timeout(1200)

        # ---- Closing a clean tab asks nothing ----------------------------
        await pg.locator(".open-beside input[type=file]").set_input_files(
            str(SAMPLES / "pUC19.gb")
        )
        await pg.wait_for_timeout(2500)
        asked.clear()
        await pg.locator(".tabstrip .tab").nth(1).locator(".tab-close").click()
        await pg.wait_for_timeout(1200)
        res["clean_close"] = {"asked": list(asked), "info": await info()}

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4500])

    def bp(s):
        m = re.search(r"(\d+) bp", s or "")
        return int(m[1]) if m else 0

    checks = {
        "one construct shows no tab strip": res["one_open_has_no_strip"],
        "a second opens beside the first": len(res["tabs"]) == 2,
        "and it is the one on screen": "XXU13853" in res["after_second"],
        "the first is still open": any("pBR322" in t for t in res["tabs"]),
        # Two molecules, not one molecule and two labels.
        "switching changes the molecule": bp(res["back_on_first"]) == 4361
        and bp(res["back_on_second"]) == 4969,
        "the edit landed on the second only": "linear" in res["edited"] and "edited" in res["edited"],
        "and the first is not marked edited": "edited" not in res["back_on_first"]
        and "circular" in res["back_on_first"],
        "the edit survives the round trip": "linear" in res["back_on_second"]
        and "edited" in res["back_on_second"],
        "so does its undo history": res["undo_survives"],
        "and undo puts the molecule back": "circular" in res["after_undo"],
        # The one that loses work.
        "an edited tab guards the window from another tab": res["background_tab_guards_the_window"],
        "closing an edited tab asks": len(res["refused_close"]["asked"]) == 1,
        "and the question names the construct": "XXU13853" in (res["refused_close"]["asked"] or [""])[0],
        "saying no keeps it": len(res["refused_close"]["tabs"]) == 2,
        "saying yes closes it": res["accepted_close"]["strip"] == 0,
        "and leaves the other one on screen": "pBR322" in res["accepted_close"]["info"],
        "with nothing left to warn about": not res["guard_gone_after_close"],
        # The same file twice is a slip, not a request for two constructs.
        "the same file again opens no second tab": len(res["reopened_same_file"]["after"])
        == len(res["reopened_same_file"]["before"]),
        "it shows the tab that already had it": "XXU13853" in res["reopened_same_file"]["info"],
        "and says so rather than doing it silently": "already open"
        in (res["reopened_same_file"]["notice"] or ""),
        "closing a clean tab asks nothing": not res["clean_close"]["asked"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
