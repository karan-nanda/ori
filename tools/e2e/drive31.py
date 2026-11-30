"""Nothing replaces a construct with unsaved edits without asking first.

Every way the construct on screen can be taken away is tried while it has an
unsaved edit (the topology toggled), and each time the question is first
*refused* — the construct, its edit and the library must be exactly as they
were — and then, where it matters, accepted:

1. A sample button, refused then accepted. With nothing edited, a sample
   replaces the construct without a question at all.
2. A file through the Open button.
3. A file that can't be read: no question (nothing would replace anything),
   an error, and the edits still there.
4. Opening a construct from the library.
5. Restoring a revision from History — refused, the library must not have
   changed either.
6. Home, refused then accepted.

The question is the browser's own confirm(); Playwright answers it.

    uv run --no-project --with playwright python drive31.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, sys, tempfile
from playwright.async_api import async_playwright

OUT = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PUC19 = os.path.join(ROOT, "samples", "pUC19.gb")


async def main():
    res = {}
    asked = []
    answer = {"accept": False}

    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        async def on_dialog(d):
            asked.append(d.message)
            await (d.accept() if answer["accept"] else d.dismiss())
        pg.on("dialog", lambda d: asyncio.ensure_future(on_dialog(d)))

        async def title():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def edit():
            await pg.locator(".seqinfo .topology").click()
            await pg.wait_for_timeout(400)

        async def sample(name):
            await pg.get_by_role("banner").get_by_role("button", name=name).click()
            await pg.wait_for_timeout(700)

        async def library_rows():
            return [" ".join((await r.locator("td.name").inner_text()).split())
                    for r in await pg.locator(".library-list tbody tr").all()]

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)

        # ---- 1. a sample ------------------------------------------------
        n = len(asked)
        await sample("pBR322")  # nothing edited: no question
        res["clean_no_question"] = len(asked) == n

        await edit()
        res["edited"] = await title()
        await sample("pUC19")
        res["sample_question"] = asked[-1] if len(asked) > n else None
        res["sample_refused_kept"] = await title()

        answer["accept"] = True
        await sample("pUC19")
        res["sample_accepted"] = await title()
        answer["accept"] = False

        # ---- 2. a file through the Open button ---------------------------
        await sample("pBR322")  # pUC19 was clean, so no question
        await edit()
        n = len(asked)
        # Open, not the "+" beside it: this check is about replacing the
        # construct on screen, which is the act that has to ask first.
        await pg.get_by_role("banner").locator(".open-file input[type=file]").set_input_files(PUC19)
        await pg.wait_for_timeout(800)
        res["file_asked"] = len(asked) > n
        res["file_refused_kept"] = await title()

        # ---- 3. a file that can't be read --------------------------------
        junk = os.path.join(tempfile.mkdtemp(prefix="ori-drive31-"), "notes.txt")
        with open(junk, "w", encoding="utf-8") as f:
            f.write("Meeting notes: order more competent cells.\n")
        n = len(asked)
        await pg.get_by_role("banner").locator(".open-file input[type=file]").set_input_files(junk)
        await pg.wait_for_timeout(800)
        res["junk_no_question"] = len(asked) == n
        res["junk_error"] = await pg.locator(".error").count() == 1
        res["junk_kept"] = await title()

        # ---- 4. opening from the library ---------------------------------
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Add the one on screen").click()  # the edited pBR322
        await pg.wait_for_timeout(500)
        # pUC19 into the library too, by way of a clean visit.
        answer["accept"] = True
        await sample("pUC19")
        answer["accept"] = False
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(500)
        await edit()
        res["library_before"] = await library_rows()
        n = len(asked)
        row = pg.locator(".library-list tbody tr", has_text="SYNPBR322")
        await row.locator("td.name").click()
        await pg.wait_for_timeout(700)
        res["library_asked"] = asked[-1] if len(asked) > n else None
        res["library_refused_kept"] = await title()

        # ---- 5. restoring a revision -------------------------------------
        await pg.locator(".view-switch button", has_text="History").click()
        await pg.wait_for_timeout(300)
        n = len(asked)
        await pg.locator(".history-list .rev").last.locator("button").click()
        await pg.wait_for_timeout(700)
        res["restore_asked"] = len(asked) > n
        res["restore_refused_kept"] = await title()
        res["restore_refused_history"] = await pg.locator(".history-list .rev").count()
        await pg.locator(".view-switch button", has_text="Constructs").click()
        await pg.wait_for_timeout(300)
        res["library_after_refusals"] = await library_rows()

        # ---- 6. home --------------------------------------------------
        n = len(asked)
        await pg.get_by_role("button", name="Home", exact=True).click()
        await pg.wait_for_timeout(600)
        res["home_question"] = asked[-1] if len(asked) > n else None
        res["home_refused_kept"] = await title()
        answer["accept"] = True
        await pg.get_by_role("button", name="Home", exact=True).click()
        await pg.wait_for_timeout(600)
        res["home_accepted_welcome"] = await pg.locator(".welcome h1").count() == 1

        await pg.screenshot(path=f"{OUT}/31-end.png")
        res["errors"] = [e for e in errors if "notes.txt" not in e]
        await b.close()

    print(json.dumps(res, indent=1))
    edited = res["edited"]
    checks = {
        "nothing edited: a sample replaces it without asking": res["clean_no_question"],
        "the edit shows": "●" in edited and "linear" in edited,
        "sample: asks, naming both": bool(res["sample_question"]) and "SYNPUC19CV" in res["sample_question"]
            and "SYNPBR322" in res["sample_question"],
        "sample: refusing keeps the construct and its edit": res["sample_refused_kept"] == edited,
        "sample: accepting replaces it": res["sample_accepted"].startswith("SYNPUC19CV"),
        "Open: asks, and refusing keeps it": res["file_asked"] and res["file_refused_kept"] == edited,
        "an unreadable file: no question, an error, edits kept": res["junk_no_question"] and res["junk_error"]
            and res["junk_kept"] == edited,
        "library: asks, and refusing keeps it": bool(res["library_asked"]) and "SYNPUC19CV" in res["library_refused_kept"]
            and "●" in res["library_refused_kept"],
        "restore: asks, refusing keeps the screen": res["restore_asked"] and "●" in res["restore_refused_kept"],
        "restore: refusing leaves the library as it was": res["library_after_refusals"] == res["library_before"],
        "home: asks, refusing keeps it": bool(res["home_question"]) and "●" in res["home_refused_kept"],
        "home: accepting goes home": res["home_accepted_welcome"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
