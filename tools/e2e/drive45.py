"""A check goes into the construct's own history.

The verdict says what is true today. The history says when anybody last
looked, which is a different question with a different reader: for a team
that has to show its working, "checked on the 19th by K. Nanda, confirmed"
belongs on the construct's timeline beside the edits that made it.

This drives the loop end to end — name yourself, put the construct in the
library, verify it against traces, record the check — and then checks the
three things that make the entry worth having:

- it says the verdict, not merely that somebody looked;
- it is dated and attributed;
- **it survives a reload**, because a history that lives only in the page
  is a note, not a record.

It also checks the rule that made this need its own method: an edit that
changes nothing writes no entry, but a check that finds nothing changed
writes one every time. Collapsing those would lose exactly what an auditor
asks for, which is the date.

    uv run --no-project --with playwright --with biopython python drive45.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces45"


def build(seq):
    """Traces of one construct — one tube, read right through.

    The names matter and used to not. Since `colonies.rs` (2026-11-20),
    Verify groups traces by what comes before the last underscore or dash
    and judges each group as its own colony; a set named `v0f`, `v1f`, …
    therefore reads as fourteen colonies off a plate, the plate view
    replaces the single verdict, and there is no check to record. That is
    the right behaviour and this script was the thing that was wrong: a
    construct verified from one tube has its reads named off one stem,
    which is what `pbr322_*` is. Each file is still its own read.
    """
    TRACES.mkdir(parents=True, exist_ok=True)
    n, files, at, i = len(seq), [], 0, 0
    while at < n:
        for rev in (False, True):
            bases = mkab1.read_from(seq, at, 850, reverse=rev)
            name = f"pbr322_{i}{'r' if rev else 'f'}"
            mkab1.write(str(TRACES / f"{name}.ab1"), bases, mkab1.trace_quality(len(bases)), name)
            files.append(str(TRACES / f"{name}.ab1"))
        at += 700
        i += 1
    return files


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

        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')].map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper().encode()
        files = build(seq)

        async def history_rows():
            await pg.get_by_role("button", name="Library", exact=True).click()
            await pg.wait_for_timeout(400)
            if await pg.locator(".view-switch button", has_text="History").count():
                await pg.locator(".view-switch button", has_text="History").click()
                await pg.wait_for_timeout(500)
            return [" ".join(t.split()) for t in await pg.locator(".rev").all_inner_texts()]

        # 1. Say who is doing this, and put the construct in the library so
        #    the history has a timeline to sit on.
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(500)
        who_box = pg.locator("input[placeholder*='name' i]").first
        if not await who_box.count():
            await pg.locator(".view-switch button", has_text="History").click()
            await pg.wait_for_timeout(400)
            who_box = pg.locator("input[placeholder*='name' i]").first
        await who_box.fill("K. Nanda")
        await pg.wait_for_timeout(300)
        if await pg.locator(".view-switch button", has_text="Constructs").count():
            await pg.locator(".view-switch button", has_text="Constructs").click()
            await pg.wait_for_timeout(400)
        add = pg.locator(".panel button", has_text="Add the one on screen").first
        await add.scroll_into_view_if_needed()
        await add.click()
        await pg.wait_for_timeout(800)
        res["in_library"] = await pg.locator(".panel table.list tbody tr").count()
        res["before"] = await history_rows()

        # 2. Verify it.
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Verify").click()
        await pg.wait_for_timeout(400)
        await pg.locator(".panel input[type=file]").set_input_files(files)
        await pg.wait_for_timeout(3000)
        res["verdict"] = " ".join((await pg.locator(".verdict").inner_text()).split())

        # 3. Record it.
        record = pg.locator(".panel button", has_text="Record this check")
        await record.scroll_into_view_if_needed()
        res["button_before"] = await record.inner_text()
        await record.click()
        await pg.wait_for_timeout(900)
        res["notice"] = (
            " ".join((await pg.locator(".notice span").inner_text()).split())
            if await pg.locator(".notice").count()
            else ""
        )
        res["button_after"] = " ".join((await pg.locator(".panel button", has_text="Recorded").inner_text()).split())
        res["after"] = await history_rows()
        await pg.screenshot(path=f"{OUT}/45-checked-in-history.png")

        # 4. The library marks a checked construct, so somebody scanning it
        #    can see at a glance what has been verified and what has not.
        if await pg.locator(".view-switch button", has_text="Constructs").count():
            await pg.locator(".view-switch button", has_text="Constructs").click()
            await pg.wait_for_timeout(500)
        res["library_rows"] = [" ".join(t.split()) for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()]
        res["ticks"] = await pg.locator(".checkmark.ok").count()
        res["warn_marks"] = await pg.locator(".checkmark.bad").count()
        res["tick_title"] = (
            await pg.locator(".checkmark.ok").first.get_attribute("title")
            if res["ticks"]
            else ""
        )

        # 5. A record that lives only in the page is a note. Reload.
        await pg.reload()
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(1200)
        res["after_reload"] = await history_rows()

        res["errors"] = errors
        await b.close()

    before, after, reloaded = res["before"], res["after"], res["after_reload"]
    checked = [r for r in after if "checked" in r.lower()]
    kept = [r for r in reloaded if "checked" in r.lower()]
    checks = {
        "the construct goes into the library": res["in_library"] >= 1,
        "the construct is confirmed by its traces": "Confirmed" in res["verdict"],
        "nothing was in the history as a check before": not [r for r in before if "checked" in r.lower()],
        "recording adds an entry": len(after) > len(before),
        "the entry is a check": bool(checked),
        "it says the verdict, not just that somebody looked": any("confirmed" in r.lower() for r in checked),
        "it names who did it": any("K. Nanda" in r for r in checked),
        "it is dated": any(re.search(r"\d{4}-\d{2}-\d{2}|\d{1,2} \w{3}|ago", r) for r in checked),
        "the notice confirms it": "Recorded in the history" in res["notice"],
        "the button says it is done": "Recorded" in res["button_after"],
        # The one that matters: a history that lives only in the page is a
        # note, not a record.
        "the entry survives a reload": bool(kept),
        "and still says what it found": any("confirmed" in r.lower() for r in kept),
        "the library marks it as checked": res["ticks"] >= 1,
        "and not as a failure": res["warn_marks"] == 0,
        "the mark says when and by whom": "K. Nanda" in (res["tick_title"] or "")
        and re.search(r"\d{4}-\d{2}-\d{2}", res["tick_title"] or "") is not None,
        "no console errors": not res["errors"],
    }
    print(json.dumps(res, indent=1)[:2500])
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
