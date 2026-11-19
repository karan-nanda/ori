"""After a Delete, the cursor is left where the bases were.

Deleting used to clear the selection outright, so the commonest edit of all —
take these bases out, put those bases in — threw away the one piece of state
the second half needed. You deleted, and then had to find the join again by
eye to select something next to it.

A cursor is not a selection of zero bases, and the difference is the point of
this check: `resolve` gives it no region, so nothing that reads a selection as
DNA can be handed an empty one. What it offers instead is the single thing a
point can do, which is take an insertion — checked here by typing into it and
confirming the bases land exactly at the join.

Also checks the caret is actually drawn (a cursor nobody can see is not a
cursor), that Escape puts it away, and that a deletion at the very end of a
circle comes round to base 1 rather than sitting one past the end.

    uv run --no-project --with playwright python drive37.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, math, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]
CX, CY, R = 500.0, 380.0, 185.0
TO_SCREEN = """([x, y]) => { const g = document.querySelector('g.zoom-layer'); const m = g.getScreenCTM();
  return [x * m.a + y * m.c + m.e, x * m.b + y * m.d + m.f]; }"""


def ring_pt(bp, n, r=R + 14):
    a = 2 * math.pi * bp / n - math.pi / 2
    return [CX + r * math.cos(a), CY + r * math.sin(a)]


async def drag_select(pg, n, a, b, steps=25):
    await pg.locator("svg.map").scroll_into_view_if_needed()
    await pg.wait_for_timeout(120)
    x, y = await pg.evaluate(TO_SCREEN, ring_pt(a, n))
    await pg.mouse.move(x, y); await pg.mouse.down()
    for i in range(1, steps + 1):
        x, y = await pg.evaluate(TO_SCREEN, ring_pt(a + (b - a) * i / steps, n))
        await pg.mouse.move(x, y); await pg.wait_for_timeout(8)
    await pg.mouse.up(); await pg.wait_for_timeout(250)


async def delete_selection(pg):
    """Open the edit box if it isn't already, and press Delete."""
    if not await pg.locator(".editbox button.danger").count():
        await pg.get_by_role("button", name="✎ Edit").click()
        await pg.wait_for_timeout(250)
    await pg.locator(".editbox button.danger").first.click()
    await pg.wait_for_timeout(500)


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
        await pg.wait_for_timeout(800)
        n = 4361

        async def bp():
            # The number in front of "bp", not every digit on the line: the
            # construct is called pBR322, and its name is full of them.
            txt = await pg.locator(".seqinfo").inner_text()
            return int(re.search(r"([\d,]+)\s*bp", txt).group(1).replace(",", ""))

        async def card():
            if not await pg.locator(".details h2").count():
                return None
            head = await pg.locator(".details h2").inner_text()
            sub = await pg.locator(".details .muted").first.inner_text()
            return " ".join((head + " · " + sub).split())

        res["start_bp"] = await bp()

        # 1. Select a stretch and delete it: the bases go, and the cursor is
        #    left at the join, where they began. The drag is aimed at 600..700
        #    but a ring drag lands within a base or two, so what is expected
        #    below is read back off the selection rather than assumed — the
        #    claim is where the cursor goes, not where the pointer went.
        await drag_select(pg, n, 600, 700)
        res["selected_card"] = await card()
        sel = re.search(r"(\d+)\.\.(\d+) . (\d+) bp", res["selected_card"])
        first, last, width = int(sel[1]), int(sel[2]), int(sel[3])
        res["selected"] = [first, last, width]
        await delete_selection(pg)
        res["after_delete_bp"] = await bp()
        res["cursor_card"] = await card()
        res["caret_drawn"] = await pg.locator(".seq-caret").count()
        res["seq_head"] = " ".join((await pg.locator(".seqview-head .muted").first.inner_text()).split())
        # No wedge for a cursor: it covers no bases, so there is nothing to
        # shade. A stale wedge from the deleted region would be a lie.
        res["wedge_paths"] = await pg.locator("svg.map path.wedge").count()
        await pg.screenshot(path=f"{OUT}/37-cursor-after-delete.png")

        # 2. The one thing a point can do: take an insertion, with no
        #    selecting first. The bases must land at the join.
        await pg.locator(".details textarea.bases").fill("gaattc")
        await pg.wait_for_timeout(200)
        await pg.locator(".details .edit-buttons button").first.click()
        await pg.wait_for_timeout(500)
        res["after_insert_bp"] = await bp()
        res["insert_notice"] = await pg.locator(".notice span").inner_text()
        res["insert_card"] = await card()
        # The inserted site is where the cursor was, which is what makes the
        # cursor worth keeping: EcoRI does not cut pBR322, so a site at 601
        # can only have come from this insertion.
        await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_timeout(400)
        res["ecori_row"] = " ".join((await pg.locator("tr", has_text="EcoRI").first.inner_text()).split())

        # 3. Escape puts the cursor away, the same key that clears a selection.
        await drag_select(pg, n, 2000, 2100)
        await delete_selection(pg)
        res["cursor_again"] = await card()
        await pg.locator("body").click(position={"x": 5, "y": 5})
        await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(400)
        res["after_escape"] = await card()
        res["caret_after_escape"] = await pg.locator(".seq-caret").count()

        # 4. Deleting the last bases of a circle. There is no "after the end"
        #    on a ring, so the cursor comes round to base 1.
        end = await bp()
        await drag_select(pg, end, end - 50, end)
        await delete_selection(pg)
        res["end_delete_card"] = await card()
        await pg.screenshot(path=f"{OUT}/37-cursor-at-origin.png")

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))
    checks = {
        "deleting takes the bases out": res["after_delete_bp"] == res["start_bp"] - res["selected"][2],
        "and leaves a cursor at the join": res["cursor_card"] == f"Cursor · before base {res['selected'][0]} · nothing selected",
        "the caret is drawn in the sequence view": res["caret_drawn"] >= 1,
        "the sequence view names the cursor": f"cursor before base {res['selected'][0]}" in res["seq_head"],
        "a cursor shades no bases on the map": res["wedge_paths"] == 0,
        "typing into the cursor inserts there": res["after_insert_bp"] == res["after_delete_bp"] + 6,
        "the notice says where it went": f"before base {res['selected'][0]}" in res["insert_notice"],
        "the inserted bases are what is now selected": "Inserted" in (res["insert_card"] or ""),
        "the site really is at the join": str(res["selected"][0]) in res["ecori_row"],
        "a second delete leaves a cursor too": (res["cursor_again"] or "").startswith("Cursor"),
        "Escape puts the cursor away": res["after_escape"] is None,
        "and the caret goes with it": res["caret_after_escape"] == 0,
        "a cursor past the end of a circle is base 1": res["end_delete_card"] == "Cursor · before base 1 · nothing selected",
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
