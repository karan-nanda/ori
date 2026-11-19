"""A notice that is only a receipt goes by itself; one that matters waits.

The bar under the map used to stay until it was dismissed, so the receipt for
something you did and watched happen sat there taking up the room where the
next thing was about to be said.

Most notices are receipts: the map already shows what they report. Two kinds
are not, and those still wait to be read — one saying annotations were removed
or trimmed, because that is a consequence you cannot see in what is left, and
one saying Ori refused, because nothing happened and the reason is the whole
message. Both halves are checked here: a bar that simply always vanished would
pass the first on its own.

    uv run --no-project --with playwright python drive39.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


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

        async def card():
            if not await pg.locator(".details h2").count():
                return None
            head = await pg.locator(".details h2").inner_text()
            sub = await pg.locator(".details .muted").first.inner_text()
            return " ".join((head + " · " + sub).split())

        async def pick_feature(name):
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(300)
            await pg.locator("tr", has_text=name).first.click()
            await pg.wait_for_timeout(600)
            return await card()

        # 1. A receipt: nothing changed and the clipboard is the result. The
        #    copy that writes one is the Edit menu's, not the card's button.
        res["selected"] = await pick_feature("ROP protein")
        await pg.locator(".menu-title", has_text="Edit").click()
        await pg.wait_for_timeout(200)
        await pg.locator(".menu-item", has_text="Copy the selected bases").first.click()
        await pg.wait_for_timeout(600)
        res["receipt"] = await pg.locator(".notice span").inner_text()
        res["receipt_up"] = await pg.locator(".notice").count()
        await pg.wait_for_timeout(10500)
        res["receipt_gone"] = await pg.locator(".notice").count() == 0

        # 2. A notice reporting lost annotations waits. The feature is picked
        #    from the list rather than dragged for, so the bases deleted are
        #    exactly one feature's and it is certainly removed.
        res["to_delete"] = await pick_feature("ROP protein")
        if not await pg.locator(".editbox button.danger").count():
            await pg.get_by_role("button", name="✎ Edit").click()
            await pg.wait_for_timeout(250)
        await pg.locator(".editbox button.danger").first.click()
        await pg.wait_for_timeout(700)
        res["consequence"] = await pg.locator(".notice span").inner_text()
        await pg.wait_for_timeout(10500)
        res["consequence_still_up"] = await pg.locator(".notice").count()
        res["consequence_after_wait"] = (
            await pg.locator(".notice span").inner_text() if res["consequence_still_up"] else None
        )
        await pg.screenshot(path=f"{OUT}/39-notice-stays.png")

        # 3. And it still goes when dismissed by hand.
        if await pg.locator(".notice").count():
            await pg.locator(".notice button").last.click()
            await pg.wait_for_timeout(400)
        res["dismissed"] = await pg.locator(".notice").count() == 0

        # 4. A refusal waits too: it is the whole of what happened.
        await pg.locator(".menu-title", has_text="Edit").click()
        await pg.wait_for_timeout(200)
        await pg.locator(".menu-item", has_text="Select the whole molecule").first.click()
        await pg.wait_for_timeout(500)
        if not await pg.locator(".editbox button.danger").count():
            await pg.get_by_role("button", name="✎ Edit").click()
            await pg.wait_for_timeout(250)
        await pg.locator(".editbox button.danger").first.click()
        await pg.wait_for_timeout(700)
        res["refusal"] = await pg.locator(".notice span").inner_text() if await pg.locator(".notice").count() else None
        await pg.wait_for_timeout(10500)
        res["refusal_still_up"] = await pg.locator(".notice").count()

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))
    checks = {
        "a feature was selected to copy": "ROP" in (res["selected"] or ""),
        "copying writes a receipt": res["receipt_up"] == 1 and "Copied" in res["receipt"],
        "and the receipt goes by itself": res["receipt_gone"],
        "deleting a feature reports it removed": "removed" in res["consequence"],
        "that notice waits instead of going": res["consequence_still_up"] == 1,
        "and it is still the same notice": res["consequence_after_wait"] == res["consequence"],
        "dismissing it by hand still works": res["dismissed"],
        "a refusal is shown": (res["refusal"] or "").startswith("Couldn't"),
        "and a refusal waits too": res["refusal_still_up"] == 1,
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
