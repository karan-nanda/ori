"""Capture the README's screenshots from the running app.

The README shows the real thing or it shows nothing: every image here is
taken by driving the app the way the docs describe it, so a screenshot
cannot drift from what Ori does without this script failing first.

It writes into `docs/screenshots/`, which is tracked — unlike everything
else this directory produces.

    uv run --no-project --with playwright python shots.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, sys
from pathlib import Path

from playwright.async_api import async_playwright

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / "docs" / "screenshots"
SAMPLES = ROOT / "samples"


async def main():
    OUT.mkdir(parents=True, exist_ok=True)
    took = []
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1500, "height": 940}, device_scale_factor=2)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))

        async def shot(name):
            await pg.screenshot(path=str(OUT / name))
            took.append(name)

        # ---- 1. The map, which is the first thing anybody sees ----------
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(1500)
        await shot("map.png")

        # ---- 2. A verdict: the thing Ori does that a picture cannot -----
        # Restriction cloning offers digests that would move a piece, with
        # what the plate will look like beside each one.
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(600)
        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel input[type=file]").set_input_files(str(SAMPLES / "pUC19_M77789.gb"))
        await pg.wait_for_timeout(1400)
        opts = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel select.wide option')].map(o => o.textContent.trim())"
        )
        pick = next((o for o in opts[1:] if " bp " in o), None)
        if pick:
            await pg.locator(".panel select.wide").select_option(label=" ".join(pick.split()))
            await pg.wait_for_timeout(1000)

        # In-Fusion, with its two primers and the warning that comes with
        # opening a vector using a single enzyme.
        sel = pg.locator("select.if-enzyme")
        if await sel.count():
            vals = await pg.evaluate(
                "() => [...document.querySelectorAll('select.if-enzyme option')].map(o => o.value).filter(v => v)"
            )
            if vals:
                await sel.select_option(value=vals[0])
                await pg.wait_for_timeout(900)
                await pg.locator(".if-verdict").scroll_into_view_if_needed()
                await pg.wait_for_timeout(400)
                await shot("infusion.png")

        # ---- 3. A real digest and its gel ------------------------------
        # With no enzymes chosen the panel says so and the gel shows one
        # uncut band, which illustrates nothing. Cut it properly.
        await pg.get_by_role("button", name="Digest", exact=True).click()
        await pg.wait_for_timeout(700)
        for name in ("EcoRI (1)", "HindIII (1)", "BamHI (1)"):
            btn = pg.get_by_role("button", name=name)
            if await btn.count():
                await btn.first.click()
                await pg.wait_for_timeout(250)
        await pg.wait_for_timeout(1000)
        await shot("digest.png")

        await b.close()
    print("wrote:", ", ".join(took))
    if errors:
        print("console errors:", errors[:3])
        sys.exit(1)
    if len(took) < 3:
        print("FAIL only got", took)
        sys.exit(1)


asyncio.run(main())
