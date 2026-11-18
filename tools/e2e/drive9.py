"""Protein tolerance strip: turn the model on, check it scores the CDSs.

Downloads ~37 MB of model the first time the browser context runs, and each
launch starts with an empty cache, so this script is slow (a minute or two)
compared with the others. Nothing else here touches the network.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        pg = await b.new_page(viewport={"width": 1600, "height": 1100})
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(1500)
        out = {"off_by_default": await pg.locator(".aa-cell").count() == 0}

        await pg.get_by_role("button", name="Show which residues are conserved").click()
        await pg.wait_for_selector(".legend", timeout=300000)
        await pg.wait_for_function("document.querySelectorAll('.aa-cell').length > 0", timeout=300000)
        await pg.wait_for_timeout(9000)

        # One block per residue of each CDS: tet 396 + bla 286 + ROP 63.
        out["cells"] = await pg.locator(".aa-cell").count()

        async def alpha(label):
            el = pg.locator(f'.aa-cell[title^="{label} "]').first
            if await el.count() == 0:
                return None
            css = await el.evaluate("e => getComputedStyle(e).backgroundColor")
            return round(float(css.rsplit("/", 1)[-1].strip(" )")), 2) if "/" in css else 1.0

        # Beta-lactamase's catalytic machinery: the SXXK serine, the SDN loop
        # and the KSG motif. The model is told nothing about the protein, so
        # these coming back near-opaque is the whole feature working.
        out["catalytic"] = {k: await alpha(k) for k in ("S68", "S128", "D129", "N130", "K232")}
        # A position today's domestication mutates silently: the model is
        # unsure here, which is what makes a non-silent rescue arguable.
        out["loose_G239"] = await alpha("G239")
        out["tip_S68"] = await pg.locator('.aa-cell[title^="S68 "]').first.get_attribute("title")

        # Selecting a feature still works with the strip in the way.
        await pg.locator('.aa-cell[title^="S68 "]').first.click()
        await pg.wait_for_timeout(400)
        out["click_through"] = (await pg.locator(".details-head h2").inner_text()).strip()

        await pg.screenshot(path=f"{OUT}/9-strip.png")
        out["errors"] = errors[:5]
        print(json.dumps(out, indent=1))
        await b.close()

asyncio.run(main())
