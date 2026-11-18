"""The conserved strip on a pasted sequence, and the ways home.

A pasted gene has no CDS annotated, so the sequence view had no translation row
and "show which residues are conserved" drew nothing at all. The frames Ori
infers for domestication are translated here too, with the strip under them.

Also checks the two ways back to the start screen — the wordmark and the home
button — including that neither throws away unsaved edits without asking.

Slow: the first run downloads ~37 MB of model.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

import mkorf

OUT = sys.argv[1]
SEQ = mkorf.build()


async def base_xy(pg, row, col):
    """Screen point at the middle of base `col` of sequence row `row`.

    Same helper as drive4.py, copied rather than imported: these scripts run
    their own `main()` at import, so importing one from another would run it.
    """
    return await pg.evaluate("""([row, col]) => {
        const r = document.getElementById('seq-row-' + row).querySelector('.dna').getBoundingClientRect();
        const cw = parseFloat(getComputedStyle(document.querySelector('.seqview')).getPropertyValue('--cw'));
        return [r.left + (col + 0.5) * cw, r.top + 5];
    }""", [row, col])


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/")
        res = {"brand_is_plain_at_home": await pg.locator("button.brand").count() == 0}

        await pg.locator(".paste textarea").fill(SEQ)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_selector(".seq-row, .aa", timeout=30000)
        await pg.wait_for_timeout(800)

        # The translation row is there without a single annotation, drawn as an
        # ORF and naming the ORF it came from when clicked.
        aa = pg.locator(".aa").first
        res["aa_rows"] = await pg.locator(".aa").count()
        res["aa_text"] = (await aa.inner_text())[:40]
        style = (await aa.get_attribute("style") or "").lower()
        # ORF_COLOR in seqview.rs; browsers keep the hex here, but accept the
        # computed rgb form too rather than pin the test to that.
        res["aa_style"] = style
        res["aa_is_orf_coloured"] = "#8b8fb0" in style or "139, 143, 176" in style
        res["aa_key"] = await aa.get_attribute("data-key")
        res["key_is_an_orf"] = bool(re.fullmatch(r"o0-456-f", res["aa_key"] or ""))
        await aa.click()
        await pg.wait_for_timeout(400)
        res["clicked_detail"] = " ".join((await pg.locator(".details, .detail").first.inner_text()).split())[:120]
        await pg.screenshot(path=f"{OUT}/80-translated.png", full_page=True)

        # Now the strip: off until asked for, then one block per codon.
        res["strip_before"] = await pg.locator(".aa-cell").count()
        await pg.get_by_role("button", name="Show which residues are conserved").click()
        await pg.wait_for_selector(".aa-cell", timeout=420000)
        await pg.wait_for_timeout(3000)
        cells = pg.locator(".aa-cell")
        res["strip_cells"] = await cells.count()
        res["cell_titles"] = [await cells.nth(i).get_attribute("title") for i in range(3)]
        res["titles_name_a_residue"] = all(
            re.match(r"[A-Z]\d+ — ", t or "") for t in res["cell_titles"]
        )
        res["legend"] = " ".join((await pg.locator(".legend").first.inner_text()).split())
        await pg.screenshot(path=f"{OUT}/81-strip.png", full_page=True)

        # Home: the button, from a clean sequence.
        res["home_button"] = await pg.get_by_role("button", name="Home").count()
        await pg.get_by_role("button", name="Home").first.click()
        await pg.wait_for_timeout(600)
        res["home_by_button"] = await pg.locator(".welcome").count() == 1

        # And the wordmark — this time with an unsaved edit in the way, which
        # it must not throw away without asking.
        await pg.locator(".paste textarea").fill(SEQ)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_selector(".aa", timeout=30000)
        await pg.wait_for_timeout(500)
        # Raw mouse clicks need the sequence view on screen, as in drive4.
        await pg.evaluate("document.querySelector('.seqview').scrollIntoView()")
        await pg.wait_for_timeout(300)
        x, y = await base_xy(pg, 0, 5)
        await pg.mouse.click(x, y)
        await pg.wait_for_timeout(400)
        # The edit box is behind the details panel's Edit button, as in drive4.
        await pg.get_by_role("button", name="✎ Edit").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".editbox button", has_text="Flip").first.click()
        await pg.wait_for_timeout(500)
        res["dirty_before"] = await pg.locator(".dirty").count() == 1
        res["brand_is_a_button"] = await pg.locator("button.brand").count() == 1

        dismiss = lambda d: asyncio.ensure_future(d.dismiss())
        pg.on("dialog", dismiss)
        await pg.locator("button.brand").click()
        await pg.wait_for_timeout(800)
        res["asked_before_discarding"] = await pg.locator(".welcome").count() == 0
        pg.remove_listener("dialog", dismiss)

        pg.on("dialog", lambda d: asyncio.ensure_future(d.accept()))
        await pg.locator("button.brand").click()
        await pg.wait_for_timeout(800)
        res["home_by_wordmark"] = await pg.locator(".welcome").count() == 1
        # Home means home: nothing is left over for the next sequence.
        res["no_sequence_left"] = await pg.locator(".aa").count() == 0
        await pg.screenshot(path=f"{OUT}/82-home.png", full_page=True)

        print(json.dumps(res | {"errors": errors[:5]}, indent=1, ensure_ascii=False))
        await b.close()


asyncio.run(main())
