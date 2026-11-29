"""Gateway in the browser, and the plain act of pasting a sequence in.

Two things, because they meet: Gateway reads att sites off the annotations a
file carries, and a pasted sequence has none. The second half of this script
exists because "I just pasted my sequence in" is how most people start, and a
feature that quietly does nothing for them is worse than one that refuses.

What it holds Ori to:

- **A pasted raw sequence actually loads and works.** Not just that the page
  stops showing the welcome screen: the length is right, the map draws, the
  sequence is really there, the tabs still work, and nothing throws.
- **A pasted sequence is told why Gateway cannot help it**, in words naming
  the fix, rather than showing an empty panel or nothing at all.
- **A real supplier's vector is read correctly.** `tools/refs/pDONR221.gb`
  is a real Gateway donor, with `attP1`/`attP2` and `ccdB`. Ori has to find
  its sites in the browser, not only in a unit test.
- **The reaction runs and the product is the right molecule**: the gene
  present, the donor's kanamycin marker present, and the ccdB cassette gone
  — which is the whole of what makes a Gateway plate clean.

    uv run --no-project --with playwright --with biopython python drive58.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, subprocess, sys
from pathlib import Path

from playwright.async_api import async_playwright

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1])
REFS = HERE.parent / "refs"

# A plain stretch of bases, the way somebody pastes one: no header, no
# annotations, mixed case and wrapped lines, because that is what comes off a
# supplier's web page.
PASTED = """atgagtaaaggagaagaacttttcactggagttgtcccaattcttgttgaattagatggt
GATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGA
aaacttacccttaaatttatttgcactactggaaaactacctgttccatggccaacactt
GTCACTACTTTCTCTTATGGTGTTCAATGCTTTTCAAGATACCCAGATCATATGAAACGG"""


async def main():
    res = {}
    subprocess.run(
        [sys.executable, str(HERE / "mkgateway.py"), str(OUT)], cwd=str(HERE), check=True
    )
    partner = OUT / "pEXP_myGene.gb"

    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        async def seqinfo():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        # ---- 1. Somebody pastes a sequence in ---------------------------
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome textarea", timeout=60000)
        await pg.locator(".welcome textarea").fill(PASTED)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_timeout(1500)

        res["pasted_title"] = await seqinfo()
        res["pasted_map_drawn"] = await pg.locator("svg").count() > 0
        # The bases really arrived, in order and upper-cased, not just a
        # length that happens to match.
        clean = re.sub(r"[^A-Za-z]", "", PASTED).upper()
        res["pasted_len_expected"] = len(clean)
        shown = await pg.evaluate(
            """() => [...document.querySelectorAll('.seqrow .top, .dna')]
                 .map(e => e.textContent).join('').replace(/[^A-Za-z]/g, '').toUpperCase()"""
        )
        res["pasted_first_40_on_screen"] = shown[:40]
        res["pasted_starts_right"] = shown.startswith(clean[:40]) if shown else False

        # The tabs still work on a pasted molecule: a sequence with no
        # annotations has broken panels before.
        tab_errors = []
        for tab in ("Features", "Find", "Enzymes", "Primers", "Digest", "Assembly"):
            try:
                await pg.get_by_role("button", name=tab, exact=True).click()
                await pg.wait_for_timeout(350)
            except Exception as e:  # noqa: BLE001
                tab_errors.append(f"{tab}: {e}")
        res["tab_errors"] = tab_errors

        # ---- 2. What Gateway says to a pasted sequence ------------------
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)
        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel input[type=file]").set_input_files(str(partner))
        await pg.wait_for_timeout(1400)
        body = " ".join((await pg.locator(".panel").inner_text()).split())
        res["pasted_gateway_message"] = "att site" in body and "bare bases" in body

        # ---- 3. A real donor vector -------------------------------------
        # pDONR221 becomes the molecule on screen; the attB partner stays
        # the donor file, so the two are a BP reaction.
        await pg.locator(".toolbar input[type=file], input[type=file]").first.set_input_files(
            str(REFS / "pDONR221.gb")
        )
        await pg.wait_for_timeout(1800)
        res["donor_title"] = await seqinfo()

        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)
        if await pg.locator(".file-fragment:not([open]) summary").count():
            await pg.locator(".file-fragment summary").click()
            await pg.wait_for_timeout(300)
        if not await pg.locator(".gw-verdict").count():
            await pg.locator(".panel input[type=file]").set_input_files(str(partner))
            await pg.wait_for_timeout(1500)

        body = " ".join((await pg.locator(".panel").inner_text()).split())
        res["sites_line"] = next(
            (ln for ln in body.split(" · ") if "attP1" in ln or "attB1" in ln), ""
        )
        res["saw_attP"] = "attP1" in body and "attP2" in body
        res["saw_attB"] = "attB1" in body and "attB2" in body
        res["verdict"] = (
            " ".join((await pg.locator(".gw-verdict").inner_text()).split())
            if await pg.locator(".gw-verdict").count()
            else ""
        )
        res["warnings"] = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel p.warn')].map(p => p.textContent.trim())"
        )
        await pg.screenshot(path=f"{OUT}/58-gateway.png")

        # ---- 4. Build it and look at the molecule -----------------------
        built = False
        if await pg.locator(".gw-verdict").count():
            btn = pg.get_by_role("button", name="Build").last
            await btn.scroll_into_view_if_needed()
            await btn.click()
            await pg.wait_for_timeout(1800)
            built = True
        res["built"] = built
        if built:
            res["product"] = await seqinfo()
            res["notice"] = (
                " ".join((await pg.locator(".notice span").inner_text()).split())
                if await pg.locator(".notice").count()
                else ""
            )
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(700)
            res["features"] = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            await pg.screenshot(path=f"{OUT}/58-product.png")

        await b.close()

    bad = []
    if errors:
        bad.append(f"console errors: {errors[:3]}")

    # --- the pasted sequence has to actually work ---
    n = res["pasted_len_expected"]
    if f"{n} bp" not in res["pasted_title"]:
        bad.append(f"a pasted {n} bp sequence loaded as {res['pasted_title']!r}")
    if not res["pasted_map_drawn"]:
        bad.append("a pasted sequence drew no map")
    if not res["pasted_starts_right"]:
        bad.append(
            f"the pasted bases are not on screen in order: saw {res['pasted_first_40_on_screen']!r}"
        )
    if res["tab_errors"]:
        bad.append(f"tabs broke on a pasted sequence: {res['tab_errors']}")
    if not res["pasted_gateway_message"]:
        bad.append("Gateway did not tell a pasted sequence why it cannot help, or how to fix it")

    # --- the real vector ---
    if "4,762 bp" not in res["donor_title"] and "4762 bp" not in res["donor_title"]:
        bad.append(f"pDONR221 did not load as 4762 bp: {res['donor_title']!r}")
    if not res["saw_attP"]:
        bad.append("the panel did not name pDONR221's attP1 and attP2")
    if not res["saw_attB"]:
        bad.append("the panel did not name the partner's attB1 and attB2")
    if not res["verdict"]:
        bad.append("no verdict for a BP reaction between two molecules that should react")
    elif "BP reaction" not in res["verdict"]:
        bad.append(f"attB against attP should be a BP reaction: {res['verdict']!r}")
    if res["warnings"]:
        bad.append(f"a textbook BP against a real donor should warn about nothing: {res['warnings']}")

    # --- the molecule that came out ---
    if res.get("built"):
        names = " ".join(res.get("features", []))
        if "myGene" not in names:
            bad.append(f"the gene did not come across: {res.get('features', [])[:6]}")
        if "kanR" not in names:
            bad.append("the product is not on pDONR221's own kanamycin backbone")
        if "ccdB" in names:
            bad.append("the ccdB cassette survived onto the product — nothing would grow")
        if "attL1" not in names or "attL2" not in names:
            bad.append(f"BP should leave attL sites on the entry clone: {res.get('features', [])[:6]}")
        if "attP1" in names:
            bad.append("an att site that recombined is still labelled attP1 on the product")
    else:
        bad.append("nothing was built, so the product was never checked")

    print(json.dumps(res, indent=1)[:2600])
    if bad:
        print("FAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("OK gateway: a real donor, a BP reaction, and a pasted sequence told why it cannot play")


asyncio.run(main())
