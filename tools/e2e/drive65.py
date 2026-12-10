"""Will anything be made? — the expression check, in a real browser.

`ori_core::express` is unit-tested against nine real vectors, and its
sentences are asserted whole in a `reads_as_english` module. What this drives
is the half no unit test can reach: that the card is folded until somebody
asks for it, that the host really is a control rather than a label, that a
line selects the bases it names, and that a file making no claim about
expression is left alone.

- **the fold is closed on arrival**, for the reason written in `details.rs`:
  an always-on card in this pane changes the height of the "nothing selected"
  state, and a click on a base then loses its own selection to the layout
  shift between mousedown and mouseup;
- on pGEX-4T-1, a real expression vector, the answer names the **tac
  promoter and the 46 bases** between it and the GST its label advertises —
  the evidence, not just a verdict;
- **"Show it" and "Show the promoter" select what they name**: the GST CDS is
  720 bases and the tac promoter is 29, read back from the details pane's own
  base counts rather than from the markup;
- **the host is a control**: pBR322's `rop` starts GTG, which is an ordinary
  bacterial start and is not a start a human ribosome uses, so switching the
  dropdown from E. coli to Human turns that part from "worth looking at" into
  "will not be made" — and switching back undoes it;
- **pUC19 is left alone.** Its NCBI record annotates no promoter, so the card
  says this file does not say, and does not invent a complaint;
- `.express-verdict` is **not** `.verdict`: a page-wide selector for *the*
  answer to the question just asked must never find this card as well. One
  new card borrowing that class broke fourteen checks once already;
- and it fits the side pane, which clips rather than scrolls.

    uv run --no-project --with playwright python drive65.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import re
import sys

from playwright.async_api import async_playwright


async def express(pg):
    """What the expression card is saying."""
    return await pg.evaluate(
        """() => {
             const v = document.querySelector('.express-verdict');
             return {
               headline: v ? v.textContent.trim() : null,
               // Inside a closed <details> a card still reports an
               // offsetParent and a non-zero rect, so only checkVisibility
               // answers "is it shown".
               shown: !!v && v.checkVisibility(),
               parts: [...document.querySelectorAll('.express-part')].map(e => ({
                 verdict: e.querySelector('p').textContent.trim(),
                 dead: !!e.querySelector('.express-dead'),
                 lines: [...e.querySelectorAll('p.small-text')].map(p => p.textContent.trim()),
               })),
               // The regression guard for the class lesson: this card must not
               // answer to the selector that means "the verdict".
               verdict_class_count: document.querySelectorAll('.verdict').length,
             };
           }"""
    )


async def counts(pg):
    """The A/C/G/T counts the details pane shows for what is selected."""
    out = {}
    for text in await pg.evaluate(
        "() => [...document.querySelectorAll('.details .stats span')].map(e => e.textContent.trim())"
    ):
        m = re.fullmatch(r"([ACGT])\s+(\d+)", text)
        if m:
            out[m.group(1)] = int(m.group(2))
    return sum(out.values())


async def open_card(pg):
    await pg.locator(".express-fold > summary").click()
    await pg.wait_for_timeout(600)


async def set_host(pg, name):
    """Choose the host in the card's own dropdown."""
    await pg.locator(".express-fold select").first.select_option(name)
    await pg.wait_for_timeout(700)


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1100})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        # ---- a real expression vector ----
        await pg.goto("http://localhost:8080/?sample=pGEX-4T-1")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)

        res["before_opening"] = await express(pg)
        await open_card(pg)
        res["pgex"] = await express(pg)

        # ---- the lines select what they name ----
        gst = pg.locator(".express-part", has_text="glutathione").first
        await gst.get_by_role("button", name="Show it").click()
        await pg.wait_for_timeout(800)
        res["gst_bp"] = await counts(pg)

        await pg.goto("http://localhost:8080/?sample=pGEX-4T-1")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(700)
        await open_card(pg)
        gst = pg.locator(".express-part", has_text="glutathione").first
        await gst.get_by_role("button", name="Show the promoter").click()
        await pg.wait_for_timeout(800)
        res["promoter_bp"] = await counts(pg)

        # ---- the host is a control ----
        await pg.goto("http://localhost:8080/?sample=pBR322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)
        await open_card(pg)
        res["pbr_ecoli"] = await express(pg)
        await set_host(pg, "Human")
        res["pbr_human"] = await express(pg)
        await set_host(pg, "E. coli")
        res["pbr_back"] = await express(pg)

        # ---- a file that makes no claim about expression ----
        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seqinfo", timeout=60000)
        await pg.wait_for_timeout(800)
        await open_card(pg)
        res["puc19"] = await express(pg)

        # ---- and it fits the pane ----
        await pg.goto("http://localhost:8080/?sample=pGEX-4T-1")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(700)
        await open_card(pg)
        res["fits"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.details');
                 if (!pane) return null;
                 const r = pane.getBoundingClientRect();
                 return [...pane.querySelectorAll('.express-verdict, .express-part')]
                   .every(e => e.getBoundingClientRect().right <= r.right + 1);
               }"""
        )

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4000])

    bad = []
    if res["before_opening"]["shown"]:
        bad.append("the expression card was on screen before anybody asked for it")

    g = res["pgex"]
    if not g["shown"]:
        bad.append("opening the fold did not show the card")
    if len(g["parts"]) != 3:
        bad.append(f"pGEX-4T-1 has three coding parts, card showed {len(g['parts'])}")
    gst = next((p for p in g["parts"] if "glutathione" in p["verdict"]), None)
    if not gst:
        bad.append("the GST the vector exists for is not in the card")
    else:
        if "46 bases downstream of the tac promoter" not in gst["verdict"]:
            bad.append(f"the GST verdict does not carry its evidence: {gst['verdict']!r}")
        if "240 residues" not in gst["verdict"]:
            bad.append(f"the GST verdict does not say what it reads as: {gst['verdict']!r}")
        if gst["dead"]:
            bad.append("the vector's own gene is reported as dead")
        if gst["lines"]:
            bad.append(f"a clean part has nothing under it: {gst['lines']}")
    laci = next((p for p in g["parts"] if "lacIq" in p["verdict"]), None)
    if not laci:
        bad.append("lacIq is missing from the card")
    elif not any("sits between the two" in l for l in laci["lines"]):
        bad.append(f"lacIq's nearest promoter is bla's, with bla in the way: {laci['lines']}")
    if g["verdict_class_count"]:
        bad.append(
            f"{g['verdict_class_count']} elements answer to `.verdict` on this page: the card "
            "must not borrow the class that means the answer to the question just asked"
        )

    # GST is 258..977 = 720 bases; the tac promoter 183..211 = 29.
    if res["gst_bp"] != 720:
        bad.append(f"\"Show it\" named a 240-residue gene and selected {res['gst_bp']} bases")
    if res["promoter_bp"] != 29:
        bad.append(f"\"Show the promoter\" selected {res['promoter_bp']} bases, not the tac promoter's 29")

    rop_ecoli = next((p for p in res["pbr_ecoli"]["parts"] if "ROP" in p["verdict"]), None)
    rop_human = next((p for p in res["pbr_human"]["parts"] if "ROP" in p["verdict"]), None)
    rop_back = next((p for p in res["pbr_back"]["parts"] if "ROP" in p["verdict"]), None)
    if not (rop_ecoli and rop_human and rop_back):
        bad.append("rop is missing from one of the three host readings")
    else:
        if rop_ecoli["dead"]:
            bad.append("a GTG start is ordinary in E. coli and was called dead")
        if not rop_human["dead"]:
            bad.append("GTG is not a start a human ribosome uses, and the card said nothing")
        if not any("GTG" in l for l in rop_human["lines"]):
            bad.append(f"the reason is not named: {rop_human['lines']}")
        if rop_back["dead"]:
            bad.append("switching the host back did not undo it, so the card is not reading the host")
    if res["pbr_ecoli"]["headline"] == res["pbr_human"]["headline"]:
        bad.append(f"the headline did not follow the host: {res['pbr_ecoli']['headline']!r}")

    u = res["puc19"]
    if u["parts"]:
        bad.append(f"pUC19 annotates no promoter and no CDS, and got {len(u['parts'])} parts")
    if "Nothing here says what is meant to be expressed" not in (u["headline"] or ""):
        bad.append(f"pUC19 should be left alone, not complained about: {u['headline']!r}")

    if res["fits"] is not True:
        bad.append("the expression card is wider than the pane")
    if res["errors"]:
        bad.append(f"console errors: {res['errors']}")

    if bad:
        print("\nFAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("\nPASS: it names the promoter and the gap, selects what it names, and follows the host.")


asyncio.run(main())
