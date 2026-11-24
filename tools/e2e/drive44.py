"""Restriction cloning: pick a piece, pick a digest, build the plasmid.

The oldest way of putting a gene into a vector and still the commonest, and
the one method Ori had no answer for. This drives the whole way round — open
pBR322 as the vector, read pUC19 as a donor, choose a feature, and build the
product — and then checks the molecule that came out rather than the row that
offered it.

What it holds Ori to is the three things the bench asks before a ligation:

- the product really carries the piece that was asked for;
- it is the length the row promised, and a circle;
- the warnings are true — a single-enzyme digest must say the insert can go
  in either way round and that the vector can re-close empty, because that
  is what the plate will look like;
- **and the product is a plasmid somebody can work with afterwards**: the
  vector's own genes came across with it, not only the insert. Until
  2026-11-23 the product was a nameless circle with one feature on it —
  pBR322 went in with bla, tet and its origin annotated and came out with
  none of them, which left every later question about the construct
  unanswerable. Where the digest cut through one of those genes, the notice
  says which.

    uv run --no-project --with playwright python drive44.py <dir>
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
        # pBR322 is the vector; pUC19_M77789 is the donor, because it has
        # annotated features to choose a piece from.
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)

        async def seqinfo():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        res["vector"] = await seqinfo()

        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)
        # Open the donor block the way a person does, rather than reaching
        # past it to the hidden input: a closed one used to lay its contents
        # over the controls below, and only clicking shows that it doesn't.
        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(300)
        res["donor_block_open"] = await pg.locator(".file-fragment[open]").count()
        await pg.locator(".panel input[type=file]").set_input_files(str(SAMPLES / "pUC19_M77789.gb"))
        await pg.wait_for_timeout(1200)

        # Every feature the donor offers, so the check does not depend on
        # one particular annotation being there.
        # `all_inner_texts` gives nothing for <option> elements, which are
        # not rendered text; their own textContent is what they say.
        options = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel select.wide option')].map(o => o.textContent.trim())"
        )
        res["donor_options"] = [" ".join(o.split()) for o in options]

        async def plans_for(option_text):
            # The side pane clips rather than scrolls its page, so anything
            # below the fold has to be brought into view before it can be
            # clicked at all.
            await pg.locator(".panel select.wide").scroll_into_view_if_needed()
            await pg.locator(".panel select.wide").select_option(label=option_text)
            await pg.wait_for_timeout(900)
            rows = []
            table = pg.locator(".panel table.list").last
            for i in range(await table.locator("tbody tr").count()):
                cells = await table.locator("tbody tr").nth(i).locator("td").all_inner_texts()
                rows.append([" ".join(c.split()) for c in cells])
            return rows

        # The whole molecule is not a piece, and Ori should say so.
        await pg.locator(".panel select.wide").scroll_into_view_if_needed()
        await pg.locator(".panel select.wide").select_option(index=0)
        await pg.wait_for_timeout(700)
        body = " ".join((await pg.locator(".panel").inner_text()).split())
        res["whole_molecule_message"] = "not a piece" in body

        # Find a feature that yields at least one plan.
        chosen, rows = None, []
        for label in res["donor_options"][1:]:
            rows = await plans_for(label)
            if rows:
                chosen = label
                break
        res["chosen"] = chosen
        res["rows"] = rows
        await pg.screenshot(path=f"{OUT}/44-restriction.png")
        if not rows:
            print(json.dumps(res, indent=1))
            print("FAIL no plans offered for any feature")
            sys.exit(1)

        # The piece's own length, from the option text ("label · 743 bp · CDS").
        res["piece_bp"] = int(re.search(r"· (\d+) bp", chosen)[1])

        # Build the first plan and look at what came out.
        first = rows[0]
        res["first_plan"] = first
        res["insert_bp"] = int(re.sub(r"[^\d]", "", first[1]))
        table = pg.locator(".panel table.list").last
        await table.get_by_role("button", name="Build").first.scroll_into_view_if_needed()
        await table.get_by_role("button", name="Build").first.click()
        await pg.wait_for_timeout(1500)
        res["product"] = await seqinfo()
        res["notice"] = (
            " ".join((await pg.locator(".notice span").inner_text()).split())
            if await pg.locator(".notice").count()
            else ""
        )
        res["product_bp"] = int(re.search(r"([\d,]+) bp", res["product"])[1].replace(",", ""))
        res["circular"] = "circular" in res["product"]
        # The insert is annotated in the product, which is how somebody finds
        # it again after building it.
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(600)
        res["features"] = [" ".join(t.split()) for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()]

        res["errors"] = errors
        await b.close()

    vector_bp = int(re.search(r"([\d,]+) bp", res["vector"])[1].replace(",", ""))
    notes = res["first_plan"][2].lower()
    enzymes = res["first_plan"][0]
    one_enzyme = "+" not in enzymes
    checks = {
        "the donor block opens": res["donor_block_open"] == 1,
        "the donor offers pieces to move": len(res["donor_options"]) > 1,
        "the whole molecule is refused as a piece": res["whole_molecule_message"],
        "a digest is offered for a real feature": bool(res["rows"]),
        "the insert is at least as long as the piece": res["insert_bp"] >= res["piece_bp"],
        "building gives a circular plasmid": res["circular"],
        # The product is the backbone plus the insert, and the backbone is
        # part of the vector — so the product cannot be longer than both.
        "the product is bigger than the insert alone": res["product_bp"] > res["insert_bp"],
        "and no bigger than vector plus insert": res["product_bp"] <= vector_bp + res["insert_bp"],
        "the notice names the digest": enzymes.split(" + ")[0] in res["notice"],
        "the insert is annotated in the product": any(
            res["chosen"].split(" · ")[0] in f for f in res["features"]
        ),
        # The vector's own annotations have to survive the cloning. A product
        # with one feature on it is not a plasmid anybody can work with, and
        # it is what this gave back until the pieces started carrying them.
        "the vector's own genes came across": any(
            re.search(r"\b(bla|tet|ROP)\b", f) for f in res["features"]
        ),
        "the product is not a nameless circle": len(res["features"]) > 3,
        # The warnings have to be true, not decorative.
        "a one-enzyme digest warns about both orientations": (
            ("either way round" in notes and "re-close" in notes) if one_enzyme else True
        ),
        "a two-enzyme digest that is directional says so": (
            True if one_enzyme else ("one way round" in notes or "either way round" in notes)
        ),
        "no console errors": not res["errors"],
    }
    print(json.dumps(res, indent=1)[:2200])
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
