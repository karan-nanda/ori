"""Clicking a residue selects that codon, not the whole gene.

Clicking a translation used to select the whole CDS — the answer to a question
the feature bar under it already answers. What a reader points at a residue to
ask is "which bases are *this* one?", so that is what they now get: three
bases, named for the residue and its number. The check reads the translation
off the page, clicks a residue, and confirms the selected bases translate to
the letter that was clicked — on an annotated CDS and on a reverse-strand one,
where the codon runs the other way along the top strand.

What makes this worth checking in a browser rather than only in `codon_at`'s
unit tests is the step between: the column clicked has to become the right
base before any of that arithmetic is reached.

    uv run --no-project --with playwright python drive38.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, math, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]
CX, CY, R = 500.0, 380.0, 185.0
TO_SCREEN = """([x, y]) => { const g = document.querySelector('g.zoom-layer'); const m = g.getScreenCTM();
  return [x * m.a + y * m.c + m.e, x * m.b + y * m.d + m.f]; }"""
# Ori's own table, so a mismatch is a mismatch in Ori and not in this script.
CODONS = {}
for i, aa in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    CODONS["TCAG"[i // 16] + "TCAG"[i // 4 % 4] + "TCAG"[i % 4]] = aa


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


async def click_a_residue(pg, aa_line, col):
    """Click column `col` of a translation line, as a reader clicks a letter."""
    cw = await pg.evaluate(
        "parseFloat(getComputedStyle(document.querySelector('.seqview')).getPropertyValue('--cw'))"
    )
    # Scroll *first* and measure after. Measuring first and scrolling after
    # clicks stale coordinates, which is why the reverse-strand half of this
    # check failed from the day it was written: the forward line was already
    # on screen so its box was right, and bla's was not, so the click landed
    # on a blank stretch of the same line. The app then did the right thing
    # -- no codon under the pointer, so select the whole frame -- and the
    # script read that as the app selecting the whole gene.
    await aa_line.scroll_into_view_if_needed()
    await pg.wait_for_timeout(150)
    box = await aa_line.bounding_box()
    await pg.mouse.click(box["x"] + cw * (col + 0.5), box["y"] + box["height"] / 2)
    await pg.wait_for_timeout(450)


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
        n = 4361

        async def card():
            if not await pg.locator(".details h2").count():
                return None
            head = await pg.locator(".details h2").inner_text()
            sub = await pg.locator(".details .muted").first.inner_text()
            return " ".join((head + " · " + sub).split())

        async def selected_bases():
            """The bases of the current selection, as the details card shows them."""
            pre = await pg.locator(".details pre.sequence").inner_text()
            return "".join(c for c in pre if c in "ACGTacgt").upper()

        # Every translation line on the page with the row it belongs to.
        # `textContent`, not `inner_text`: a residue sits at a column of a
        # monospace line, and inner_text drops the leading spaces that put
        # it there.
        LINES = """() => [...document.querySelectorAll('.seq-row .aa')].map((e, i) => ({
            i, key: e.dataset.key, text: e.textContent,
            row: parseInt(e.closest('.seq-row').querySelector('.seq-pos').textContent, 10) }))"""

        # pBR322 has tet on the forward strand and bla on the reverse, so one
        # page gives both directions of codon.
        async def codon_check(which, pick_line):
            lines = await pg.evaluate(LINES)
            line = pick_line([ln for ln in lines if ln["text"].strip()])
            # A column holding a letter: that is where a residue is drawn.
            col = next(i for i, c in enumerate(line["text"]) if c.strip())
            letter = line["text"][col]
            await click_a_residue(pg, pg.locator(".seq-row .aa").nth(line["i"]), col)
            got = await card()
            bases = await selected_bases()
            res[which] = {"letter": letter, "card": got, "bases": bases, "row": line["row"]}
            return letter, got, bases

        # 1. A residue on the first translation line on screen.
        await pg.locator(".seqview").scroll_into_view_if_needed()
        await pg.wait_for_timeout(300)
        res["lines_on_screen"] = await pg.locator(".seq-row .aa").count()
        await codon_check("first_codon", lambda lines: lines[0])
        await pg.screenshot(path=f"{OUT}/38-codon-selected.png")

        # 2. The reverse-strand gene: scroll to bla (3192..4052, complement)
        #    and click a residue of it. The codon is three top-strand bases
        #    read the other way, which is the case the arithmetic can get
        #    wrong without anything looking wrong.
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator("tr", has_text="bla").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(700)
        res["bla_card"] = await card()
        # A line in the middle of bla, well clear of either end.
        await codon_check("reverse_codon", lambda lines: next(ln for ln in lines if 3400 < ln["row"] < 3900))
        res["found_reverse_line"] = res["reverse_codon"]["row"] > 3400

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1))

    def translates(entry):
        """The selected bases are a codon, and it is the residue clicked."""
        if not entry or len(entry["bases"]) != 3:
            return False
        fwd = CODONS.get(entry["bases"])
        rev = CODONS.get(entry["bases"][::-1].translate(str.maketrans("ACGT", "TGCA")))
        return entry["letter"] in (fwd, rev)

    def names_the_residue(entry):
        return bool(entry) and bool(re.match(rf"^{re.escape(entry['letter'])}\d+", entry["card"] or ""))

    checks = {
        "there are translations on screen": res["lines_on_screen"] > 0,
        "clicking a residue selects three bases": len(res["first_codon"]["bases"]) == 3,
        "and they are the codon for that residue": translates(res["first_codon"]),
        "the card names the residue and its number": names_the_residue(res["first_codon"]),
        "a reverse-strand translation was found": res["found_reverse_line"],
        "a reverse codon is three bases too": len(res["reverse_codon"]["bases"]) == 3,
        "and it is the right codon on that strand": translates(res["reverse_codon"]),
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
