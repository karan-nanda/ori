"""TA cloning: both ways round, and which digest tells them apart.

TA is the cheapest cloning there is and the least decisive: both ends are an
A against a T, so the insert goes in both ways and about half the colonies
are backwards. There is nothing to be done about that, so the thing worth
checking is not that Ori builds a molecule — it is that Ori answers the
question the method leaves behind.

What it holds Ori to:

- **Both orientations are offered**, and as two different molecules. One
  Build button would be a lie about the chemistry.
- **The two products are the same length and different sequences.** Same
  length because they are the same two pieces joined the other way up;
  different sequences because otherwise there would be nothing to screen.
- **A T-vector is said not to re-close.** T does not pair with T, which is
  the one advantage TA has over a single-enzyme digest, and it is derived
  rather than asserted — the same `self_closes` that tells restriction
  cloning its vector *does* re-close.
- **The polymerase condition is stated.** A proofreading enzyme leaves no A
  and the reaction gives nothing, which is the commonest way TA fails and
  the one thing Ori cannot read off the bases.
- **A digest that separates the orientations is named**, by reusing the
  same gel the Library tab screens with.

    uv run --no-project --with playwright python drive59.py <dir>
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

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)

        async def seqinfo():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        res["vector"] = await seqinfo()
        vector_bp = int(re.search(r"([\d,]+) bp", res["vector"])[1].replace(",", ""))

        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)
        # Nothing before an enzyme is chosen, so the card cannot add a
        # `.verdict` to a tab other scripts read page-wide.
        res["verdicts_before"] = await pg.locator(".ta-verdict").count()

        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel input[type=file]").set_input_files(str(SAMPLES / "pUC19_M77789.gb"))
        await pg.wait_for_timeout(1300)

        options = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel select.wide option')].map(o => o.textContent.trim())"
        )
        chosen = None
        for label in [" ".join(o.split()) for o in options][1:]:
            m = re.search(r"· (\d+) bp", label)
            if m and 300 <= int(m[1]) <= 2000:
                chosen = label
                break
        res["chosen"] = chosen
        if not chosen:
            print(json.dumps(res, indent=1))
            print("FAIL no feature between 300 and 2000 bp to clone")
            sys.exit(1)
        res["insert_bp"] = int(re.search(r"· (\d+) bp", chosen)[1])
        await pg.locator(".panel select.wide").scroll_into_view_if_needed()
        await pg.locator(".panel select.wide").select_option(label=chosen)
        await pg.wait_for_timeout(900)

        sel = pg.locator("select.ta-enzyme")
        await sel.scroll_into_view_if_needed()
        enzymes = await pg.evaluate(
            "() => [...document.querySelectorAll('select.ta-enzyme option')].map(o => o.value).filter(v => v)"
        )
        if not enzymes:
            print(json.dumps(res, indent=1))
            print("FAIL no single-cut enzyme offered to open the vector")
            sys.exit(1)
        res["enzyme"] = enzymes[0]
        await sel.select_option(value=enzymes[0])
        await pg.wait_for_timeout(1000)

        res["verdict"] = " ".join((await pg.locator(".ta-verdict").inner_text()).split())
        body = " ".join((await pg.locator(".panel").inner_text()).split())
        res["says_polymerase"] = "non-proofreading" in body and "Taq and dATP" in body
        res["screen_lines"] = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel p.screen-line')].map(p => p.textContent.trim())"
        )
        # Only TA's own two. The restriction panel above has a Build per
        # digest, so a filter on "starts with Build" counts those as well.
        res["build_buttons"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.panel button')]
                 .map(b => b.textContent.trim())
                 .filter(t => t === 'Build forward' || t === 'Build reverse')"""
        )
        await pg.screenshot(path=f"{OUT}/59-ta.png")

        # Build each orientation and compare the molecules themselves.
        #
        # Each one starts from a fresh page rather than trying to put the
        # panel back together: building a product opens it, which collapses
        # the donor block and leaves the pickers hidden. Reloading is both
        # shorter and closer to what a person does.
        async def set_up():
            await pg.goto("http://localhost:8080/?sample=pbr322")
            await pg.wait_for_selector("path.feature", timeout=60000)
            await pg.wait_for_timeout(800)
            await pg.get_by_role("button", name="Assembly", exact=True).click()
            await pg.wait_for_timeout(500)
            await pg.locator(".file-fragment summary").click()
            await pg.wait_for_timeout(300)
            await pg.locator(".panel input[type=file]").set_input_files(
                str(SAMPLES / "pUC19_M77789.gb")
            )
            await pg.wait_for_timeout(1300)
            await pg.locator(".panel select.wide").scroll_into_view_if_needed()
            await pg.locator(".panel select.wide").select_option(label=chosen)
            await pg.wait_for_timeout(900)
            await pg.locator("select.ta-enzyme").scroll_into_view_if_needed()
            await pg.locator("select.ta-enzyme").select_option(value=enzymes[0])
            await pg.wait_for_timeout(1000)

        res["products"] = []
        for which in ("Build forward", "Build reverse"):
            await set_up()
            btn = pg.get_by_role("button", name=which, exact=True)
            if not await btn.count():
                continue
            await btn.scroll_into_view_if_needed()
            await btn.click()
            await pg.wait_for_timeout(1600)
            info = await seqinfo()
            gc = re.search(r"GC ([\d.]+)%", info)
            res["products"].append(
                {
                    "which": which,
                    "info": info,
                    "bp": int(re.search(r"([\d,]+) bp", info)[1].replace(",", "")),
                    "gc": gc[1] if gc else "",
                }
            )
        await b.close()

    bad = []
    if errors:
        bad.append(f"console errors: {errors[:3]}")
    if res["verdicts_before"]:
        bad.append("the panel showed a verdict before an enzyme was chosen")

    v = res["verdict"]
    if "both ways round" not in v:
        bad.append(f"TA is never directional and the verdict must say so: {v!r}")
    if "cannot come back empty" not in v:
        bad.append(f"a T-vector cannot self-ligate, and that is its one advantage: {v!r}")
    if f"{res['insert_bp']} bp" not in v:
        bad.append(f"the verdict does not name the {res['insert_bp']} bp insert: {v!r}")
    if not res["says_polymerase"]:
        bad.append("the polymerase condition is not stated, and it is how TA usually fails")
    if len(res["build_buttons"]) != 2:
        bad.append(f"both orientations must be offered, got {res['build_buttons']}")
    if not res["screen_lines"]:
        bad.append("no answer to which digest tells the two orientations apart")
    else:
        # The two lanes must actually read differently, or the digest named
        # does not in fact tell them apart and the answer is decorative.
        lanes = [ln for ln in res["screen_lines"] if ":" in ln]
        if len(lanes) >= 2 and lanes[0].split(":", 1)[1] == lanes[1].split(":", 1)[1]:
            bad.append(f"the digest gives both orientations the same lane: {lanes[:2]}")

    if len(res["products"]) != 2:
        bad.append(f"could not build both orientations: {res['products']}")
    else:
        a, c = res["products"]
        want = vector_bp + res["insert_bp"] + 2  # the two A:T base pairs
        if a["bp"] != c["bp"]:
            bad.append(f"the two orientations differ in length ({a['bp']} vs {c['bp']})")
        if a["bp"] != want:
            bad.append(f"expected {want} bp (vector + insert + the two A:T pairs), got {a['bp']}")
        if not all(p["info"].startswith(("pBR322", "SYNPBR322")) or "circular" in p["info"] for p in res["products"]):
            bad.append("a product is not circular")
        if a["gc"] and a["gc"] == c["gc"] and a["info"] == c["info"]:
            bad.append("the two orientations look identical, so nothing was actually turned over")

    print(json.dumps(res, indent=1)[:2400])
    if bad:
        print("FAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("OK ta: both ways round, a vector that cannot re-close, and a digest that tells them apart")


asyncio.run(main())
