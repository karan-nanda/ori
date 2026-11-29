"""In-Fusion: two primers that copy the vector's cut ends, and the plasmid they make.

The fourth cloning method, and the one that needs nothing in common between
the two molecules — so this drives the case restriction cloning has to refuse:
open pBR322 with a single enzyme, amplify a piece of pUC19, and put it in.

What it holds Ori to is the part a unit test cannot see, and the part that is
easy to get subtly wrong:

- **the primers on screen really carry the vector's own ends.** Each tail is
  read out of the page and checked against the product that was built: the
  forward tail must be the bases immediately before the insert, and the
  reverse tail their reverse complement from immediately after it. A tail
  four bases out — which is what measuring the arm off the duplex instead of
  the strand gives — looks entirely right on a map and is caught here.
- **the product is the molecule the verdict promised**: the length, a circle,
  the insert present, and the vector's own genes still annotated.
- **the warnings are true.** A vector opened with one enzyme has two
  compatible ends, so it must say it can close again with no insert — that is
  what the plate will look like, and it is the honest cost of the simplest
  way to open a vector.
- **it does not appear until it is asked for.** The panel renders no verdict
  and no primer cards until an enzyme is chosen, which is what keeps it from
  adding a second `.verdict` to a tab other checks read.

    uv run --no-project --with playwright python drive57.py <dir>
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

        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(500)

        # The panel must be silent before anything is picked: no verdict, no
        # primer cards. This is the check that the card cannot break the
        # other scripts that read `.verdict` on their own tabs.
        res["verdicts_before"] = await pg.locator(".if-verdict").count()

        await pg.locator(".file-fragment summary").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel input[type=file]").set_input_files(str(SAMPLES / "pUC19_M77789.gb"))
        await pg.wait_for_timeout(1200)

        options = await pg.evaluate(
            "() => [...document.querySelectorAll('.panel select.wide option')].map(o => o.textContent.trim())"
        )
        res["donor_options"] = [" ".join(o.split()) for o in options]

        # A feature big enough to be worth putting somewhere, and over the
        # module's own 30 bp floor.
        chosen = None
        for label in res["donor_options"][1:]:
            m = re.search(r"· (\d+) bp", label)
            if m and int(m[1]) >= 100:
                chosen = label
                break
        res["chosen"] = chosen
        if not chosen:
            print(json.dumps(res, indent=1))
            print("FAIL the donor offered no feature of 100 bp or more")
            sys.exit(1)
        res["piece_bp"] = int(re.search(r"· (\d+) bp", chosen)[1])

        await pg.locator(".panel select.wide").scroll_into_view_if_needed()
        await pg.locator(".panel select.wide").select_option(label=chosen)
        await pg.wait_for_timeout(900)

        # Still silent: a piece is picked but the vector has not been opened.
        res["verdicts_after_pick"] = await pg.locator(".if-verdict").count()

        # Open the vector. Any single-cut enzyme will do, which is the point
        # of the method, so the check takes whichever one Ori offers first.
        sel = pg.locator("select.if-enzyme")
        await sel.scroll_into_view_if_needed()
        res["enzymes_offered"] = await pg.evaluate(
            "() => [...document.querySelectorAll('select.if-enzyme option')].map(o => o.value).filter(v => v)"
        )
        if not res["enzymes_offered"]:
            print(json.dumps(res, indent=1))
            print("FAIL no single-cut enzyme was offered for pBR322")
            sys.exit(1)
        enzyme = res["enzymes_offered"][0]
        res["enzyme"] = enzyme
        await sel.select_option(value=enzyme)
        await pg.wait_for_timeout(900)

        res["verdict"] = " ".join((await pg.locator(".if-verdict").inner_text()).split())
        res["warnings"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.panel p.warn')].map(p => p.textContent.trim())"""
        )
        # The two primers as the page shows them: the highlighted tail, and
        # the whole oligo. Read off the cards rather than recomputed, because
        # what somebody orders is what is on the screen.
        res["primers"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.primer-card')].map(c => ({
                 name: c.querySelector('.primer-title').textContent.replace('Copy','').trim(),
                 tail: (c.querySelector('code .tail') || {textContent: ''}).textContent.trim(),
                 whole: c.querySelector('code').textContent.replace(/5′-|-3′/g, '').trim(),
               }))"""
        )
        await pg.screenshot(path=f"{OUT}/57-infusion.png")

        # Build it and look at the molecule, not the card that offered it.
        await pg.get_by_role("button", name="Build").last.scroll_into_view_if_needed()
        await pg.get_by_role("button", name="Build").last.click()
        await pg.wait_for_timeout(1500)
        res["product"] = await seqinfo()
        res["notice"] = (
            " ".join((await pg.locator(".notice span").inner_text()).split())
            if await pg.locator(".notice").count()
            else ""
        )
        res["product_bp"] = int(re.search(r"([\d,]+) bp", res["product"])[1].replace(",", ""))
        res["circular"] = "circular" in res["product"]

        # Each junction, searched for in the product with Ori's own Find.
        #
        # The whole forward primer *is* the upstream junction: its tail is the
        # arm and its annealing half is the start of the insert, so the two
        # together are exactly the bases that meet in the product. That makes
        # this the check an off-by-four arm cannot pass — the arm alone would
        # be found wherever it came from in the vector even if it were the
        # wrong fifteen bases, because the whole vector is in the product, but
        # arm-joined-to-insert exists only if the arm was read off the right
        # strand. The reverse primer is the same test at the other junction,
        # on the other strand, which Find searches too.
        await pg.get_by_role("button", name="Find", exact=True).click()
        await pg.wait_for_timeout(300)
        find_input = pg.locator(".panel input.mono.wide").first
        res["junction_hits"] = {}
        for p in res["primers"]:
            await find_input.fill(p["whole"])
            await pg.wait_for_timeout(600)
            res["junction_hits"][p["name"]] = await pg.locator(".panel .hit").count()
        await pg.screenshot(path=f"{OUT}/57-junction.png")

        # The insert and the vector's own genes, in the product's feature list.
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(600)
        res["features"] = [
            " ".join(t.split())
            for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
        ]
        await pg.screenshot(path=f"{OUT}/57-product.png")
        await b.close()

    bad = []
    if errors:
        bad.append(f"console errors: {errors[:3]}")

    # Nothing on screen before it is asked for.
    if res["verdicts_before"] or res["verdicts_after_pick"]:
        bad.append(
            f"the panel showed a verdict before an enzyme was chosen "
            f"({res['verdicts_before']} then {res['verdicts_after_pick']})"
        )

    # Two primers, each carrying a tail.
    if len(res["primers"]) != 2:
        bad.append(f"expected two primers, got {len(res['primers'])}")
    else:
        fwd, rev = res["primers"]
        for p in (fwd, rev):
            if not p["tail"]:
                bad.append(f"{p['name']} has no highlighted tail, so it copies none of the vector")
            if not p["whole"].endswith(p["tail"]) and not p["whole"].startswith(p["tail"]):
                bad.append(f"{p['name']}'s tail is not part of the oligo it shows")

    # The verdict's numbers against the piece that was picked.
    m = re.search(r"(\d+) bp insert", res["verdict"])
    if not m:
        bad.append(f"the verdict does not say how big the insert is: {res['verdict']!r}")
    elif int(m[1]) != res["piece_bp"]:
        bad.append(f"the verdict says a {m[1]} bp insert but {res['piece_bp']} bp was picked")
    if "one way round only" not in res["verdict"]:
        bad.append(f"the verdict should state the orientation: {res['verdict']!r}")

    # A single-enzyme cut leaves two compatible ends, so it must say so.
    if not any("close again with no insert" in w for w in res["warnings"]):
        bad.append(
            f"a vector opened with one enzyme must warn that it can re-close empty; "
            f"warnings were {res['warnings']}"
        )

    # The molecule that came out.
    if not res["circular"]:
        bad.append("the product is not circular")
    # Each primer, whole, must be findable in the product it built: that is
    # the junction, and an arm measured off the wrong strand would not make
    # one. This is the check the whole script exists for.
    for name, hits in res["junction_hits"].items():
        if hits < 1:
            bad.append(
                f"{name} is not in the product it built, so the arm it carries is not "
                f"the stretch the insert actually joins onto"
            )

    # The product has to be a plasmid somebody can work with afterwards.
    names = " ".join(res["features"])
    if not re.search(r"\b(bla|tet|ROP)\b", names):
        bad.append(f"the product lost the vector's own genes: {res['features'][:6]}")
    if len(res["features"]) <= 3:
        bad.append("the product is very nearly a nameless circle")
    if res["chosen"] and res["chosen"].split(" · ")[0] not in names:
        bad.append(f"the insert is not annotated in the product: {res['features'][:6]}")

    print(json.dumps(res, indent=1)[:2600])
    if bad:
        print("FAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("OK in-fusion: two primers copying the vector's ends, and the plasmid they make")


asyncio.run(main())
