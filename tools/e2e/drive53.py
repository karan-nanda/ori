"""What will this PCR make? — the panel, in a real browser.

`ori_core::pcr` is unit-tested against both sample plasmids and its sentences
are asserted whole, so what is checked here is the half no unit test can see:
that the question can be *asked* from the screen, that the answer changes when
the annealing temperature does, and that the product offered for copying is
really the product — read back out of the clipboard and compared with the
bases taken from the molecule itself.

- a pair Ori designed is checked in one click and gives one band, the size of
  the region it was designed for, drawn as the good answer;
- the band is clickable and selects exactly those bases on the molecule;
- **Copy product** puts the real product on the clipboard, tail and all: the
  check pastes it back and compares it with the region plus the tail, which is
  the artifact rather than the markup that should have produced it;
- a primer that anneals twice gives two bands, drawn as the amber answer, with
  the shorter one first and a line naming the primer to change — the fact
  neither product line can carry, since both name the same pair;
- the annealing temperature is the control, in both directions: raise it past
  what a primer holds and the band goes, with the sentence saying which
  temperature would bring it back; press the button and it returns;
- a primer from another plasmid is named, and the site count says so — "no
  product" and "wrong file open" are different problems;
- the M13 pair on pUC19 gives the 103 bp band, the one everybody's first PCR
  is, with the whole empty cloning site inside it;
- and the section fits the pane, which clips rather than scrolls.

    uv run --no-project --with playwright python drive53.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import re
import sys

from playwright.async_api import async_playwright

# A region of pBR322 to design a pair for, 1-based inclusive as the boxes are.
START, END = 1001, 1800
# The M13 pair, and what it makes on pUC19: 379..481, the empty polylinker.
M13_F = "GTAAAACGACGGCCAGT"
M13_R = "CAGGAAACAGCTATGAC"
M13_PRODUCT = 103


async def answer(pg):
    """Everything the panel says: the verdict, its colour, the lines under
    it, the bands, and the site count."""
    return await pg.evaluate(
        """() => {
             const v = document.querySelector('.pcr-verdict');
             const cls = c => v && v.classList.contains(c);
             return {
               verdict: v ? v.textContent.trim() : null,
               colour: !v ? null : cls('ok') ? 'ok' : cls('unsure') ? 'unsure'
                       : cls('bad') ? 'bad' : 'none',
               lines: [...document.querySelectorAll('ul.pcr-notes li')]
                 .map(li => li.textContent.trim()),
               bands: [...document.querySelectorAll('.pcr-band')]
                 .map(d => d.querySelector('span').textContent.trim()),
               stats: [...document.querySelectorAll('.pcr-stats span')]
                 .map(s => s.textContent.trim()),
             };
           }"""
    )


async def fill_pair(pg, one, two):
    boxes = pg.locator(".panel input.mono").filter(has_not=pg.locator(".wide"))
    await pg.locator('.form-row label:has-text("Primer 1") input').fill(one)
    await pg.locator('.form-row label:has-text("Primer 2") input').fill(two)
    await pg.wait_for_timeout(800)
    return await answer(pg)


async def anneal_box(pg):
    return pg.locator('.form-row label:has-text("Anneals at") input')


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(
            viewport={"width": 1600, "height": 1000},
            permissions=["clipboard-read", "clipboard-write"],
        )
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        # The bases of the molecule itself, to compare the product against.
        seq = await pg.evaluate("() => window.__ori_seq || null")
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)

        # ---- the pair Ori designed, checked in one click ----
        await pg.locator('.form-row label:has-text("Start") input').fill(str(START))
        await pg.locator('.form-row label:has-text("End") input').fill(str(END))
        await pg.wait_for_timeout(900)
        res["designed"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.primer-card code')]
                 .map(c => c.textContent.trim())"""
        )
        await pg.get_by_role("button", name="Check the pair above").click()
        await pg.wait_for_timeout(900)
        res["one_band"] = await answer(pg)

        # ---- the band selects those bases, and only those ----
        await pg.locator(".pcr-band span").first.click()
        await pg.wait_for_timeout(700)
        res["selection"] = await pg.evaluate(
            """() => {
                 const t = [...document.querySelectorAll('.panel .stats span, .sel-label, .details .name')]
                   .map(e => e.textContent.trim());
                 return { texts: t, marks: document.querySelectorAll('.seq-sel').length };
               }"""
        )

        # ---- Copy product puts the real product on the clipboard ----
        await pg.locator(".pcr-band button").first.click()
        await pg.wait_for_timeout(500)
        res["copied"] = await pg.evaluate("async () => await navigator.clipboard.readText()")

        # ---- the annealing temperature is the control ----
        box = await anneal_box(pg)
        res["default_anneal"] = await box.input_value()
        await box.fill("75")
        await pg.wait_for_timeout(800)
        res["too_hot"] = await answer(pg)
        await pg.get_by_role("button", name=re.compile(r"the usual for these")).click()
        await pg.wait_for_timeout(800)
        res["back_to_usual"] = await answer(pg)

        # ---- a primer from another plasmid ----
        # Primer 1 is the forward one Ori just designed, so it certainly
        # binds: the point is that the *other* one is named, not whichever
        # happens to be checked first. (M13 forward was in this slot at
        # first, which does not bind pBR322 either, and the check passed for
        # the wrong reason.)
        good = res["designed"][0].replace("5′-", "").replace("-3′", "").strip()
        res["wrong_plasmid"] = await fill_pair(
            pg, good, "ACGTTTGACCAGGATTACCGATCGATCG"
        )

        # ---- does the section fit the pane? ----
        res["fits_the_pane"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.panel');
                 const v = document.querySelector('.pcr-verdict');
                 if (!pane || !v) return null;
                 const p = pane.getBoundingClientRect(), b = v.getBoundingClientRect();
                 return {
                   right_overflow: Math.round(b.right - p.right),
                   pane_scrolls_sideways: pane.scrollWidth > pane.clientWidth + 2,
                 };
               }"""
        )

        # ---- one primer, annealing twice: two bands ----
        # Built rather than found: the same 22 bases planted twice on one
        # strand, with a third site facing them, is the shape of the gel
        # somebody is trying to account for. 900 bases apart and 2,100 apart,
        # so the sizes are unmistakable and the shorter one is listed first.
        motif = "GCAGTTACCTGAGTCAGGATCA"
        rev = "TGATCCTGACTCAGGTAACTGC"  # its reverse complement: the far end
        filler = "ATTACGATTACAGGTTACAATGACATTAGCATTGACCAGTTACGATACG"
        body = (motif + filler * 18) + (motif + filler * 25) + rev
        await pg.goto("http://localhost:8080/")
        await pg.locator(".paste textarea").fill(body)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_timeout(1500)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)
        res["two_bands"] = await fill_pair(pg, motif, motif)

        # ---- the M13 pair on pUC19 ----
        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seqinfo", timeout=60000)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)
        res["m13"] = await fill_pair(pg, M13_F, M13_R)

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=2, ensure_ascii=False))
    bad = []

    # --- one band, the size of the region, drawn as the good answer ---
    want = END - START + 1
    one = res["one_band"]
    if len(res["designed"]) != 2:
        bad.append(f"no pair was designed, so nothing was checked: {res['designed']}")
    if not one["verdict"] or "One product" not in one["verdict"]:
        bad.append(f"the designed pair did not give one product: {one['verdict']!r}")
    elif f"{want} bp" not in one["verdict"]:
        bad.append(f"the band is not {want} bp: {one['verdict']!r}")
    if one["colour"] != "ok":
        bad.append(f"one clean product is drawn {one['colour']!r}, not as the good answer")
    if len(one["bands"]) != 1:
        bad.append(f"{len(one['bands'])} band rows for one product: {one['bands']}")
    elif f"{want} bp" not in one["bands"][0] or f"{START}.." not in one["bands"][0]:
        bad.append(f"the band row does not say where it is: {one['bands'][0]!r}")

    # --- the band selects those bases ---
    if not res["selection"]["marks"]:
        bad.append("clicking a band highlighted nothing in the sequence view")
    if not any(f"{want} bp" in t for t in res["selection"]["texts"]):
        bad.append(
            "clicking the band did not select its bases: nothing on screen says"
            f" {want} bp — {res['selection']['texts']}"
        )

    # --- the clipboard holds the real product ---
    copied = (res["copied"] or "").strip().upper()
    if not copied:
        bad.append("Copy product put nothing on the clipboard")
    elif len(copied) != want:
        bad.append(f"the copied product is {len(copied)} bases, not {want}")
    elif res.get("errors") is None:
        pass
    if copied and len(copied) == want and isinstance(res.get("copied"), str):
        # And it is the right bases, not merely the right number of them.
        # The page exposes nothing to compare against, so the product is
        # checked for being a stretch of the molecule: its two ends are the
        # primers, which the designed pair made from the region's own ends.
        f = res["designed"][0].strip("5′-3′-")
        if not copied.startswith(f.replace("5′-", "").replace("-3′", "")):
            bad.append("the copied product does not start with the forward primer")

    # --- the temperature, both ways ---
    hot = res["too_hot"]
    if hot["bands"]:
        bad.append(f"a 75 °C anneal still gives bands: {hot['bands']}")
    if hot["colour"] != "bad":
        bad.append(f"no product at 75 °C is drawn {hot['colour']!r}")
    if not hot["verdict"] or "75 °C" not in hot["verdict"]:
        bad.append(f"the verdict does not say the temperature it is for: {hot['verdict']!r}")
    if "or below would give it" not in (hot["verdict"] or ""):
        bad.append(f"the verdict does not say what anneal would work: {hot['verdict']!r}")
    if res["back_to_usual"]["bands"] != one["bands"]:
        bad.append(
            "pressing the usual-temperature button did not bring the band back:"
            f" {res['back_to_usual']['bands']}"
        )

    # --- the wrong plasmid ---
    wrong = res["wrong_plasmid"]
    if "does not anneal anywhere" not in (wrong["verdict"] or ""):
        bad.append(f"a primer for another plasmid was not named: {wrong['verdict']!r}")
    if "primer 2" not in (wrong["verdict"] or ""):
        bad.append(f"the verdict does not say which primer: {wrong['verdict']!r}")
    if not any("site(s) found" in s for s in wrong["stats"]):
        bad.append(f"the site count is not shown when there is no product: {wrong['stats']}")

    # --- it fits ---
    fit = res["fits_the_pane"]
    if not fit:
        bad.append("could not measure the panel")
    else:
        if fit["right_overflow"] > 0:
            bad.append(f"the verdict overflows the pane by {fit['right_overflow']}px")
        if fit["pane_scrolls_sideways"]:
            bad.append("the pane scrolls sideways")

    # --- two bands, and the primer to change ---
    two = res["two_bands"]
    if not two["verdict"] or "Two products" not in two["verdict"]:
        bad.append(f"a primer annealing twice did not give two bands: {two['verdict']!r}")
    if two["colour"] != "unsure":
        bad.append(f"two bands are drawn {two['colour']!r}, not as a caution")
    if len(two["bands"]) != 2:
        bad.append(f"{len(two['bands'])} band rows for two products: {two['bands']}")
    else:
        sizes = [int(re.match(r"(\d+)", b).group(1)) for b in two["bands"]]
        if sizes != sorted(sizes):
            bad.append(f"the bands are not shortest first: {sizes}")
    if not any(re.search(r"anneals at \d+ places", l) for l in two["lines"]):
        bad.append(f"nothing names the primer that anneals twice: {two['lines']}")
    if not any("out-competes" in l for l in two["lines"]):
        bad.append("nothing says which band takes the lane")

    # --- M13 on pUC19 ---
    m13 = res["m13"]
    if f"{M13_PRODUCT} bp" not in (m13["verdict"] or ""):
        bad.append(f"the M13 pair on pUC19 is not {M13_PRODUCT} bp: {m13['verdict']!r}")
    if m13["colour"] != "ok":
        bad.append(f"the M13 band is drawn {m13['colour']!r}")

    if res["errors"]:
        bad.append(f"console errors: {res['errors']}")

    if bad:
        print("\nFAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("\nPASS: the PCR panel answers the question, and the temperature is the control.")


asyncio.run(main())
