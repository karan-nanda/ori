"""Auto-annotation: from a blank map to named parts, out of your own library.

The whole journey a person takes, because every step of it is somewhere the
feature could be useless without being broken:

1. Put a real plasmid in the library, so there is something to recognise from.
2. Open the *same molecule with no annotations* — the case that makes people
   give up on a file — and confirm the map really is blank.
3. Recognise, and check what comes back is a measurement: a percentage and
   the name of the construct it was matched against, not a bare label.
4. Add them, and confirm the features are on the molecule afterwards, on the
   bases they name.

What it holds Ori to beyond that:

- **An empty library says so, and says what to do.** This is the first state
  every new user is in, and a dead button with no explanation is how a
  feature gets written off.
- **Nothing is annotated until asked.** Opening a file must not silently
  gain features; proposing and accepting are separate acts.
- **The percentage is on screen.** A bare label asserts an identity Ori is
  in no position to assert — the whole design of the module is that it does
  not do that, and the UI is where that promise is kept or broken.

    uv run --no-project --with playwright python drive60.py <dir>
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

        async def seqinfo():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def features():
            """The file's own annotations, not the ORFs Ori computes.

            The Features tab lists both, so counting rows calls a stripped
            file "14 features" when every one of them is an open reading
            frame Ori worked out for itself."""
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(500)
            rows = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            return [r for r in rows if not r.startswith("ORF ")]

        # ---- 1. The empty-library state, which every new user starts in --
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(500)
        body = " ".join((await pg.locator(".panel").inner_text()).split())
        res["empty_explains"] = "Nothing to recognise from yet" in body
        res["empty_says_where"] = "Library tab" in body or "library" in body.lower()
        btn = pg.get_by_role("button", name="Recognise parts from my library")
        res["button_present"] = await btn.count() > 0
        res["button_disabled_when_empty"] = await btn.first.is_disabled() if await btn.count() else None

        # ---- 2. Put pBR322 in the library -------------------------------
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(600)
        added = False
        # The Library tab offers "Add the one on screen", or "Add as a copy"
        # when it already holds something under that name.
        for name in ("Add the one on screen", "Add as a copy"):
            cand = pg.get_by_role("button", name=name, exact=True)
            if await cand.count():
                await cand.first.click()
                await pg.wait_for_timeout(900)
                added = True
                break
        res["added_to_library"] = added
        if not added:
            print(json.dumps(res, indent=1))
            print("FAIL could not find a button to add the open construct to the library")
            sys.exit(1)

        # ---- 3. Open the same molecule with nothing annotated -----------
        bare = OUT / "mystery.gb"
        src = (SAMPLES / "pBR322.gb").read_text(encoding="utf-8", errors="replace")
        # Keep the LOCUS and ORIGIN, drop every feature: the file a vendor
        # sends, or a paste saved out again.
        head, _, rest = src.partition("FEATURES")
        origin = rest[rest.index("ORIGIN") :] if "ORIGIN" in rest else ""
        bare.write_text(head.replace("SYNPBR322", "MYSTERY") + origin, encoding="utf-8")

        await pg.locator("input[type=file]").first.set_input_files(str(bare))
        await pg.wait_for_timeout(1800)
        res["bare_title"] = await seqinfo()
        before = await features()
        res["features_before"] = len(before)

        # ---- 4. Recognise -----------------------------------------------
        btn = pg.get_by_role("button", name="Recognise parts from my library")
        res["button_enabled_now"] = not await btn.first.is_disabled()
        await btn.first.scroll_into_view_if_needed()
        await btn.first.click()
        await pg.wait_for_timeout(2500)

        res["verdict"] = (
            " ".join((await pg.locator(".anno-verdict").inner_text()).split())
            if await pg.locator(".anno-verdict").count()
            else ""
        )
        res["rows"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.anno-list tbody tr')]
                 .map(r => [...r.querySelectorAll('td')]
                   .map(c => c.textContent.trim()).join(' | '))"""
        )
        await pg.screenshot(path=f"{OUT}/60-recognised.png")

        # ---- 5. Accept them and look at the molecule --------------------
        add_all = pg.get_by_role("button", name=re.compile(r"^Add all"))
        res["has_add_all"] = await add_all.count() > 0
        if res["has_add_all"]:
            await add_all.first.scroll_into_view_if_needed()
            await add_all.first.click()
            await pg.wait_for_timeout(1800)
        after = await features()
        res["features_after"] = len(after)
        res["after_sample"] = after[:8]
        await pg.screenshot(path=f"{OUT}/60-annotated.png")
        await b.close()

    bad = []
    if errors:
        bad.append(f"console errors: {errors[:3]}")
    if not res["button_present"]:
        bad.append("no way to recognise parts from the Features tab")
    if not res["empty_explains"]:
        bad.append("an empty library does not explain itself, which is where every user starts")
    if res["button_disabled_when_empty"] is False:
        bad.append("the button is live with an empty library, so it can only disappoint")

    if res["features_before"] != 0:
        bad.append(f"the stripped file is not blank: {res['features_before']} features")
    if not res["button_enabled_now"]:
        bad.append("the button is still disabled after adding a construct to the library")

    v = res["verdict"]
    if not v:
        bad.append("no verdict after recognising")
    else:
        m = re.search(r"covering (\d+)% ", v)
        if not m:
            bad.append(f"the verdict does not say how much was covered: {v!r}")
        elif not 0 < int(m[1]) <= 100:
            bad.append(f"covering {m[1]}% is not a possible answer: {v!r}")
        if "not an identification" not in v:
            bad.append(f"the verdict must not let a match pass as an identification: {v!r}")

    rows = [r for r in res["rows"] if r]
    if not rows:
        bad.append("nothing was recognised, though the library holds the same molecule")
    else:
        # Every row has to be a measurement: a percentage and a source.
        for r in rows[:6]:
            if "%" not in r:
                bad.append(f"a row shows a bare label with no percentage: {r!r}")
                break
        if not any(re.search(r"\d+% of \S", r) for r in rows):
            bad.append(f"no row names what it matched against: {rows[:2]}")

    if res["features_after"] <= res["features_before"]:
        bad.append(
            f"accepting added nothing ({res['features_before']} then {res['features_after']})"
        )
    else:
        names = " ".join(res["after_sample"]).lower()
        if "tet" not in names and "bla" not in names and "amp" not in names:
            bad.append(f"the parts added are not pBR322's genes: {res['after_sample'][:4]}")

    print(json.dumps(res, indent=1)[:2600])
    if bad:
        print("FAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("OK annotate: a blank map named from the library, every part a measurement")


asyncio.run(main())
