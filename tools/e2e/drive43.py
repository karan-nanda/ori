"""The evidence you can look at: the peaks behind a reported difference.

Ori reaches its verdict from the base calls and their quality scores, and
nothing here changes that. But a clean single peak under a disagreement means
something different from two peaks on top of each other, and no number says
which it was. So clicking a difference draws the trace around that base, from
every read that witnessed it.

The one way a picture like this can be worse than none is by drawing the
right peaks under the wrong letters — a wrong base order, an off-by-one in
the peak list, or a reverse read indexed from the wrong end. So this check
does not merely assert that a drawing appeared: it reads the letters out of
the SVG and holds them against the sequence the traces were made from, on a
forward read and on a reverse one.

    uv run --no-project --with playwright --with biopython python drive43.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces43"
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def build(seq, target):
    """A walk that covers the molecule, plus two reads carrying one change."""
    TRACES.mkdir(parents=True, exist_ok=True)
    n = len(seq)

    def one(name, start, length, reverse=False, swap=None):
        bases = bytearray(mkab1.read_from(seq, start, length))
        if swap is not None:
            off = (swap - start) % n
            bases[off] = ord("A") if bases[off] != ord("A") else ord("C")
        bases = bytes(bases)
        if reverse:
            bases = mkab1.revcomp(bases)
        path = TRACES / f"{name}.ab1"
        mkab1.write(str(path), bases, mkab1.trace_quality(len(bases)), name)
        return str(path)

    files, at, i = [], 0, 0
    while at < n:
        files.append(one(f"pbr_w{i}f", at, 850))
        files.append(one(f"pbr_w{i}r", at, 850, reverse=True))
        at += 700
        i += 1
    files.append(one("pbr_mutf", target - 300, 800, swap=target))
    files.append(one("pbr_mutr", target - 300, 800, reverse=True, swap=target))
    return files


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

        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')].map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper().encode()
        target = 2500  # 0-based, in the backbone and well inside the walk
        res["target"] = target + 1
        res["expected_base"] = chr(seq[target])

        files = build(seq, target)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Verify").click()
        await pg.wait_for_timeout(400)
        await pg.locator(".panel input[type=file]").set_input_files(files)
        await pg.wait_for_timeout(3500)
        res["verdict"] = " ".join((await pg.locator(".verdict").inner_text()).split())

        # Find the row for our difference and open it.
        rows = pg.locator(".panel table.list tr")
        row_index = None
        for i in range(await rows.count()):
            text = " ".join((await rows.nth(i).inner_text()).split())
            if text.startswith(f"{target + 1} "):
                row_index = i
                res["row"] = text
                break
        res["found_row"] = row_index is not None
        if row_index is None:
            print(json.dumps(res, indent=1))
            sys.exit(1)

        res["chromas_before"] = await pg.locator(".chroma-svg").count()
        await rows.nth(row_index).click()
        await pg.wait_for_timeout(900)
        res["chromas_after"] = await pg.locator(".chroma-svg").count()
        await pg.screenshot(path=f"{OUT}/43-chromatogram.png")
        # The drawing on its own, at the size it is really read at.
        await pg.locator(".chromas").scroll_into_view_if_needed()
        await pg.wait_for_timeout(300)
        await pg.locator(".chromas").screenshot(path=f"{OUT}/43-peaks.png")

        # Read the drawing back: the letters, their colours, and which one is
        # marked as the base in question.
        panels = await pg.evaluate(
            """() => {
               const letter = e => [...e.childNodes].filter(n => n.nodeType === 3)
                                     .map(n => n.textContent).join('').trim();
               return [...document.querySelectorAll('.chroma')].map(p => ({
                 label: p.querySelector('.small-text').textContent.trim(),
                 // Only the text nodes: each letter carries a <title> child
                 // holding its quality score, and textContent would swallow
                 // that into the letter.
                 letters: [...p.querySelectorAll('text.chroma-base')].map(letter),
                 here: [...p.querySelectorAll('text.chroma-base.here')].map(letter),
                 scores: [...p.querySelectorAll('text.chroma-base title')].map(t => t.textContent),
                 colours: [...p.querySelectorAll('text.chroma-base')].map(t => t.getAttribute('fill')),
                 lines: p.querySelectorAll('path.chroma-line').length,
                 marks: p.querySelectorAll('rect.chroma-mark').length,
               }));
             }"""
        )
        res["panels"] = panels

        # Clicking again puts it away.
        await rows.nth(row_index).click()
        await pg.wait_for_timeout(600)
        res["chromas_closed"] = await pg.locator(".chroma-svg").count()

        res["errors"] = errors
        await b.close()

    panels = res["panels"]
    fwd = [p for p in panels if "reverse" not in p["label"]]
    rev = [p for p in panels if "reverse" in p["label"]]
    # What the traces should show either side of the changed base: the
    # template, with the one base swapped, and complemented for a reverse
    # read (which Ori draws as the trace itself reads).
    expect = res["expected_base"]
    swapped = "A" if expect != "A" else "C"
    colours = {"A": "#2e9b57", "C": "#2f6fb0", "G": "#3a362e", "T": "#c0392b"}

    def centre_ok(panel, want):
        return panel["here"] == [want]

    checks = {
        "the construct differs at the base we changed": res["found_row"],
        "no peaks are drawn until one is asked for": res["chromas_before"] == 0,
        "clicking a difference draws its traces": res["chromas_after"] >= 2,
        "one panel per witnessing read": len(panels) == 2,
        "a forward read is shown": len(fwd) == 1,
        "and the reverse read is labelled as such": len(rev) == 1,
        "each panel draws all four dye channels": all(p["lines"] == 4 for p in panels),
        "and marks the base in question": all(p["marks"] == 1 for p in panels),
        "eleven bases are shown (five either side)": all(len(p["letters"]) == 11 for p in panels),
        # The letters themselves: this is what makes the picture trustworthy.
        "the forward trace shows the changed base": centre_ok(fwd[0], swapped) if fwd else False,
        "the reverse trace shows its complement": (
            centre_ok(rev[0], swapped.translate(COMPLEMENT)) if rev else False
        ),
        "every letter is drawn in its own colour": all(
            all(c == colours.get(l, c) for l, c in zip(p["letters"], p["colours"])) for p in panels
        ),
        "clicking again puts the peaks away": res["chromas_closed"] == 0,
        "each letter carries its quality score": all(
            len(p["scores"]) == len(p["letters"]) and all(s.startswith("Q") for s in p["scores"])
            for p in panels
        ),
        "no console errors": not res["errors"],
    }
    print(json.dumps(res, indent=1)[:2500])
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
