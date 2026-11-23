"""Which digest tells these constructs apart — the panel, in a real browser.

`ori_core::screen` is unit-tested on both sample plasmids and its sentences
are asserted whole. What is checked here is the half no unit test can see: that
two constructs can be *picked* from the library, that the answer is about the
ones ticked and nothing else, and that the enzyme it names really loads into
the gel it tells you to run.

- a library of two constructs, ticked one at a time: the button says how many
  more are needed and does nothing until there are two;
- the answer names an enzyme and gives a line per construct, and the verdict is
  drawn as the good answer;
- **the gel it points at is the gel you get**: "Show AccI on the gel" switches
  to the Digest tab with that enzyme loaded, and the lane there carries the
  band sizes the answer predicted — the artifact, not the markup;
- unticking a construct drops the answer rather than leaving a gel for a set
  nobody asked about;
- a construct compared with itself is reported as the same sequence, with no
  enzyme offered, which is the one answer a search for a difference must not
  turn into a hunt;
- and the section fits the side pane, which clips rather than scrolls.

    uv run --no-project --with playwright python drive54.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import io
import json
import os
import re
import sys
import tempfile

from playwright.async_api import async_playwright


async def rows(pg):
    return await pg.evaluate(
        """() => [...document.querySelectorAll('.library table.list tbody tr')].map(tr => ({
             tick: (tr.querySelector('td.tick') || {}).textContent,
             name: (tr.querySelector('td.name') || {}).textContent,
           }))"""
    )


async def answer(pg):
    return await pg.evaluate(
        """() => {
             const v = document.querySelector('.verdict');
             return {
               verdict: v ? v.textContent.trim() : null,
               colour: !v ? null : v.classList.contains('ok') ? 'ok'
                       : v.classList.contains('bad') ? 'bad' : 'other',
               lines: [...document.querySelectorAll('.screen-line')].map(p => p.textContent.trim()),
               button: await_button(),
             };
             function await_button() {
               const b = [...document.querySelectorAll('button')]
                 .find(b => b.textContent.includes('on the gel'));
               return b ? b.textContent.trim() : null;
             }
           }"""
    )


async def tick(pg, name):
    await pg.locator(".library table.list tbody tr", has_text=name).first.click()
    await pg.wait_for_timeout(400)


def sample_as_fasta(name):
    """pBR322's bases out of the sample GenBank file, written as a FASTA
    under another name.

    The point is to get **two identical constructs under two names** into the
    library, which no button can do: adding the construct on screen twice is
    recognised as the same one, which is the right behaviour and leaves this
    case unreachable from the UI. A file is how it really happens — somebody
    is sent a construct they already have under another name.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    text = io.open(os.path.join(here, "..", "..", "samples", "pBR322.gb"), encoding="utf-8").read()
    lines = text.splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip().startswith("ORIGIN"))
    bases = []
    for line in lines[start + 1:]:
        if line.startswith("//"):
            break
        bases.append("".join(c for c in line if c.isalpha()))
    seq = "".join(bases).upper()
    assert len(seq) == 4361, f"read {len(seq)} bases, not pBR322"
    path = os.path.join(tempfile.gettempdir(), f"{name}.fa")
    with io.open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f">{name} the same molecule under another name\n")
        for i in range(0, len(seq), 70):
            f.write(seq[i : i + 70] + "\n")
    return path


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        # Two constructs in the library: pBR322 and pUC19, added the way a
        # person adds them.
        for sample in ("pbr322", "puc19"):
            await pg.goto(f"http://localhost:8080/?sample={sample}")
            await pg.wait_for_selector(".seqinfo", timeout=60000)
            await pg.get_by_role("button", name="Library", exact=True).click()
            await pg.wait_for_timeout(400)
            await pg.get_by_role("button", name=re.compile("^Add the one on screen$")).click()
            await pg.wait_for_timeout(600)

        await pg.get_by_role("button", name="Tell apart").click()
        await pg.wait_for_timeout(500)
        res["offered"] = await rows(pg)
        # The library renames to what a GenBank LOCUS line can hold, so
        # pBR322 is in there as SYNPBR322. Read the names rather than
        # assuming them: this script asserted "pBR322" at first and failed
        # for a reason that had nothing to do with what it was checking.
        shown_names = [r["name"] for r in res["offered"]]
        first = next(n for n in shown_names if "PBR322" in n.upper())
        second = next(n for n in shown_names if "PUC19" in n.upper())
        res["button_with_none"] = (
            await pg.locator(".library .panel-controls button").first.text_content() or ""
        ).strip()

        await tick(pg, first)
        res["button_with_one"] = (
            await pg.locator(".library .panel-controls button").first.text_content() or ""
        ).strip()
        res["answer_with_one"] = await answer(pg)

        await tick(pg, second)
        await pg.get_by_role("button", name=re.compile("Which digest tells them apart")).click()
        await pg.wait_for_timeout(2500)
        res["two"] = await answer(pg)
        res["names"] = [first, second]
        res["alternatives"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.library h4')]
                 .some(h => h.textContent.trim() === 'Or')"""
        )
        res["fits_the_pane"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.panel');
                 const v = document.querySelector('.verdict');
                 if (!pane || !v) return null;
                 const p = pane.getBoundingClientRect(), b = v.getBoundingClientRect();
                 return {
                   right_overflow: Math.round(b.right - p.right),
                   pane_scrolls_sideways: pane.scrollWidth > pane.clientWidth + 2,
                 };
               }"""
        )

        # ---- the gel it points at is the gel you get ----
        # The construct on screen is pUC19 (the last one added), so the
        # digest shown is pUC19's lane of the answer.
        await pg.get_by_role("button", name=re.compile("on the gel")).click()
        await pg.wait_for_timeout(1200)
        res["after_click"] = await pg.evaluate(
            """() => ({
                 tab: (document.querySelector('.tabs button.active') || {}).textContent,
                 chips: [...document.querySelectorAll('.panel .chips .chip.on')]
                   .map(c => c.textContent.trim()),
                 // The numbers drawn beside the gel's own bands: the
                 // artifact, not the table that fed it.
                 bands: [...document.querySelectorAll('.gel text.gel-size')]
                   .map(t => t.textContent.trim()),
                 fragments: [...document.querySelectorAll('.panel table.list tbody tr td.num')]
                   .map(td => td.textContent.trim()),
               })"""
        )

        # ---- unticking drops the answer ----
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(400)
        await pg.get_by_role("button", name="Tell apart").click()
        await pg.wait_for_timeout(400)
        res["answer_survived_the_tab_switch"] = (await answer(pg))["verdict"]
        await tick(pg, second)
        res["after_unticking"] = await answer(pg)

        # ---- a construct against a copy of itself, read in from a file ----
        twin = sample_as_fasta("pbr322_again")
        # "Add a file…" lives in the Constructs view, not this one.
        await pg.get_by_role("button", name=re.compile(r"^Constructs \(")).click()
        await pg.wait_for_timeout(400)
        await pg.locator(".library-import input[type=file]").set_input_files(twin)
        await pg.wait_for_timeout(1500)
        await pg.get_by_role("button", name="Tell apart").click()
        await pg.wait_for_timeout(400)
        names = [r["name"] for r in await rows(pg)]
        res["library_after_copy"] = names
        twins = [n for n in names if "PBR322" in n.upper()]
        res["twins"] = twins
        if len(twins) >= 2:
            for n in twins[:2]:
                await tick(pg, n)
            await pg.get_by_role("button", name=re.compile("Which digest tells them apart")).click()
            await pg.wait_for_timeout(2500)
            res["same_molecule"] = await answer(pg)

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=2, ensure_ascii=False))
    bad = []

    names = [r["name"] for r in res["offered"]]
    if len(names) != 2 or not any("PBR322" in n.upper() for n in names) or not any(
        "PUC19" in n.upper() for n in names
    ):
        bad.append(f"the library offered {names}")
    if not all(r["tick"] == "☐" for r in res["offered"]):
        bad.append(f"something was ticked before anything was picked: {res['offered']}")
    if "Pick 2 more" not in res["button_with_none"]:
        bad.append(f"with nothing picked the button says {res['button_with_none']!r}")
    if "Pick 1 more" not in res["button_with_one"]:
        bad.append(f"with one picked the button says {res['button_with_one']!r}")
    if res["answer_with_one"]["verdict"]:
        bad.append("an answer was shown for one construct")

    two = res["two"]
    if not two["verdict"] or "Cut with" not in two["verdict"]:
        bad.append(f"no enzyme was named for two different plasmids: {two['verdict']!r}")
    if two["colour"] != "ok":
        bad.append(f"a complete answer is drawn {two['colour']!r}")
    if len(two["lines"]) < 3:
        bad.append(f"fewer lines than one per construct plus a reason: {two['lines']}")
    for n in res["names"]:
        if not any(l.startswith(n) for l in two["lines"]):
            bad.append(f"no lane line for {n}: {two['lines']}")
    if not two["button"] or "on the gel" not in two["button"]:
        bad.append("the answer does not offer to show the gel")
    if not res["alternatives"]:
        bad.append("no alternatives were offered at all")

    fit = res["fits_the_pane"]
    if not fit:
        bad.append("could not measure the pane")
    elif fit["right_overflow"] > 0 or fit["pane_scrolls_sideways"]:
        bad.append(f"the answer does not fit the pane: {fit}")

    # The gel really is the one named, carrying the sizes that were promised.
    enzyme = (two["button"] or "").replace("Show ", "").replace(" on the gel", "").strip()
    after = res["after_click"]
    if (after["tab"] or "").strip() != "Digest":
        bad.append(f"the gel button left us on {after['tab']!r}")
    if not any(enzyme in c for c in after["chips"]):
        bad.append(f"{enzyme} is not loaded in the digest: {after['chips']}")
    # pUC19's own lane, as the answer worded it, e.g. "pUC19: 2.7 kb."
    lane = next((l for l in two["lines"] if l.startswith(res["names"][1])), "")
    promised = re.findall(r"([\d.]+)\s*kb", lane) + [
        f"{int(x) / 1000:.1f}" for x in re.findall(r"(\d+)\s*bp", lane)
    ]
    shown = " ".join(after["fragments"] + after["bands"])
    for kb in promised:
        bases = round(float(kb) * 1000)
        if not any(abs(int(m) - bases) <= 60 for m in re.findall(r"(\d{3,6})", shown)):
            bad.append(f"the answer promised a {kb} kb band and the gel shows {shown!r}")
    if not promised:
        bad.append(f"could not read the promised bands out of {lane!r}")

    if res["answer_survived_the_tab_switch"]:
        bad.append("the answer outlived the tab switch, so it could describe another set")
    if res["after_unticking"]["verdict"]:
        bad.append("unticking a construct left the old answer on screen")

    if len(res.get("twins", [])) < 2:
        bad.append(f"could not get two copies of pBR322 into the library: {res['library_after_copy']}")
    else:
        same = res.get("same_molecule") or {}
        if "are the same sequence" not in (same.get("verdict") or ""):
            bad.append(f"two copies of one construct were not called the same: {same.get('verdict')!r}")
        if same.get("button"):
            bad.append("an enzyme was offered to tell two identical constructs apart")

    if res["errors"]:
        bad.append(f"console errors: {res['errors']}")

    if bad:
        print("\nFAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("\nPASS: the digest it names is the digest you run.")


asyncio.run(main())
