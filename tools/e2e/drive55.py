"""Will these two parts read as one protein — the panel, in a real browser.

`ori_core::fusion` is unit-tested on made-up constructs and its sentences are
asserted whole. What no unit test can see is the half this script drives: that
the verdict appears under the feature list of a file somebody opened, that it
is drawn as good or bad to match what it says, and — the part that matters
most — that **the stop codon it tells you to remove is the one it selects**.

Three fixtures from `mkfusion.py`, all of them pBR322 with two extra CDS
features and not one base changed:

- `inframe.gb`  two parts of tet, abutting, in its own frame: one protein, and
  the junction shown as protein either side of a bar;
- `shifted.gb`  the same two with one base between them: out of frame by one,
  drawn as the bad answer, with the fix in bases;
- `stopped.gb`  two in-frame parts with a real stop codon between them, found
  by searching the sequence. "Select the stop codon" must select **three**
  bases whose composition is that codon's — the artifact, not the markup.

And pBR322 itself, where every coding part ends in its own stop codon: the
panel must offer nothing at all. A tool that cried "out of frame" about a
plasmid's resistance marker would be switched off within a day.

Last, the pair picker: two parts named by hand on the plain sample, which is
the way in for a file that does not announce its own fusions.

    uv run --no-project --with playwright python drive55.py <out-dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import re
import sys

from playwright.async_api import async_playwright

import mkfusion

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


async def section(pg):
    """Everything the fusion section is saying."""
    return await pg.evaluate(
        """() => {
             const cards = [...document.querySelectorAll('.verdict')].map(v => ({
               text: v.textContent.trim(),
               colour: v.classList.contains('ok') ? 'ok'
                       : v.classList.contains('bad') ? 'bad' : 'other',
             }));
             const head = [...document.querySelectorAll('.panel h3')]
               .find(h => h.textContent.includes('read as one protein'));
             return {
               present: !!head,
               cards,
               junctions: [...document.querySelectorAll('.fusion-junction .mono')]
                 .map(e => e.textContent.trim()),
               stop_button: !!document.querySelector('.fusion-junction button'),
               parts: [...document.querySelectorAll('.fusion-pick select')]
                 .map(s => [...s.options].map(o => o.textContent.trim())),
               note: [...document.querySelectorAll('.panel p.muted')]
                 .map(p => p.textContent.trim())
                 .filter(t => t.includes('separate proteins')),
             };
           }"""
    )


async def open_file(pg, path):
    await pg.goto("http://localhost:8080/")
    # Attached, not visible: the real control is a styled label over a hidden
    # input, which is how every other script here opens a file.
    await pg.wait_for_selector("input[type=file]", state="attached", timeout=60000)
    await pg.locator("input[type=file]").first.set_input_files(path)
    await pg.wait_for_selector("path.feature", timeout=30000)
    await pg.wait_for_timeout(700)


async def main():
    made = mkfusion.build(out_dir=OUT)
    res = {"stop_at": made["stop_at"], "stop_codon": made["stop_codon"], "part_bp": made["part_bp"]}

    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        # ---- in frame: one protein ----
        await open_file(pg, made["inframe"])
        res["inframe"] = await section(pg)

        # ---- one base out ----
        await open_file(pg, made["shifted"])
        res["shifted"] = await section(pg)

        # ---- a stop codon in the way, and the bases it points at ----
        await open_file(pg, made["stopped"])
        res["stopped"] = await section(pg)
        await pg.locator(".fusion-junction button").first.click()
        await pg.wait_for_timeout(700)
        res["selection"] = await pg.evaluate(
            """() => ({
                 stats: [...document.querySelectorAll('.details .stats span, .panel .stats span')]
                   .map(e => e.textContent.trim()),
                 texts: [...document.querySelectorAll('.details, .seqinfo')]
                   .map(e => e.textContent.trim().slice(0, 400)),
                 marks: document.querySelectorAll('.seq-sel').length,
               })"""
        )

        # ---- a real plasmid: three proteins, no fusions ----
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seqinfo", timeout=60000)
        await pg.wait_for_timeout(800)
        res["plain"] = await section(pg)

        # ---- the pair picker: name two parts by hand ----
        picks = pg.locator(".fusion-pick select")
        first = await picks.nth(0).evaluate("s => s.options[0].value")
        second = await picks.nth(1).evaluate("s => s.options[1].value")
        await picks.nth(0).select_option(first)
        await picks.nth(1).select_option(second)
        await pg.get_by_role("button", name="Read these two").click()
        await pg.wait_for_timeout(800)
        res["asked"] = await section(pg)

        # ---- and it fits the pane ----
        res["fits"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.panel');
                 if (!pane) return null;
                 const r = pane.getBoundingClientRect();
                 return [...pane.querySelectorAll('.fusion-pick, .fusion-junction, .verdict')]
                   .every(e => e.getBoundingClientRect().right <= r.right + 1);
               }"""
        )

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4000])

    bad = []
    part_bp = res["part_bp"]
    aa = part_bp // 3

    # --- in frame ---
    f = res["inframe"]
    if not f["present"]:
        bad.append("no fusion section on a file with two abutting parts")
    one = next((c for c in f["cards"] if "read as one protein" in c["text"]), None)
    if not one:
        bad.append(f"two parts in frame were not called one protein: {f['cards']}")
    else:
        if one["colour"] != "ok":
            bad.append(f"a working fusion is drawn {one['colour']!r}")
        if f"{aa * 2} residues" not in one["text"]:
            bad.append(f"{aa * 2} residues expected: {one['text']!r}")
    if not any("|" in j for j in f["junctions"]):
        bad.append(f"no junction shown as protein: {f['junctions']}")

    # --- out of frame ---
    s = res["shifted"]
    off = next((c for c in s["cards"] if "out of frame" in c["text"]), None)
    if not off:
        bad.append(f"one base between the parts was not called out of frame: {s['cards']}")
    else:
        if off["colour"] != "bad":
            bad.append(f"an out-of-frame junction is drawn {off['colour']!r}")
        if "1 base out of frame" not in off["text"]:
            bad.append(f"the shift is not reported as one base: {off['text']!r}")
        if "Add 2 bases" not in off["text"]:
            bad.append(f"no fix in bases: {off['text']!r}")

    # --- a stop codon in the way, and the bases it selects ---
    st = res["stopped"]
    stopped = next((c for c in st["cards"] if "stop codon" in c["text"]), None)
    if not stopped:
        bad.append(f"a stop codon between the parts was not reported: {st['cards']}")
    elif f"stop codon at {res['stop_at']}" not in stopped["text"]:
        bad.append(f"the stop is not reported at {res['stop_at']}: {stopped['text']!r}")
    if not st["stop_button"]:
        bad.append("no way to select the stop codon it says to remove")
    sel = res["selection"]
    if not sel["marks"]:
        bad.append("clicking it selected nothing on the molecule")
    # Three bases, and the composition of the codon it named. A, C, G and T
    # counts are how the details pane says what is selected, so this is the
    # artifact: the right three bases, not merely three.
    want = {b: res["stop_codon"].count(b) for b in "ACGT"}
    got = {}
    for text in sel["stats"]:
        m = re.fullmatch(r"([ACGT])\s+(\d+)", text)
        if m:
            got[m.group(1)] = int(m.group(2))
    if not got:
        bad.append(f"no base counts for the selection: {sel['stats'][:12]}")
    elif got != want:
        bad.append(f"selected {got}, which is not {res['stop_codon']} ({want})")

    # --- a real plasmid raises nothing ---
    pl = res["plain"]
    if not pl["present"]:
        bad.append("the section vanished on pBR322, which has three coding parts")
    if any("out of frame" in c["text"] or "read as one protein" in c["text"] for c in pl["cards"]):
        bad.append(f"pBR322's own genes were reported as fusions: {pl['cards']}")
    if not pl["note"]:
        bad.append("nothing explains why there is no answer on a plasmid of finished proteins")
    if len(pl["parts"]) != 2 or any(len(opts) < 3 for opts in pl["parts"]):
        bad.append(f"the pair picker does not offer pBR322's three parts: {pl['parts']}")

    # --- the pair you name is answered ---
    if not res["asked"]["cards"]:
        bad.append("naming two parts gave no answer")
    elif not any(
        re.search(r"(out of frame|read as one protein|stop codon|in frame)", c["text"])
        for c in res["asked"]["cards"]
    ):
        bad.append(f"the answer to a named pair says nothing recognisable: {res['asked']['cards']}")

    if res["fits"] is not True:
        bad.append("the fusion section is wider than the pane")
    if res["errors"]:
        bad.append(f"console errors: {res['errors']}")

    if bad:
        print("\nFAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("\nPASS: the stop codon it names is the stop codon it selects.")


asyncio.run(main())
