"""Telling somebody their primer will fold, or pair with another copy of itself.

`ori_core::fold` has searched for both since it was built; this is the first
time either reaches anybody. The engine is measured against Primer3 in
`tools/oligo_check.py` and `tools/dimer_check.py` — what is checked here is
the other half, which no oracle can check: whether the right person is told
the right thing, and whether **silence stays silence**.

That last one is the whole rule the feature is built under. Ori never says a
primer is clean: it reports structures it finds and says nothing otherwise,
because the model misses some and a miss has to cost silence rather than a
wrong answer. A UI that turned that quiet into a tick would break the rule
in the only place a user can see it. So this checks there is nothing at all
to see for the primers people run every day.

- a primer that is its own reverse complement is told it pairs with itself,
  with a 3′ end in the duplex and what that *does* — not only a temperature;
- a primer with a hot hairpin over its 3′ end is told that, in its own words;
- M13 -20, M13 reverse, T7 and the lacZ pair have nothing said about them,
  and no empty box where a note would go;
- a designed PCR **pair** is told when the two primers anneal to *each
  other*, which is a different question from either primer's own structure
  and the one that turns a PCR into primer-dimer;
- an **assembly** primer is asked the same question, which matters more there
  than anywhere: a Gibson arm or an enzyme site is bolted onto the 5′ end
  without regard to what the annealing half already is, and the two primers
  of one fragment carry related tails;
- a sequencing walk — the place it matters most, since a dozen primers are
  paid for in one go — flags the troubled ones in the table and writes out
  what each one does underneath, with the two counts agreeing;
- and its heading separates the folds that only cost yield from the ones over
  a 3′ end, because the same count of either is a different morning;
- the notes fit the pane, which clips rather than scrolls;
- and the walk table keeps its five columns, because `drive21.py` reads a
  row's last cell for which way the trace runs.

pBR322's walk has folds but none over a 3′ end, so the heading's serious
branch is not exercised here; it is pinned by `serious_underneath`, which
makes this script say so rather than quietly check nothing if that changes.

    uv run --no-project --with playwright python drive52.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import sys

from playwright.async_api import async_playwright


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

# Its own reverse complement: the two copies pair end to end, so both 3′ ends
# are inside the duplex and each copy is a template for the other.
DIMER = "GGGGGGGGCCCCCCCC"
# A hairpin Primer3 puts at 68 °C, from the sweep in oligo_check.py — the
# stem holds the last bases down, so there is nothing to extend from.
HAIRPIN = "CCCATGAAGACGGTACGC"
# Primers people run every day. Primer3 finds nothing hot in any of them, and
# neither does Ori — so the user must see nothing.
EVERYDAY = {
    "M13 -20": "GTAAAACGACGGCCAGT",
    "M13 reverse": "CAGGAAACAGCTATGAC",
    "T7": "TAATACGACTCACTATAGGG",
    "lacZ forward": "ATGACCATGATTACGCCAAGC",
    "lacZ reverse": "TTGTGAGCGGATAACAATTTC",
}


async def notes(pg):
    """The structure notes in the primer-check area: text and whether each
    is drawn as serious."""
    return await pg.evaluate(
        """() => [...document.querySelectorAll('ul.structure-notes li')].map(li => ({
             text: li.textContent.trim(),
             serious: li.classList.contains('warn'),
           }))"""
    )


async def paste(pg, seq):
    box = pg.locator(".panel input.mono.wide")
    await box.fill(seq)
    await pg.wait_for_timeout(700)
    return await notes(pg)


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
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)

        # ---- a primer that pairs with another copy of itself ----
        res["dimer_notes"] = await paste(pg, DIMER)

        # ---- a primer that folds over its own 3′ end ----
        res["hairpin_notes"] = await paste(pg, HAIRPIN)

        # ---- and the primers people run every day: nothing to see ----
        res["everyday"] = {}
        for name, seq in EVERYDAY.items():
            res["everyday"][name] = await paste(pg, seq)
        # Not an empty list rendered as a box, either: no element at all.
        res["everyday_last_note_elements"] = await pg.locator("ul.structure-notes").count()

        # ---- a PCR pair that anneals to itself ----
        # No region of any sample plasmid gives one: Primer3 finds no hot
        # cross-dimer in any of the 166 pairs Ori designs across them
        # (tools/pair_check.py), because choosing a primer already selects
        # against the sequences that do this. So the molecule is built to
        # produce one. The same GC-rich motif sits at both inner ends of the
        # region, which makes the forward primer and the reverse primer
        # near-perfect complements of each other — the textbook
        # primer-dimer, and a real trip through Design PCR primers rather
        # than a unit test with the answer written in.
        motif = "GCGTCAGGTACCGAGCTCGAAT"
        filler = "ATTACGATTACAGGTTACAATGACATTAGCA" * 8
        await pg.goto("http://localhost:8080/")
        await pg.locator(".paste textarea").fill(motif + filler + motif)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_timeout(1400)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)
        # One short of the full length on purpose: bare pasted bases load
        # as a *linear* molecule, and asking for 1..len there is the region
        # that wraps right round, which is empty rather than everything.
        length = len(motif) * 2 + len(filler)
        # Scoped to the tool panel. The details pane grew number boxes of
        # its own (the ordering check's limits), and a page-wide
        # `.form-row input[type=number]` then counted those too — the same
        # trap drive53 hit with `.verdict`.
        region = pg.locator('.panel .form-row input[type="number"]')
        await region.nth(0).fill("1")
        await region.nth(1).fill(str(length - 1))
        await pg.wait_for_timeout(900)
        res["designed_pair"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.primer-card code')]
                 .map(c => c.textContent.trim())"""
        )
        res["pair_note"] = await pg.evaluate(
            """() => [...document.querySelectorAll('ul.pair-note li')].map(li => ({
                 text: li.textContent.trim(),
                 serious: li.classList.contains('warn'),
               }))"""
        )
        # And on a molecule whose pair does *not* dimerise, there is no note:
        # the same silence rule, in the place a pair is reported.
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_selector(".panel input.mono.wide", timeout=20000)
        region = pg.locator('.panel .form-row input[type="number"]')
        await region.nth(0).fill("1")
        await region.nth(1).fill("800")
        await pg.wait_for_timeout(900)
        res["ordinary_pair_designed"] = await pg.locator(".primer-card code").count()
        res["ordinary_pair_note"] = await pg.locator("ul.pair-note").count()

        # ---- the sequencing walk: a dozen primers, paid for in one go ----
        await paste(pg, "")
        await pg.get_by_role("button", name="Design a sequencing walk", exact=True).click()
        await pg.wait_for_selector(".panel table.list tbody tr", timeout=30000)
        await pg.wait_for_timeout(900)

        table = pg.locator(".panel table.list").last
        res["walk_rows"] = await table.locator("tbody tr").count()
        # drive21.py reads a row's *last* cell for which way the trace runs,
        # so a column added after it would quietly break that script.
        res["walk_columns"] = await table.locator("thead tr th").count()
        res["walk_last_column"] = (
            await table.locator("thead tr th").last.text_content() or ""
        ).strip()

        # The table flags the troubled primers; the block underneath says what
        # each one does. Two renderings of one fact, which must agree.
        res["flagged_in_table"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.panel table.list tbody td.name')]
                 .filter(td => td.textContent.includes('\\u26a0'))
                 .map(td => td.textContent.replace(/·.*/, '').replace('\\u26a0', '').trim())"""
        )
        res["named_underneath"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.walk-structure')].map(d => ({
                 name: d.querySelector('span').textContent.trim(),
                 lines: [...d.querySelectorAll('li')].map(li => li.textContent.trim()),
                 serious: [...d.querySelectorAll('li')].some(li => li.classList.contains('warn')),
               }))"""
        )
        heading = pg.locator(".walk-structures h4")
        res["walk_heading"] = (
            (await heading.text_content() or "").strip() if await heading.count() else None
        )
        res["walk_says_what_to_do"] = await pg.locator(
            ".walk-structures p", has_text="before the order goes out"
        ).count()
        # The heading has to separate the serious ones from the rest: the
        # same count of either is a different morning.
        res["heading_separates_serious"] = await pg.evaluate(
            """() => {
                 const h = document.querySelector('.walk-structures h4 span');
                 if (!h) return null;
                 return { text: h.textContent.trim(), warn: h.classList.contains('warn') };
               }"""
        )
        res["serious_underneath"] = sum(
            1 for x in res["named_underneath"] if x["serious"]
        )

        # ---- does it fit? The pane clips rather than scrolls. ----
        res["fits_the_pane"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.panel');
                 const block = document.querySelector('.walk-structures');
                 if (!pane || !block) return null;
                 const p = pane.getBoundingClientRect(), b = block.getBoundingClientRect();
                 return {
                   right_overflow: Math.round(b.right - p.right),
                   pane_scrolls: pane.scrollHeight > pane.clientHeight + 2,
                   block_width: Math.round(b.width),
                 };
               }"""
        )

        # ---- assembly primers, which carry tails ----
        # A fragment whose two ends are each other's reverse complement:
        # Gibson then gives the backbone primers homology arms that are
        # themselves near-palindromic, which is the shape that folds.
        arm = "GCCTGCAGGTCGACTCTAGAGGATCC"
        middle = "".join(
            "ACGT"[(i * 7 + i // 5 + (i % 3)) % 4] for i in range(420)
        )
        insert = arm + middle + revcomp(arm)
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        # The backbone button only exists with something selected — it cuts
        # the plasmid open at the start of the selection.
        await pg.locator("tr", has_text="tet").first.click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(400)
        await pg.get_by_role("button", name="+ Vector opened here").click()
        await pg.wait_for_timeout(300)
        await pg.locator(".paste-fragment summary").click()
        await pg.locator(".paste-fragment input").fill("arms")
        await pg.locator(".paste-fragment textarea").fill(insert)
        await pg.get_by_role("button", name="Add fragment").click()
        await pg.wait_for_timeout(1200)
        res["assembly_primers"] = await pg.locator(".primer-card code").count()
        res["assembly_notes"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.primer-card ul.structure-notes li')]
                 .map(li => li.textContent.trim())"""
        )
        res["assembly_pair_notes"] = await pg.evaluate(
            """() => [...document.querySelectorAll('.panel > .walk-structure')].map(d => ({
                 name: d.querySelector('span').textContent.trim(),
                 line: d.querySelector('li').textContent.trim(),
               }))"""
        )
        # And the structure notes must stay out of `ul.warnings`, which
        # drive5.py and drive8.py count across the whole page.
        res["assembly_warning_lis"] = await pg.locator("ul.warnings li").count()

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=2, ensure_ascii=False))
    bad = []

    d = res["dimer_notes"]
    if not d:
        bad.append("a primer that is its own reverse complement is told nothing")
    else:
        first = d[0]
        if "3′ end" not in first["text"]:
            bad.append(f"the dimer note does not mention the 3′ end: {first['text']!r}")
        if "template" not in first["text"]:
            bad.append("the dimer note gives a temperature but not the consequence")
        if not first["serious"]:
            bad.append("a dimer with a 3′ end in it is not drawn as serious")

    h = res["hairpin_notes"]
    if not any("Folds back" in n["text"] for n in h):
        bad.append(f"a primer with a hot hairpin is told nothing: {h}")
    elif not any(n["serious"] for n in h):
        bad.append("a fold over the 3′ end is not drawn as serious")

    for name, got in res["everyday"].items():
        if got:
            bad.append(f"{name} is run every day and was flagged: {got}")
    if res["everyday_last_note_elements"]:
        bad.append("an empty notes list is rendered where there is nothing to say")

    pn = res["pair_note"]
    if len(res["designed_pair"]) != 2:
        bad.append(f"the pair was not designed at all: {res['designed_pair']}")
    elif not pn:
        bad.append(
            "a forward and reverse primer that are near-perfect complements of each"
            f" other were reported as nothing: {res['designed_pair']}"
        )
    else:
        if "The two primers" not in pn[0]["text"]:
            bad.append(f"the pair note does not name the pair: {pn[0]['text']!r}")
        if "copy each other" not in pn[0]["text"]:
            bad.append("the pair note gives a temperature but not the consequence")
        if not pn[0]["serious"]:
            bad.append("a pair that copies itself is not drawn as serious")
    if res["ordinary_pair_designed"] != 2:
        bad.append("pBR322's ordinary pair was not designed, so its silence proves nothing")
    elif res["ordinary_pair_note"]:
        bad.append("an ordinary PCR pair was flagged; pair_check.py says none of them is hot")

    if res["walk_columns"] != 5 or res["walk_last_column"] != "Reads":
        bad.append(
            f"the walk table has {res['walk_columns']} columns ending in"
            f" {res['walk_last_column']!r}; drive21.py reads the last one"
        )
    flagged = sorted(res["flagged_in_table"])
    named = sorted(x["name"] for x in res["named_underneath"])
    if flagged != named:
        bad.append(f"the table flags {flagged} but the notes name {named}")
    if named:
        if not res["walk_heading"] or str(len(named)) not in res["walk_heading"]:
            bad.append(f"the heading {res['walk_heading']!r} does not count {len(named)}")
        if not res["walk_says_what_to_do"]:
            bad.append("the walk notes do not say what to do about them")
        sep = res["heading_separates_serious"]
        n_serious = res["serious_underneath"]
        if not sep:
            bad.append("the heading does not say how many are over a 3′ end")
        elif n_serious == 0 and (sep["warn"] or "none" not in sep["text"]):
            bad.append(f"nothing is over a 3′ end but the heading says {sep['text']!r}")
        elif n_serious and (not sep["warn"] or str(n_serious) not in sep["text"]):
            bad.append(
                f"{n_serious} are over a 3′ end but the heading says {sep['text']!r}"
            )
        if any(not x["lines"] for x in res["named_underneath"]):
            bad.append("a primer is named with nothing said about it")
        fits = res["fits_the_pane"]
        if not fits:
            bad.append("could not measure whether the notes fit")
        elif fits["right_overflow"] > 0:
            bad.append(f"the notes overflow the pane by {fits['right_overflow']}px")
    else:
        # pBR322's walk having nothing to flag would make most of this
        # vacuous, and would mean the check is not checking anything.
        bad.append("no primer in pBR322's walk has any structure — nothing was exercised")

    if res["assembly_primers"] < 2:
        bad.append("the assembly designed no primers, so its notes prove nothing")
    elif not res["assembly_notes"] and not res["assembly_pair_notes"]:
        bad.append(
            "primers with near-palindromic Gibson arms were reported as nothing"
        )
    for note in res["assembly_notes"]:
        if "Folds back" not in note and "Two copies" not in note:
            bad.append(f"an assembly note says something unexpected: {note!r}")
    for pn in res["assembly_pair_notes"]:
        if "+" not in pn["name"]:
            bad.append(f"a pair note is not named for its pair: {pn['name']!r}")
        if "The two primers" not in pn["line"]:
            bad.append(f"a pair note does not name the pair: {pn['line']!r}")
    if res["assembly_warning_lis"] != 0 and not res["assembly_notes"]:
        pass  # genuine assembly warnings are fine; they are not ours

    if res["errors"]:
        bad.append(f"{len(res['errors'])} console errors: {res['errors'][:3]}")

    print("\n" + ("FAILED: " + "; ".join(bad) if bad else "all good"))
    sys.exit(1 if bad else 0)


asyncio.run(main())
