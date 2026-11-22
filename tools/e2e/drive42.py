"""The verification record: the verdict written down well enough to keep.

A verdict on a screen settles an argument today. A regulated team needs the
same thing in a file they can attach to a batch record and an auditor can
check two years from now — and the whole value of such a file is in the parts
that are easy to leave out.

So this check downloads the real record and reads it, rather than checking
that a button exists. What it holds the file to is exactly the three things
that make it evidence rather than a note:

- it names the **exact sequence** it was about, by fingerprint, so anybody
  holding the files can tell whether the record is about them;
- it writes out **every unread stretch by position**, because a percentage
  can be read past and a plasmid going into a freezer with paperwork saying
  it was checked is the failure this exists to prevent;
- it carries **the standard it judged by** and says, in as many words, that
  it is not signed.

It is written twice over, for a confirmed construct and for one with a real
fault in it, since a record that said the right thing only when the news was
good would be worse than none.

    uv run --no-project --with playwright --with biopython python drive42.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces42"


def fingerprint(data: bytes) -> str:
    """The same FNV-1a Ori writes into the record (dna::fingerprint)."""
    h = 0xCBF29CE484222325
    for b in data:
        h ^= b
        h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return "%08x" % (h & 0xFFFFFFFF)


def build(seq, tet_start):
    TRACES.mkdir(parents=True, exist_ok=True)
    n = len(seq)

    # One tube, one stem: since `colonies.rs` (2026-11-20) Verify groups
    # traces by what comes before the last underscore or dash, so names
    # without one read as a plate of separate colonies and the plate view
    # replaces the single verdict these checks are about.
    def one(name, start, length, reverse=False, drop=None):
        bases = bytearray(mkab1.read_from(seq, start, length))
        if drop is not None:
            del bases[(drop - start) % n]
        bases = bytes(bases)
        if reverse:
            bases = mkab1.revcomp(bases)
        path = TRACES / f"{name}.ab1"
        mkab1.write(str(path), bases, mkab1.trace_quality(len(bases)), name)
        return str(path)

    full, at, i = [], 0, 0
    while at < n:
        full.append(one(f"pbr_w{i}f", at, 850))
        full.append(one(f"pbr_w{i}r", at, 850, reverse=True))
        at += 700
        i += 1
    target = tet_start + 450
    broken = full + [
        one("pbr_fsf", target - 300, 800, drop=target),
        one("pbr_fsr", target - 300, 800, reverse=True, drop=target),
    ]
    return {"full": full, "broken": broken, "partial": [one("pbr_part", 200, 900)]}, target


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000}, accept_downloads=True)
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
        tet_row = " ".join((await pg.locator("tr", has_text="tet").first.inner_text()).split())
        tet_start = int(re.search(r"(\d+)\.\.", tet_row)[1]) - 1
        res["seq_fingerprint"] = fingerprint(seq)

        traces, target = build(seq, tet_start)
        res["target"] = target + 1

        # Name the checker, the way the version history is named.
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(400)
        if await pg.locator(".view-switch button", has_text="History").count():
            await pg.locator(".view-switch button", has_text="History").click()
            await pg.wait_for_timeout(400)
        who_box = pg.locator("input[placeholder*='name' i]").first
        if await who_box.count():
            await who_box.fill("K. Nanda")
            await pg.wait_for_timeout(300)
            res["named_checker"] = True
        else:
            res["named_checker"] = False

        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Verify").click()
        await pg.wait_for_timeout(400)

        async def record_for(files):
            if await pg.locator(".panel button", has_text="Clear").count():
                await pg.locator(".panel button", has_text="Clear").click()
                await pg.wait_for_timeout(300)
            await pg.locator(".panel input[type=file]").set_input_files(files)
            await pg.wait_for_timeout(2500)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            # `.record-save` is shared by several buttons in this view now
            # (download the record, add it to the history, search the
            # library for what these reads really are), so the one wanted
            # has to be named rather than picked by position.
            save = pg.locator(".record-save button").filter(has_text="the record")
            async with pg.expect_download() as dl:
                await save.first.click()
            d = await dl.value
            path = OUT / d.suggested_filename
            await d.save_as(str(path))
            return verdict, d.suggested_filename, path.read_text(encoding="utf-8")

        res["confirmed_verdict"], res["confirmed_file"], confirmed = await record_for(traces["full"])
        res["broken_verdict"], _, broken = await record_for(traces["broken"])
        res["partial_verdict"], _, partial = await record_for(traces["partial"])
        await pg.screenshot(path=f"{OUT}/42-record.png")
        res["confirmed_record"] = confirmed
        res["broken_head"] = broken[:400]
        res["errors"] = errors
        await b.close()

    # Everything below reads the downloaded files, not the page.
    checks = {
        "the record is named after the construct": res["confirmed_file"].endswith("-sequencing-record.txt"),
        # The page says "Confirmed"; the record shouts it. Both are checked,
        # against the text each actually uses.
        "a clean walk is confirmed on screen": "Confirmed" in res["confirmed_verdict"],
        "and in the record": "VERDICT        CONFIRMED" in confirmed,
        # Identity: the record must pin the exact molecule.
        "the record names the exact sequence": res["seq_fingerprint"] in confirmed,
        "and its length and topology": "4361 bp, circular" in confirmed,
        "and who checked it, and when": "K. Nanda" in confirmed and re.search(r"Checked\s+\d{4}-\d{2}-\d{2}", confirmed) is not None,
        # The standard, in every record.
        "the standard travels with the record": "HOW THIS WAS DECIDED" in confirmed and "Q30" in confirmed,
        "and it admits it is not signed": "not signed" in confirmed and "does not verify" in confirmed,
        # Coverage, stated both ways round.
        "coverage is stated": "Read at all" in confirmed and "Read on both strands" in confirmed,
        "a fully read construct says no stretch was missed": "Unread stretches      none" in confirmed,
        "every read is listed with where it landed": confirmed.count("fwd") >= 3 and confirmed.count("rev") >= 3,
        # The bad news case.
        "a broken construct says so": "DIFFERS FROM ITS DESIGN" in broken,
        "the fault is written with its position": f"base {res['target']}" in broken,
        "and named as a frameshift in the gene": "FRAMESHIFT in tet" in broken,
        "and who saw it": "seen by" in broken and "both strands" in broken,
        # The one that lets a wrong plasmid through.
        "a partial check is not confirmed": "NOT FULLY READ" in partial,
        "and every unread stretch is written out": len(re.findall(r"^\s+\d+\.\.\d+\s+\(\d+ bp\)", partial, re.M)) >= 1,
        "no console errors": not res["errors"],
    }
    print(json.dumps({k: v for k, v in res.items() if k != "confirmed_record"}, indent=1)[:1500])
    print("\n--- the record, as downloaded ---")
    print(res["confirmed_record"][:1800])
    print("--- end ---\n")
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
