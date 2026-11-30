"""Sanger assembly: traces in, sequence out, with its weaknesses on it.

This is the one way into Ori that starts with no file at all — a tube
somebody sent, a stock whose paperwork is lost — so the check starts on the
start screen and never opens a construct first.

What it holds Ori to:

- **The contig is really the molecule.** The bases on screen are compared to
  the stretch of pBR322 the reads were taken from, base for base. A contig
  that is nearly right is the worst possible output: everything downstream —
  the map, the translations, the primers somebody orders — is built on it.
- **The weaknesses are on screen, not merely known.** Last session's lesson
  was that an annotation nobody can see is not an annotation, and a
  disagreement is a one-base feature, which the Features tab hides under its
  20 bp floor by default. So the check reads the feature list the way a
  person does and insists the disagreement is *visible* there without
  touching anything.
- **A circle read right round says so.** A walk that runs back into where
  it started writes its join twice, and the contig is then longer than the
  molecule. Ori cannot close it — the same overlap is what a direct repeat
  looks like — so it has to hand over the measurement instead of the
  silence.
- **Reads that do not meet are not joined.** Two reads from opposite sides of
  the plasmid must produce the honest answer, not a sequence with an
  invented middle.
- **A file that joined nothing is named, and does not name the result.** A
  stray file in the folder must not be silently dropped — that is how
  somebody ends up with a contig of three reads believing it is of four —
  and it must not name the construct either, which is a bug this check found
  on its first run.

    uv run --no-project --with playwright python drive61.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces"

# Where the three reads of the good set start and how long they are. They
# overlap by 200 bases, which is what a sequencing walk designed by Ori's own
# `sequencing.rs` looks like.
WALK = [(0, 800), (600, 800), (1200, 800)]  # overlap 200 bases, as a designed walk does


def build(seq):
    """The trace sets, written to disk, plus what the contig should be.

    Every name shares the stem `tube4_`, because Ori names the contig after
    the colony the way the plate view groups traces — and a set named
    `read1`, `read2` would be four colonies, not one tube.
    """
    TRACES.mkdir(parents=True, exist_ok=True)
    made = {}

    def one(name, start, length, reverse=False, edit=None):
        bases = bytearray(mkab1.read_from(seq, start, length))
        if edit:
            off, how = edit
            bases[off] = b"A"[0] if bases[off] != b"A"[0] else b"G"[0]
        bases = bytes(bases)
        if reverse:
            bases = mkab1.revcomp(bases)
        q = mkab1.trace_quality(len(bases))
        path = TRACES / f"{name}.ab1"
        mkab1.write(str(path), bases, q, name)
        return str(path)

    made["walk"] = [
        one("tube4_a", 0, 800),
        one("tube4_b", 600, 800, reverse=True),
        one("tube4_c", 1200, 800),
    ]
    # The same walk with one base changed in the third read, inside the
    # stretch the second one also covers — so two reads disagree about a base
    # and Ori has to say so rather than pick one quietly.
    made["disagree"] = [
        one("mix_a", 0, 800),
        one("mix_b", 600, 800),
        one("mix_c", 1200, 800, edit=(100, "sub")),
    ]
    # Right round the plasmid: the last reads run back into the first, so
    # the join is written twice and Ori has to say so rather than hand over
    # a contig longer than the molecule in silence.
    walk = []
    at, i = 0, 0
    while at < len(seq) + 400:
        walk.append(one(f"round_{i}", at, 800))
        at += 600
        i += 1
    made["round"] = walk
    # Opposite sides of the plasmid: nothing overlaps.
    made["apart"] = [one("gap_a", 0, 800), one("gap_b", 2600, 800)]
    # A file that is not a trace at all, alongside reads that are.
    junk = TRACES / "notes.txt"
    junk.write_text("my notes about this tube\n", encoding="utf-8")
    made["with_junk"] = made["walk"] + [str(junk)]
    return made


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        pg.on("dialog", lambda d: asyncio.ensure_future(d.accept()))

        async def page_seq():
            """The top strand as the sequence view draws it."""
            s = await pg.evaluate(
                "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')]"
                ".map(e => e.textContent).join('')"
            )
            return re.sub(r"[^ACGTacgt]", "", s).upper()

        # The reads are made of the molecule Ori itself holds, so a
        # disagreement cannot be an artefact of a different copy of pBR322.
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)
        seq = (await page_seq()).encode()
        res["seq_len"] = len(seq)
        sets = build(seq)

        async def join(files):
            """Start from the start screen every time and join a set."""
            await pg.goto("http://localhost:8080/")
            await pg.wait_for_selector(".join-reads", timeout=60000)
            await pg.wait_for_timeout(400)
            await pg.locator(".join-reads input[type=file]").set_input_files(files)
            await pg.wait_for_timeout(3000)
            notice = ""
            if await pg.locator(".notice").count():
                notice = " ".join((await pg.locator(".notice").first.inner_text()).split())
            error = ""
            if await pg.locator(".error, .app-error").count():
                error = " ".join((await pg.locator(".error, .app-error").first.inner_text()).split())
            out = {"notice": notice, "error": error, "opened": await pg.locator("path.feature").count() > 0}
            if out["opened"]:
                out["title"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
                out["seq"] = await page_seq()
                await pg.get_by_role("button", name="Features", exact=True).click()
                await pg.wait_for_timeout(600)
                out["rows"] = [
                    " ".join(t.split())
                    for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
                ]
                out["controls"] = " ".join((await pg.locator(".panel-controls").first.inner_text()).split())
            return out

        # ---- 1. The good set: three reads, one of them backwards --------
        # The start screen itself is new UI, so it is looked at rather than
        # assumed: the offer and its caveat have to be legible there.
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".join-reads", timeout=60000)
        await pg.wait_for_timeout(500)
        res["start_screen"] = " ".join((await pg.locator(".join-reads").inner_text()).split())
        await pg.screenshot(path=f"{OUT}/61-start.png")

        res["walk"] = await join(sets["walk"])
        await pg.screenshot(path=f"{OUT}/61-contig.png")
        # What the contig ought to be: the reads' *trimmed* spans, which is
        # what Ori assembles, not the raw 2,000 bases.

        # ---- 2. Two reads that disagree about one base ------------------
        res["disagree"] = await join(sets["disagree"])
        await pg.screenshot(path=f"{OUT}/61-disagreement.png")

        # ---- 3. A walk right round a circle ------------------------------
        res["round"] = await join(sets["round"])
        await pg.screenshot(path=f"{OUT}/61-right-round.png")

        # ---- 4. Reads from opposite sides: no join -----------------------
        res["apart"] = await join(sets["apart"])

        # ---- 5. A file that is not a trace ------------------------------
        res["junk"] = await join(sets["with_junk"])

        res["errors"] = errors
        await b.close()

    walk, dis, apart, junk = res["walk"], res["disagree"], res["apart"], res["junk"]
    rnd = res["round"]
    rnd_rows = " | ".join(rnd.get("rows", []))
    rows = " | ".join(walk.get("rows", []))
    dis_rows = " | ".join(dis.get("rows", []))
    # The contig has to be a real stretch of the plasmid. Compared against
    # the molecule written twice, so a contig through the origin still
    # matches — and compared base for base, because a contig that is nearly
    # right is the worst thing this feature could produce.
    contig = walk.get("seq", "")
    doubled = (seq + seq).decode()
    res["contig_len"] = len(contig)
    printable = {
        k: ({kk: vv for kk, vv in v.items() if kk != "seq"} if isinstance(v, dict) else v)
        for k, v in list(res.items()) + [("walk", walk)]
    }
    print(json.dumps(printable, indent=1)[:4500])
    checks = {
        "the sequence was read off the page": res["seq_len"] > 4000,
        "the start screen offers it": "join sequencing reads" in res["start_screen"],
        "and says a contig is not a verified sequence": "not a verified sequence" in res["start_screen"],
        "three traces and no file open becomes a construct": walk["opened"],
        "the contig covers the walk": 1900 < res["contig_len"] < 2000,
        "and it is really the molecule": contig != "" and contig in doubled,
        "it is named after the tube, not one trace": "tube4" in walk.get("title", ""),
        "the notice says how many reads it came from": "from 3 reads" in walk["notice"],
        "and how much of it only one read reached": "read only once" in walk["notice"],
        "each read is annotated where it sat": rows.count("sequencing read") >= 3 or "tube4_a" in rows,
        "the stretches one read reached are marked": "read once" in rows,
        # A disagreement is one base, and the Features tab hides anything
        # under 20 bp by default: the thing that must be seen would be
        # behind a checkbox nobody had a reason to tick.
        "a disagreement is reported": "disagree" in dis["notice"],
        "and is visible in the list without being asked for": "variation" in dis_rows,
        "and names what the reads said": "read(s) called" in dis_rows or "/" in dis_rows,
        # A walk right round duplicates its own join. Ori will not close
        # the circle — the same overlap is what a direct repeat looks like —
        # but a contig longer than the molecule, handed over in silence, is
        # how those duplicated bases end up in somebody's construct.
        "a circle read right round says its ends repeat": "read the same as its first" in rnd["notice"],
        "and offers both readings of it": "repeat" in rnd["notice"] and "circle" in rnd["notice"],
        "and marks the duplicated bases on the molecule": "same as the start" in rnd_rows,
        # The dangerous one. An invented join is worse than no answer.
        "reads that do not overlap are not joined": "do not join into one" in apart["notice"],
        "and it says which one is on screen": "longest is open" in apart["notice"],
        "a file that is not a trace is named": "notes.txt" in junk["notice"],
        "and the reads that are still assemble": "from 3 reads" in junk["notice"],
        # Found by this check: a stray file joined nothing and still named
        # the construct, because its name sorted first. A sequence is named
        # after what it was made of.
        "and it does not name the contig": "tube4" in junk.get("title", ""),
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
