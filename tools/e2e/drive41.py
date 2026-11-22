"""The verdict: is this construct the one on screen?

Ori could plan a sequencing walk but never read the traces back. This drives
the whole way round — drop .ab1 files on a plasmid, get an answer — and holds
Ori to the three answers it is allowed to give.

The traces are built by `mkab1.py` in the format real instruments write (and
checked against Biopython there), with faults put in on purpose, so what each
set *should* say is known before Ori is asked:

1. one read of part of pBR322, clean        -> not fully read
2. reads covering all of it, clean          -> confirmed
3. the same, with a point mutation in tet   -> differs, missense, named
4. the same, with a base dropped in tet     -> differs, frameshift
5. a trace from another tube                -> no read matches

The dangerous answer is the second: a tool that says "confirmed" when it has
only seen half the molecule is worse than no tool at all, so step 1 exists to
make sure it will not.

    uv run --no-project --with playwright --with biopython python drive41.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces"


def build_traces(seq, tet_start):
    """Every trace set the check needs, written to disk."""
    TRACES.mkdir(parents=True, exist_ok=True)
    n = len(seq)
    made = {}

    # Every trace of one tube shares a stem. Since `colonies.rs`
    # (2026-11-20), Verify groups traces by what comes before the last
    # underscore or dash and judges each group as its own colony, so a set
    # named `walk0f`, `walk1f`, … reads as a plate of fourteen colonies and
    # the plate view replaces the verdict this script is about. These reads
    # are all one construct, so they are all named `pbr_*`.
    def one(name, start, length, reverse=False, edit=None):
        bases = bytearray(mkab1.read_from(seq, start, length, reverse=False))
        if edit:
            at, how = edit
            off = (at - start) % n
            if how == "sub":
                bases[off] = b"A"[0] if bases[off] != b"A"[0] else b"C"[0]
            elif how == "del":
                del bases[off]
        bases = bytes(bases)
        if reverse:
            bases = mkab1.revcomp(bases)
        q = mkab1.trace_quality(len(bases))
        path = TRACES / f"{name}.ab1"
        mkab1.write(str(path), bases, q, name)
        return str(path)

    # 1. one read: a quarter of the molecule at most.
    made["partial"] = [one("pbr_partf", 200, 900)]

    # 2. right the way round, both directions.
    full = []
    step, i, at = 700, 0, 0
    while at < n:
        full.append(one(f"pbr_w{i}f", at, 850))
        full.append(one(f"pbr_w{i}r", at, 850, reverse=True))
        at += step
        i += 1
    made["full"] = full

    # 3. the same walk with one base changed inside tet, in two reads that
    #    overlap it, so the change has two independent witnesses.
    target = tet_start + 450
    made["mutant"] = full[:] + [
        one("pbr_mutf", target - 300, 800, edit=(target, "sub")),
        one("pbr_mutr", target - 300, 800, reverse=True, edit=(target, "sub")),
    ]
    # 4. a dropped base, which is the one that wrecks a gene quietly.
    made["frameshift"] = full[:] + [
        one("pbr_fsf", target - 300, 800, edit=(target, "del")),
        one("pbr_fsr", target - 300, 800, reverse=True, edit=(target, "del")),
    ]
    # 5. something else entirely.
    other = bytes(b"ACGT"[(i * 7 + i // 3) % 4] for i in range(700))
    q = mkab1.trace_quality(len(other))
    mkab1.write(str(TRACES / "stranger.ab1"), other, q, "stranger")
    made["stranger"] = [str(TRACES / "stranger.ab1")]
    return made, target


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

        # The sequence and tet's start, read out of the page so the traces
        # are of the molecule Ori actually holds.
        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')].map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper().encode()
        tet_row = await pg.locator("tr", has_text="tet").first.inner_text()
        tet_start = int(re.search(r"(\d+)\.\.", " ".join(tet_row.split()))[1]) - 1
        res["seq_len"] = len(seq)
        res["tet_start"] = tet_start

        traces, target = build_traces(seq, tet_start)
        res["target"] = target + 1

        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Verify").click()
        await pg.wait_for_timeout(400)
        res["has_verify_view"] = await pg.locator(".panel h3", has_text="Check it against its sequencing").count()

        async def run_set(files):
            if await pg.locator(".panel button", has_text="Clear").count():
                await pg.locator(".panel button", has_text="Clear").click()
                await pg.wait_for_timeout(300)
            await pg.locator(".panel input[type=file]").set_input_files(files)
            await pg.wait_for_timeout(2500)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            klass = await pg.locator(".verdict").get_attribute("class")
            rows = [" ".join(t.split()) for t in await pg.locator(".panel table.list tr").all_inner_texts()]
            return {"verdict": verdict, "class": klass, "rows": rows}

        res["partial"] = await run_set(traces["partial"])
        await pg.screenshot(path=f"{OUT}/41-incomplete.png")
        res["full"] = await run_set(traces["full"])
        await pg.screenshot(path=f"{OUT}/41-confirmed.png")
        res["mutant"] = await run_set(traces["mutant"])
        await pg.screenshot(path=f"{OUT}/41-differs.png")
        res["frameshift"] = await run_set(traces["frameshift"])
        res["stranger"] = await run_set(traces["stranger"])

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:4000])
    mutant_rows = " | ".join(res["mutant"]["rows"])
    fs_rows = " | ".join(res["frameshift"]["rows"])
    checks = {
        "the sequence was read off the page": res["seq_len"] > 4000,
        "the Verify view is there": res["has_verify_view"] == 1,
        # The dangerous one: half a molecule read is never "confirmed".
        "one partial read is not confirmed": "Not fully read" in res["partial"]["verdict"],
        "and it says what was not read": "unread" in res["partial"]["verdict"],
        "the partial verdict is not styled as good": "ok" not in (res["partial"]["class"] or ""),
        "a full clean walk is confirmed": "Confirmed" in res["full"]["verdict"],
        "and says every base was read": "every base read" in res["full"]["verdict"],
        "a point mutation makes it differ": "Differs" in res["mutant"]["verdict"],
        "the mutation is named in tet": "tet" in mutant_rows,
        "and it is at the base it was put at": str(res["target"]) in mutant_rows,
        "a dropped base is called a frameshift": "frameshift" in fs_rows.lower(),
        "a trace from another tube matches nothing": "No read matches" in res["stranger"]["verdict"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
