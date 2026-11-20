"""Which colony should I pick?

The plate is the shape the work really has. Nobody sequences *a* construct:
they pick eight colonies, miniprep them, send two reads each, and on Monday
they have a pile of trace files and a decision to make. Every tool on the
market will verify one of those colonies beautifully, one at a time, and
leave the decision — which is the whole job — on the bench.

So this drops a whole plate into the real UI at once: one colony that is
right, one with a base changed inside *tet*, one barely sequenced, and one
that is a different molecule entirely. Ori must:

- notice it is a plate rather than a tube, and not pool sixteen files from
  four colonies into one meaningless verdict;
- name the colony to pick, in a sentence somebody can act on;
- grade each of the others, with the reason on the row;
- open any one colony's own evidence on a click;
- and let a bench whose file names defeat the grouping say so and get the
  pooled check back.

    uv run --no-project --with playwright --with biopython python drive50.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "plate50"

BROKEN_AT = 400  # inside tet; 401 G->A is tet A106T, which changes the protein


def build(seq, colony, upto=None):
    """Two reads per step, both ways round, named the way a service names
    them: the colony first, the primer last."""
    out = TRACES / colony
    out.mkdir(parents=True, exist_ok=True)
    seq = seq.encode() if isinstance(seq, str) else seq
    upto = len(seq) if upto is None else upto
    files, at, i = [], 0, 0
    while at < upto:
        for tag, rev in (("T7", False), ("M13R", True)):
            bases = mkab1.read_from(seq, at, 850, reverse=rev)
            name = f"{colony}_{tag}{i}"
            mkab1.write(str(out / f"{name}.ab1"), bases, mkab1.trace_quality(len(bases)), name)
            files.append(str(out / f"{name}.ab1"))
        at += 700
        i += 1
    return files


def made_up(n, seed):
    x, out = seed, []
    for _ in range(n):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= x >> 7
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        out.append("ACGT"[(x >> 33) % 4])
    return "".join(out)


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
        await pg.wait_for_timeout(1200)
        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')]"
            ".map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper()
        res["len"] = len(seq)

        broken = list(seq)
        broken[BROKEN_AT] = "A" if broken[BROKEN_AT] != "A" else "G"

        files = []
        files += build(seq, "A5")                       # right
        files += build("".join(broken), "A1")           # one protein changed
        files += build(seq, "A2", upto=700)             # barely sequenced
        files += build(made_up(3000, 0xDEADBEEFCAFE), "A3")  # a different molecule

        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Verify").click()
        await pg.wait_for_timeout(400)
        await pg.locator(".panel input[type=file]").set_input_files(files)
        await pg.wait_for_timeout(9000)

        res["headline"] = " ".join((await pg.locator(".verdict").inner_text()).split())
        res["advice"] = " ".join((await pg.locator(".verdict ~ p").first.inner_text()).split())
        rows = await pg.locator(".panel table.list tbody tr").all_inner_texts()
        res["rows"] = [" ".join(t.split()) for t in rows]
        await pg.screenshot(path=f"{OUT}/50-plate.png")

        # One colony's own evidence, on a click.
        await pg.locator(".panel table.list tbody button.linklike", has_text="A1").first.click()
        await pg.wait_for_timeout(4000)
        res["colony_verdict"] = " ".join((await pg.locator(".verdict").inner_text()).split())
        res["colony_panel"] = " ".join((await pg.locator(".panel").inner_text()).split())
        await pg.screenshot(path=f"{OUT}/50-one-colony.png")

        back = pg.locator(".panel button.linklike", has_text="all 4 colonies")
        res["has_way_back"] = await back.count() > 0
        if res["has_way_back"]:
            await back.first.click()
            await pg.wait_for_timeout(3000)

        # And the escape for a bench whose names defeat the grouping.
        one_tube = pg.locator(".panel button", has_text="all one tube")
        res["offers_one_tube"] = await one_tube.count() > 0
        if res["offers_one_tube"]:
            await one_tube.first.click()
            await pg.wait_for_timeout(6000)
            res["pooled"] = " ".join((await pg.locator(".verdict").inner_text()).split())
            await pg.screenshot(path=f"{OUT}/50-pooled.png")

        res["overflow"] = await pg.evaluate(
            "() => { const p = document.querySelector('.panel'); return p ? p.scrollWidth - p.clientWidth : -1 }"
        )
        res["errors"] = errors
        await b.close()

    rows = res["rows"]
    row = lambda name: next((r for r in rows if r.split()[0] == name), "")
    checks = {
        "Ori sees a plate, not a tube": res["headline"].startswith("4 colonies"),
        # The sentence is the feature: a ranked list on its own invites
        # somebody to take the top row.
        "it names the colony to pick": res["advice"].startswith("Pick A5"),
        "every colony is on the list": len(rows) == 4,
        "the right one is confirmed": "confirmed" in row("A5").lower(),
        "the broken one is called broken": "broken" in row("A1").lower()
        and "protein" in row("A1").lower(),
        # A colony nobody sequenced has nothing wrong with it because there
        # is nothing there to be wrong.
        "the barely-sequenced one is not confirmed": "not confirmed" in row("A2").lower(),
        "and says how little was read": "%" in row("A2"),
        "a different molecule is said to be one": "not this construct" in row("A3").lower(),
        # A verdict a reviewer cannot check is an opinion.
        "one colony's own evidence opens on a click": "Differs" in res["colony_verdict"]
        or "differs" in res["colony_verdict"].lower(),
        "with the difference that broke it": f"{BROKEN_AT + 1}" in res["colony_panel"]
        and "A106T" in res["colony_panel"],
        "and a way back to the plate": res["has_way_back"],
        # The grouping is a guess, so it has to be reversible.
        "a bench whose names defeat it can say so": res["offers_one_tube"],
        "and gets the pooled check back": "colonies" not in res.get("pooled", "colonies"),
        "the pane still fits": res["overflow"] <= 0,
        "no console errors": not res["errors"],
    }
    print(json.dumps(res, indent=1)[:3000])
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
