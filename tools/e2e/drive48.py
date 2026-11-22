"""Then what did I sequence?

The worst verdict Ori can give is also the least informative, and in a real
lab it nearly always has the same cause: the tube was not what the label
said. A plate column read off by one, two preps swapped at the bench, a
glycerol stock named by somebody who left.

This drives that whole afternoon through the UI. Two real constructs go into
the library. Traces are built from pUC19 and handed to Ori with pBR322 on
screen — the plate was labelled wrong. Ori must:

- not confirm it;
- offer to say what the reads really are;
- name pUC19 out of the library, confirmed;
- say it in as many words — "these are reads of pUC19, not pBR322";
- and, given traces of nothing in the library, name nothing rather than
  something, because sending somebody to relabel a tube on a guess is worse
  than saying nothing.

    uv run --no-project --with playwright --with biopython python drive48.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

import mkab1
from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
TRACES = OUT / "traces48"


def build(seq, tag):
    """Reads covering a whole molecule, both ways round, as real .ab1 files."""
    out = TRACES / tag
    out.mkdir(parents=True, exist_ok=True)
    seq = seq.encode() if isinstance(seq, str) else seq
    files, at, i = [], 0, 0
    while at < len(seq):
        for rev in (False, True):
            bases = mkab1.read_from(seq, at, 850, reverse=rev)
            # `{tag}_` and not `{tag}`: see the note in drive41.py. The
            # tag is the tube, and every read of it shares that stem.
            name = f"{tag}_{i}{'r' if rev else 'f'}"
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

        async def seq_on_screen():
            s = await pg.evaluate(
                "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')].map(e => e.textContent).join('')"
            )
            return re.sub(r"[^ACGTacgt]", "", s).upper()

        async def add_to_library():
            await pg.get_by_role("button", name="Library", exact=True).click()
            await pg.wait_for_timeout(500)
            if await pg.locator(".view-switch button", has_text="Constructs").count():
                await pg.locator(".view-switch button", has_text="Constructs").click()
                await pg.wait_for_timeout(300)
            add = pg.locator(".panel button", has_text="Add the one on screen").first
            await add.scroll_into_view_if_needed()
            await add.click()
            await pg.wait_for_timeout(700)

        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.wait_for_timeout(900)
        puc = await seq_on_screen()
        await add_to_library()

        await pg.get_by_role("button", name="pBR322", exact=True).click()
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.wait_for_timeout(1200)
        await add_to_library()
        res["library_rows"] = await pg.locator(".panel table.list tbody tr").count()

        wrong_tube = build(puc, "puc")
        stranger = build(made_up(2400, 0xDEADBEEFCAFEF00D), "odd")

        async def sequence_with(files):
            await pg.get_by_role("button", name="Primers", exact=True).click()
            await pg.wait_for_timeout(300)
            await pg.locator(".view-switch button", has_text="Verify").click()
            await pg.wait_for_timeout(400)
            if await pg.locator(".panel button", has_text="Clear").count():
                await pg.locator(".panel button", has_text="Clear").first.click()
                await pg.wait_for_timeout(500)
            await pg.locator(".panel input[type=file]").set_input_files(files)
            await pg.wait_for_timeout(5000)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            ask = pg.locator(".panel button", has_text="Then what did I sequence")
            offered = await ask.count() > 0
            if offered:
                await ask.scroll_into_view_if_needed()
                await ask.click()
                await pg.wait_for_timeout(5000)
            rows = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            said = (
                " ".join((await pg.locator(".panel p.warn").first.inner_text()).split())
                if await pg.locator(".panel p.warn").count()
                else ""
            )
            muted = " ".join(
                " ".join(t.split()) for t in await pg.locator(".panel .muted").all_inner_texts()
            )
            return {"verdict": verdict, "offered": offered, "rows": rows, "said": said, "muted": muted}

        res["wrong_tube"] = await sequence_with(wrong_tube)
        await pg.screenshot(path=f"{OUT}/48-wrong-tube.png")
        res["stranger"] = await sequence_with(stranger)
        await pg.screenshot(path=f"{OUT}/48-stranger.png")

        res["overflow"] = await pg.evaluate(
            "() => { const p = document.querySelector('.panel'); return p ? p.scrollWidth - p.clientWidth : -1 }"
        )
        res["errors"] = errors
        await b.close()

    wrong, odd = res["wrong_tube"], res["stranger"]
    checks = {
        "both constructs are in the library": res["library_rows"] >= 2,
        # The headline, not the word: "3 confirmed difference(s)" is the
        # opposite of a confirmation and contains it.
        "the wrong tube is not confirmed": not wrong["verdict"].lower().startswith("confirmed"),
        "Ori offers to say what was sequenced": wrong["offered"],
        "and names pUC19 out of the library": any("puc19" in r.lower() for r in wrong["rows"]),
        "as confirmed, not merely covered": any(
            "puc19" in r.lower() and "confirmed" in r.lower() for r in wrong["rows"]
        ),
        "and says so in as many words": "not" in wrong["said"].lower()
        and "puc19" in wrong["said"].lower(),
        # Sending somebody to relabel a tube on a guess is worse than nothing.
        "traces of a stranger name nothing": not any(
            "puc19" in r.lower() or "pbr322" in r.lower() for r in odd["rows"]
        ),
        "and say so plainly": "do not land on anything" in odd["muted"].lower(),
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
