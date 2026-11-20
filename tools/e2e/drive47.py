"""Then what *is* it?

"It differs from your design" is the least useful place for a comparison to
stop. The commonest reason a construct is not what its label says is that it
is something else on the same bench: a tube picked up in the wrong order, a
plate column read off by one, a glycerol stock labelled by somebody who
left. Ori has the whole library in a file on the team's own drive, so it can
say which one — and "this is pUC19, not pBR322" ends an afternoon that
otherwise ends in a repeat prep.

This puts two real constructs in the library, then hands Ori a file that is
the *other* one while pBR322 is on screen, and checks that:

- the verdict says they are not the same molecule;
- the library search names what it really is;
- it says so in as many words — "X is pUC19, not pBR322";
- a sequence in nobody's library gets no name rather than a wrong one,
  because a ranked list with a wrong answer at the top is worse than none.

    uv run --no-project --with playwright python drive47.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
FILES = OUT / "compare47"


def fasta(name, seq):
    body = "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70))
    return f">{name}\n{body}\n"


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
    FILES.mkdir(parents=True, exist_ok=True)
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

        # Two real constructs in the library: the bench they both sit on.
        # Switched with the app's own sample buttons rather than by
        # navigating, which is the real path and does not have to argue with
        # the guard that asks before replacing what is on screen.
        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.wait_for_timeout(900)
        puc = await seq_on_screen()
        await add_to_library()

        await pg.get_by_role("button", name="pBR322", exact=True).click()
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.wait_for_timeout(1200)
        pbr = await seq_on_screen()
        await add_to_library()
        res["library_rows"] = await pg.locator(".panel table.list tbody tr").count()
        res["lengths"] = [len(puc), len(pbr)]

        # The tube said pBR322. It is pUC19, rotated the way a vendor would
        # hand it back.
        (FILES / "mixup.fa").write_text(fasta("tube-7", puc[900:] + puc[:900]), encoding="utf-8")
        (FILES / "stranger.fa").write_text(
            fasta("tube-8", made_up(3000, 0xDEADBEEFCAFEF00D)), encoding="utf-8"
        )

        async def ask(path):
            await pg.get_by_role("button", name="Primers", exact=True).click()
            await pg.wait_for_timeout(300)
            await pg.locator(".view-switch button", has_text="Compare").click()
            await pg.wait_for_timeout(400)
            await pg.locator(".panel input[type=file]").set_input_files(str(path))
            await pg.wait_for_timeout(2500)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            search = pg.locator(".panel button", has_text="Then what is it")
            offered = await search.count() > 0
            if offered:
                await search.scroll_into_view_if_needed()
                await search.click()
                await pg.wait_for_timeout(2500)
            rows = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            said = " ".join(
                (await pg.locator(".panel p.warn").first.inner_text()).split()
            ) if await pg.locator(".panel p.warn").count() else ""
            muted = " ".join(
                " ".join(t.split())
                for t in await pg.locator(".panel .muted").all_inner_texts()
            )
            return {"verdict": verdict, "offered": offered, "rows": rows, "said": said, "muted": muted}

        res["mixup"] = await ask(FILES / "mixup.fa")
        await pg.screenshot(path=f"{OUT}/47-mixup.png")
        res["stranger"] = await ask(FILES / "stranger.fa")
        await pg.screenshot(path=f"{OUT}/47-stranger.png")

        res["overflow"] = await pg.evaluate(
            "() => { const p = document.querySelector('.panel'); return p ? p.scrollWidth - p.clientWidth : -1 }"
        )
        res["errors"] = errors
        await b.close()

    mix, stranger = res["mixup"], res["stranger"]
    checks = {
        "both constructs are in the library": res["library_rows"] >= 2,
        "the mixed-up tube is not the same molecule": "same molecule" not in mix["verdict"].lower(),
        # pUC19 and pBR322 share bla and an origin. "A version of pBR322
        # with a protein changed" is the sentence somebody is hoping to
        # read, which is exactly why Ori must not say it.
        "and is not called a version of what is on screen": mix["verdict"].lower().startswith("related"),
        "Ori offers to say what it is": mix["offered"],
        "and names it out of the library": any("puc19" in r.lower() for r in mix["rows"]),
        "as the same molecule, not a near miss": any(
            "same molecule" in r.lower() for r in mix["rows"]
        ),
        "and says so in as many words": "not" in mix["said"].lower()
        and "puc19" in mix["said"].lower(),
        # A ranked list with a wrong answer at the top is worse than no list.
        "a stranger gets no name": not any(
            "puc19" in r.lower() or "pbr322" in r.lower() for r in stranger["rows"]
        ),
        "and is told so plainly": "nothing in the library" in stranger["muted"].lower(),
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
