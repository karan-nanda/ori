"""Is this the same construct?

Two sequences land on somebody's desk: the map they designed, and a file
from a vendor, a collaborator, or a folder nobody remembers. The question
is not "show me an alignment", it is "is this the same thing".

The answer worth having is the one a diff cannot give. A circular plasmid
has no first base, so every tool, vendor and colleague picks a different
one — and a tool that reports three thousand differences because of it has
answered a question nobody asked. The same goes for a sequence handed back
on the other strand.

So this drives four files through the real UI and checks the verdict each
time:

- the same plasmid rotated by 1,200 bases -> **the same molecule**, nothing
  listed;
- the same plasmid reverse-complemented -> **the same molecule**, read the
  other way round;
- one base changed inside a gene -> one difference, at the right position,
  named for what it does to the protein;
- an unrelated sequence -> **not comparable**, and no list of differences,
  because a list there would read as though Ori had understood something.

It also clicks a difference's position and checks the map selects it: a
difference nobody can go and look at is a number on a screen.

    uv run --no-project --with playwright python drive46.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
FILES = OUT / "compare46"

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def revcomp(s):
    return "".join(COMPLEMENT[c] for c in reversed(s))


def fasta(name, seq):
    body = "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70))
    return f">{name}\n{body}\n"


def made_up(n, seed):
    """A sequence with nothing in common with a real plasmid."""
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
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(900)

        # The sequence the app itself is showing, so the comparison is against
        # the molecule on screen and not against our idea of it.
        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')].map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper()
        res["len"] = len(seq)

        rotated = seq[1200:] + seq[:1200]
        one_off = list(seq)
        # Inside tet, which starts at base 85 on pBR322: a change there has a
        # protein consequence to name.
        spot = 400
        one_off[spot] = "A" if one_off[spot] != "A" else "G"
        cases = {
            "rotated": fasta("pBR322-rotated", rotated),
            "flipped": fasta("pBR322-flipped", revcomp(seq)),
            "one_base": fasta("pBR322-returned", "".join(one_off)),
            "unrelated": fasta("something-else", made_up(len(seq), 0xDEADBEEFCAFEF00D)),
        }
        for name, text in cases.items():
            (FILES / f"{name}.fa").write_text(text, encoding="utf-8")

        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Compare").click()
        await pg.wait_for_timeout(400)
        res["has_compare_view"] = await pg.locator(".panel h3", has_text="same construct").count() > 0

        async def answer(path):
            await pg.locator(".panel input[type=file]").set_input_files(str(path))
            await pg.wait_for_timeout(2500)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            # The paragraph under the verdict, not the panel's own blurb:
            # `.panel p` first is the explanation of what Compare is for.
            prose = " ".join(
                (await pg.locator(".verdict ~ p").first.inner_text()).split()
            )
            rows = [
                " ".join(t.split())
                for t in await pg.locator(".panel table.list tbody tr").all_inner_texts()
            ]
            return {
                "verdict": verdict,
                "class": await pg.locator(".verdict").get_attribute("class"),
                "prose": prose,
                "rows": rows,
            }

        for name in cases:
            res[name] = await answer(FILES / f"{name}.fa")
            await pg.screenshot(path=f"{OUT}/46-{name}.png")

        # A difference you can go and look at. Load the one-base file again,
        # click the position, and see the map select it.
        await pg.locator(".panel input[type=file]").set_input_files(str(FILES / "one_base.fa"))
        await pg.wait_for_timeout(2500)
        await pg.locator(".panel table.list tbody button.linklike").first.click()
        await pg.wait_for_timeout(700)
        res["highlighted"] = await pg.locator(".seq-sel").count()
        res["selection"] = " ".join(
            (await pg.locator(".panel, .details").first.inner_text()).split()
        )[:400]
        await pg.screenshot(path=f"{OUT}/46-clicked.png")

        # The side pane clips rather than scrolls, so a new view must fit.
        res["overflow"] = await pg.evaluate(
            "() => { const p = document.querySelector('.panel'); return p ? p.scrollWidth - p.clientWidth : -1 }"
        )
        res["errors"] = errors
        await b.close()

    rot, flip, one, un = res["rotated"], res["flipped"], res["one_base"], res["unrelated"]
    checks = {
        "the Compare view is there": res["has_compare_view"],
        # The whole reason the feature exists.
        "a rotated plasmid is the same molecule": "same molecule" in rot["verdict"].lower(),
        "a rotation is not reported as a difference": not rot["rows"],
        "and it says where the other one starts": "1,200" in rot["prose"],
        "a flipped plasmid is the same molecule": "same molecule" in flip["verdict"].lower(),
        "and the other strand is said out loud": "other strand" in flip["prose"].lower()
        or "other way round" in flip["verdict"].lower(),
        "a flip is not reported as a difference": not flip["rows"],
        "one changed base is one difference": len(one["rows"]) == 1,
        "at the position it really is": one["rows"] and f"{spot + 1}" in one["rows"][0],
        "named for what it does to the protein": one["rows"]
        and re.search(r"silent|[A-Z]\d+[A-Z*]|frameshift|codon", one["rows"][0]) is not None,
        "an unrelated sequence is not forced to fit": "not comparable" in un["verdict"].lower(),
        "and gets no list of differences": not un["rows"],
        "and says how little was placed": "%" in un["prose"],
        # A difference nobody can see on the map is a number on a screen.
        "clicking a difference selects it on the molecule": res["highlighted"] > 0,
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
