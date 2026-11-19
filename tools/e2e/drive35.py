"""Turning the plasmid round: where base 1 sits, and which strand is on top.

Neither is an edit — the same molecule comes out — so the check is that the
molecule really is the same afterwards, read back through the app rather than
believed from a menu label:

- after starting the plasmid at a gene, that gene begins at base 1, the length
  and GC are unchanged, every feature is still there, and the enzymes still
  cut the same number of times;
- after reverse-complementing, the length and feature count hold, the strand
  arrows have flipped, and a CDS still translates to the same protein;
- both are undoable, and a GenBank file saved from the turned plasmid is read
  back by Biopython with the gene at the front.

    uv run --no-project --with playwright --with biopython python drive35.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1]


def biopython(path):
    try:
        from Bio import SeqIO
    except ImportError:
        return "biopython not installed"
    r = SeqIO.read(path, "genbank")
    feats = [(f.type, int(f.location.start), int(f.location.end), f.qualifiers.get("label", [None])[0])
             for f in r.features if f.type == "CDS"]
    return {"len": len(r.seq), "head": str(r.seq[:12]).upper(), "cds": feats}


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1500, "height": 1100}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)

        async def pick(menu, item):
            await pg.locator(".menu-title", has_text=menu).click()
            await pg.wait_for_timeout(200)
            await pg.locator(".menu-item", has_text=item).first.click()
            await pg.wait_for_timeout(700)

        async def info():
            return " ".join((await pg.locator(".seqinfo").inner_text()).split())

        async def features():
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(250)
            return [" ".join((await r.inner_text()).split())
                    for r in await pg.locator(".panel table.list tbody tr").all()]

        async def cut_counts():
            await pg.get_by_role("button", name="Enzymes", exact=True).click()
            await pg.wait_for_timeout(300)
            return await pg.evaluate("""() => {
                const out = {};
                for (const tr of document.querySelectorAll('.panel table.list tbody tr')) {
                  const td = [...tr.querySelectorAll('td')].map(c => c.innerText.trim());
                  if (td.length > 3) out[td[0]] = td[3];
                }
                return out; }""")

        res["before"] = {"info": await info(), "features": await features(), "cuts": await cut_counts()}

        # Select the tet CDS and turn the plasmid to start there.
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(250)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(500)
        res["tet_before"] = " ".join((await pg.locator("tr", has_text="tet").first.inner_text()).split())
        await pick("Edit", "Start the plasmid at base")
        res["notice"] = " ".join((await pg.locator(".notice span").first.inner_text()).split())
        res["after_turn"] = {"info": await info(), "features": await features(), "cuts": await cut_counts()}
        res["tet_after"] = next((r for r in res["after_turn"]["features"] if r.startswith("tet CDS")), "")

        # Saved and read by something that is not Ori.
        async with pg.expect_download() as dl:
            await pick("File", "Save as GenBank")
        d = await dl.value
        path = os.path.join(OUT, "turned.gb")
        await d.save_as(path)
        res["biopython_turned"] = biopython(path)

        await pick("Edit", "Undo")
        res["after_undo"] = {"info": await info(), "features": await features()}

        # And the flip.
        async def protein_of(gene):
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(250)
            await pg.locator("tr", has_text=gene).filter(has_text="CDS").first.click()
            await pg.wait_for_timeout(600)
            pre = pg.locator(".details pre.protein")
            return (await pre.first.inner_text()).strip() if await pre.count() else None

        protein_before = await protein_of("bla")
        await pick("Edit", "Reverse-complement the whole molecule")
        res["flip_notice"] = " ".join((await pg.locator(".notice span").first.inner_text()).split())
        res["after_flip"] = {"info": await info(), "features": await features()}
        protein_after = await protein_of("bla")
        res["protein_same_after_flip"] = protein_before is not None and protein_before == protein_after
        await pg.screenshot(path=f"{OUT}/35-flipped.png")
        res["errors"] = errors
        await b.close()

    print("before    :", res["before"]["info"])
    print("afterturn :", res["after_turn"]["info"])
    print("afterundo :", res["after_undo"]["info"])
    print("afterflip :", res["after_flip"]["info"])
    print("biopython :", json.dumps(res["biopython_turned"])[:400])
    print("tet before:", res["tet_before"])
    print("tet after :", res["tet_after"])
    before, turned, undone, flipped = res["before"], res["after_turn"], res["after_undo"], res["after_flip"]
    bp = res["biopython_turned"]
    arrows = lambda rows: sorted(r[-1] for r in rows if r and r[-1] in "→←·")
    # The edited marker is not part of the molecule; everything else is.
    plain = lambda info: info.replace("● edited", "").replace("  ", " ").strip()
    checks = {
        "turning keeps the molecule's length and GC": plain(turned["info"]) == plain(before["info"]),
        "turning says what it did": "now starts at what was base" in res["notice"],
        "the gene is at the front afterwards": res["tet_after"].split()[2].startswith("1.."),
        "no feature is lost": len(turned["features"]) == len(before["features"]),
        "the enzymes still cut the same number of times": turned["cuts"] == before["cuts"],
        # pBR322's CDSs carry /gene rather than /label, so the gene is
        # recognised by where it is and what it starts with, not by a name.
        "a turned plasmid reads back the same elsewhere": isinstance(bp, dict)
            and bp["len"] == 4361 and any(c[1] == 0 and c[2] == 1191 for c in bp["cds"])
            and bp["head"].startswith("ATG"),
        "undo puts it back": plain(undone["info"]) == plain(before["info"])
            and undone["features"] == before["features"],
        "flipping keeps every feature": len(flipped["features"]) == len(before["features"]),
        "flipping turns the strand arrows round": arrows(flipped["features"]) != arrows(before["features"]),
        "a gene still makes its protein": res["protein_same_after_flip"],
        "no console errors": not res["errors"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
