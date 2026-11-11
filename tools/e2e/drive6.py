"""SnapGene import: drop a .dna file in and check the map, features and primers.

The .dna file is built here rather than downloaded, so the test needs no
network. `tools/snapgene_check.py` is the one that checks real SnapGene files.
"""
import asyncio, json, random, struct, sys
from playwright.async_api import async_playwright
OUT = sys.argv[1]

random.seed(6)
SEQ = "".join(random.choice("acgt") for _ in range(400))
# A primer that really binds, so the binding-site search has something to find.
BINDER = SEQ[100:122].upper()

FEATURES = (
    '<?xml version="1.0"?><Features nextValidID="4">'
    '<Feature recentID="0" name="gfp" type="CDS" directionality="1">'
    '<Segment range="41-160" color="#ccffcc" type="standard" translated="1"/>'
    '<Q name="product"><V text="&lt;html&gt;&lt;body&gt;&lt;i&gt;green&lt;/i&gt; protein&lt;/body&gt;&lt;/html&gt;"/></Q>'
    '<Q name="codon_start"><V int="1"/></Q></Feature>'
    '<Feature recentID="1" name="revprom" type="promoter" directionality="2">'
    '<Segment range="200-260" color="#ffffff" type="standard"/></Feature>'
    '<Feature recentID="2" name="over the origin" type="misc_feature">'
    '<Segment range="390-10" color="#a6acb3" type="standard"/></Feature>'
    '<Feature recentID="3" name="split" type="gene" directionality="1">'
    '<Segment range="300-320"/><Segment range="321-340"/></Feature>'
    "</Features>"
)
NOTES = (
    "<Notes><Type>Synthetic</Type>"
    "<Description>&lt;html&gt;&lt;body&gt;a vector made by the test&lt;/body&gt;&lt;/html&gt;</Description>"
    "</Notes>"
)
PRIMERS = (
    '<?xml version="1.0"?><Primers nextValidID="2">'
    f'<Primer name="binds_me" sequence="{BINDER}" description="should find one site"/>'
    '<Primer name="nowhere" sequence="TTTTTTTTTTTTTTTTTTTTGG" description=""/>'
    "</Primers>"
)


def dna_file(path):
    """Write a minimal SnapGene file: type byte, big-endian length, body."""
    out = bytearray()

    def packet(kind, body):
        out.append(kind)
        out.extend(struct.pack(">I", len(body)))
        out.extend(body)

    packet(9, b"SnapGene" + struct.pack(">HHH", 1, 14, 16))
    packet(0, bytes([0x03]) + SEQ.encode())  # bit 0 = circular
    packet(10, FEATURES.encode())
    packet(5, PRIMERS.encode())
    packet(6, NOTES.encode())
    open(path, "wb").write(bytes(out))
    return path


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def main():
    path = dna_file(f"{OUT}/pTEST.dna")
    async with async_playwright() as pw:
        b = await pw.chromium.launch(channel="msedge", headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome", timeout=30000)
        res = {}

        await pg.locator("input[type=file]").first.set_input_files(path)
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(800)

        res["header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        res["notice"] = await pg.locator(".notice span").inner_text()
        res["features"] = await rows(pg, ".panel table.list tbody tr")
        res["map_labels"] = [await e.text_content() for e in await pg.locator("text.feature-label").all()]
        await pg.screenshot(path=f"{OUT}/40-snapgene.png", full_page=True)

        # The origin-crossing feature must draw as two arcs, like a GenBank join.
        await pg.locator("tr", has_text="over the origin").first.click()
        await pg.wait_for_timeout(300)
        res["wrapping"] = " ".join((await pg.locator(".details").inner_text()).split())[:220]

        # The HTML in the CDS qualifier must arrive flattened.
        await pg.locator("tr", has_text="gfp").first.click()
        await pg.wait_for_timeout(300)
        res["cds_details"] = " ".join((await pg.locator(".details").inner_text()).split())[:260]

        # Primers saved in the file show up and are clickable.
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        res["saved_primers"] = await rows(pg, ".panel table.list tbody tr")
        await pg.locator("tr", has_text="binds_me").first.click()
        await pg.wait_for_timeout(500)
        res["after_click"] = " ".join((await pg.locator(".panel .stats").first.inner_text()).split())
        res["hits"] = await rows(pg, ".panel .hit")
        await pg.screenshot(path=f"{OUT}/41-saved-primers.png", full_page=True)

        # Imported annotations must survive a GenBank round-trip.
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Save .gb").click()
        gb = f"{OUT}/from-dna.gb"
        await (await dl.value).save_as(gb)
        await pg.locator("input[type=file]").first.set_input_files(gb)
        await pg.wait_for_timeout(1200)
        res["reopened_header"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        res["reopened_features"] = await rows(pg, ".panel table.list tbody tr")
        # A GenBank file has no saved primers, so that section must go away.
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        res["reopened_has_saved"] = await pg.locator("h3", has_text="Primers in this file").count()

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
