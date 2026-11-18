"""SnapGene export: save a .dna from the browser and check what it holds.

The unit tests read Ori's own output back with Ori's own reader, which only
proves the writer agrees with the reader. This drives the real button and then
checks the downloaded bytes two ways: by reopening them in Ori (so the
annotations have to survive a full round trip through the UI), and, when
biopython is installed, by parsing them with a reader that is nobody's here —
which is what catches a file only Ori can open.

    uv run --no-project --with playwright --with biopython python drive22.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, math, random, struct, sys
import mkdna
from playwright.async_api import async_playwright
OUT = sys.argv[1]

random.seed(22)
SEQ = "".join(random.choice("acgt") for _ in range(400))

# The awkward cases, as a file SnapGene itself would write: a feature through
# the origin, one with no direction at all, HTML inside a qualifier, and a
# saved primer that has to come back out the other side.
FEATURES = (
    '<?xml version="1.0"?><Features nextValidID="3">'
    '<Feature recentID="0" name="gfp" type="CDS" directionality="1">'
    '<Segment range="41-160" color="#ccffcc" type="standard" translated="1"/>'
    '<Q name="product"><V text="&lt;html&gt;&lt;body&gt;&lt;i&gt;green&lt;/i&gt; protein&lt;/body&gt;&lt;/html&gt;"/></Q>'
    '<Q name="codon_start"><V int="1"/></Q></Feature>'
    '<Feature recentID="1" name="blunt" type="terminator">'
    '<Segment range="200-260" color="#ffffff" type="standard"/></Feature>'
    '<Feature recentID="2" name="over the origin" type="misc_feature">'
    '<Segment range="390-10" color="#a6acb3" type="standard"/></Feature>'
    "</Features>"
)
NOTES = (
    "<Notes><Type>Synthetic</Type>"
    "<Description>&lt;html&gt;&lt;body&gt;a vector made by the test&lt;/body&gt;&lt;/html&gt;</Description>"
    "</Notes>"
)
# The second one is how a cloning primer really looks: an EcoRI site and a
# clamp that are *not* on the template, then 20 bases that are. Its site must
# cover the annealed 20 only — writing the tail as though it were on the
# plasmid would put bases where they are not.
TAIL = "GCGGAATTCGC"
PRIMERS = (
    '<?xml version="1.0"?><Primers nextValidID="2">'
    f'<Primer name="saved_one" sequence="{SEQ[100:122].upper()}" description="came with the file"/>'
    f'<Primer name="tailed_one" sequence="{TAIL}{SEQ[200:220].upper()}" description="EcoRI arm"/>'
    "</Primers>"
)


# Copied from drive3.py: these scripts run at import, so they can't share.
CX, CY, R = 500.0, 380.0, 185.0
TO_SCREEN = """([x, y]) => { const g = document.querySelector('g.zoom-layer'); const m = g.getScreenCTM();
  return [x * m.a + y * m.c + m.e, x * m.b + y * m.d + m.f]; }"""


def ring_pt(bp, n, r=R + 14):
    a = 2 * math.pi * bp / n - math.pi / 2
    return [CX + r * math.cos(a), CY + r * math.sin(a)]


async def drag_select(pg, n, a, b, steps=25):
    await pg.locator("svg.map").scroll_into_view_if_needed()
    await pg.wait_for_timeout(120)
    x, y = await pg.evaluate(TO_SCREEN, ring_pt(a, n))
    await pg.mouse.move(x, y); await pg.mouse.down()
    for i in range(1, steps + 1):
        x, y = await pg.evaluate(TO_SCREEN, ring_pt(a + (b - a) * i / steps, n))
        await pg.mouse.move(x, y); await pg.wait_for_timeout(8)
    await pg.mouse.up(); await pg.wait_for_timeout(250)


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def text_of(pg, sel):
    return " ".join((await pg.locator(sel).first.inner_text()).split())


def packets(data):
    """The packet types in the file, so the layout itself can be asserted on."""
    out, off = [], 0
    while off + 5 <= len(data):
        kind = data[off]
        (n,) = struct.unpack(">I", data[off + 1 : off + 5])
        out.append((kind, data[off + 5 : off + 5 + n]))
        off += 5 + n
    return out


def with_biopython(path):
    """What a reader that isn't Ori's makes of the file.

    Biopython strips HTML tags out of a value but never decodes the entities
    inside it (`_decode` is one `re.sub`), so a label holding a literal `<`
    comes back here as `&lt;`. That is Biopython being lossy, not the file
    being wrong: SnapGene's own `linebreak_in_qualifier_text` fixture stores a
    newline as `&#10;` the same way, and both SnapGene and Ori decode it.
    """
    try:
        from Bio import SeqIO
    except ImportError:
        return "biopython not installed"
    r = SeqIO.read(path, "snapgene")
    feats = [
        (f.type, str(f.location), f.qualifiers.get("label", [None])[0])
        for f in r.features
        if f.type != "source"
    ]
    # A primer reaches a third-party reader only through the <BindingSite>
    # elements, so this is where the primer coordinates get checked by
    # something that isn't Ori: the bases under the site must be the primer.
    primers = [
        (f.qualifiers.get("label", [None])[0], int(f.location.start), int(f.location.end),
         f.location.strand, str(r.seq[f.location.start : f.location.end]).upper())
        for f in r.features
        if f.type == "primer_bind"
    ]
    return {
        "len": len(r.seq),
        "seq_head": str(r.seq)[:20].upper(),
        "topology": r.annotations.get("topology"),
        "features": feats,
        "primer_sites": primers,
    }


async def main():
    src = mkdna.write(f"{OUT}/pIN.dna", SEQ, True, FEATURES, NOTES, PRIMERS)
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome", timeout=30000)
        res = {}

        await pg.locator("input[type=file]").first.set_input_files(src)
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(800)
        res["opened"] = await text_of(pg, ".seqinfo")
        res["features_opened"] = await rows(pg, ".panel table.list tbody tr")

        # Annotate something, so what gets written is an edited molecule with
        # a feature Ori made rather than only the ones it imported, and so the
        # save has an "edited" mark to clear.
        await drag_select(pg, 400, 280, 330)
        if not await pg.locator("textarea.bases").count():
            await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator(".annotate input").fill("mine <new>")
        await pg.locator(".annotate select").first.select_option("promoter")
        await pg.get_by_role("button", name="Add feature").click()
        await pg.wait_for_timeout(400)
        res["after_annotate"] = await text_of(pg, ".seqinfo")
        res["edited_before_save"] = "●" in res["after_annotate"]
        res["features_in"] = await rows(pg, ".panel table.list tbody tr")

        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name=".dna", exact=True).click()
        out = f"{OUT}/from-ori.dna"
        await (await dl.value).save_as(out)
        data = open(out, "rb").read()

        res["bytes"] = len(data)
        res["packet_types"] = [k for k, _ in packets(data)]
        # A .dna is binary: it must not have been written as text.
        res["is_snapgene"] = data[:13] == b"\x09\x00\x00\x00\x0eSnapGene"
        res["circular_bit"] = packets(data)[1][1][0] == 0b11
        res["notice"] = await text_of(pg, ".notice span")
        # A .dna keeps the annotations, so saving one means the edits are safe
        # and the "edited" mark goes, the way Save .gb clears it.
        res["edited_after_save"] = "●" in await text_of(pg, ".seqinfo")

        res["biopython"] = with_biopython(out)

        # Ori's own round trip: reopen what the browser just wrote.
        await pg.locator("input[type=file]").first.set_input_files(out)
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(1000)
        res["reopened"] = await text_of(pg, ".seqinfo")
        res["features_out"] = await rows(pg, ".panel table.list tbody tr")
        res["features_survived"] = res["features_in"] == res["features_out"]
        await pg.screenshot(path=f"{OUT}/42-dna-roundtrip.png", full_page=True)

        # The HTML that was in the CDS qualifier must still be flat, not
        # re-wrapped in tags by the writer.
        await pg.locator("tr", has_text="gfp").first.click()
        await pg.wait_for_timeout(300)
        res["cds_details"] = (await text_of(pg, ".details"))[:260]

        # The primer that came with the original file is in the new one too.
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        res["saved_primers"] = await rows(pg, ".panel table.list tbody tr")
        # The primer the file came in with must land on the bases it came from
        # (SEQ[100:122]), as read by biopython rather than by Ori.
        sites = res["biopython"]["primer_sites"] if isinstance(res["biopython"], dict) else []
        res["primer_site_is_right"] = sites == [
            ("saved_one", 100, 122, 1, SEQ[100:122].upper()),
            # The tail is not in the footprint: 200..220, not 189..220.
            ("tailed_one", 200, 220, 1, SEQ[200:220].upper()),
        ]

        # A sequence with no annotations at all still writes a valid file.
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(800)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name=".dna", exact=True).click()
        pb = f"{OUT}/pbr322.dna"
        await (await dl.value).save_as(pb)
        res["pbr322_name"] = (await dl.value).suggested_filename
        res["pbr322_biopython"] = with_biopython(pb)

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
