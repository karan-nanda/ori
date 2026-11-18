"""The straight-line map: topology on open, the toggle, split features, drag-select."""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, random, sys
import mkdna
from playwright.async_api import async_playwright
OUT = sys.argv[1]

random.seed(7)
SEQ = "".join(random.choice("acgt") for _ in range(600))

# f0 is ordinary, f1 runs through the origin (SnapGene writes that descending),
# f2 is on the reverse strand so it lands below the line.
FEATURES = (
    '<?xml version="1.0"?><Features nextValidID="3">'
    '<Feature recentID="0" name="middle" type="CDS" directionality="1">'
    '<Segment range="200-400" type="standard"/></Feature>'
    '<Feature recentID="1" name="over the origin" type="CDS" directionality="1">'
    '<Segment range="560-40" type="standard"/></Feature>'
    '<Feature recentID="2" name="downstairs" type="promoter" directionality="2">'
    '<Segment range="100-180" type="standard"/></Feature>'
    "</Features>"
)


async def main():
    circ = mkdna.write(f"{OUT}/circ.dna", SEQ, True, FEATURES)
    lin = mkdna.write(f"{OUT}/lin.dna", SEQ, False, FEATURES)
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".welcome", timeout=30000)
        res = {}

        async def shape():
            """Which view is on screen, and how tall the map is."""
            box = await pg.locator("svg.map").bounding_box()
            return {
                "backbone_circles": await pg.locator("circle.backbone").count(),
                "backbone_line": await pg.locator("path.backbone.line").count(),
                "height": round(box["height"]),
                "topo": await pg.locator("text.center-topo").text_content(),
            }

        # A circular file opens as a ring.
        await pg.locator("input[type=file]").first.set_input_files(circ)
        await pg.wait_for_selector("path.feature", timeout=20000)
        await pg.wait_for_timeout(700)
        res["circular_file"] = await shape()
        # On the ring, a feature through the origin is one arc.
        res["wrapping_arcs_circular"] = await pg.locator('path.feature[data-key="f1"]').count()

        # The toggle unrolls it.
        await pg.locator(".view-toggle").click()
        await pg.wait_for_timeout(700)
        res["after_toggle"] = await shape()
        # Unrolled, it has to be drawn as a piece at each end.
        res["wrapping_arcs_linear"] = await pg.locator('path.feature[data-key="f1"]').count()
        boxes = [await e.bounding_box() for e in await pg.locator('path.feature[data-key="f1"]').all()]
        res["wrapping_pieces_at_both_ends"] = (
            len(boxes) == 2 and min(b["x"] for b in boxes) < 200 and max(b["x"] + b["width"] for b in boxes) > 900
        )
        # Forward features above the line, reverse below.
        fwd = await pg.locator('path.feature[data-key="f0"]').bounding_box()
        rev = await pg.locator('path.feature[data-key="f2"]').bounding_box()
        line = await pg.locator("path.backbone.line").bounding_box()
        res["forward_above_reverse_below"] = fwd["y"] < line["y"] < rev["y"]
        await pg.screenshot(path=f"{OUT}/50-unrolled.png", full_page=True)

        # Clicking a feature on the line selects it.
        await pg.locator('path.feature[data-key="f0"]').click()
        await pg.wait_for_timeout(400)
        res["clicked"] = " ".join((await pg.locator(".details").inner_text()).split())[:90]
        res["wedges"] = await pg.locator("path.wedge").count()

        # Dragging along the line selects a region. 1/6 of the width of a
        # 600 bp sequence is about 100 bp.
        x0 = line["x"] + line["width"] * 0.2
        x1 = line["x"] + line["width"] * 0.3666
        y = line["y"] + line["height"] / 2
        await pg.mouse.move(x0, y)
        await pg.mouse.down()
        await pg.mouse.move((x0 + x1) / 2, y, steps=6)
        await pg.mouse.move(x1, y, steps=6)
        await pg.mouse.up()
        await pg.wait_for_timeout(400)
        res["dragged"] = " ".join((await pg.locator(".details").inner_text()).split())[:70]

        # A linear file opens as a line with no toggling, and says so.
        await pg.locator("input[type=file]").first.set_input_files(lin)
        await pg.wait_for_timeout(1200)
        res["linear_file"] = await shape()
        # Nothing wraps on a linear molecule, so the reader drops the
        # descending range rather than keeping an empty feature.
        res["linear_features"] = await pg.locator("path.feature").count()
        res["linear_rows"] = await pg.locator(".panel table.list tbody tr").count()
        await pg.screenshot(path=f"{OUT}/51-linear-file.png", full_page=True)

        # Zoom and pan still work on the line.
        await pg.mouse.move(line["x"] + 300, y)
        await pg.mouse.wheel(0, -400)
        await pg.wait_for_timeout(500)
        res["zoomed"] = await pg.locator(".zoom-controls button").last.inner_text()
        await pg.locator(".zoom-controls button").last.click()
        await pg.wait_for_timeout(400)
        res["zoom_reset"] = await pg.locator(".zoom-controls button").last.inner_text()

        res["errors"] = errors
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()

asyncio.run(main())
