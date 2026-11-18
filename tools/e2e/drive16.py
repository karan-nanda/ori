"""Exporting the map as a picture.

The map on screen carries almost no paint of its own — classes, custom
properties and generated highlight rules do all of it — so the thing worth
checking is that the exported file stands on its own: every shape painted, no
class attributes left pointing at a stylesheet that isn't there, and the whole
map rather than whatever happens to be on screen.

The subtle one is type size. Labels counter-scale against zoom through --inv,
so at 150% their computed size is two thirds of what it looks like. The export
multiplies back, and this asserts the same label comes out the same size from
two different zoom levels.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, base64, json, re, struct, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


async def grab(pg, name, out):
    async with pg.expect_download() as dl:
        await pg.locator(".map-export").get_by_role("button", name=name).click()
    d = await dl.value
    path = f"{out}/{d.suggested_filename}"
    await d.save_as(path)
    return d.suggested_filename, path


def label_sizes(svg):
    """font-size of every text element, in px."""
    return [float(m) for m in re.findall(r"font-size:([\d.]+)px", svg)]


# Markup checks can all pass on a file that draws nothing: an inlined
# `opacity:0` high up the tree leaves every path present, filled, and
# invisible. So render the exported SVG and count pixels that differ from the
# background. Done in the page because that is where a renderer already is.
INK = """async (svgText) => {
    const direct = svgText.startsWith("data:");
    const url = direct ? svgText : URL.createObjectURL(new Blob([svgText], { type: "image/svg+xml;charset=utf-8" }));
    const img = new Image();
    try {
        await new Promise((ok, no) => { img.onload = ok; img.onerror = () => no("load failed"); img.src = url; });
    } catch (e) { if (!direct) { URL.revokeObjectURL(url); } return { error: String(e) }; }
    const c = document.createElement("canvas");
    c.width = img.width || 1000;
    c.height = img.height || 760;
    const x = c.getContext("2d");
    x.drawImage(img, 0, 0);
    const d = x.getImageData(0, 0, c.width, c.height).data;
    if (!direct) { URL.revokeObjectURL(url); }
    const [r0, g0, b0] = [d[0], d[1], d[2]];
    let ink = 0, colours = new Set();
    for (let i = 0; i < d.length; i += 4) {
        if (Math.abs(d[i] - r0) + Math.abs(d[i + 1] - g0) + Math.abs(d[i + 2] - b0) > 24) {
            ink++;
            colours.add((d[i] >> 3) + "," + (d[i + 1] >> 3) + "," + (d[i + 2] >> 3));
        }
    }
    return { ink: ink, total: c.width * c.height, colours: colours.size };
}"""


async def ink_of(pg, svg):
    r = await pg.evaluate(INK, svg)
    if "error" in r:
        return r
    return {
        "ink_fraction": round(r["ink"] / r["total"], 4),
        "distinct_colours": r["colours"],
    }


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1700, "height": 1300})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)
        res = {}

        # What's on screen, to compare the export against.
        res["live_paths"] = await pg.locator("svg.map path").count()
        res["live_texts"] = await pg.locator("svg.map text").count()
        res["view_box"] = await pg.locator("svg.map").get_attribute("viewBox")

        # ---- SVG, at 100% ---------------------------------------------
        name, path = await grab(pg, "SVG", OUT)
        svg = open(path, encoding="utf-8").read()
        res["svg_name"] = name
        res["svg_bytes"] = len(svg)
        res["svg_is_svg"] = svg.lstrip().startswith("<svg") and "http://www.w3.org/2000/svg" in svg
        res["svg_has_size"] = bool(re.search(r'width="1000"', svg)) and bool(re.search(r'height="\d', svg))
        # Everything came across...
        res["svg_paths"] = svg.count("<path")
        res["svg_texts"] = svg.count("<text")
        res["svg_keeps_everything"] = svg.count("<path") == res["live_paths"] and svg.count("<text") == res["live_texts"]
        # ...painted, and with nothing left pointing at a stylesheet.
        res["svg_has_fills"] = svg.count("fill:") > 50
        res["svg_has_strokes"] = "stroke:" in svg
        res["svg_no_classes"] = 'class="' not in svg
        res["svg_no_data_keys"] = "data-key" not in svg
        res["svg_has_background"] = bool(re.search(r"<rect[^>]*fill:rgb", svg))
        # A feature colour from main.rs, proving real paint and not a default.
        res["svg_has_feature_colour"] = "rgb(72, 120, 166)" in svg or "#4878a6" in svg
        sizes_100 = label_sizes(svg)
        res["svg_label_sizes"] = sorted(set(round(s, 1) for s in sizes_100))
        # The check the markup ones can't make: does it actually draw?
        res["svg_render"] = await ink_of(pg, svg)
        res["svg_no_invisible_layer"] = "opacity:0;" not in svg

        # ---- SVG again, zoomed in -------------------------------------
        zoom_in = pg.locator(".zoom-controls button[title='Zoom in']")
        await zoom_in.click()
        await pg.wait_for_timeout(700)
        res["zoom_now"] = " ".join((await pg.locator(".zoom-controls button").last.inner_text()).split())
        name_z, path_z = await grab(pg, "SVG", OUT)
        svg_z = open(path_z, encoding="utf-8").read()
        sizes_zoom = label_sizes(svg_z)
        res["zoomed_label_sizes"] = sorted(set(round(s, 1) for s in sizes_zoom))
        # The whole map, not the zoomed view, and type the same size as before.
        res["zoomed_same_view_box"] = re.search(r'viewBox="([^"]+)"', svg_z).group(1) == res["view_box"]
        res["zoomed_no_transform"] = "scale(" not in svg_z
        res["zoomed_type_matches"] = res["zoomed_label_sizes"] == res["svg_label_sizes"]
        res["zoomed_paths_match"] = svg_z.count("<path") == res["svg_paths"]
        res["zoomed_render"] = await ink_of(pg, svg_z)

        # ---- PNG ------------------------------------------------------
        await pg.locator(".zoom-controls button").last.click()  # reset view
        await pg.wait_for_timeout(500)
        name_p, path_p = await grab(pg, "PNG", OUT)
        raw = open(path_p, "rb").read()
        res["png_name"] = name_p
        res["png_bytes"] = len(raw)
        res["png_is_png"] = raw[:8] == b"\x89PNG\r\n\x1a\n"
        if res["png_is_png"]:
            w, h = struct.unpack(">II", raw[16:24])
            res["png_size"] = [w, h]
            vb = [float(x) for x in res["view_box"].split()]
            res["png_is_2x"] = w == round(vb[2] * 2) and h == round(vb[3] * 2)
            # Byte count proves nothing — a blank 2000x1520 canvas of flat
            # colour compresses to 64 kB. Rasterise it and count the ink.
            res["png_render"] = await ink_of(pg, "data:image/png;base64," + base64.b64encode(raw).decode())

        # ---- the line view exports too, under its own name -------------
        await pg.locator(".zoom-controls button.view-toggle").click()
        await pg.wait_for_timeout(900)
        name_l, path_l = await grab(pg, "SVG", OUT)
        svg_l = open(path_l, encoding="utf-8").read()
        res["line_name"] = name_l
        res["line_view_box"] = re.search(r'viewBox="([^"]+)"', svg_l).group(1)
        res["line_differs"] = res["line_view_box"] != res["view_box"]
        res["line_has_fills"] = svg_l.count("fill:") > 50
        res["line_render"] = await ink_of(pg, svg_l)

        # ---- a plain figure leaves the state out ------------------------
        # Back to the ring, then put something on the map worth leaving out:
        # a selection wedge and a set of Find marks.
        await pg.locator(".zoom-controls button.view-toggle").click()
        await pg.wait_for_timeout(900)
        await pg.get_by_role("button", name="Find", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel input.mono.wide").first.fill("GAATTC")
        await pg.wait_for_timeout(1200)
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel table.list tbody tr").first.click()
        await pg.wait_for_timeout(600)
        res["marks_on_map"] = await pg.locator("svg.map .find-mark").count()
        res["wedge_on_map"] = await pg.locator("svg.map .wedge").count()
        res["state_is_showing"] = res["marks_on_map"] > 0 and res["wedge_on_map"] > 0

        _, path_w = await grab(pg, "SVG", OUT)
        svg_w = open(path_w, encoding="utf-8").read()
        await pg.locator(".map-export button.plain-toggle").click()
        await pg.wait_for_timeout(300)
        res["toggle_shows_on"] = "on" in (
            await pg.locator(".map-export button.plain-toggle").get_attribute("class")
        )
        _, path_pl = await grab(pg, "SVG", OUT)
        svg_pl = open(path_pl, encoding="utf-8").read()
        # The classes are stripped from both files, so the marks can't be
        # counted by name. What distinguishes them is the accent paint the
        # wedge and the marks carry, and the element count.
        shapes = lambda s: s.count("<path") + s.count("<rect") + s.count("<circle")
        res["with_state_shapes"] = shapes(svg_w)
        res["plain_shapes"] = shapes(svg_pl)
        res["plain_drops_shapes"] = (
            res["plain_shapes"] == res["with_state_shapes"] - res["marks_on_map"] - res["wedge_on_map"]
        )
        # ...and it still draws: a plain map is smaller, not blank.
        res["plain_render"] = await ink_of(pg, svg_pl)
        res["plain_still_draws"] = res["plain_render"].get("ink_fraction", 0) > 0.01
        res["plain_is_not_blank"] = res["plain_render"].get("distinct_colours", 0) > 3

        # The hint under the map and the export controls must not overlap at
        # any width. They used to be pinned to the corners independently, and
        # at 1440 px the controls sat on the end of the hint. Measured as
        # boxes, not judged from a screenshot.
        overlaps = {}
        for width in (1700, 1440, 1100, 820):
            await pg.set_viewport_size({"width": width, "height": 1100})
            await pg.wait_for_timeout(400)
            overlaps[width] = await pg.evaluate("""() => {
                const a = document.querySelector('.map-hint').getBoundingClientRect();
                const b = document.querySelector('.map-export').getBoundingClientRect();
                const map = document.querySelector('.map-foot').parentElement.getBoundingClientRect();
                return {
                  overlap: !(a.right <= b.left || b.right <= a.left || a.bottom <= b.top || b.bottom <= a.top),
                  hint_inside: a.left >= map.left && a.right <= map.right && a.bottom <= map.bottom + 1,
                  export_inside: b.left >= map.left && b.right <= map.right && b.bottom <= map.bottom + 1,
                };
            }""")
        res["hint_vs_export"] = overlaps
        res["hint_never_under_export"] = all(not o["overlap"] and o["hint_inside"] and o["export_inside"]
                                             for o in overlaps.values())

        res["console_errors"] = errors
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
