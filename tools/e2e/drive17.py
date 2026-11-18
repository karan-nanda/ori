"""A pasted sequence: the topology nobody stated, and the frames nobody annotated.

Pasting bare bases used to load them as circular, silently, which decides
which reading frames exist — so a synthetic gene was read as a plasmid. It now
loads as linear, says so, and the topology is a control rather than a drawing
option: this checks that changing it actually changes the analysis (the ORF
list), not just the shape on screen.

Also: the ORF panel's own minimum used to be 100 aa while inference used 60, so
a frame the Assembly tab named could be missing from the list; and nothing said
in the sequence view that its translations were Ori's own reading.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."

# A synthetic gene: ATG, 80 codons with no stop among them, TAA. Long enough
# to be read as coding (60 codons is the threshold) and repetitive on purpose,
# so the fixture is the same every run.
CODONS = ["GCT", "CTG", "CGT", "GAA", "AAC", "ATT", "ACC", "GTT", "TCT", "CCG",
          "TAC", "CAT", "TTC", "GGT", "ATG", "AAA", "GAT", "CAG", "TGG", "TTA"]
GENE = "ATG" + "".join(CODONS[i % len(CODONS)] for i in range(80)) + "TAA"


async def text_of(pg, sel):
    loc = pg.locator(sel)
    return " ".join((await loc.first.inner_text()).split()) if await loc.count() else ""


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1700, "height": 1300})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        # Going home with edits in hand asks first, on purpose (see Ori::home),
        # and the topology change counts as an edit.
        pg.on("dialog", lambda d: asyncio.ensure_future(d.accept()))
        await pg.goto("http://localhost:8080/")
        await pg.wait_for_selector(".paste textarea", timeout=60000)
        res = {"gene_bp": len(GENE)}

        # ---- paste it -------------------------------------------------
        await pg.locator(".paste textarea").fill(GENE)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_selector("svg.map", timeout=30000)
        await pg.wait_for_timeout(900)

        res["topology"] = await text_of(pg, ".seqinfo .topology")
        res["notice"] = await text_of(pg, ".notice")
        res["drawn_as_line"] = await pg.locator("svg.map.line").count() == 1
        res["header_bp"] = await text_of(pg, ".seqinfo span")

        # ---- the sequence view says the frames are its own -------------
        res["inferred_note"] = await text_of(pg, ".seq-inferred")
        res["note_names_threshold"] = "60 codons" in res["inferred_note"]
        res["has_translation_row"] = await pg.locator(".seqview .aa").count() > 0

        # ---- the ORF list and inference agree on the threshold ---------
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        res["orf_min"] = await pg.locator(".panel input[type=number]").last.input_value()
        orf_rows = [" ".join((await r.inner_text()).split())
                    for r in await pg.locator(".panel table.list tbody tr").all()]
        res["orf_rows_linear"] = orf_rows
        # The gene itself: 81 aa, forward, the whole molecule.
        res["gene_orf_listed"] = any("81 aa" in r for r in orf_rows)

        # ---- topology is the molecule, not the drawing -----------------
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(900)
        res["topology_after"] = await text_of(pg, ".seqinfo .topology")
        res["notice_after"] = await text_of(pg, ".notice")
        res["drawn_as_ring"] = await pg.locator("svg.map.ring").count() == 1
        res["is_dirty"] = await pg.locator(".seqinfo .dirty").count() == 1

        # Undo puts the topology back.
        await pg.get_by_title(re.compile("^Undo")).first.click()
        await pg.wait_for_timeout(700)
        res["topology_undone"] = await text_of(pg, ".seqinfo .topology")

        # ---- topology changes which frames exist, not just the shape ----
        # The same gene, rotated so its start codon sits 120 bases in. Read as
        # a line the gene is in two pieces and no frame is long enough to count;
        # closed into a circle it is one 81-residue frame through the origin.
        # This is the case that makes topology a property of the molecule
        # rather than a way of drawing it.
        await pg.get_by_title("Home — back to the start screen").first.click()
        await pg.wait_for_selector(".paste textarea", timeout=30000)
        rotated = GENE[120:] + GENE[:120]
        await pg.locator(".paste textarea").fill(rotated)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_selector("svg.map", timeout=30000)
        await pg.wait_for_timeout(900)
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(400)
        rot_linear = [" ".join((await r.inner_text()).split())
                      for r in await pg.locator(".panel table.list tbody tr").all()]
        res["rotated_orfs_linear"] = rot_linear
        res["rotated_note_linear"] = await text_of(pg, ".seq-inferred")
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(900)
        rot_circular = [" ".join((await r.inner_text()).split())
                        for r in await pg.locator(".panel table.list tbody tr").all()]
        res["rotated_orfs_circular"] = rot_circular
        res["rotated_orfs_changed"] = rot_linear != rot_circular
        res["rotated_gene_only_when_closed"] = (
            not any("81 aa" in r for r in rot_linear) and any("81 aa" in r for r in rot_circular)
        )
        res["rotated_note_circular"] = await text_of(pg, ".seq-inferred")

        # ---- a real plasmid is untouched by all of this ----------------
        await pg.get_by_role("button", name="pBR322", exact=True).click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(800)
        res["pbr322_topology"] = await text_of(pg, ".seqinfo .topology")
        res["pbr322_drawn_as_ring"] = await pg.locator("svg.map.ring").count() == 1
        res["pbr322_no_inferred_note"] = await pg.locator(".seq-inferred").count() == 0
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        before = await pg.locator(".panel table.list").last.locator("tbody tr").count()
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(900)
        res["pbr322_now"] = await text_of(pg, ".seqinfo .topology")
        res["pbr322_notice"] = await text_of(pg, ".notice")
        # Opening the circle drops the frames that ran through the origin.
        after = await pg.locator(".panel table.list").last.locator("tbody tr").count()
        res["pbr322_orfs"] = [before, after]
        res["pbr322_features_kept"] = await pg.locator(".panel table.list").first.locator("tbody tr").count()
        res["pbr322_drawn_as_line"] = await pg.locator("svg.map.line").count() == 1

        # ---- undoing a topology change undoes the drawing too ----------
        # The molecule always came back; the map didn't, so the title bar read
        # "circular" over a straight map and the undo looked like a no-op.
        await pg.keyboard.press("Control+z")
        await pg.wait_for_timeout(900)
        res["undo_topology"] = await text_of(pg, ".seqinfo .topology")
        res["undo_drawn_as_ring"] = await pg.locator("svg.map.ring").count() == 1
        res["undo_agrees_with_map"] = (
            res["undo_topology"] == "circular" and res["undo_drawn_as_ring"]
        )
        res["undo_orfs_restored"] = (
            await pg.locator(".panel table.list").last.locator("tbody tr").count() == before
        )
        await pg.keyboard.press("Control+Shift+z")
        await pg.wait_for_timeout(900)
        res["redo_topology"] = await text_of(pg, ".seqinfo .topology")
        res["redo_drawn_as_line"] = await pg.locator("svg.map.line").count() == 1
        res["redo_agrees_with_map"] = (
            res["redo_topology"] == "linear" and res["redo_drawn_as_line"]
        )
        # An unrelated undo must NOT reset the view: unrolling a circular
        # plasmid to read it is the user's choice, not something to tidy up.
        # Back to circular, then unroll it by hand and make a plain edit.
        await pg.keyboard.press("Control+z")
        await pg.wait_for_timeout(900)
        await pg.locator(".view-toggle").click()
        await pg.wait_for_timeout(700)
        res["unrolled_by_hand"] = await pg.locator("svg.map.line").count() == 1
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".panel table.list").first.locator("tbody tr").first.click()
        await pg.wait_for_timeout(500)
        await pg.get_by_role("button", name="✎ Edit").click()
        await pg.locator("textarea.bases").fill("gaattc")
        await pg.get_by_role("button", name="Insert before").click()
        await pg.wait_for_timeout(700)
        res["unrelated_edit_ran"] = "4367 bp" in await text_of(pg, ".seqinfo")
        await pg.locator("body").click(position={"x": 5, "y": 5})
        await pg.keyboard.press("Control+z")
        await pg.wait_for_timeout(900)
        # The molecule is circular throughout, so the hand-chosen line view
        # survives: only a topology step moves the drawing.
        res["after_plain_undo"] = await text_of(pg, ".seqinfo .topology")
        res["view_override_kept"] = await pg.locator("svg.map.line").count() == 1

        res["console_errors"] = errors
        await pg.screenshot(path=f"{OUT}/drive17.png", full_page=True)
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
