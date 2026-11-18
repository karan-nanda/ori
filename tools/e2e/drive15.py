"""The seven tools added on top of the map: find, stats, codons, silent sites,
excision, selection export and the sequencing walk.

Read-only checks run first, then the two that change the sequence, because a
silent EcoRI site and a codon rewrite both alter what the earlier checks are
looking at. The two mutating steps are the interesting ones: each asserts the
protein is byte-for-byte the same afterwards, which is the whole claim both
features make.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

OUT = sys.argv[1] if len(sys.argv) > 1 else "."


async def texts(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1700, "height": 1300})
        await ctx.grant_permissions(["clipboard-read", "clipboard-write"])
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(700)
        res = {}

        # ---- 1. whole-molecule stats, with nothing selected -------------
        card = await texts(pg, ".details")
        res["molecule_stats"] = bool(card) and "This molecule" in card[0]
        flat = card[0].replace("\n", " ") if card else ""
        counts = {k: int(v) for k, v in re.findall(r"\b([ACGT]) (\d+)\b", flat)}
        res["molecule_counts"] = counts
        # The four bases have to account for every base of the molecule.
        res["counts_sum_to_length"] = sum(counts.values()) == 4361
        res["molecule_weight"] = "MDa" in card[0]
        res["gc_extremes"] = "GC-richest" in card[0] and "AT-richest" in card[0]

        # ---- 2. Find: DNA, then protein --------------------------------
        await pg.get_by_role("button", name="Find", exact=True).click()
        await pg.wait_for_timeout(200)
        find_input = pg.locator(".panel input.mono.wide").first
        await find_input.fill("GAATTC")
        await pg.wait_for_timeout(400)
        res["find_dna_hits"] = await pg.locator(".panel .hit").count()
        res["find_dna_summary"] = (await texts(pg, ".panel .stats"))[0]
        # A degenerate pattern must find at least as much as the literal one.
        await find_input.fill("GAWTTC")
        await pg.wait_for_timeout(400)
        res["find_iupac_hits"] = await pg.locator(".panel .hit").count()
        # Mismatches widen it further.
        await pg.locator(".panel select").first.select_option("1")
        await pg.wait_for_timeout(500)
        res["find_mismatch_hits"] = await pg.locator(".panel .hit").count()
        await pg.locator(".panel select").first.select_option("0")

        # Protein: the catalytic serine motif of a beta-lactamase, read off
        # the DNA with no reference to any annotation.
        await pg.locator(".panel label.check", has_text="protein").click()
        await pg.wait_for_timeout(200)
        await pg.locator(".panel input.mono.wide").first.fill("SXXK")
        await pg.wait_for_timeout(600)
        res["find_protein_hits"] = await pg.locator(".panel .hit").count()
        hit_rows = await texts(pg, ".panel .hit")
        res["find_protein_first"] = hit_rows[0] if hit_rows else ""
        # Clicking a hit selects it, so the card follows.
        if hit_rows:
            await pg.locator(".panel .hit").first.click()
            await pg.wait_for_timeout(400)
            res["find_hit_selects"] = "match" in (await texts(pg, ".details h2"))[0]

        # ---- 3. the tet CDS: composition and codon usage ---------------
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(200)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(500)
        res["selection"] = (await texts(pg, ".details h2"))[0]
        res["selection_summary"] = (await texts(pg, ".details .muted"))[0]
        stats = await texts(pg, ".details .stats")
        res["selection_stats"] = stats[0] if stats else ""
        protein_before = (await pg.locator(".details pre.protein").inner_text()).strip()
        res["protein_len"] = len(protein_before)
        res["has_codon_block"] = "Codon usage" in " ".join(await texts(pg, ".details h3"))
        res["cai_before"] = next((s for s in stats if "CAI" in s), "")

        # ---- 4. excision: how do I cut tet out? ------------------------
        await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_timeout(400)
        res["has_excisions"] = "Cut out the selection" in " ".join(await texts(pg, ".panel h3"))
        exc_table = pg.locator(".panel table.list").first
        res["excision_rows"] = await exc_table.locator("tbody tr").count()
        res["excision_first"] = " ".join((await exc_table.locator("tbody tr").first.inner_text()).split())
        # The Digest button loads those enzymes and shows the gel.
        await exc_table.get_by_role("button", name="Digest").first.click()
        await pg.wait_for_timeout(600)
        res["digest_tab_chips"] = [t for t in await texts(pg, ".panel .chip.on")]
        res["digest_bands"] = await pg.locator(".panel .digest-body table.list tbody tr").count()

        # ---- 5. the sequencing walk ------------------------------------
        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Design a sequencing walk").click()
        await pg.wait_for_timeout(2500)
        res["walk_primers"] = await pg.locator(".panel table.list").last.locator("tbody tr").count()
        walk_stats = await texts(pg, ".panel .stats")
        res["walk_summary"] = next((s for s in walk_stats if "primers" in s), "")
        res["walk_complete"] = any("every base read" in s for s in walk_stats)
        await pg.get_by_role("button", name="Copy order sheet").click()
        await pg.wait_for_timeout(400)
        sheet = await pg.evaluate("navigator.clipboard.readText()")
        res["order_sheet_lines"] = len([l for l in sheet.splitlines() if l.strip()])
        res["order_sheet_first"] = sheet.splitlines()[0] if sheet else ""
        res["order_sheet_has_tab"] = "\t" in sheet

        # ---- 6. copy and export the selection --------------------------
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(200)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(400)
        await pg.get_by_role("button", name="Copy DNA").click()
        await pg.wait_for_timeout(300)
        dna = await pg.evaluate("navigator.clipboard.readText()")
        await pg.get_by_role("button", name="Copy ⇄").click()
        await pg.wait_for_timeout(300)
        rc = await pg.evaluate("navigator.clipboard.readText()")
        comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
        res["revcomp_is_right"] = rc == "".join(comp.get(c, c) for c in reversed(dna))
        res["copied_bp"] = len(dna)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Save FASTA").click()
        download = await dl.value
        res["fasta_name"] = download.suggested_filename
        path = await download.path()
        text = open(path, encoding="utf-8").read()
        res["fasta_header"] = text.splitlines()[0]
        res["fasta_bp"] = len("".join(text.splitlines()[1:]))
        res["fasta_matches_copy"] = "".join(text.splitlines()[1:]) == dna

        # ---- 7. write an EcoRI site into tet, silently -----------------
        await pg.get_by_role("button", name="Enzymes", exact=True).click()
        await pg.wait_for_timeout(300)
        ecori_before = await texts(pg, ".panel table.list tr.unique")
        res["ecori_cuts_before"] = next((r for r in ecori_before if "EcoRI" in r), "")
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(200)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(400)
        res["has_silent_block"] = "Add a cut site" in " ".join(await texts(pg, ".details h3"))

        # The unique-site suggestions: enzymes that can go in here silently
        # *and* cut nowhere else. The claim is checked on the molecule below,
        # not taken from the label.
        opts = pg.locator(".unique-options button.chip")
        res["unique_options"] = [await c.inner_text() for c in await opts.all()]
        if res["unique_options"]:
            suggested = res["unique_options"][0].split(" \u00b7")[0]
            res["suggested_enzyme"] = suggested
            # It must be offered because it cuts nowhere, so the Enzymes tab
            # must not list it at all before the edit.
            res["suggested_absent_before"] = not any(
                r.startswith(suggested + " ") for r in ecori_before)
            await opts.first.click()
            await pg.wait_for_timeout(700)
            # Clicking the chip picks that enzyme, and no "won't be unique"
            # warning appears for it.
            picked = pg.locator(".details label", has_text="Enzyme").locator("select")
            res["chip_picks_enzyme"] = await picked.first.input_value() == suggested
            res["no_warning_for_suggested"] = await pg.locator(".details .form-row .warn").count() == 0
            srow = pg.locator(".details table.list tbody tr")
            if await srow.count():
                await srow.first.get_by_role("button", name="Add").click()
                await pg.wait_for_timeout(900)
                await pg.get_by_role("button", name="Enzymes", exact=True).click()
                await pg.wait_for_timeout(500)
                # It now cuts, and cuts once: the site is really there and
                # really unique. The count comes from its own cell, not from
                # the row's text, where a cut position could look like a count.
                cells = await pg.evaluate("""(name) => {
                    for (const tr of document.querySelectorAll('.panel table.list tr')) {
                      const td = [...tr.querySelectorAll('td')].map(c => c.innerText.trim());
                      if (td[0] === name) return td;
                    }
                    return null;
                }""", suggested)
                res["suggested_cells_after"] = cells
                res["suggested_is_unique_after"] = bool(cells) and "1" in cells
                # Put the molecule back for the EcoRI run below.
                # By title: the button's text is the glyph, not the tooltip
                # (drive3 does the same).
                await pg.get_by_title("Undo (Ctrl+Z)").click()
                await pg.wait_for_timeout(700)
            await pg.get_by_role("button", name="Features", exact=True).click()
            await pg.wait_for_timeout(200)
            await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
            await pg.wait_for_timeout(400)

        enzyme_select = pg.locator(".details .form-row select").last
        await enzyme_select.select_option("EcoRI")
        await pg.wait_for_timeout(800)
        cand = pg.locator(".details table.list tbody tr")
        res["silent_candidates"] = await cand.count()
        res["silent_first"] = " ".join((await cand.first.inner_text()).split()) if await cand.count() else ""
        if await cand.count():
            await cand.first.get_by_role("button", name="Add").click()
            await pg.wait_for_timeout(900)
            res["silent_notice"] = (await pg.locator(".notice").inner_text()).strip()
            protein_after = (await pg.locator(".details pre.protein").inner_text()).strip()
            res["silent_keeps_protein"] = protein_after == protein_before
            await pg.get_by_role("button", name="Enzymes", exact=True).click()
            await pg.wait_for_timeout(500)
            rows = await texts(pg, ".panel table.list tr")
            res["ecori_cuts_after"] = next((r for r in rows if r.startswith("EcoRI")), "")

        # ---- 8. optimise tet's codons ----------------------------------
        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(200)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(400)
        opt = pg.get_by_role("button", name=re.compile(r"^Optimise"))
        res["optimise_label"] = (await opt.inner_text()).strip()
        await opt.click()
        await pg.wait_for_timeout(1200)
        res["optimise_notice"] = (await pg.locator(".notice").inner_text()).strip()
        protein_opt = (await pg.locator(".details pre.protein").inner_text()).strip()
        res["optimise_keeps_protein"] = protein_opt == protein_before
        stats = await texts(pg, ".details .stats")
        res["cai_after"] = next((s for s in stats if "CAI" in s), "")
        res["optimise_button_gone"] = await pg.get_by_role("button", name=re.compile(r"^Optimise")).count() == 0

        # A different host wants different codons, so the button comes back.
        await pg.locator(".details .form-row select").first.select_option("Yeast")
        await pg.wait_for_timeout(900)
        res["host_switch_reopens"] = await pg.get_by_role("button", name=re.compile(r"^Optimise")).count() == 1
        stats = await texts(pg, ".details .stats")
        res["cai_for_yeast"] = next((s for s in stats if "CAI" in s), "")

        # ---- 9. undo puts everything back ------------------------------
        undos = 0
        for _ in range(5):
            btn = pg.get_by_title(re.compile("^Undo")).first
            if await btn.is_disabled():
                break
            await btn.click()
            await pg.wait_for_timeout(500)
            undos += 1
        res["undos"] = undos
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(500)
        res["undone_protein_matches"] = (await pg.locator(".details pre.protein").inner_text()).strip() == protein_before
        res["len_after_undo"] = (await texts(pg, ".seqinfo"))[0]

        res["console_errors"] = errors
        await pg.screenshot(path=f"{OUT}/drive15.png", full_page=True)
        print(json.dumps(res, indent=2))
        await b.close()


asyncio.run(main())
