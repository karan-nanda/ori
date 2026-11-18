"""Pasted sequences: does everything that reads a reading frame still work?

Everything coding-aware in Ori — the silent change, the host's codon
preference, the protein model's rescue offers — used to be driven off CDS
*features*. A pasted sequence has none, which is the case worth checking,
because the thing people paste into an assembly is usually a gene.

Two pastes, from mkorf.py:

  * a synthetic gene with one in-frame BsaI site. The fixture knows the frame,
    so the test can check that what Ori proposes really is silent — this is
    where it used to apply a Gly→Ser through the middle of a codon and call it
    "outside every feature" — that it says which frame it inferred, and that
    the host picker now reaches it;
  * a gene whose site has no silent way out (two frames over the same bases).
    The model is turned on from the card, and the offers it produces have to
    name residues of the pasted gene's own protein and clear the site.

Slow, like drive10.py: the first run downloads ~37 MB of model, and each offer
costs a masked forward pass.
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from playwright.async_api import async_playwright

import mkorf

OUT = sys.argv[1]
SEQ = mkorf.build()
WT = mkorf.protein(SEQ)
STUCK = mkorf.stuck()


async def rows(pg, sel):
    return [" ".join((await r.inner_text()).split()) for r in await pg.locator(sel).all()]


def applied(seq, row):
    """Apply one change row ("123 G→C · why") to `seq`."""
    m = re.match(r"(\d+) ([ACGT])→([ACGT])", row)
    pos, frm, to = int(m.group(1)) - 1, m.group(2), m.group(3)
    assert seq[pos] == frm, f"row says {frm} at {pos + 1}, sequence has {seq[pos]}"
    return seq[:pos] + to + seq[pos + 1 :]


async def paste_fragment(pg, name, seq):
    await pg.locator(".paste-fragment input").fill(name)
    await pg.locator(".paste-fragment textarea").fill(seq)
    await pg.get_by_role("button", name="Add fragment").click()
    await pg.wait_for_timeout(400)


async def main():
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1200})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        # The other pasted path: a raw sequence as the whole molecule. It
        # loads linear now (bare bases state no topology), which is why this
        # only asks that something rendered.
        await pg.goto("http://localhost:8080/")
        await pg.locator(".paste textarea").fill(SEQ)
        await pg.get_by_role("button", name="Load sequence").click()
        await pg.wait_for_timeout(1200)
        res = {"loaded": await pg.locator("canvas, svg.map, .seq").count() > 0}

        # Stage the pasted gene as a fragment, which is the common route.
        await pg.get_by_role("button", name="Assembly", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".paste-fragment summary").click()
        await paste_fragment(pg, "synth_gene", SEQ)
        await pg.get_by_text("Golden Gate", exact=True).click()
        await pg.wait_for_timeout(800)

        res["cards"] = await pg.locator(".dom-card").count()
        changes = await rows(pg, ".dom-card ul.warnings li")
        res["changes"] = changes

        # The honest question: does what Ori proposes keep the protein?
        res["protein_kept"] = None
        if changes and re.match(r"\d+ [ACGT]→[ACGT]", changes[0]):
            res["protein_kept"] = mkorf.protein(applied(SEQ, changes[0])) == WT
        res["says_silent_in_an_orf"] = [c for c in changes if re.search(r"silent in ORF \d+-\d+", c)]
        res["claims_no_feature"] = [c for c in changes if "outside every feature" in c]

        # And does it say the frame is its own guess, not an annotation?
        note = await rows(pg, ".dom-card .inferred-frames")
        res["inferred_note"] = note
        res["note_names_the_orf"] = bool(note) and bool(re.search(r"ORF \d+-\d+", note[0]))

        # Does the host picker reach a pasted sequence at all?
        picks = {}
        sel = pg.locator(".panel .form-row select").last
        for h in await sel.locator("option").all_inner_texts():
            await sel.select_option(h)
            await pg.wait_for_timeout(400)
            got = await rows(pg, ".dom-card ul.warnings li")
            picks[h] = got[0] if got else None
        res["per_host"] = picks
        res["host_reaches_paste"] = len(set(map(str, picks.values()))) > 1
        # Whichever host is chosen, the protein is still the protein.
        res["every_host_keeps_the_protein"] = all(
            v and mkorf.protein(applied(SEQ, v)) == WT for v in picks.values()
        )
        await sel.select_option("E. coli")
        await pg.wait_for_timeout(400)
        await pg.screenshot(path=f"{OUT}/70-pasted.png", full_page=True)

        # Applying it leaves a clean fragment and no site.
        await pg.get_by_role("button", name="Domesticate (", exact=False).first.click()
        await pg.wait_for_timeout(600)
        res["clean_after_apply"] = await pg.locator(".dom-card").count() == 0

        # Second half: a pasted gene with no silent way out.
        await paste_fragment(pg, "stuck_gene", STUCK)
        await pg.wait_for_timeout(800)
        res["stuck_reported"] = [w for w in await rows(pg, ".dom-card ul.warnings li") if "has to stay" in w]
        res["stuck_blames_an_orf"] = any("ORF" in w for w in res["stuck_reported"])
        # `.rescues` is shared with the junction-shifting block, which is also on
        # screen here; `:not(.shifts)` is what tells the two apart.
        res["offers_before_model"] = await pg.locator(".rescues:not(.shifts)").count()
        res["model_offered"] = await pg.get_by_role("button", name="Score the proteins").count() > 0
        await pg.screenshot(path=f"{OUT}/71-stuck-paste.png", full_page=True)

        if res["model_offered"]:
            await pg.get_by_role("button", name="Score the proteins").click()
            await pg.wait_for_selector(".rescues:not(.shifts)", timeout=420000)
            await pg.wait_for_timeout(20000)
            offers = await rows(pg, ".rescues:not(.shifts) ul.warnings li")
            res["offers"] = offers
            res["offers_name_a_mutation"] = all(re.search(r"ORF \d+-\d+ [A-Z]\d+[A-Z] ", o) for o in offers)
            res["offers_have_numbers"] = all(re.search(r"[A-Z] \d+% vs [A-Z] \d+%", o) for o in offers)
            await pg.screenshot(path=f"{OUT}/72-offered.png", full_page=True)

            if offers:
                label = re.search(r"([A-Z]\d+[A-Z])", offers[0]).group(1)
                res["applied_offer"] = label
                await pg.get_by_role("button", name=f"Use {label}").click()
                await pg.wait_for_timeout(1500)
                res["no_site_left"] = not [
                    w for w in await rows(pg, "ul.warnings li") if "internal BsaI" in w
                ]
                res["cards_after"] = await pg.locator(".dom-card").count()
                await pg.screenshot(path=f"{OUT}/73-rescued.png", full_page=True)

        res["errors"] = errors[:5]
        print(json.dumps(res, indent=1, ensure_ascii=False))
        await b.close()


asyncio.run(main())
