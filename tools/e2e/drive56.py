"""Will a vendor make this? — the ordering check, in a real browser.

`ori_core::synthesis` is unit-tested on generated sequences and on both
sample plasmids. What this drives is the half no unit test can see: that the
check appears under a selection somebody made, that the limits really are a
control rather than decoration, and that the stretch a line names is the
stretch clicking it selects.

- **the whole molecule is checked with nothing selected at all**, because a
  whole construct is a thing people order and there is no way to select one:
  Ctrl+A does nothing, which this script found while trying to use it. On
  pBR322 the one answer is the AT-rich unwinding element of its origin, and
  clicking it selects those 63 bases — which the details pane's own counts
  then show really are AT-rich;
- select `tet`, a real 1,191-base gene of the kind somebody orders, and the
  answer is that there is nothing here to hold an order up;
- the limits are a control, not decoration: tighten the repeat limit and
  complaints appear, widen the GC range and they go;
- **a line selects its own bases**: clicking one selects exactly as many
  bases as its sentence names, read back from the details pane's own base
  counts — the artifact rather than the markup;
- a short selection says nothing at all, because nobody orders eighty bases
  from a synthesis company;
- and the section fits the side pane, which clips rather than scrolls.

    uv run --no-project --with playwright python drive56.py
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio
import json
import re
import sys

from playwright.async_api import async_playwright


async def order(pg):
    """What the ordering check is saying."""
    return await pg.evaluate(
        """() => {
             const head = [...document.querySelectorAll('.details h3, .panel h3')]
               .find(h => h.textContent.trim() === 'Ordering this');
             const v = document.querySelector('.order-verdict');
             return {
               present: !!head,
               verdict: v ? v.textContent.trim() : null,
               colour: !v ? null : v.classList.contains('ok') ? 'ok'
                       : v.classList.contains('bad') ? 'bad' : 'unsure',
               lines: [...document.querySelectorAll('.order-trouble')].map(e => e.textContent.trim()),
               // A closed <details> keeps its contents in the DOM, so
               // "is it there" and "is it shown" are different questions and
               // only the second one is about the fold. `offsetParent` and
               // `getClientRects()` both answer the first: inside a closed
               // fold this card still reports a parent and a 42px rect.
               // `checkVisibility()` is the one that answers the second.
               shown: !!v && v.checkVisibility(),
             };
           }"""
    )


async def counts(pg):
    """The A/C/G/T counts the details pane shows for what is selected."""
    out = {}
    for text in await pg.evaluate(
        "() => [...document.querySelectorAll('.details .stats span')].map(e => e.textContent.trim())"
    ):
        m = re.fullmatch(r"([ACGT])\s+(\d+)", text)
        if m:
            out[m.group(1)] = int(m.group(2))
    return out


async def select_feature(pg, name):
    """Select an annotated part by clicking its row, as a person does.

    Ctrl+A was the obvious way to get a big selection and does not select
    anything: the molecule has no "select all". Clicking the gene you are
    about to order is what somebody actually does anyway.
    """
    await pg.get_by_role("button", name="Features", exact=True).click()
    await pg.wait_for_timeout(400)
    await pg.locator(".panel table.list tbody tr", has_text=name).first.click()
    await pg.wait_for_timeout(800)


async def selected_bp(pg):
    """How many bases are selected, from the details pane's own counts."""
    c = await counts(pg)
    return sum(c.values())


async def main():
    res = {}
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1100})
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await pg.wait_for_timeout(800)

        # ---- nothing selected: the whole molecule, once asked ----
        # Folded, because an always-on card of this size changes the height of
        # the "nothing selected" pane and a click on a base then loses its
        # own selection to the layout shift. See details.rs.
        res["fold_before_opening"] = await order(pg)
        await pg.locator(".order-fold > summary").click()
        await pg.wait_for_timeout(500)
        res["whole"] = await order(pg)
        await pg.locator(".order-trouble span").first.click()
        await pg.wait_for_timeout(800)
        res["origin_counts"] = await counts(pg)

        # ---- a real gene, which is what somebody orders ----
        await select_feature(pg, "tet")
        res["gene_bp"] = await selected_bp(pg)
        res["gene"] = await order(pg)

        # ---- the limits are a control ----
        await pg.locator(".order-limits summary").click()
        await pg.wait_for_timeout(300)
        boxes = pg.locator(".order-limits input")
        res["limit_count"] = await boxes.count()
        # The last box is the longest repeat allowed. Ten bases is absurd for
        # a real vendor and finds plenty in a 1.2 kb gene, which is the point:
        # the answer follows the number you give it.
        await boxes.last.fill("10")
        await boxes.last.press("Enter")
        await pg.wait_for_timeout(900)
        res["tight"] = await order(pg)

        # ---- a line selects exactly the bases it names ----
        named = None
        for line in res["tight"]["lines"]:
            m = re.match(r"(\d+) bases at ", line)
            if m:
                named = int(m.group(1))
                break
        res["named_bases"] = named
        if named:
            i = next(i for i, l in enumerate(res["tight"]["lines"]) if l.startswith(f"{named} bases at "))
            await pg.locator(".order-trouble span").nth(i).click()
            await pg.wait_for_timeout(800)
            res["clicked_bp"] = await selected_bp(pg)

        # ---- and the GC range is a control too ----
        await select_feature(pg, "tet")
        await pg.locator(".order-limits summary").click()
        await pg.wait_for_timeout(300)
        boxes = pg.locator(".order-limits input")
        await boxes.nth(1).fill("45")
        await boxes.nth(1).press("Enter")
        await boxes.nth(2).fill("55")
        await boxes.nth(2).press("Enter")
        await pg.wait_for_timeout(900)
        res["narrow"] = await order(pg)

        # ---- a short selection says nothing ----
        await pg.goto("http://localhost:8080/?sample=puc19")
        await pg.wait_for_selector(".seqinfo", timeout=60000)
        await pg.wait_for_timeout(700)
        # A short drag in the sequence view is a short selection.
        rows = pg.locator(".seq-row .strand").first
        box = await rows.bounding_box()
        if box:
            await pg.mouse.move(box["x"] + 5, box["y"] + box["height"] / 2)
            await pg.mouse.down()
            await pg.mouse.move(box["x"] + 60, box["y"] + box["height"] / 2, steps=8)
            await pg.mouse.up()
            await pg.wait_for_timeout(700)
        res["short"] = await order(pg)
        res["short_len"] = await pg.evaluate(
            """() => {
                 const t = [...document.querySelectorAll('.details')].map(e => e.textContent).join(' ');
                 const m = t.match(/(\\d+) bp/);
                 return m ? Number(m[1]) : null;
               }"""
        )

        # ---- and it fits the pane ----
        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector("path.feature", timeout=60000)
        await select_feature(pg, "tet")
        res["fits"] = await pg.evaluate(
            """() => {
                 const pane = document.querySelector('.details') || document.querySelector('.panel');
                 if (!pane) return null;
                 const r = pane.getBoundingClientRect();
                 return [...pane.querySelectorAll('.order-trouble, .order-limits, .order-verdict')]
                   .every(e => e.getBoundingClientRect().right <= r.right + 1);
               }"""
        )

        res["errors"] = errors
        await b.close()

    print(json.dumps(res, indent=1)[:3000])

    bad = []
    if res["fold_before_opening"]["shown"]:
        bad.append("the whole-molecule check was on screen before anybody asked for it")
    if not res["whole"]["shown"]:
        bad.append("opening the fold did not show the check")
    w = res["whole"]
    if not w["present"]:
        bad.append("no ordering check for the whole molecule")
    if len(w["lines"]) != 1:
        bad.append(f"pBR322 should have one thing to answer for, not {len(w['lines'])}: {w['lines']}")
    elif "too poor" not in w["lines"][0]:
        bad.append(f"the origin's AT-rich element should read as too poor: {w['lines'][0]!r}")
    if w["colour"] != "unsure":
        bad.append(f"a reviewable molecule is drawn {w['colour']!r}, not as a caution")
    # And that line selects the bases it names, which really are AT-rich.
    c = res["origin_counts"]
    if not c:
        bad.append("clicking the line selected nothing the details pane could count")
    else:
        total = sum(c.values())
        gc = c.get("G", 0) + c.get("C", 0)
        if total != 63:
            bad.append(f"the line named 63 bases and selected {total}")
        elif gc / total > 0.3:
            bad.append(f"the selected stretch is {gc}/{total} GC, so it is not the AT-rich one")

    g = res["gene"]
    if not g["present"]:
        bad.append("no ordering check under a 1.2 kb gene")
    if res["gene_bp"] != 1191:
        bad.append(f"tet is 1,191 bases and {res['gene_bp']} were selected")
    if "nothing here that usually holds up an order" not in (g["verdict"] or ""):
        bad.append(f"an ordinary gene should pass: {g['verdict']!r}")
    if g["colour"] != "ok":
        bad.append(f"a clean sequence is drawn {g['colour']!r}")
    if g["lines"]:
        bad.append(f"a clean sequence has no lines under it: {g['lines']}")

    if res["limit_count"] < 5:
        bad.append(f"only {res['limit_count']} limits are editable")

    t = res["tight"]
    if not t["lines"]:
        bad.append("a 10-base repeat limit found nothing in a 1.2 kb gene, which cannot be right")
    elif not any("repeated exactly" in l for l in t["lines"]):
        bad.append(f"the new complaints are not about repeats: {t['lines'][:2]}")
    if t["colour"] != "unsure":
        bad.append(f"a reviewable sequence is drawn {t['colour']!r}, not as a caution")
    # The verdict has to say which numbers it applied: they are a setting.
    if "GC" not in (t["verdict"] or "") or "repeats under 10" not in (t["verdict"] or ""):
        bad.append(f"the verdict does not name the limits it used: {t['verdict']!r}")

    if not res.get("named_bases"):
        bad.append("no line named a length to check the selection against")
    elif res.get("clicked_bp") != res["named_bases"]:
        bad.append(
            f"a line named {res['named_bases']} bases and selected {res.get('clicked_bp')}"
        )

    n = res["narrow"]
    if not n["lines"]:
        bad.append("a 45-55% GC window is narrow enough to catch a real gene, and caught nothing")
    elif not any("% GC over" in l for l in n["lines"]):
        bad.append(f"narrowing the GC range should complain about GC: {n['lines'][:2]}")

    if res["short"]["present"]:
        bad.append(f"a {res['short_len']} bp selection was offered an ordering check")

    if res["fits"] is not True:
        bad.append("the ordering check is wider than the pane")
    if res["errors"]:
        bad.append(f"console errors: {res['errors']}")

    if bad:
        print("\nFAIL")
        for x in bad:
            print(" -", x)
        sys.exit(1)
    print("\nPASS: the stretch it names is the stretch it selects, and the limits are yours.")


asyncio.run(main())
