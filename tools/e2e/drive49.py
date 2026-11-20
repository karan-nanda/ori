"""A comparison somebody can file.

A verdict on a screen settles an argument today. A team that has to show a
reviewer — or themselves, two years from now — needs it in a file they can
attach, and the comparison record is the one most likely to be attached to
something that matters, because its verdict is usually the *good* news.
"The same molecule" is what gets filed, forwarded and relied on.

So this drives the real UI with a file as a vendor would really hand one
back — the same plasmid, started 1,200 bases along, written on the other
strand, with one base changed inside *tet* — downloads the record Ori
writes, and reads it. It must:

- name both sequences by fingerprint and not merely by name, because
  "pBR322 is the same molecule as pBR322" is a sentence about two files;
- record the rotation and the strand as what Ori had to do, never as
  differences;
- give the changed base a position in the *vendor's own file*, which is not
  the position Ori read it at;
- refuse to round 4,360 of 4,361 bases up to 100%;
- and say, in the record itself, that two files agreeing is not a statement
  about what is in the tube.

    uv run --no-project --with playwright python drive49.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, re, sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(sys.argv[1])
FILES = OUT / "compare49"

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
ROTATE = 1200
SPOT = 2000  # where the changed base sits in the vendor's file


def revcomp(s):
    return "".join(COMPLEMENT[c] for c in reversed(s))


def fasta(name, seq):
    body = "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70))
    return f">{name}\n{body}\n"


async def main():
    res = {}
    FILES.mkdir(parents=True, exist_ok=True)
    async with async_playwright() as pw:
        b = await pw.chromium.launch(headless=True)
        ctx = await b.new_context(viewport={"width": 1600, "height": 1000}, accept_downloads=True)
        pg = await ctx.new_page()
        errors = []
        pg.on("pageerror", lambda e: errors.append(str(e)))
        pg.on("console", lambda m: m.type == "error" and errors.append(m.text))

        await pg.goto("http://localhost:8080/?sample=pbr322")
        await pg.wait_for_selector(".seq-row .strand", timeout=60000)
        await pg.wait_for_timeout(1200)
        seq = await pg.evaluate(
            "() => [...document.querySelectorAll('.seq-row .strand:not(.bottom)')]"
            ".map(e => e.textContent).join('')"
        )
        seq = re.sub(r"[^ACGTacgt]", "", seq).upper()
        res["len"] = len(seq)

        # A name typed into the Library is the name the record carries. It is
        # worth having even though — and the record says so itself — nobody
        # verifies it.
        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(400)
        if await pg.locator(".view-switch button", has_text="History").count():
            await pg.locator(".view-switch button", has_text="History").click()
            await pg.wait_for_timeout(400)
        who = pg.locator("input[placeholder*='name' i]").first
        res["named"] = bool(await who.count())
        if res["named"]:
            await who.fill("K. Nanda")
            await pg.wait_for_timeout(300)

        # The file as it really comes back: started elsewhere, on the other
        # strand, with one base changed.
        vendor = list(revcomp(seq[ROTATE:] + seq[:ROTATE]))
        res["was"] = vendor[SPOT]
        vendor[SPOT] = "A" if vendor[SPOT] != "A" else "G"
        res["now"] = vendor[SPOT]
        (FILES / "vendor.fa").write_text(fasta("pBR322-from-vendor", "".join(vendor)), encoding="utf-8")
        # And the same molecule with nothing changed at all, which is the
        # record most likely to be filed.
        (FILES / "clean.fa").write_text(
            fasta("pBR322-returned", revcomp(seq[ROTATE:] + seq[:ROTATE])), encoding="utf-8"
        )

        await pg.get_by_role("button", name="Primers", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.locator(".view-switch button", has_text="Compare").click()
        await pg.wait_for_timeout(400)

        async def record_for(path):
            await pg.locator(".panel input[type=file]").set_input_files(str(path))
            await pg.wait_for_timeout(3000)
            verdict = " ".join((await pg.locator(".verdict").inner_text()).split())
            save = pg.locator(".record-save button", has_text="comparison")
            await save.scroll_into_view_if_needed()
            async with pg.expect_download() as dl:
                await save.click()
            d = await dl.value
            out = OUT / d.suggested_filename
            await d.save_as(str(out))
            return verdict, d.suggested_filename, out.read_text(encoding="utf-8")

        res["verdict"], res["file_name"], text = await record_for(FILES / "vendor.fa")
        await pg.screenshot(path=f"{OUT}/49-record.png")
        res["clean_verdict"], _, clean = await record_for(FILES / "clean.fa")
        res["record"] = text
        res["errors"] = errors
        await b.close()

    # Everything below reads the downloaded file, not the page.
    prints = re.findall(r"fingerprint ([0-9a-f]{8})", text)
    positions = re.findall(r"^  (\d+) +(\d+) ", text, re.M)
    clean_prints = re.findall(r"fingerprint ([0-9a-f]{8})", clean)
    res["fingerprints"] = prints
    res["difference_row"] = positions

    checks = {
        "the file says what it compared with what": res["file_name"]
        == "SYNPBR322-vs-pBR322-from-vendor-comparison.txt",
        # The names are the part that lies: two files both called pBR322 are
        # the normal case, not the odd one.
        "both sequences are named by fingerprint": len(prints) == 2 and prints[0] != prints[1],
        "the construct's fingerprint is the same in both records": clean_prints[0] == prints[0],
        "and one changed base is a different sequence": clean_prints[1] != prints[1],
        "the strand Ori had to read is recorded": "reverse complement of the file" in text,
        "so is where it had to start": f"{ROTATE} bases round" in text,
        # The whole reason the comparison exists: neither is a difference.
        "neither is reported as a difference": "DIFFERENCES (1)" in text,
        "and the record explains why not": "neither is one" in text,
        # A position nobody can find is a number on a screen.
        "the changed base is given in the vendor's own numbering": any(
            p[1] == str(SPOT + 1) for p in positions
        ),
        "the change is the one that was made": f"{res['was']} -> {res['now']}" in text
        or f"{COMPLEMENT[res['was']]} -> {COMPLEMENT[res['now']]}" in text,
        # 4,360 of 4,361 is not 100%, and a printout that says it is, is how
        # one unexamined base gets signed off.
        "99.9% is not rounded up to 100%": "(100%)" not in text,
        # The sentence this record exists to make unmissable.
        "the record refuses to be read as a check of the DNA": "not a check of anything physical"
        in text
        and "only sequencing the DNA itself can say that" in text,
        "the name typed into Ori is carried, and said to be unverified": "K. Nanda" in text,
        # An unchanged file is the record most likely to be filed, so it must
        # be the one that is most careful.
        "a clean return is recorded as the same molecule": "THE SAME MOLECULE" in clean,
        "with no list of differences": "DIFFERENCES (0)" in clean,
        "and the same warning on it": "not a check of anything physical" in clean,
        "no console errors": not res["errors"],
    }
    shown = dict(res)
    shown["record"] = text[:1200]
    print(json.dumps(shown, indent=1)[:4000])
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


asyncio.run(main())
