"""The desktop app saves through a Save dialog, and what it saves is right.

Two launches of the real desktop executable, each on a fresh ORI_DATA_DIR:

1. **Every kind of save, through the seam.** With ORI_SAVE_DIR set, a save
   goes straight into that folder instead of asking — the only way to cover
   eight kinds of file without a person. Each file is then read by something
   that isn't Ori: Biopython for .gb, .dna and FASTA, Pillow for the PNG
   (its pixels, not its size: a blank map compresses beautifully), an XML
   parser for the SVG. The folder must hold exactly those files — no .bak,
   no .tmp left beside a person's exports.
2. **The real dialog**, driven with pywinauto through Windows UI Automation.
   An edit marks the construct as edited; Save .gb opens the dialog;
   *Cancel* must leave it marked edited and save nothing. Then the dialog is
   given a path and Save is pressed: the file appears there, holding the edit
   (the topology change reads back as linear), the mark clears, and the
   notice names the path.

    cd ori-app && dx build --platform desktop
    uv run --no-project --with playwright --with biopython --with pillow --with pywinauto python drive28.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, shutil, socket, subprocess, sys, tempfile, time
import xml.etree.ElementTree as ET
from playwright.async_api import async_playwright

OUT = sys.argv[1]
EXE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "target", "dx", "ori-app",
                                   "debug", "windows", "app", "ori-app.exe"))
PORT = 9335
LAUNCHED = []


def port_taken():
    with socket.socket() as s:
        return s.connect_ex(("localhost", PORT)) == 0


async def launch(pw, data, save_dir=None):
    """Start the app and hand back (process, browser, page). See drive27 for
    why a port already in use is refused rather than connected to."""
    if port_taken():
        sys.exit(f"port {PORT} is already in use — an earlier ori-app.exe is still running")
    env = ondrive.desktop_env(ORI_DATA_DIR=data,
                              WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f"--remote-debugging-port={PORT}")
    env.pop("ORI_SAVE_DIR", None)
    if save_dir:
        env["ORI_SAVE_DIR"] = save_dir
        ondrive._refuse_c({"ORI_SAVE_DIR": save_dir})
    proc = subprocess.Popen([EXE], env=env, cwd=os.path.dirname(EXE))
    LAUNCHED.append(proc)
    b = None
    for _ in range(60):
        try:
            b = await pw.chromium.connect_over_cdp(f"http://localhost:{PORT}")
            break
        except Exception:
            time.sleep(1)
    if b is None:
        sys.exit("the desktop app never opened its debugging port")
    ctx = b.contexts[0]
    for _ in range(40):
        if ctx.pages:
            break
        await asyncio.sleep(0.25)
    pg = ctx.pages[0]
    await pg.wait_for_selector(".welcome h1", timeout=30000)
    await pg.wait_for_timeout(1000)
    await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
    await pg.wait_for_selector("path.feature", timeout=30000)
    await pg.wait_for_timeout(600)
    return proc, b, pg


async def kill(proc, b):
    try:
        await b.close()
    except Exception:
        pass
    proc.kill()
    proc.wait(timeout=15)
    time.sleep(0.5)


async def notice(pg):
    n = pg.locator(".notice span").first
    return " ".join((await n.inner_text()).split()) if await n.count() else ""


async def click_and_wait(pg, locator, expect_file):
    before = await notice(pg)
    await locator.click()
    for _ in range(40):
        await pg.wait_for_timeout(150)
        if os.path.exists(expect_file) and await notice(pg) != before:
            break
    return await notice(pg)


def bio(path, fmt):
    from Bio import SeqIO
    return [(r.name, len(r.seq), len(r.features), r.annotations.get("topology")) for r in SeqIO.parse(path, fmt)]


def png_ink(path):
    from PIL import Image
    im = Image.open(path).convert("RGB")
    bg = im.getpixel((0, 0))
    px = im.get_flattened_data() if hasattr(im, "get_flattened_data") else im.getdata()
    return im.size, sum(1 for p in px if p != bg)


def dialog(pid):
    """The Save dialog Ori opened, as (dialog, its file-name box), or None.

    Found through the Win32 window list, by its class (#32770, every Windows
    common dialog) and Ori's process ID: UI Automation does not list a modal
    dialog among the top-level windows, so a search there finds nothing even
    while the dialog is on screen. The file-name box is the Edit with control
    ID 1001 — there are others (the address bar, the search box).
    """
    from pywinauto import Desktop
    for _ in range(40):
        for w in Desktop(backend="win32").windows():
            try:
                if w.class_name() == "#32770" and w.process_id() == pid and w.is_visible():
                    box = [c for c in w.descendants() if c.class_name() == "Edit" and c.control_id() == 1001]
                    if box:
                        return w, box[0]
            except Exception:
                pass
        time.sleep(0.25)
    return None


def type_into(box, text):
    """Type into the dialog's file-name box, as keystrokes.

    Setting the text directly (WM_SETTEXT, or UI Automation's value) changes
    what the box shows and not what the dialog will save: pressing Save then
    writes the *suggested* name into the dialog's default folder. That is how
    an early run of this check left a SYNPBR322.gb in Documents. Keystrokes
    are what the dialog listens to. They are *posted to the box itself*, not
    sent through the keyboard, so they cannot land in whatever other window
    happens to have focus on the machine running the check.
    """
    box.set_edit_text("")
    box.send_keystrokes(text.replace("{", "{{}").replace("}", "{}}"), with_spaces=True)


def documents_saves():
    """What this check could wrongly have saved in Documents, by name."""
    docs = os.path.join(os.path.expanduser("~"), "Documents")
    try:
        return {n for n in os.listdir(docs) if n.startswith("SYNPBR322") or n.startswith("my edit")}
    except OSError:
        return set()


async def main():
    if not os.path.exists(EXE):
        sys.exit("no desktop build: run `dx build --platform desktop` in ori-app first")
    data = tempfile.mkdtemp(prefix="ori-drive28-data-")
    saves = tempfile.mkdtemp(prefix="ori-drive28-saves-")
    docs_before = documents_saves()
    res = {}
    errors = []

    async with async_playwright() as pw:
        # ---- 1. every kind of save, through the seam ---------------------
        proc, b, pg = await launch(pw, data, save_dir=saves)
        pg.on("console", lambda m: m.type == "error" and "favicon" not in m.text and errors.append(m.text))
        at = lambda n: os.path.join(saves, n)

        res["gb_notice"] = await click_and_wait(pg, pg.get_by_role("button", name="Save .gb"), at("SYNPBR322.gb"))
        await click_and_wait(pg, pg.get_by_role("button", name=".dna", exact=True), at("SYNPBR322.dna"))
        await click_and_wait(pg, pg.get_by_role("banner").get_by_role("button", name="FASTA", exact=True),
                             at("SYNPBR322.fasta"))
        await click_and_wait(pg, pg.locator(".map-export").get_by_role("button", name="SVG"), at("SYNPBR322_map.svg"))
        await click_and_wait(pg, pg.locator(".map-export").get_by_role("button", name="PNG"), at("SYNPBR322_map.png"))

        await pg.get_by_role("button", name="Features", exact=True).click()
        await pg.wait_for_timeout(250)
        await pg.locator("tr", has_text="tet").filter(has_text="CDS").first.click()
        await pg.wait_for_timeout(400)
        res["selection_tooltip"] = await pg.get_by_role("button", name="Save FASTA").get_attribute("title")
        await pg.get_by_role("button", name="Save FASTA").click()
        await pg.wait_for_timeout(1200)

        await pg.get_by_role("button", name="Library", exact=True).click()
        await pg.wait_for_timeout(300)
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(600)
        await click_and_wait(pg, pg.get_by_role("button", name="Export library"), at("ori-library.gb"))
        await pg.locator(".view-switch button", has_text="History").click()
        await pg.wait_for_timeout(300)
        res["team_notice"] = await click_and_wait(pg, pg.get_by_role("button", name="Export for the team"),
                                                  at("ori-team.gb"))
        res["toolbar_tooltip"] = await pg.get_by_role("button", name="Save .gb").get_attribute("title")
        await kill(proc, b)

        res["saved"] = sorted(os.listdir(saves))
        res["gb"] = bio(at("SYNPBR322.gb"), "genbank")
        res["dna"] = bio(at("SYNPBR322.dna"), "snapgene")
        res["fasta"] = bio(at("SYNPBR322.fasta"), "fasta")
        sel = [n for n in res["saved"] if n.startswith("SYNPBR322_") and n.endswith(".fasta")]
        res["selection_fasta"] = bio(at(sel[0]), "fasta") if sel else None
        res["library"] = bio(at("ori-library.gb"), "genbank")
        res["team_records"] = len(bio(at("ori-team.gb"), "genbank"))
        svg = ET.parse(at("SYNPBR322_map.svg")).getroot()
        res["svg_paths"] = sum(1 for e in svg.iter() if e.tag.endswith("path"))
        res["png_size"], res["png_ink"] = png_ink(at("SYNPBR322_map.png"))

        # ---- 2. the real dialog -----------------------------------------
        chosen_dir = tempfile.mkdtemp(prefix="ori-drive28-chosen-")
        chosen = os.path.join(chosen_dir, "my edit.gb")
        proc, b, pg = await launch(pw, data)
        await pg.locator(".seqinfo .topology").click()  # an edit: circular -> linear
        await pg.wait_for_timeout(500)
        res["edited_before"] = "●" in await pg.locator(".seqinfo").inner_text()

        await pg.get_by_role("button", name="Save .gb").click()
        found = dialog(proc.pid)
        res["dialog_opened"] = found is not None
        if found:
            dlg, box = found
            res["dialog_suggests"] = box.window_text()
            box.send_keystrokes("{ESC}")  # Cancel, posted to the dialog's own box
            await pg.wait_for_timeout(800)
        res["after_cancel_edited"] = "●" in await pg.locator(".seqinfo").inner_text()
        res["after_cancel_notice"] = await notice(pg)

        await pg.get_by_role("button", name="Save .gb").click()
        found = dialog(proc.pid)
        if found:
            dlg, box = found
            type_into(box, chosen)
            res["typed"] = box.window_text()
            # Enter only if the box holds exactly the path on D:. Otherwise the
            # dialog would save its own suggestion into its own default folder
            # (Documents, on C:) — so cancel instead and let the check fail.
            if res["typed"] == chosen:
                box.send_keystrokes("{ENTER}")
            else:
                box.send_keystrokes("{ESC}")
            for _ in range(40):
                await pg.wait_for_timeout(150)
                if os.path.exists(chosen):
                    break
            await pg.wait_for_timeout(400)
        res["after_save_edited"] = "●" in await pg.locator(".seqinfo").inner_text()
        res["after_save_notice"] = await notice(pg)
        await pg.screenshot(path=f"{OUT}/28-saved.png")
        await kill(proc, b)
        res["chosen"] = bio(chosen, "genbank") if os.path.exists(chosen) else None
        res["chosen_dir"] = sorted(os.listdir(chosen_dir))

    res["errors"] = errors
    res["stray_in_documents"] = sorted(documents_saves() - docs_before)
    print(json.dumps(res, indent=1, default=str))

    expected = sorted(["SYNPBR322.gb", "SYNPBR322.dna", "SYNPBR322.fasta", "SYNPBR322_map.svg",
                       "SYNPBR322_map.png", "ori-library.gb", "ori-team.gb"] + (sel[:1] if sel else ["<missing>"]))
    checks = {
        "every save landed, nothing beside them": res["saved"] == expected,
        "notice names the path": res["gb_notice"] == f"Saved {at('SYNPBR322.gb')}",
        "tooltips say Save": res["toolbar_tooltip"].startswith("Save as") and res["selection_tooltip"].startswith("Save just"),
        ".gb reads back": res["gb"] and res["gb"][0][:2] == ("SYNPBR322", 4361) and res["gb"][0][2] > 30,
        ".dna reads back": res["dna"] and res["dna"][0][1] == 4361 and res["dna"][0][2] > 30,
        "FASTA reads back": res["fasta"] and res["fasta"][0][1] == 4361,
        "selection FASTA is the tet CDS": bool(res["selection_fasta"]) and res["selection_fasta"][0][1] == 1191,
        "library export": res["library"] and res["library"][0][1] == 4361,
        "team file": res["team_records"] >= 2 and "construct(s)" in res["team_notice"],
        "SVG has the map": res["svg_paths"] > 30,
        "PNG has ink": res["png_size"][0] >= 1500 and res["png_ink"] > 50000,
        # Windows hides a known extension in the box when the filter names it.
        "dialog opened, suggesting the name": res["dialog_opened"] and res.get("dialog_suggests") in ("SYNPBR322", "SYNPBR322.gb"),
        "edited before": res["edited_before"],
        "cancel saves nothing and keeps the mark": res["after_cancel_edited"] and not res["after_cancel_notice"].startswith("Saved"),
        "save writes the edit": bool(res["chosen"]) and res["chosen"][0][3] == "linear",
        "only that file in the chosen folder": res["chosen_dir"] == ["my edit.gb"],
        "save clears the mark": not res["after_save_edited"],
        "notice names the chosen path": res["after_save_notice"] == f"Saved {chosen}",
        "no console errors": not errors,
        "nothing saved anywhere it wasn't asked to be": not res["stray_in_documents"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    if ok:
        for d in (data, saves, chosen_dir):
            shutil.rmtree(d, ignore_errors=True)
    sys.exit(0 if ok else 1)


try:
    asyncio.run(main())
finally:
    for p in LAUNCHED:
        if p.poll() is None:
            p.kill()
