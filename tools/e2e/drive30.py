"""The desktop Open dialog: Ori knows where a file came from, and saves back there.

A copy of samples/pBR322.gb is put in a fresh folder on D: as
"my construct v2.gb" — a file name deliberately unlike its LOCUS name
(SYNPBR322), since a save that suggests the LOCUS name would be wrong. The
real dialogs are stood in for by scripted answers (ORI_OPEN_ANSWER,
ORI_SAVE_ANSWER=suggested), because a real Windows file dialog records what
went through it in the Recent folder on C:.

1. **Open.** The construct appears, and the notice names the full path.
2. **Edit and Save .gb, taking what the dialog suggests.** The file written is
   the opened one — same folder, same name, not SYNPBR322.gb — it holds the
   edit (Biopython reads it as linear), the edited mark clears, and nothing
   else appears in the folder. Save .dna then suggests "my construct v2.dna"
   beside it.
3. **Something else on screen forgets the source.** After opening a sample,
   Save suggests the sample's own name, still in the last folder used.
4. **Cancel, and a file that isn't a sequence.** Cancelling leaves the start
   screen as it was, and a file Ori can't read says so without opening
   anything.
5. **Opening over unsaved edits asks** — WebView2's own confirm(), answered
   over the debugging connection: refused keeps the edit, accepted opens.

    cd ori-app && dx build --platform desktop
    uv run --no-project --with playwright --with biopython python drive30.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, shutil, socket, subprocess, sys, tempfile, time
from playwright.async_api import async_playwright

OUT = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EXE = os.path.join(ROOT, "target", "dx", "ori-plasmid", "debug", "windows", "app", "ori-plasmid.exe")
SAMPLE = os.path.join(ROOT, "samples", "pBR322.gb")
PORT = 9339
LAUNCHED = []


def port_taken():
    with socket.socket() as s:
        return s.connect_ex(("localhost", PORT)) == 0


async def launch(pw, **answers):
    if port_taken():
        sys.exit(f"port {PORT} is already in use — an earlier ori-plasmid.exe is still running")
    for k, v in answers.items():
        if os.path.isabs(v):
            ondrive._refuse_c({k: v})
    env = ondrive.desktop_env(ORI_DATA_DIR=tempfile.mkdtemp(prefix="ori-drive30-data-"),
                              WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f"--remote-debugging-port={PORT}",
                              **answers)
    for k in ("ORI_SAVE_DIR",):
        env.pop(k, None)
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
    await pg.wait_for_timeout(800)
    return proc, b, pg


async def done(proc, b):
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


async def wait_for_file(pg, path, before_mtime=None):
    for _ in range(40):
        await pg.wait_for_timeout(150)
        if os.path.exists(path) and (before_mtime is None or os.path.getmtime(path) != before_mtime):
            return True
    return False


def bio(path):
    from Bio import SeqIO
    return [(r.name, len(r.seq), r.annotations.get("topology")) for r in SeqIO.parse(path, "genbank")]


async def main():
    for p in (EXE, SAMPLE):
        if not os.path.exists(p):
            sys.exit(f"missing {p} (build the desktop app first: dx build --platform desktop)")
    folder = tempfile.mkdtemp(prefix="ori-drive30-folder-")
    mine = os.path.join(folder, "my construct v2.gb")
    shutil.copyfile(SAMPLE, mine)
    res = {"folder": folder}
    errors = []

    async with async_playwright() as pw:
        # ---- 1-3. open, edit, save back; then a sample ------------------
        proc, b, pg = await launch(pw, ORI_OPEN_ANSWER=mine, ORI_SAVE_ANSWER="suggested")
        pg.on("console", lambda m: m.type == "error" and "favicon" not in m.text and errors.append(m.text))
        res["welcome_says"] = " ".join((await pg.locator(".welcome .lede").inner_text()).split())
        await pg.locator(".welcome-actions").get_by_role("button", name="Open file…").click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.wait_for_timeout(400)
        res["opened_notice"] = await notice(pg)
        res["title"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())

        await pg.locator(".seqinfo .topology").click()  # an edit: circular -> linear
        await pg.wait_for_timeout(500)
        res["edited"] = "●" in await pg.locator(".seqinfo").inner_text()
        before = os.path.getmtime(mine)
        await pg.get_by_role("button", name="Save .gb").click()
        res["gb_written"] = await wait_for_file(pg, mine, before)
        await pg.wait_for_timeout(300)
        res["gb_notice"] = await notice(pg)
        res["edited_after_save"] = "●" in await pg.locator(".seqinfo").inner_text()
        res["gb_reads"] = bio(mine)

        dna = os.path.join(folder, "my construct v2.dna")
        await pg.get_by_role("button", name=".dna", exact=True).click()
        res["dna_written"] = await wait_for_file(pg, dna)
        res["folder_after_saves"] = sorted(os.listdir(folder))

        await pg.get_by_role("banner").get_by_role("button", name="pUC19").click()
        await pg.wait_for_selector(".seqinfo", timeout=30000)
        await pg.wait_for_timeout(500)
        sample_gb = os.path.join(folder, "pUC19.gb")
        await pg.get_by_role("button", name="Save .gb").click()
        res["sample_saved_under_its_own_name"] = await wait_for_file(pg, sample_gb)
        res["folder_at_end"] = sorted(os.listdir(folder))
        await pg.screenshot(path=f"{OUT}/30-open-save.png")
        await done(proc, b)

        # ---- 4. cancel, and a file that isn't a sequence ----------------
        proc, b, pg = await launch(pw, ORI_OPEN_ANSWER="cancel")
        await pg.locator(".welcome-actions").get_by_role("button", name="Open file…").click()
        await pg.wait_for_timeout(1000)
        res["cancel_still_welcome"] = await pg.locator(".welcome h1").count() == 1
        res["cancel_error"] = await pg.locator(".error").count()
        await done(proc, b)

        junk = os.path.join(folder, "notes.txt")
        with open(junk, "w", encoding="utf-8") as f:
            f.write("Meeting notes: order more competent cells.\n")
        proc, b, pg = await launch(pw, ORI_OPEN_ANSWER=junk)
        await pg.locator(".welcome-actions").get_by_role("button", name="Open file…").click()
        await pg.wait_for_timeout(1200)
        res["junk_error"] = " ".join((await pg.locator(".error").first.inner_text()).split()) \
            if await pg.locator(".error").count() else None
        res["junk_nothing_opened"] = await pg.locator(".welcome h1").count() == 1
        await done(proc, b)

        # ---- 5. opening over unsaved edits asks (WebView2's confirm) ------
        proc, b, pg = await launch(pw, ORI_OPEN_ANSWER=mine)
        asked, answer = [], {"accept": False}

        async def on_dialog(d):
            asked.append(d.message)
            await (d.accept() if answer["accept"] else d.dismiss())
        pg.on("dialog", lambda d: asyncio.ensure_future(on_dialog(d)))
        await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
        await pg.wait_for_selector("path.feature", timeout=30000)
        await pg.locator(".seqinfo .topology").click()
        await pg.wait_for_timeout(400)
        await pg.get_by_role("banner").get_by_role("button", name="Open file…").click()
        await pg.wait_for_timeout(1000)
        res["over_edits_asked"] = asked[-1] if asked else None
        res["over_edits_refused_kept"] = " ".join((await pg.locator(".seqinfo").inner_text()).split())
        answer["accept"] = True
        await pg.get_by_role("banner").get_by_role("button", name="Open file…").click()
        await pg.wait_for_timeout(1000)
        res["over_edits_accepted_notice"] = await notice(pg)
        await done(proc, b)

    res["errors"] = errors
    print(json.dumps(res, indent=1, default=str))
    checks = {
        "the welcome screen says it runs on this computer": "on this computer" in res["welcome_says"],
        "open: the notice names the file's path": res["opened_notice"] == f"Opened {mine}",
        "open: the construct is on screen": "SYNPBR322" in res["title"],
        "edit marks it edited": res["edited"],
        "save .gb goes back to the opened file": res["gb_written"] and res["gb_notice"] == f"Saved {mine}",
        "the saved file holds the edit": bool(res["gb_reads"]) and res["gb_reads"][0][2] == "linear",
        "saving clears the edited mark": not res["edited_after_save"],
        ".dna goes beside it under the same name": res["dna_written"]
            and res["folder_after_saves"] == ["my construct v2.dna", "my construct v2.gb"],
        "a sample on screen forgets the source": res["sample_saved_under_its_own_name"]
            and "pUC19.gb" in res["folder_at_end"],
        "cancel leaves the start screen as it was": res["cancel_still_welcome"] and res["cancel_error"] == 0,
        "a file that isn't a sequence is refused, nothing opened": bool(res["junk_error"])
            and "notes.txt" in res["junk_error"] and res["junk_nothing_opened"],
        # Both names are in the question. The file here is a copy of
        # pBR322.gb under another name, so what is coming in calls itself
        # SYNPBR322 while the sample on screen is called pBR322 — and the
        # person is owed both, not "the other copy".
        "opening over unsaved edits asks (desktop), naming both": bool(res["over_edits_asked"])
            and "SYNPBR322" in res["over_edits_asked"]
            and "pBR322" in res["over_edits_asked"]
            and "unsaved edits" in res["over_edits_asked"],
        "refusing keeps the edited construct": "●" in res["over_edits_refused_kept"]
            and "linear" in res["over_edits_refused_kept"],
        "accepting opens the file": res["over_edits_accepted_notice"] == f"Opened {mine}",
        "no console errors": not errors,
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    if ok:
        shutil.rmtree(folder, ignore_errors=True)
    sys.exit(0 if ok else 1)


try:
    asyncio.run(main())
finally:
    for p in LAUNCHED:
        if p.poll() is None:
            p.kill()
