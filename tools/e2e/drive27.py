"""The desktop app keeps its library as real files, and keeps them safe.

Drives the actual desktop executable — not a browser tab — through WebView2's
debugging port, with ORI_DATA_DIR pointed at a fresh folder so the person's
own library is never touched. Three launches:

1. **First run.** Name the author, add pBR322 to the library. The folder must
   then hold library.gb and history.gb, Biopython must read library.gb as one
   4361 bp record, and the Library tab must name the folder. The app is then
   *killed*, not closed: a save that only happens on a clean exit is a save
   that a crash loses.
2. **Second run, same folder.** The construct, its revision and the author's
   name are all back. Adding pUC19 must leave the one-construct library in
   library.gb.bak — the previous version, kept.
3. **A damaged library.** library.gb is replaced with bytes that aren't text.
   The app must say it couldn't read it, and adding a construct afterwards
   must leave those bytes exactly as they were: the file nobody can read is
   still the only copy, and the app does not get to decide it's rubbish.

Build the desktop app first:

    cd ori-app && dx build --platform desktop
    uv run --no-project --with playwright --with biopython python drive27.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, shutil, subprocess, sys, tempfile, time
from playwright.async_api import async_playwright

OUT = sys.argv[1]
EXE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "target", "dx", "ori-plasmid",
                                   "debug", "windows", "app", "ori-plasmid.exe"))
PORT = 9334
DAMAGE = bytes([0xFF, 0xFE, 0x00, 0x9F, 0x80]) * 20


def port_taken():
    import socket
    with socket.socket() as s:
        return s.connect_ex(("localhost", PORT)) == 0


LAUNCHED = []


async def launch(pw, data):
    """Start the app on `data` and hand back (process, browser, page).

    Refuses if something already holds the debugging port: that is an Ori
    left over from an earlier run, on an earlier folder, and connecting to it
    would test the wrong process while every file check looked at this one.
    """
    if port_taken():
        sys.exit(f"port {PORT} is already in use — an earlier ori-plasmid.exe is still running")
    env = ondrive.desktop_env(ORI_DATA_DIR=data,
                              WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f"--remote-debugging-port={PORT}")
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
        proc.kill()
        sys.exit("the desktop app never opened its debugging port")
    ctx = b.contexts[0]
    for _ in range(40):
        if ctx.pages:
            break
        await asyncio.sleep(0.25)
    pg = ctx.pages[0]
    await pg.wait_for_selector(".welcome h1, .workspace", timeout=30000)
    # The kept library and history are read in the background after the
    # first frame; give them their moment before anything writes.
    await pg.wait_for_timeout(1200)
    return proc, b, pg


async def kill(proc, b):
    try:
        await b.close()
    except Exception:
        pass
    proc.kill()
    proc.wait(timeout=15)
    time.sleep(0.5)  # WebView2's own processes let go of the folder


async def load(pg, name):
    btn = pg.locator(".welcome-actions").get_by_role("button", name=name)
    if await btn.count() == 0:
        btn = pg.get_by_role("banner").get_by_role("button", name=name)
    await btn.first.click()
    await pg.wait_for_timeout(900)


async def open_library(pg):
    await pg.get_by_role("button", name="Library", exact=True).click()
    await pg.wait_for_timeout(350)


async def show(pg, which):
    await pg.locator(".view-switch button", has_text=which).click()
    await pg.wait_for_timeout(350)


async def constructs(pg):
    await show(pg, "Constructs")
    return [" ".join((await r.locator("td.name").inner_text()).split())
            for r in await pg.locator(".library-list tbody tr").all()]


def read(path):
    with open(path, "rb") as f:
        return f.read()


def biopython_records(path):
    try:
        from Bio import SeqIO
    except ImportError:
        return "biopython not installed"
    return [(r.name, len(r.seq)) for r in SeqIO.parse(path, "genbank")]


async def main():
    if not os.path.exists(EXE):
        sys.exit("no desktop build: run `dx build --platform desktop` in ori-app first")
    data = tempfile.mkdtemp(prefix="ori-drive27-")
    lib, hist, who = (os.path.join(data, n) for n in ("library.gb", "history.gb", "author.txt"))
    res = {"data_dir": data}
    errors = []

    async with async_playwright() as pw:
        # ---- 1. first run ------------------------------------------------
        proc, b, pg = await launch(pw, data)
        pg.on("console", lambda m: m.type == "error" and "favicon" not in m.text and errors.append(m.text))
        await load(pg, "pBR322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await open_library(pg)
        await show(pg, "History")
        await pg.locator(".history .who input").fill("kim")
        await pg.locator(".history .who input").blur()
        await pg.wait_for_timeout(300)
        await show(pg, "Constructs")
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(1200)
        res["footnote"] = " ".join((await pg.locator(".kept-folder").inner_text()).split())
        await pg.screenshot(path=f"{OUT}/27-first-run.png")
        await kill(proc, b)

        res["files_after_first"] = sorted(os.listdir(data))
        res["library_names_pbr322"] = os.path.exists(lib) and b"SYNPBR322" in read(lib)
        res["history_has_a_revision"] = os.path.exists(hist) and b"ori-rev|" in read(hist)
        res["author_on_disk"] = read(who).decode() if os.path.exists(who) else None
        res["biopython"] = biopython_records(lib) if os.path.exists(lib) else None
        first_library = read(lib) if os.path.exists(lib) else b""

        # ---- 2. second run, same folder ---------------------------------
        proc, b, pg = await launch(pw, data)
        # The side pane, Library tab included, only exists with a construct
        # open, so open the one that is about to be added.
        await load(pg, "pUC19")
        await pg.wait_for_selector(".seqinfo", timeout=30000)
        await open_library(pg)
        res["constructs_back"] = await constructs(pg)
        await show(pg, "History")
        res["revisions_back"] = await pg.locator(".history-list .rev").count()
        res["author_back"] = await pg.locator(".history .who input").input_value()
        await show(pg, "Constructs")
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(1200)
        res["constructs_now"] = await constructs(pg)
        await kill(proc, b)
        res["backup_is_previous"] = os.path.exists(lib + ".bak") and read(lib + ".bak") == first_library
        res["no_temp_left"] = not any(n.endswith(".tmp") for n in os.listdir(data))

        # ---- 3. a damaged library ---------------------------------------
        with open(lib, "wb") as f:
            f.write(DAMAGE)
        proc, b, pg = await launch(pw, data)
        res["damage_error"] = " ".join((await pg.locator(".error").first.inner_text()).split()) \
            if await pg.locator(".error").count() else None
        await load(pg, "pBR322")
        await pg.wait_for_selector("path.feature", timeout=30000)
        await open_library(pg)
        await show(pg, "Constructs")
        await pg.get_by_role("button", name="Add the one on screen").click()
        await pg.wait_for_timeout(1200)
        await pg.screenshot(path=f"{OUT}/27-damaged.png")
        await kill(proc, b)
        res["damaged_file_untouched"] = read(lib) == DAMAGE

    res["errors"] = errors
    print(json.dumps(res, indent=1))
    ok = (
        res["library_names_pbr322"]
        and res["history_has_a_revision"]
        and res["author_on_disk"] == "kim"
        and res["biopython"] == [("SYNPBR322", 4361)]
        and data in res["footnote"]
        and res["constructs_back"] == ["SYNPBR322"]
        and res["revisions_back"] >= 1
        and res["author_back"] == "kim"
        # pUC19's sample file names itself SYNPUC19CV.
        and sorted(res["constructs_now"]) == ["SYNPBR322", "SYNPUC19CV"]
    )
    ok = ok and res["backup_is_previous"] and res["no_temp_left"]
    ok = ok and res["damage_error"] is not None and "couldn't be read" in res["damage_error"]
    ok = ok and res["damaged_file_untouched"] and not res["errors"]
    print("PASS" if ok else "FAIL")
    if ok:
        shutil.rmtree(data, ignore_errors=True)
    sys.exit(0 if ok else 1)


try:
    asyncio.run(main())
finally:
    # Whatever happened, no Ori is left holding the port for the next run.
    for p in LAUNCHED:
        if p.poll() is None:
            p.kill()
