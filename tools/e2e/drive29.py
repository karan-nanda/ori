"""Closing the desktop window asks first when there are unsaved edits.

Each case is a fresh launch of the real desktop executable on fresh folders.
The window is closed the way its ✕ closes it — a WM_CLOSE message — and the
question box is answered through its own controls (posted messages, never
the keyboard, so nothing can land in another window).

1. **Nothing edited.** The window closes and the process exits; nothing asks.
2. **Edited, then Cancel.** The question appears naming the construct; after
   Cancel, Ori is still running, still visible and still marked edited.
   Then close again and answer **No**: the process exits and no file is
   written anywhere.
3. **Edited, then Yes.** With ORI_SAVE_DIR set (no Save dialog), the file is
   written — holding the edit — and only then does the process exit.
4. **Edited, Yes, then the Save dialog is cancelled.** Ori must stay open
   and stay edited: "save, then close" closes only when a file was written.

    cd ori-app && dx build --platform desktop
    uv run --no-project --with playwright --with biopython --with pywinauto python drive29.py <dir>
"""
import ondrive  # noqa: F401  (first: keeps every file this writes on D:, see ondrive.py)
import asyncio, json, os, shutil, socket, subprocess, sys, tempfile, time
from playwright.async_api import async_playwright

OUT = sys.argv[1]
EXE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "target", "dx", "ori-app",
                                   "debug", "windows", "app", "ori-app.exe"))
PORT = 9337
LAUNCHED = []
WM_CLOSE, WM_COMMAND, IDCANCEL, IDYES, IDNO = 0x0010, 0x0111, 2, 6, 7


def port_taken():
    with socket.socket() as s:
        return s.connect_ex(("localhost", PORT)) == 0


async def launch(pw, save_dir=None):
    if port_taken():
        sys.exit(f"port {PORT} is already in use — an earlier ori-app.exe is still running")
    env = ondrive.desktop_env(ORI_DATA_DIR=tempfile.mkdtemp(prefix="ori-drive29-data-"),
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
    await pg.wait_for_timeout(800)
    await pg.locator(".welcome-actions").get_by_role("button", name="pBR322").click()
    await pg.wait_for_selector("path.feature", timeout=30000)
    await pg.wait_for_timeout(500)
    return proc, b, pg


async def edit(pg):
    await pg.locator(".seqinfo .topology").click()  # circular -> linear
    await pg.wait_for_timeout(500)


async def edited(pg):
    return "●" in await pg.locator(".seqinfo").inner_text()


def windows_of(pid):
    import win32gui, win32process
    found = []

    def each(h, _):
        if win32process.GetWindowThreadProcessId(h)[1] == pid:
            found.append(h)
    win32gui.EnumWindows(each, None)
    return found


def main_window(pid):
    import win32gui
    for h in windows_of(pid):
        if win32gui.GetClassName(h) == "Window Class" and win32gui.GetWindowText(h).startswith("Ori"):
            return h
    return None


def visible(h):
    import win32gui
    return bool(h) and bool(win32gui.IsWindow(h)) and bool(win32gui.IsWindowVisible(h))


def ask_close(pid):
    import win32gui
    win32gui.PostMessage(main_window(pid), WM_CLOSE, 0, 0)


def dialog_of(pid, want_save_dialog=False, wait=10.0):
    """A visible #32770 of Ori's: the question box, or (want_save_dialog) the
    Save dialog, told apart by the file-name box (control 1001)."""
    import win32gui
    end = time.time() + wait
    while time.time() < end:
        for h in windows_of(pid):
            if win32gui.GetClassName(h) != "#32770" or not win32gui.IsWindowVisible(h):
                continue
            has_name_box = False

            def each(c, _):
                nonlocal has_name_box
                if win32gui.GetDlgCtrlID(c) == 1001 and win32gui.GetClassName(c) == "Edit":
                    has_name_box = True
            win32gui.EnumChildWindows(h, each, None)
            if has_name_box == want_save_dialog:
                return h
        time.sleep(0.2)
    return None


def text_of(h):
    import win32gui
    parts = []
    win32gui.EnumChildWindows(h, lambda c, _: parts.append(win32gui.GetWindowText(c)), None)
    return " ".join(" ".join(parts).split())


def answer(h, button):
    import win32gui
    win32gui.PostMessage(h, WM_COMMAND, button, 0)


def exited(proc, wait=10.0):
    try:
        proc.wait(timeout=wait)
        return True
    except subprocess.TimeoutExpired:
        return False


async def done(proc, b):
    try:
        await b.close()
    except Exception:
        pass
    if proc.poll() is None:
        proc.kill()
        proc.wait(timeout=15)
    time.sleep(0.5)


def bio(path):
    from Bio import SeqIO
    return [(r.name, len(r.seq), r.annotations.get("topology")) for r in SeqIO.parse(path, "genbank")]


async def main():
    if not os.path.exists(EXE):
        sys.exit("no desktop build: run `dx build --platform desktop` in ori-app first")
    res = {}
    async with async_playwright() as pw:
        # ---- 1. nothing edited ------------------------------------------
        proc, b, pg = await launch(pw)
        ask_close(proc.pid)
        res["clean_exits"] = exited(proc)
        res["clean_asked"] = dialog_of(proc.pid, wait=0.5) is not None if proc.poll() is None else False
        await done(proc, b)

        # ---- 2. edited: Cancel, then No ---------------------------------
        saves = tempfile.mkdtemp(prefix="ori-drive29-saves-")
        proc, b, pg = await launch(pw, save_dir=saves)
        await edit(pg)
        ask_close(proc.pid)
        q = dialog_of(proc.pid)
        res["asked"] = q is not None
        res["question"] = text_of(q) if q else None
        if q:
            answer(q, IDCANCEL)
            time.sleep(1.0)
        res["cancel_alive"] = proc.poll() is None
        res["cancel_visible"] = visible(main_window(proc.pid))
        res["cancel_still_edited"] = await edited(pg) if proc.poll() is None else None
        await pg.screenshot(path=f"{OUT}/29-after-cancel.png")

        ask_close(proc.pid)
        q = dialog_of(proc.pid)
        if q:
            answer(q, IDNO)
        res["no_exits"] = exited(proc)
        res["no_wrote_nothing"] = os.listdir(saves) == []
        await done(proc, b)

        # ---- 3. edited: Yes ---------------------------------------------
        saves = tempfile.mkdtemp(prefix="ori-drive29-saves-")
        proc, b, pg = await launch(pw, save_dir=saves)
        await edit(pg)
        ask_close(proc.pid)
        q = dialog_of(proc.pid)
        if q:
            answer(q, IDYES)
        res["yes_exits"] = exited(proc)
        gb = os.path.join(saves, "SYNPBR322.gb")
        res["yes_saved"] = bio(gb) if os.path.exists(gb) else None
        await done(proc, b)

        # ---- 4. edited: Yes, then cancel the Save dialog ----------------
        proc, b, pg = await launch(pw)  # no seam: the real Save dialog
        await edit(pg)
        ask_close(proc.pid)
        q = dialog_of(proc.pid)
        if q:
            answer(q, IDYES)
        sd = dialog_of(proc.pid, want_save_dialog=True)
        res["save_dialog_opened"] = sd is not None
        if sd:
            answer(sd, IDCANCEL)
            time.sleep(1.0)
        res["save_cancel_alive"] = proc.poll() is None
        res["save_cancel_visible"] = visible(main_window(proc.pid))
        res["save_cancel_still_edited"] = await edited(pg) if proc.poll() is None else None
        await done(proc, b)

    print(json.dumps(res, indent=1, default=str))
    checks = {
        "nothing edited: closes without asking": res["clean_exits"] and not res["clean_asked"],
        "edited: asks, naming the construct": res["asked"] and "SYNPBR322" in (res["question"] or ""),
        "Cancel: still running, visible, edited": res["cancel_alive"] and res["cancel_visible"] and res["cancel_still_edited"],
        "No: exits and writes nothing": res["no_exits"] and res["no_wrote_nothing"],
        "Yes: exits after saving the edit": res["yes_exits"] and bool(res["yes_saved"]) and res["yes_saved"][0][2] == "linear",
        "Yes then cancel the Save dialog: stays open and edited": res["save_dialog_opened"] and res["save_cancel_alive"]
            and res["save_cancel_visible"] and res["save_cancel_still_edited"],
    }
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
    ok = all(checks.values())
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


try:
    asyncio.run(main())
finally:
    for p in LAUNCHED:
        if p.poll() is None:
            p.kill()
