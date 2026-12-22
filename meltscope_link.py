"""Start MeltScope (Per's melting-profile program, the ``varmelt`` package)
from Limoncello.

MeltScope is a Qt (PySide6) program with its own Python environment, so it is
started as a separate process, never imported into the Tk window.  Where it is
comes from the preferences (``library/prefs.json`` -> ``"meltscope"``), else a
``meltscope`` command on the PATH, else ``~/MeltScope-MAMA`` with its own
``.venv``.

A fragment's melting work is kept as a MeltScope project next to the mark
library, ``library/melt/<fragment>.varmelt.json``: opened from CTCE review
(Melting…) it shows that fragment's profiles; saved there from MeltScope it is
found again next time."""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import mark_library

PREFS_KEY = "meltscope"
DEFAULT_DIRS = ("~/MeltScope-MAMA",)
MELT_DIR = mark_library.LIBRARY_DIR / "melt"
LOG_NAME = "meltscope.log"


class MeltScopeNotFound(RuntimeError):
    """No usable MeltScope: the caller asks the user for its folder."""


def check_folder(src) -> Optional[Tuple[str, str]]:
    """``(python, folder)`` when *src* is a MeltScope source folder with its
    own ``.venv`` (``varmelt/gui/__main__.py`` and ``.venv/bin/python``)."""
    if not src:
        return None
    d = Path(src).expanduser()
    if not (d / "varmelt" / "gui" / "__main__.py").is_file():
        return None
    for py in (d / ".venv" / "bin" / "python", d / ".venv" / "Scripts" / "python.exe"):
        if py.is_file():
            return str(py), str(d)
    return None


def find(prefs: Optional[Dict] = None) -> Optional[Tuple[List[str], Optional[str]]]:
    """How to start MeltScope: ``(command, source folder or None)``, or None."""
    prefs = mark_library.load_prefs() if prefs is None else prefs
    rec = prefs.get(PREFS_KEY) or {}
    if isinstance(rec, dict) and rec.get("src"):
        hit = check_folder(rec["src"])
        if hit:
            return [rec.get("python") if rec.get("python") and Path(rec["python"]).is_file()
                    else hit[0], "-m", "varmelt.gui"], hit[1]
    exe = shutil.which("meltscope")
    if exe:
        return [exe], None
    for d in DEFAULT_DIRS:
        hit = check_folder(d)
        if hit:
            return [hit[0], "-m", "varmelt.gui"], hit[1]
    return None


def remember(src: str) -> bool:
    """Save a MeltScope folder the user picked; False if it is not one."""
    hit = check_folder(src)
    if not hit:
        return False
    prefs = mark_library.load_prefs()
    prefs[PREFS_KEY] = {"python": hit[0], "src": hit[1]}
    mark_library.save_prefs(prefs)
    return True


def project_path(fragment: str) -> Path:
    """Where a fragment's MeltScope project is kept."""
    name = re.sub(r"[^A-Za-z0-9._+-]+", "_", (fragment or "").strip()).strip("._") or "fragment"
    return MELT_DIR / f"{name}.varmelt.json"


def launch(project=None, prefs: Optional[Dict] = None) -> subprocess.Popen:
    """Start MeltScope, opening *project* when given; raises MeltScopeNotFound.

    Its output goes to ``library/melt/meltscope.log`` so a start-up failure
    (no PySide6 in its environment, say) can be shown to the user."""
    how = find(prefs)
    if how is None:
        raise MeltScopeNotFound("MeltScope not found")
    cmd, src = how
    if project:
        cmd = cmd + [str(project)]
    env = dict(os.environ)
    if src:
        # varmelt need not be installed in its environment: run from source
        env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    MELT_DIR.mkdir(parents=True, exist_ok=True)
    log = open(MELT_DIR / LOG_NAME, "w", encoding="utf-8")
    try:
        kw = {"start_new_session": True} if sys.platform != "win32" else {}
        return subprocess.Popen(cmd, cwd=src or None, env=env, stdin=subprocess.DEVNULL,
                                stdout=log, stderr=subprocess.STDOUT, **kw)
    finally:
        log.close()


def log_tail(n: int = 12) -> str:
    """The last lines MeltScope wrote, for an error message."""
    try:
        lines = (MELT_DIR / LOG_NAME).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return ""
    return "\n".join(lines[-n:])


def open_from_gui(parent, project=None, title: str = "MeltScope") -> Optional[subprocess.Popen]:
    """Start MeltScope from a Tk window: ask for its folder once when it is
    not found, and report it if it stops right away (checked after 2.5 s)."""
    from tkinter import filedialog, messagebox
    try:
        proc = launch(project)
    except MeltScopeNotFound:
        if not messagebox.askokcancel(
                title, "MeltScope was not found.\n\nChoose its folder (the one holding "
                "varmelt/ and its .venv, e.g. MeltScope-MAMA).", parent=parent):
            return None
        d = filedialog.askdirectory(title="MeltScope folder", parent=parent,
                                    initialdir=str(Path.home()))
        if not d:
            return None
        if not remember(d):
            messagebox.showerror(title, f"{d}\n\nis not a MeltScope folder: it needs "
                                 "varmelt/gui/ and a .venv with Python.", parent=parent)
            return None
        try:
            proc = launch(project)
        except (MeltScopeNotFound, OSError) as e:
            messagebox.showerror(title, f"MeltScope could not start: {e}", parent=parent)
            return None
    except OSError as e:
        messagebox.showerror(title, f"MeltScope could not start: {e}", parent=parent)
        return None

    def check():
        code = proc.poll()
        if code not in (None, 0):
            messagebox.showerror(title, f"MeltScope stopped (exit {code}).\n\n{log_tail()}",
                                 parent=parent)
    try:
        parent.after(2500, check)
    except Exception:                                    # noqa: BLE001
        pass
    return proc
