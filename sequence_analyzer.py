#!/usr/bin/env python3
"""
Limoncello CE Analyzer (Python)
===============================
A desktop viewer and base caller for capillary-electrophoresis traces:

  • Multi-folder project load (RSD / SCF / ABI .ab1 / text traces)
  • Multi-instrument trace display with current (µA) overlay
  • 1–8 electropherogram panes, plus a Wrap view (one well in N rows)
  • Raw / processed / wrapped / base-called views
  • Quality profile (0–100, teal=good / brown=poor) + base letters
  • Basecaller versions (mb1000/mb4000 × accuracy/length, legacy aliases)
  • Auto-tour (slideshow) through the loaded wells
  • Sort wells by well / name / folder, jump-to-well filter
  • Export: FASTA, peak CSV, trace text (channels V + current µA)

Base calling uses our own tuned caller (best_basecaller spacing tracker),
not commercial instrument algorithms.

Genotyping sits next to base calling in the Genotyping menu: manual peak
picking straight on the stacked viewer (batch 4-6 wells at a time, click to
pick, CTCE duplex internal standard, CSV/Excel/JSON export for ML).

Run:
  python sequence_analyzer.py
  python sequence_analyzer.py --folder /path/to/rsd_dir
"""
from __future__ import annotations

import sys  # noqa: I001 -- needed before the GUI imports below

# ``--check`` must work even where tkinter/matplotlib are not installed, so
# answer it before the GUI imports below are executed.
if __name__ == "__main__" and "--check" in sys.argv[1:]:
    from analyzer_core import environment_report
    sys.exit(environment_report())

import argparse
import os
from types import SimpleNamespace
import json
import random
import re
from datetime import datetime
import shutil
import subprocess
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext, simpledialog
import tkinter.font as tkfont
import textsize
from textsize import pt
from pathlib import Path
from typing import List, Optional

import numpy as np

import mark_library

# matplotlib embedded
import matplotlib

matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter

from analyzer_core import (
    AnalysisSettings,
    BASECALLER_VERSIONS,
    TraceDocument,
    discover_files,
    find_run_folders,
    declared_dye_order,
    load_trace,
    run_basecall,
    display_trace,
    run_params_summary,
    temperature_cycling,
)

CHANNEL_ORDER = "ACGT"
MAX_CHANNELS = 8      # detector channels the viewer can show (Ch5.. beyond A,C,G,T)
LADDER_FLAG_BP = 1.5   # a ladder band this far (bp) off the curve through the others is labelled orange


def _dye_color(dye: str) -> str:
    """Display colour for an extra channel's dye (LIZ orange, ...)."""
    try:
        import ladder_library
        return ladder_library.default_color(dye) if dye else "#ff7f0e"
    except Exception:                                      # noqa: BLE001
        return "#ff7f0e"
QUALITY_COLOR = "#C77B00"   # brownish (poor-quality colour, manual)
QUALITY_GOOD = "#00998A"    # blue-green (good-quality colour, manual)
CURRENT_COLOR = "#8C8C9E"

# Limoncello palette — the lime-yellow, slightly fluorescent colour of the
# Italian lemon liqueur that gives this app its name.
LIMON_BAR = "#D9F24A"       # fluorescent lime-yellow top strip
LIMON_DRK = "#22350E"       # dark green-lemon for text on the bar
LIMON_ACCENT = "#BEE027"    # accent green-yellow
LIMON_PALE = "#F1F9CF"      # pale lime
# Each run folder gets one of these pale tints when it is added (in turn,
# then round again); its row in Data folders and its files' rows in Samples
# share it while the run is listed, so you see which run a file is from.
# Pale enough that black and the file-type colours stay easy to read.
RUN_TINTS = ("#FFF3B8", "#D9ECFF", "#DDF3D2", "#FFDDE2",
             "#E9DFFA", "#FFE3C7", "#D2F1EC", "#ECECDD")
# plot text: big enough to read beside 12 stacked graphs (was 6-7 pt)
TICK_PT = 8
SMALL_PT = 7
DOC_CACHE_MAX = 300         # keep memory bounded on huge run collections
SCAN_RATE_HZ = 1.75         # instrument scan rate (~0.571 s per scan)
WELL_RE = re.compile(r"([A-Ha-h]\d{1,2})")

TRACE_THEMES = {
    # Classic = the MegaBACE software look, colours FIXED per base letter:
    # A green, C blue, T red, G black.  Traces are drawn Ch1..Ch4 in the run's
    # base order (default A·C·T·G), so on a default run Ch1=A (green),
    # Ch2=C (blue), Ch3=T (red), Ch4=G (black) — exactly as on the MegaBACE
    # sequence analyser.  The base order only shifts which channel shows
    # which colour; colours stay with the letters.
    "Classic": {"A": "#00AA00", "C": "#0000DD", "G": "#111111", "T": "#DD0000"},
    # Sequencing (MegaBACE SA) colours are FIXED per base, exactly as the SA
    # software shows them: A green, C blue, T red, G black.  The base order
    # changes per chemistry (it only decides which base sits on which physical
    # channel), so the traces keep these colours at all times.  The dye-kit
    # names below therefore match the equivalent of these colours on MegaBACE.
    "Seq DYEnamic (T·G·C·A)": {"A": "#00AA00", "C": "#0000DD", "G": "#111111", "T": "#DD0000"},
    "Seq ET primer (A·C·T·G)": {"A": "#00AA00", "C": "#0000DD", "G": "#111111", "T": "#DD0000"},
    "Chromas": {"A": "#00AA00", "C": "#1E90FF", "G": "#444444", "T": "#FF0000"},
    "High-contrast": {"A": "#2E8B57", "C": "#1F4FC0", "G": "#000000", "T": "#E03030"},
    "Monochrome": {"A": "#777777", "C": "#555555", "G": "#333333", "T": "#888888"},
    # MegaBACE genotyping dye sets are FIXED per CHANNEL (no base colours),
    # applied physically: Channel1,2,3,4.  Dye set 1 = Ch1 Red (ET-ROX),
    # Ch2 Blue (FAM), Ch3 Black (HEX/NED), Ch4 Green (TET/HEX).  Many users
    # are used to Red=Ch3 / Black=Ch4, hence the second variant.
    "Genotyping (R·B·Blk·G)": {"A": "#E03030", "C": "#2557E8", "G": "#111111", "T": "#00B052"},
    "Genotyping (G·B·R·Blk)": {"A": "#00B052", "C": "#2557E8", "G": "#E03030", "T": "#111111"},
}

# "channel" themes paint each trace by position (Channel1..4), ignoring which
# base letter the channel carries (genotyping dye sets).  Everything else,
# including Classic, paints by the colour of the base letter (MegaBACE SA).
TRACE_THEME_MODE = {
    "Genotyping (R·B·Blk·G)": "channel",
    "Genotyping (G·B·R·Blk)": "channel",
}

SRC_FG = {
    "rsd": "#000000",
    "scf": "#1E55C0",
    "abi": "#0F7A4D",
    "text": "#B45A00",
}

# well sorting modes: "letter first" = A01,A02,…; "number first" = A01,B01,…H01,A02…
def _event_mods(event):
    """(ctrl, shift) held during a matplotlib mouse event."""
    key = (getattr(event, "key", None) or "").lower()
    ge = getattr(event, "guiEvent", None)
    state = getattr(ge, "state", 0) if ge is not None else 0
    try:
        state = int(state)
    except (TypeError, ValueError):
        state = 0
    ctrl = "control" in key or "ctrl" in key or bool(state & 0x0004)
    shift = "shift" in key or bool(state & 0x0001)
    return ctrl, shift


# Most graphs stacked at once.  Every place that reads the Graphs box goes
# through _graph_count(), so the box, the viewer and the picking modes agree.
MAX_GRAPHS = 12

# Line styles that tell runs apart when "Overlay runs" puts the same well from
# several runs into one graph (colour stays the dye's).
RUN_STYLES = ["-", "--", ":", "-."]

SORT_OPTIONS = [
    ("well_row", "Well, row order"),
    ("well_col", "Well, column order"),
    ("name", "File name"),
    ("folder", "Run, then file"),
]
SORT_CODES = {label: code for code, label in SORT_OPTIONS}
SORT_LABELS = {code: label for code, label in SORT_OPTIONS}


from tooltips import ToolTip, install_tooltips  # noqa: E402

# Hover help for every button-like control, keyed by its label (see
# tooltips.label_key: symbols and spacing dropped, lower case).  A new button
# needs a line here; tests/test_tooltips.py lists any that have none.
BUTTON_HELP = {
    # left panel
    "add…": "Add a data folder: every run folder found under it appears in "
            "Data folders. Double-click a run to list its files.",
    "remove run": "Remove the run folder selected above from the list "
                  "(nothing is deleted on disk).",
    "show hidden": "Show the wells hidden with Hide selected / Delete again "
                   "(the count is beside Samples / files).",
    "hide selected": "Hide the selected wells from the Samples list (Delete "
                     "key); nothing is deleted on disk.",
    "clear list": "Empty the Samples list (the broom). The runs stay in Data "
                  "folders: double-click the next ones to list their files.",
    "list files": "List the files of the runs selected in Data folders (or "
                  "double-click a run; Enter does the same).",
    "tour": "Auto-tour: step through the wells by themselves, a page of graphs "
            "at a time, at the interval set beside it (Space starts/stops it "
            "in the samples list).",
    "stop": "Stop the auto-tour (Space).",
    # channel bar
    "µa": "Show the instrument current (µA) as a dotted line on its own axis.",
    "time (min)": "Show minutes instead of scan numbers along the x axis.",
    "plate map": "A 96-well map of the run: click a well to show it.",
    "align": "Align graphs to each other: to the top graph, on the internal "
             "standard, or reset.",
    # view bar
    "−": "Zoom out along the scans (mouse wheel down on the graphs).",
    "+": "Zoom in along the scans (mouse wheel up on the graphs).",
    "go": "Zoom to the scan range typed in the Scans boxes (or press Enter).",
    "fit y to view": "Scale each graph's height to the peaks inside the "
                     "visible scan range.",
    "overlay runs": "Draw every run of the same well in one graph (e.g. the "
                    "temperatures of a CTCE gradient).",
    "baseline": "Baseline correction: take the slow background (broader than "
                "the window, View → Baseline window…; 101 scans) off every "
                "trace. A peak-area drag then measures the corrected trace "
                "too, and drags already made are measured again.",
    "reset view": "Back to the whole trace, unzoomed (Home key or "
                  "double-click on a graph). Backspace goes back one view.",
    # picking banner
    "exit (esc)": "Leave peak picking / area measuring and go back to viewing.",
    "clear shown wells": "Remove the picks or measurements of the wells shown now.",
    "mark standard in shown wells": "Mark the internal standard peaks in every well "
                              "shown, from the marked pattern.",
    # dialogs and tool windows
    "apply": "Apply these settings.",
    "apply + redraw": "Apply these settings and redraw the graphs.",
    "base-call selected": "Base-call the selected wells with these settings.",
    "analyse": "Run the analysis on the selected wells.",
    "show well": "Show this well in the main window.",
    "show sequence": "Show the called sequence of this well.",
    "save table…": "Save the table shown (CSV / JSON / Excel).",
    "save": "Save.",
    "cancel": "Close without changing anything.",
    "close": "Close this window.",
    "discard": "Throw these changes away.",
    "undo last": "Undo the last pick or measurement (Ctrl+Z).",
    "clear": "Clear the picks of this well.",
    "clear all": "Clear every pick.",
    "close / back to viewer": "Close this tool and go back to the trace viewer.",
    "use my picked peaks as template": "Use the peaks you picked as the "
                                       "pattern for the other wells.",
    "measure homo1 / homo2 / heteroduplex blocks (plate pattern)":
        "Measure the CTCE species blocks in every well from the plate's pattern.",
    "add stutter to its parent peak": "Count stutter peaks into the area of "
                                      "the peak they belong to.",
    "add +a (a-addition) peak": "Count the +A (non-templated A) peak into its "
                                "parent's area.",
    "mark picked peaks as standard": "Mark the picked peaks as the internal standard.",
    "mark start/end from the 2nd derivative": "Set each peak's start and end "
                                              "where its curvature changes.",
    # base calling settings
    "colour separation": "Separate the four dyes with the colour matrix "
                         "before calling (removes dye overlap).",
    "colour separation adapts along the read": "Let the dye matrix change along "
                                               "the run instead of one matrix "
                                               "for the whole trace.",
    "dye mobility correction": "Correct the small run-speed differences between "
                               "the four dyes so bases line up.",
    "sharpen peaks (gaussian deconvolution)": "Deconvolve overlapping bands into "
                                              "Gaussian peaks before calling "
                                              "(segment length and noise damping "
                                              "below).",
    # ladder / sizing dialogs
    "size": "Size the selected wells with these settings.",
    "manage ladders…": "Open the ladder library: add, import, edit or export ladders.",
    "new…": "Make a new ladder: type or paste its band lengths.",
    "import…": "Import a ladder from a file: ladder JSON, a list/CSV of "
               "lengths, or a Genetic Profiler .tdb table.",
    "edit…": "Edit your ladder (bundled ones are read-only: duplicate them).",
    "duplicate": "Make an editable copy of the selected ladder.",
    "delete": "Delete the selected ladder from your library.",
    "export…": "Save the selected ladder as a JSON file to share.",
    "choose…": "Pick the display colour for this ladder's dye.",
}
BUTTON_PATTERNS = [
    (r"^ch\d+ ", "Show or hide this detector channel (the dye or base it "
                 "carries is named after the number)."),
    (r"^ch\d+$", "Show or hide this detector channel."),
]


def _broom_icon(master) -> "tk.PhotoImage":
    """A 16x16 broom, drawn pixel by pixel (no emoji font needed): the
    MegaBACE software's symbol for clearing the file list."""
    img = tk.PhotoImage(master=master, width=16, height=16)
    handle, band, straw = "#8B5A2B", "#B22222", "#E0B000"
    for i in range(9):                         # the stick, top right to middle
        x, y = 14 - i, 1 + i
        img.put(handle, (x, y))
        img.put(handle, (x - 1, y))
    for x in range(3, 9):                      # binding
        img.put(band, (x, 9))
        img.put(band, (x, 10))
    for y in range(11, 16):                    # bristles, flaring out
        spread = y - 11
        for x in range(2 - spread // 2, 10 + spread // 2):
            if 0 <= x < 16 and (x + y) % 2 == 0 or spread < 2:
                if 0 <= x < 16:
                    img.put(straw, (x, y))
    return img


def _install_help(win):
    """Hover help on every control of *win* (main window or a dialog)."""
    try:
        install_tooltips(win, BUTTON_HELP, BUTTON_PATTERNS)
    except Exception:                                      # noqa: BLE001
        pass


# The caller choices shown to the user.  The keys are the presets' internal
# names; several older names are the same caller under another name and are
# mapped onto these, so saved settings keep working.
CALLER_CHOICES = [
    ("mb1000_accuracy", "Accuracy (recommended)",
     "Fewest errors: the read is trimmed where the quality drops."),
    ("mb1000_length", "Length",
     "Longer reads (at least 95 % identity), with more errors near the end."),
    ("hz_soften", "Length, gentler sharpening",
     "As Length, with milder peak sharpening in the middle of the read."),
    ("raw_peaks", "Quick look (no processing)",
     "The tallest channel at each peak, for a first look, not for results."),
]
CALLER_ALIASES = {"pos_bonus07": "mb1000_accuracy", "pos_profile": "mb1000_length",
                  "mb4000_accuracy": "mb1000_accuracy", "mb4000_length": "mb1000_length"}


def _pad_total(v) -> int:
    """pack_info padding ("4", "4 2", (4, 2)) as the total in pixels."""
    parts = [float(x) for x in (v if isinstance(v, (tuple, list)) else str(v).split())] or [0.0]
    return int(sum(parts)) if len(parts) > 1 else int(2 * parts[0])


# ------------------------------------------------------------ genotypes
# One vocabulary for every view: the call (hom-1 / hom-2 / het / no-call, the
# scorer's) and the genotype in allele numbers ("1", "2", "1/2", "2/4"), which
# the template engine gives when an assay has alleles past Homo2 (REV3L #668).
GENOTYPE_CHOICES = ("1", "2", "1/2", "2/4", "1/4", "4", "2/3", "3")
_SNP_CALL = {"hom1": "hom-1", "hom2": "hom-2", "het": "het", "no-call": "no-call"}


def genotype_of(row) -> str:
    """A row's genotype in allele numbers, '' for no call."""
    g = str((row or {}).get("genotype") or "").strip()
    if g:
        return g
    c = str((row or {}).get("call") or "").lower().replace("_", "-")
    return {"hom-1": "1", "hom1": "1", "hom-2": "2", "hom2": "2",
            "het": "1/2"}.get(c, "")


def call_for_genotype(g: str) -> str:
    """The call that goes with genotype *g* ("2/4" -> het, "2" -> hom-2)."""
    alleles = [a for a in str(g).replace(" ", "").split("/") if a]
    if len(alleles) == 2 and alleles[0] != alleles[1]:
        return "het"
    if alleles and alleles[0] in ("1", "2"):
        return f"hom-{alleles[0]}"
    return "hom-major" if alleles else "no-call"


def is_genotype(text: str) -> bool:
    return bool(re.fullmatch(r"\d+(/\d+)?", str(text).replace(" ", "")))


def snp_table_row(row: dict, run: str, assay: str, is_ch: int, sa_ch: int) -> dict:
    """A :func:`snp_genotyping.genotype_plate` row in the table's shape."""
    het = [float(h) for h in str(row.get("hetero") or "").split("/") if h.strip()]
    out = {"run": run, "well": row.get("well", ""),
           "call": _SNP_CALL.get(row.get("call"), row.get("call") or "no-call"),
           "genotype": row.get("genotype") or "",
           "frac": float(row.get("frac2") or 0.0),
           "hom1": float(row.get("homo1") or 0.0), "hom2": float(row.get("homo2") or 0.0),
           "het1": het[0] if het else 0.0, "het2": het[1] if len(het) > 1 else 0.0,
           "std_scans": row.get("std_scans") or "", "flags": row.get("flags") or "",
           "reason": row.get("reason") or "", "engine": "snp", "assay": assay,
           "std_source": "template" if assay != "plate vote" else "plate vote",
           "is_channel": is_ch, "sample_channel": sa_ch}
    if not out["genotype"] and out["call"] != "no-call":
        out["genotype"] = genotype_of(out)
    for k in ("extra", "extra_pos", "std_rel"):
        if row.get(k) not in (None, ""):
            out[k] = row[k]
    return out


def plate_class(row) -> str:
    """The plate-map class of a table row: hom1 / hom2 / het for the two
    known alleles, "new" for a genotype with any other allele ("2/4"),
    else what the call says (no-call, other, unscored)."""
    g = genotype_of(row).replace(" ", "")
    known = {"1": "hom1", "1/1": "hom1", "2": "hom2", "2/2": "hom2",
             "1/2": "het", "2/1": "het"}
    if g in known:
        return known[g]
    if g:
        return "new"
    return LimoncelloAnalyzerApp._call_class((row or {}).get("call", ""))


def is_edited(row) -> bool:
    """True when the operator changed the engine's answer for this well."""
    row = row or {}
    return bool(row.get("edited") or row.get("label_source") == "edited")


# Review queue (Auto genotyping ▸ Review queue…): which wells to go through.
REVIEW_FILTERS = ("To check", "No-call", "Flagged", "New allele",
                  "Not reviewed", "Edited", "All")
# keys in the queue -> what they set (allele numbers, or a scorer call)
REVIEW_KEYS = {"1": "1", "2": "2", "h": "1/2", "n": "no-call"}
# what an undo in the queue puts back
_REVIEW_FIELDS = ("call", "genotype", "edited", "label_source", "history",
                  "engine_call", "engine_genotype", "reviewed")


def is_reviewed(row) -> bool:
    """True once the operator accepted or corrected this well's call."""
    return bool((row or {}).get("reviewed")) or is_edited(row)


def review_reasons(row) -> List[str]:
    """Why a well is worth a second look: no-call, its flags, a new allele."""
    row = row or {}
    out = []
    cls = plate_class(row)
    if cls in ("nocall", "unscored"):
        out.append("no-call")
    flags = (row.get("flags") or "").strip()
    if flags:
        out.append(f"flagged: {flags}")
    if cls == "new":
        out.append(f"new allele ({genotype_of(row)})")
    return out


def in_review(row, which: str = "To check") -> bool:
    """Does *row* belong in the review queue under filter *which*?"""
    cls = plate_class(row)
    if which == "All":
        return True
    if which == "Edited":
        return is_edited(row)
    if which == "Not reviewed":
        return not is_reviewed(row)
    if which == "No-call":
        return cls in ("nocall", "unscored")
    if which == "Flagged":
        return bool(((row or {}).get("flags") or "").strip())
    if which == "New allele":
        return cls == "new"
    return bool(review_reasons(row)) and not is_reviewed(row)       # To check


def record_edit(row: dict, what: str, before: str, after: str, note: str = "") -> None:
    """Log one operator change on *row*: the engine's answer is kept the
    first time (``engine_call`` / ``engine_genotype``) so Revert can go back
    to it, and every change lands in ``history`` with its time."""
    if "engine_call" not in row:
        row["engine_call"] = row.get("call", "")
        row["engine_genotype"] = genotype_of(row)
    hist = list(row.get("history") or [])
    hist.append({"time": datetime.now().isoformat(timespec="seconds"),
                 "what": what, "from": before, "to": after, "note": note})
    row["history"] = hist
    row["edited"] = True
    row["label_source"] = "edited"


def history_text(row) -> str:
    """``history`` as one cell: "2026-12-11T10:02 genotype 2→2/4; …"."""
    parts = []
    for h in (row or {}).get("history") or []:
        if not isinstance(h, dict):
            continue
        t = str(h.get("time", ""))[:16]
        s = f"{t} {h.get('what', '')} {h.get('from', '') or '–'}→{h.get('to', '') or '–'}"
        if h.get("note"):
            s += f" ({h['note']})"
        parts.append(s.strip())
    return "; ".join(parts)


def export_rows(rows) -> list:
    """The table rows as Save writes them: the edit history flattened to
    text, so CSV and XLSX cells hold something readable, not a Python list."""
    out = []
    for r in rows:
        r = dict(r)
        if "history" in r:
            r["history"] = history_text(r)
        out.append(r)
    return out


def _scrolled(parent, widget, x=True, y=True):
    """Put *widget* (a Treeview, Listbox, Text or Canvas) in *parent* with a
    vertical and a horizontal scrollbar, so a wide table can be scrolled to
    its last columns instead of being cut off.  *parent* should hold nothing
    else; the widget takes all the room it is given."""
    parent.grid_rowconfigure(0, weight=1)
    parent.grid_columnconfigure(0, weight=1)
    widget.grid(row=0, column=0, sticky="nsew", in_=parent)
    if widget.master is not parent:
        # a sibling created before *parent* sits below it in the stacking
        # order, so *parent*'s background would hide it (the genotyping
        # table showed no rows at all): raise it over its container
        try:
            widget.lift(parent)
        except tk.TclError:
            pass
    if y:
        vs = ttk.Scrollbar(parent, orient=tk.VERTICAL, command=widget.yview)
        vs.grid(row=0, column=1, sticky="ns")
        widget.configure(yscrollcommand=vs.set)
    if x:
        hs = ttk.Scrollbar(parent, orient=tk.HORIZONTAL, command=widget.xview)
        hs.grid(row=1, column=0, sticky="ew")
        widget.configure(xscrollcommand=hs.set)
    return widget


WRAP_MARGIN = 40      # px kept free at a toolbar's end (widths are estimates)


def _wrap_toolbar(bar):
    """Let a packed toolbar wrap: the controls that do not fit move to a
    second row inside the same bar (pack ``in_``), in their order -- the
    left group first, then the right group from the outside in -- so nothing
    is cut off on a small screen.  Controls packed later by other code
    (Ch5.. switches) stay where they are and only count as used width."""
    ovf = ttk.Frame(bar)
    ovf.lower()          # made after the controls: it would cover them
    items = [(w, {k: v for k, v in w.pack_info().items() if k != "in"})
             for w in bar.pack_slaves()]
    known = {str(w) for w, _ in items}
    state = {"over": None}

    def need(w, info):
        if getattr(w, "_wrap_hidden", False):
            return 0
        return (w.winfo_reqwidth() + _pad_total(info.get("padx", 0))
                + 2 * int(float(info.get("ipadx", 0) or 0)))

    def reflow(_e=None):
        width = bar.winfo_width()
        if width <= 1:
            return
        others = [w for w in bar.pack_slaves() + ovf.pack_slaves()
                  if str(w) not in known and w is not ovf]
        used = sum(w.winfo_reqwidth() + 4 for w in others)
        order = ([it for it in items if it[1].get("side") == "left"]
                 + [it for it in items if it[1].get("side") != "left"])
        # a control marked _wrap_glue moves with the one before it (a label
        # and its box stay together)
        groups = []
        for w, info in order:
            if groups and getattr(w, "_wrap_glue", False):
                groups[-1].append((w, info))
            else:
                groups.append([(w, info)])
        over, full = set(), False
        for g in groups:
            n = sum(need(w, info) for w, info in g)
            if full or used + n > width - WRAP_MARGIN:
                full = True
                over.update(str(w) for w, _ in g)
            else:
                used += n
        hidden = frozenset(str(w) for w, _ in items if getattr(w, "_wrap_hidden", False))
        if (over, hidden) == state["over"]:
            return
        state["over"] = (over, hidden)
        for w, _ in items:
            w.pack_forget()
        if over:
            first = bar.pack_slaves()
            ovf.pack(side=tk.BOTTOM, fill=tk.X, **({"before": first[0]} if first else {}))
        else:
            ovf.pack_forget()
        for w, info in items:
            if str(w) not in hidden:
                w.pack(in_=ovf if str(w) in over else bar, **info)

    pending = {"job": None}

    def schedule(_e=None):
        # the bar's own size, and any control's (a label whose text grew),
        # can change what fits
        if pending["job"] is None:
            def run():
                pending["job"] = None
                reflow()
            pending["job"] = bar.after_idle(run)

    bar.bind("<Configure>", schedule, add="+")
    for w, _ in items:
        w.bind("<Configure>", schedule, add="+")
    bar._wrap_reflow = reflow
    return reflow


class LimoncelloAnalyzerApp(tk.Tk):
    def __init__(self, initial_folders: Optional[List[Path]] = None):
        super().__init__()
        # Tk asks the desktop's input method (IBus, fcitx) for an input
        # context for every window it creates; with IBus under Wayland each
        # request is slow, and the main window's ~80 widgets took ~40 s to
        # show.  Off, they show at once.  Plain keys (æ ø å on a Norwegian
        # layout) still type; composing with dead keys in text boxes may
        # not.  LIMONCELLO_INPUT_METHODS=1 keeps the input method.
        if os.environ.get("LIMONCELLO_INPUT_METHODS", "") != "1":
            try:
                self.tk.call("tk", "useinputmethods", "0")
            except tk.TclError:
                pass
        self.title("Limoncello CE Analyzer")
        # small enough for a 1366x768 laptop with a taskbar
        self.minsize(960, 640)
        self.configure(bg="#F2F4F7")
        # The system title bar stays: minimise, maximise, edge-resize and window
        # snapping come from the window manager on every platform.  (A
        # 'splash' window with a drawn title bar lost them on Linux and was
        # ignored on Windows/macOS, which then showed two title bars.)
        # 1440x920, or the screen less a margin for the panel and title bar
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        self.geometry(f"{max(960, min(1440, sw - 40))}x{max(640, min(920, sh - 90))}")
        self.protocol("WM_DELETE_WINDOW", self._on_close)
        self._zoomed = False
        self._pre_zoom = ""
        self._busy = False
        self._cancel = False
        self.bind("<Escape>", self._on_escape)
        self.bind("<F11>", lambda e: self._toggle_zoom())
        self.bind("<F1>", lambda e: self.show_help())
        # Home and Space belong to a text field while one is typed in
        self.bind("<Home>", lambda e: None if self._typing() else (self._reset_zoom(), "break")[1])
        self.bind("<space>", self._space_key)
        for k in ("<Control-slash>", "<Control-question>"):
            self.bind(k, lambda e: (self.show_shortcuts(), "break")[1])
        # every dialog: Esc / Ctrl+W close it, F1 opens the manual
        for seq in ("<Escape>", "<Control-w>", "<Control-W>"):
            self.bind_all(seq, self._dialog_close_key, add="+")
        self.bind_all("<F1>", self._dialog_help_key, add="+")
        # align the graph under the mouse: Alt+←/→ one scan, Alt+Shift ten
        self.bind("<Alt-Left>", lambda e: self._nudge(-1))
        self.bind("<Alt-Right>", lambda e: self._nudge(1))
        self.bind("<Alt-Shift-Left>", lambda e: self._nudge(-10))
        self.bind("<Alt-Shift-Right>", lambda e: self._nudge(10))
        self.bind("<Alt-Home>", lambda e: self._reset_alignment("hover"))
        # zoom history; Alt+← stays with alignment (above), as it always was
        self.bind("<BackSpace>", lambda e: self._zoom_key(e, back=True))
        self.bind("<Shift-BackSpace>", lambda e: self._zoom_key(e, back=False))
        self.bind("<Control-z>", self._undo_key)
        self.bind("<Control-Z>", self._undo_key)
        # the shortcuts every desktop program has (shown beside the menu items)
        # Ctrl+S / Ctrl+Shift+S are told apart by the Shift key, not by the
        # letter's case: with Caps Lock on, Ctrl+S sends "S" too.
        for k in ("<Control-s>", "<Control-S>"):
            self.bind(k, lambda e: (self.save_figure() if int(e.state) & 0x1
                                    else self._save_key(), "break")[1])
        for keys, cmd in ((("<Control-o>", "<Control-O>"), self.add_folder),
                          (("<Control-e>", "<Control-E>"), self.export_peaks),
                          (("<Control-p>", "<Control-P>"), lambda: self.toggle_plate_map()),
                          (("<Control-g>", "<Control-G>"), self.genotype_plate_dialog),
                          (("<Control-r>", "<Control-R>"), self.review_queue),
                          (("<Control-q>", "<Control-Q>"), self._on_close),
                          (("<Control-plus>", "<Control-equal>", "<Control-KP_Add>"),
                           lambda: self._text_size_step(1)),
                          (("<Control-minus>", "<Control-KP_Subtract>"),
                           lambda: self._text_size_step(-1)),
                          (("<Control-0>", "<Control-KP_0>", "<Control-KP_Insert>"),
                           lambda: self._text_size_step(0)),
                          (("<F5>",), self.redraw)):
            for k in keys:
                self.bind(k, lambda e, c=cmd: (c(), "break")[1])
        # Hold R and click a picked peak to remove it (its +A tag too).  Kept
        # at the window level and checked in the plot click, because matplotlib
        # does not carry a plain letter through a mouse event the way it does
        # Shift/Ctrl/Alt.
        # drop run folders from the file manager onto the window
        self.drop_enabled = self._setup_drop()
        self._remove_mod = False
        self.bind("<KeyPress-r>", self._on_remove_key)
        self.bind("<KeyPress-R>", self._on_remove_key)
        self.bind("<KeyRelease-r>", self._on_remove_release)
        self.bind("<KeyRelease-R>", self._on_remove_release)

        self.folders: List[Path] = list(initial_folders or [])
        self.files: List[Path] = []
        self.docs: dict[str, TraceDocument] = {}
        self._comment_cache: dict[str, str] = {}
        self.selected: List[Path] = []
        self.excluded: set[str] = set()   # individual files hidden by the user
        # run folders whose files are in the Samples list: a folder added to
        # Data folders is only listed there until it is opened (double-click)
        self.active_runs: set[str] = set()
        # the session (Data folders, opened runs, hidden files, the well on
        # screen) is saved as it changes and reopened at the next start --
        # only when started as the program (main() calls restore_session),
        # so tests and scripts never read or overwrite it
        self._session_on = False
        self._session_last = None
        self._session_missing: List[str] = []     # folders not found at start
        self._session_missing_open: set[str] = set()
        self._bg_checked = False
        self.settings = AnalysisSettings()
        self.base_order_var = tk.StringVar(value=self.settings.base_order)
        # View options (View menu + the view bar), remembered across sessions.
        _vp = mark_library.load_prefs().get("view", {})
        self.text_size = tk.IntVar(
            value=textsize.clamp(_vp.get("text_size", textsize.DEFAULT)))
        try:
            _ng = int(_vp.get("n_graphs", 1))
        except (TypeError, ValueError):
            _ng = 1
        self.n_graphs = tk.IntVar(value=max(1, min(MAX_GRAPHS, _ng)))
        self.y_scale = tk.StringVar(
            value=_vp.get("y_scale", "shared") if _vp.get("y_scale") in
            ("shared", "each") else "shared")
        self.fit_y = tk.BooleanVar(value=bool(_vp.get("fit_y", True)))
        self.always_table = tk.BooleanVar(value=bool(_vp.get("always_table", False)))
        # the nature photos behind the empty view are on unless turned off
        self.bg_photo = tk.BooleanVar(value=bool(_vp.get("bg_photo", True)))
        self.overlay_runs = tk.BooleanVar(value=bool(_vp.get("overlay_runs", False)))
        # baseline correction of every trace shown -- and of what a drag measures
        self.baseline_corr = tk.BooleanVar(value=bool(_vp.get("baseline_correct", False)))
        # smoothing of what is shown (and measured by a drag): off unless ticked
        from analyzer_core import SMOOTH_METHODS, SMOOTH_WINDOWS
        self.smooth_on = tk.BooleanVar(value=bool(_vp.get("smooth", False)))
        _sm = _vp.get("smooth_method", "Savitzky-Golay")
        self.smooth_method = tk.StringVar(
            value=_sm if _sm in SMOOTH_METHODS else "Savitzky-Golay")
        _sw = _vp.get("smooth_window", 7)
        self.smooth_window = tk.IntVar(
            value=_sw if _sw in SMOOTH_WINDOWS else 7)
        try:
            _bw = int(_vp.get("baseline_window", 101))
        except (TypeError, ValueError):
            _bw = 101
        self.baseline_win = tk.IntVar(value=max(11, min(1001, _bw)))
        self._bc_cache: dict = {}
        self.view_mode = tk.StringVar(value="processed")
        self.basecaller = tk.StringVar(value="mb1000_accuracy")
        self.status_var = tk.StringVar(value="Ready — add a data folder to begin")

        # Visualization state
        # one switch per physical channel: Ch1-Ch4 always, Ch5.. (e.g. LIZ on
        # a five-dye instrument) shown only when a loaded file has them
        self.chan_show = [tk.BooleanVar(value=True) for _ in range(MAX_CHANNELS)]
        self.show_letters = tk.BooleanVar(value=True)
        self.show_qnum = tk.BooleanVar(value=False)
        self.show_qcurve = tk.BooleanVar(value=False)
        self.show_current = tk.BooleanVar(value=True)
        # fragment sizing marks: ladder bands and sized peaks on the traces
        self.show_sizes = tk.BooleanVar(value=True)
        self.dye_corrected = tk.BooleanVar(value=False)
        self.size_min_quality = 50
        self.size_quality_var = tk.IntVar(value=50)
        self._sizing: dict = {}
        self._last_sizing = []
        try:
            _fsp = mark_library.load_prefs().get("fragment_sizing", {})
        except Exception:                                  # noqa: BLE001
            _fsp = {}
        self.matrix_pref = tk.StringVar(value=_fsp.get("matrix") or "auto")
        self.x_time = tk.BooleanVar(value=False)  # x axis: scans (off) vs time (on)
        self.theme = tk.StringVar(value="Classic")
        self.wrap_rows = tk.IntVar(value=5)

        # Main-window manual genotyping: the user pages the current batch
        # (n_graphs wells at a time), zooms in and clicks peaks on the stacked
        # viewer.  One PeakPicker per displayed well accumulates the records.
        self.genotyping_active = False
        # area_mode reuses this whole mode for the plainer drag-to-measure
        # tool: same stacked viewer, same table, same batching, but a
        # press-drag-release span instead of a click that detects a peak.
        self.area_mode = False
        self._gen_pickers: dict = {}
        self._area_pickers: dict = {}
        self._area_drag = None
        self._area_cursors: list = []
        self._gen_active_path: Optional[Path] = None
        # Auto genotyping: which physical channel carries the internal
        # standard and which carries the sample.  These are per-run assay
        # roles, not dye names -- they start at the T9 kit's Ch3/Ch2 but the
        # user can move them, and the pairing is checked before a single well
        # is scored, because swapping them does not fail loudly: it scores the
        # sample's own peaks as the standard and returns confident nonsense.
        self._auto_is_channel = tk.IntVar(value=3)
        self._auto_sample_channel = tk.IntVar(value=2)
        # The operator's floor on the minor allele before a well may be called
        # a het: 0 keeps the engine's own behaviour, where an off-balance het
        # is called and only flagged.  It is remembered with the marks, because
        # a setting that shaped a plate should not quietly vanish on restart.
        self._auto_min_het_frac = tk.DoubleVar(
            value=float(mark_library.load_prefs().get("min_het_frac", 0.0)))
        self._auto_rows: list = []
        # The plate model learned by the semi-automatic pass, if one has been
        # run.  Auto genotyping uses it when present and refuses to guess a
        # standard when it is not: there is no built-in geometry to fall back
        # on, because one plate's internal standard does not predict another's.
        self._auto_is_model = None
        self._auto_is_model_note = ""
        # One standard shape per run: a window can hold several runs at once
        # and each has its own drift, so the model is looked up by run rather
        # than assumed to be the only one there is.
        self._auto_models: dict = {}
        # A standard fitted on one plate and loaded here to seed another, used
        # only for a run that has no marks of its own to fit from.  Cleared by
        # "Forget learned standard" like everything else.
        self._auto_saved_model = None
        self._auto_saved_run = ""
        # Saved marks on disk (library/), read per run on first use.
        self._library_cache: dict = {}
        self._auto_tree = None
        self._auto_table = None
        # What sits under the graphs: the genotyping table by default, the
        # basecalled sequence when the toggle asks for it.  Manual picking and
        # area measuring take the slot over while they are on.
        self._below_mode = "geno"
        self._geno_rows: list = []          # the table's rows, in display order
        self._auto_iids: dict = {}          # (run, well) -> tree item id
        self._auto_cols: tuple = ()         # the table's columns, in order
        # Popup for editing a call cell off the auto-genotype table; the window
        # is re-raised, not recreated, while one edit is in progress.
        self._auto_edit_win = None
        self._pick_cid = None
        self._gen_motion_cid = None
        self._area_release_cid = None
        self._gen_cursors: list = []
        self.pick_table = None
        self.pick_tree = None
        self._gen_sh = tk.BooleanVar(value=False)
        self._gen_d2 = tk.BooleanVar(value=False)
        # The two pick modes are radio buttons in effect: at most one can own
        # the canvas, and the menu shows which one is live.
        self._mode_pick = tk.BooleanVar(value=False)
        self._mode_area = tk.BooleanVar(value=False)
        self._gen_lock_var = tk.StringVar(value="any")

        # Shared X/Y view, stored as [first, last] fractions of the full data
        # range. One model drives every visible graph plus the axis bars.
        self._view_x = [0.0, 1.0]
        self._view_y = [0.0, 1.0]
        self._zoom_back: list = []     # earlier views (see _remember_view)
        self._zoom_fwd: list = []
        self._plot_axes: List = []
        self._full_xlim = None
        self._full_ylim = None
        self._wrap_active = False      # wrap rows: each row its own X slice
        self._plot_drag = None         # box-zoom / pan gesture in progress
        # Per-graph alignment: file -> (a, b) with  reference = a * scan + b.
        # Display only: every graph keeps its true scans (picks, tables and
        # marks never move); alignment changes WHICH scans a graph shows.
        self._align: dict = {}
        self._axes_keys: List = []     # file key per graph (None: not alignable)
        self._axes_titles: List = []   # (text artist, base label) per graph
        self._data_full = None         # union of the graphs' true scan ranges
        self._hover_idx = None         # graph under the mouse (for nudging)

        # List sorting / filtering / tour
        self.sort_mode = tk.StringVar(value="well_row")
        self.filter_var = tk.StringVar()
        self.cycle_ms = tk.IntVar(value=3000)
        self.touring = False
        self.cycle_pos = 0
        self._tour_job = None

        self._style()
        self._build_menu()
        self._build_layout()
        _install_help(self)
        # dialogs and tool windows get the same hover help when they appear
        self.bind_class("Toplevel", "<Map>", lambda e: _install_help(e.widget),
                        add="+")
        roots = list(self.folders)
        self.folders = []
        for root in roots:
            self._absorb_runs(root, activate=True)   # asked for by name: list them
        self.refresh_file_list()
        # Draw the empty (background) view once the window is up, otherwise
        # the plot area stays blank until the first selection.
        self.after(50, self.redraw)

    # ------------------------------------------------------------------ style
    def _style(self):
        style = ttk.Style(self)
        self._apply_text_size(self.text_size.get(), redraw=False)
        # NOTE: stay on the native theme — the 'clam' theme repaints the
        # scale thumb on every hover motion and flickers on X11.
        bg = "#F2F4F7"
        style.configure("TFrame", background=bg)
        style.configure("TLabel", background=bg)
        style.configure("TLabelframe", background=bg)
        style.configure("TLabelframe.Label", background=bg, foreground="#0F3A6E",
                        font="LimBold")
        style.configure("TListbox", background="#FFFFFF", fieldbackground="#FFFFFF",
                        foreground="#1A1C22")
        style.configure("TCheckbutton", background=bg)

    def _apply_text_size(self, size, redraw=True):
        """View > Text size: one size for every font in the window, the
        Treeview rows and the plot text (textsize.apply); never below 9 pt."""
        size = textsize.apply(self, size)
        self.text_size.set(size)
        if not redraw:
            return
        self._save_view_prefs()
        if isinstance(getattr(self, "_layout_cache", None), dict):
            self._layout_cache.clear()         # tick labels change width
        if getattr(self, "_plate_canvas", None) is not None:
            self._plate_map_refresh()
        self.redraw()
        self.status_var.set(f"Text size {size} pt (Ctrl+= larger, Ctrl+- smaller, "
                            "Ctrl+0 normal)")

    def _text_size_step(self, step):
        """Ctrl+= / Ctrl+-: the next size in textsize.SIZES; Ctrl+0 (0): normal."""
        cur = self.text_size.get()
        new = textsize.step(cur, step)
        if new == cur:
            self.bell()
            return
        self._apply_text_size(new)

    def _toggle_zoom(self):
        """F11: full screen and back, through the window manager."""
        try:
            self._zoomed = not bool(self.attributes("-fullscreen"))
            self.attributes("-fullscreen", self._zoomed)
            return
        except tk.TclError:
            pass
        if self._zoomed:                       # no fullscreen support: fill the screen
            self.geometry(self._pre_zoom)
            self._zoomed = False
        else:
            self._pre_zoom = self.geometry()
            self.geometry(f"{self.winfo_screenwidth()}x{self.winfo_screenheight()}+0+0")
            self._zoomed = True

    def _picks_signature(self, area=False):
        """A fingerprint of the picked peaks (or measured areas), to tell
        whether they changed since they were last saved."""
        import hashlib
        pickers = self._area_pickers if area else self._gen_pickers
        h = hashlib.sha1()
        n = 0
        for key in sorted(pickers, key=str):
            recs = getattr(pickers[key], "records", None) or []
            if recs:
                n += len(recs)
                h.update(str(key).encode())
                h.update(json.dumps(recs, default=str, sort_keys=True).encode())
        return (n, h.hexdigest()) if n else (0, "")

    def _unsaved_picks(self):
        """[(kind, count)] of picks / areas not saved since they last changed."""
        out = []
        saved = getattr(self, "_saved_picks", {})
        for area, kind in ((False, "picked peak"), (True, "measured area")):
            try:
                sig = self._picks_signature(area)
            except Exception:                              # noqa: BLE001
                continue
            if sig[0] and sig != saved.get(area):
                out.append((kind, sig[0]))
        return out

    def _on_close(self, confirm=True):
        """Write anything still waiting (batched alignment saves) and quit.

        Picked peaks and measured areas live only in this window until they
        are saved, so quitting with unsaved ones asks first (Yes saves,
        No quits without, Cancel stays)."""
        unsaved = self._unsaved_picks() if confirm else []
        if unsaved:
            what = " and ".join(f"{n} {k}{'s' if n != 1 else ''}" for k, n in unsaved)
            ans = messagebox.askyesnocancel(
                "Quit Limoncello",
                f"{what} not saved yet.\n\nSave before quitting?", parent=self)
            if ans is None:
                return
            if ans:
                for area, kind in ((False, "picked peak"), (True, "measured area")):
                    if not any(k == kind for k, _n in unsaved):
                        continue
                    was = self.area_mode
                    self.area_mode = area
                    try:
                        self._gen_save()
                    finally:
                        self.area_mode = was
                if self._unsaved_picks():          # the save was cancelled
                    return
        # an Add data folder window still open goes with the program
        self._close_folder_picker()
        try:
            if getattr(self, "_align_save_job", None) is not None:
                self.after_cancel(self._align_save_job)
                self._flush_alignment()
        except Exception:                                  # noqa: BLE001
            pass
        self.destroy()

    def _popup_menu(self, menu, mb):
        """Open a top menu bar dropdown (stock Menubutton posting fails here).

        The menu is posted without keeping a pointer grab (under this WM a
        grabbed menu misbehaves), so nothing would close it on its own: the
        handlers below give it menu-bar manners instead -- hovering another
        title switches to that menu, and moving clearly away from the open
        menu, or clicking elsewhere, closes it."""
        self._close_open_menu()
        try:
            menu.tk_popup(mb.winfo_rootx(), mb.winfo_rooty() + mb.winfo_height())
        finally:
            menu.grab_release()
        self._open_menu = (menu, mb)
        return "break"

    # how far (px) the pointer may stray from an open menu before it closes
    MENU_CLOSE_MARGIN = 40

    def _close_open_menu(self):
        open_ = getattr(self, "_open_menu", None)
        self._open_menu = None
        if open_ is not None:
            try:
                open_[0].unpost()
            except tk.TclError:
                pass

    def _menu_is_open(self) -> bool:
        open_ = getattr(self, "_open_menu", None)
        if open_ is None:
            return False
        try:
            if open_[0].winfo_ismapped():
                return True
        except tk.TclError:
            pass
        self._open_menu = None             # closed by a pick or Escape
        return False

    def _menu_title_enter(self, menu, mb):
        """Hovering another menu-bar title while a menu is open switches."""
        if self._menu_is_open() and self._open_menu[0] is not menu:
            self._popup_menu(menu, mb)

    def _menu_pointer_moved(self, event):
        """Close the open menu once the pointer is clearly away from it and
        from its title (submenus are menus too, so they never count)."""
        if not self._menu_is_open():
            return
        if isinstance(event.widget, (tk.Menu, tk.Menubutton)):
            return
        menu, mb = self._open_menu
        try:
            x, y = event.x_root, event.y_root
            m = self.MENU_CLOSE_MARGIN
            boxes = [(menu.winfo_rootx(), menu.winfo_rooty(),
                      menu.winfo_width(), menu.winfo_height()),
                     (mb.winfo_rootx(), mb.winfo_rooty(),
                      mb.winfo_width(), mb.winfo_height())]
        except tk.TclError:
            return
        if not any(bx - m <= x <= bx + bw + m and by - m <= y <= by + bh + m
                   for bx, by, bw, bh in boxes):
            self._close_open_menu()

    def _menu_click_elsewhere(self, event):
        if self._menu_is_open() and not isinstance(event.widget, (tk.Menu, tk.Menubutton)):
            self._close_open_menu()

    def _confirm(self, title: str, message: str) -> bool:
        """Ask before a step that throws work away (default answer: No)."""
        return bool(messagebox.askyesno(title, message, icon="warning",
                                        default="no", parent=self))

    def _undo_key(self, event=None):
        """Ctrl+Z: undo the last pick while picking; elsewhere just say so
        (it used to open a dialog that had to be clicked away)."""
        if getattr(self, "genotyping_active", False):
            self._gen_undo()
        else:
            self.status_var.set("Nothing to undo here: Ctrl+Z undoes peak picks "
                                "while Manual peak picking is on.")
        return "break"

    def _save_run_name(self):
        """The run the selection belongs to, for a suggested file name."""
        runs = sorted({Path(p).parent.name for p in (self.selected or [])})
        if not runs:
            runs = sorted({Path(p).parent.name for p in (self.files or [])})
        if not runs:
            return "limoncello"
        return runs[0] if len(runs) == 1 else f"{runs[0]}_and_{len(runs) - 1}_more"

    def _ask_save(self, kind, title, filetypes, ext=".csv", parent=None, name=None):
        """One save dialog for every export.

        Suggests ``<run>_<kind>_<date><ext>``, opens in the folder last used
        for this kind of file (else the last folder used at all), puts the
        format last chosen for it first, and remembers both in the prefs.
        Returns the chosen path, or "" when cancelled."""
        try:
            prefs = mark_library.load_prefs()
        except Exception:                                  # noqa: BLE001
            prefs = {}
        dirs = dict(prefs.get("save_dirs") or {})
        exts = dict(prefs.get("save_ext") or {})
        ext = exts.get(kind, ext)
        types = list(filetypes)
        types.sort(key=lambda ft: 0 if ft[1].endswith(ext) else 1)   # stable
        if name is None:
            name = f"{self._save_run_name()}_{kind}_{datetime.now():%Y%m%d}"
        name = re.sub(r"[^\w.+-]+", "_", name).strip("_") or kind
        kw = dict(parent=parent or self, title=title, defaultextension=ext,
                  filetypes=types, initialfile=name + ext)
        last = dirs.get(kind) or dirs.get("_last") or ""
        if last and Path(last).is_dir():
            kw["initialdir"] = last
        try:
            path = filedialog.asksaveasfilename(**kw)
        except tk.TclError:
            path = ""
        if not path:
            return ""
        folder = str(Path(path).parent)
        dirs[kind] = dirs["_last"] = folder
        if Path(path).suffix:
            exts[kind] = Path(path).suffix.lower()
        prefs["save_dirs"], prefs["save_ext"] = dirs, exts
        try:
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass
        return str(path)

    def _table_types(self):
        types = [("CSV (Excel-compatible)", "*.csv"), ("JSON (ML)", "*.json")]
        try:
            import openpyxl  # noqa: F401
            types.insert(1, ("Excel workbook (.xlsx)", "*.xlsx"))
        except ImportError:
            pass
        return types

    def _save_key(self, event=None):
        """Ctrl+S: save the table that is in use -- the pick table while
        picking, else the auto-genotype table."""
        if getattr(self, "genotyping_active", False):
            self._gen_save()
        else:
            self.auto_genotype_save()

    # (label, key) for Help > Keyboard shortcuts; kept beside the bindings
    SHORTCUTS = (
        ("Add data folder", "Ctrl+O"),
        ("Add run folders by dragging", "drop them from the file manager on the window"),
        ("Save the table in use", "Ctrl+S"),
        ("Save graph image", "Ctrl+Shift+S"), ("Export base-call peaks", "Ctrl+E"),
        ("Plate map on / off", "Ctrl+P"), ("Genotype plate", "Ctrl+G"),
        ("Quit", "Ctrl+Q"), ("Open the menus", "F10 or Alt+letter"),
        ("User manual", "F1"), ("Keyboard shortcuts", "Ctrl+/"),
        ("Redraw", "F5"), ("Full screen", "F11"),
        ("Text size larger / smaller / normal", "Ctrl+= / Ctrl+- / Ctrl+0"),
        ("Next / previous page of graphs", "PgDn / PgUp, ↓ / ↑, ← / →"),
        ("Start / stop the tour", "Space"),
        ("Reset zoom", "Home or double-click a graph"),
        ("Zoom back / forward", "Backspace / Shift+Backspace, mouse back / forward buttons"),
        ("Graph menu (zoom, pick, remove, copy, align)", "right-click a graph"),
        ("Zoom at the cursor", "mouse wheel (Ctrl: Y, Shift: pan)"),
        ("Zoom one axis", "wheel over the axis bar; double-click it resets"),
        ("Zoom to a box", "drag (Ctrl+drag while picking)"),
        ("Pan", "middle-drag"),
        ("Slide one graph (alignment)", "Shift+drag"),
        ("Align the graph under the mouse", "Alt+← / Alt+→ (Shift: 10 scans), Alt+Home resets"),
        ("Undo last pick", "Ctrl+Z (while picking)"),
        ("Remove a pick", "right-click it ▸ Remove, or hold R and click it"),
        ("Correct a call", "double-click the call, genotype or IS peaks"),
        ("Review queue", "Ctrl+R; then J / K next / previous, 1 2 H N set the call, "
                         "E or F2 edit, Enter accept, U undo, Esc close"),
        ("List the files of a run", "Enter or double-click (Data folders)"),
        ("Pick several wells", "Ctrl-click / Shift-click (Samples list)"),
        ("Hide selected samples", "Delete (in the Samples list)"),
        ("Select all samples", "Ctrl+A"),
        ("Plate map: add a well / a whole row or column",
         "Ctrl-click / click the row letter or column number"),
        ("Close a dialog", "Esc or Ctrl+W"),
        ("Leave picking / full screen, cancel a long job", "Esc"),
    )

    def show_shortcuts(self):
        win = tk.Toplevel(self)
        win.title("Keyboard shortcuts")
        win.transient(self)
        tree = ttk.Treeview(win, columns=("key",), show="tree headings",
                            height=len(self.SHORTCUTS))
        tree.heading("#0", text="Action")
        tree.heading("key", text="Keys")
        tree.column("#0", width=300)
        tree.column("key", width=360)
        for label, key in self.SHORTCUTS:
            tree.insert("", tk.END, text=label, values=(key,))
        tree.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        ttk.Button(win, text="Close", command=win.destroy).pack(pady=(0, 8))
        win.bind("<Escape>", lambda e: win.destroy())
        return win

    def _open_menu_key(self, label):
        """F10 / Alt+letter: open a menu-bar menu from the keyboard."""
        mb = getattr(self, "_menubuttons", {}).get(label)
        if mb is None:
            return "break"
        menu = self._menus[label]
        self._popup_menu(menu, mb)
        try:
            menu.focus_set()
            menu.activate(0)
        except tk.TclError:
            pass
        return "break"

    def _on_escape(self, event=None):
        if self._rq_active() and not self._busy and not self._typing():
            self.review_queue_close()
        elif self._busy:
            self._cancel = True
            self.status_var.set("Cancelling…")
        elif self._zoomed:
            self._toggle_zoom()
        elif getattr(self, "genotyping_active", False):
            self.exit_genotyping_picking()

    # ------------------------------------------------------------------ UI
    def _build_menu(self):
        file_m = tk.Menu(self, tearoff=0)
        file_m.add_command(label="Add data folder…", command=self.add_folder,
                           accelerator="Ctrl+O")
        file_m.add_command(label="Clear folders…",
                           command=lambda: self.clear_folders(confirm=True))
        self.reopen_folders = tk.BooleanVar(
            value=bool(mark_library.load_prefs().get("reopen_folders", True)))
        file_m.add_checkbutton(label="Reopen last folders at start",
                               variable=self.reopen_folders,
                               command=self._reopen_changed)
        file_m.add_separator()
        file_m.add_command(label="Export sequence (FASTA)…", command=self.export_fasta)
        file_m.add_command(label="Export base-call peaks (CSV)…", command=self.export_peaks,
                           accelerator="Ctrl+E")
        file_m.add_command(label="Export trace text (V + µA)…", command=self.export_text)
        file_m.add_separator()
        file_m.add_command(label="Save graph image…", command=self.save_figure,
                           accelerator="Ctrl+Shift+S")
        file_m.add_separator()
        file_m.add_command(label="Save settings JSON…", command=self.save_settings)
        file_m.add_command(label="Load settings JSON…", command=self.load_settings)
        file_m.add_separator()
        file_m.add_command(label="Quit", command=self._on_close, accelerator="Ctrl+Q")

        view_m = tk.Menu(self, tearoff=0)
        for mode, label in [
            ("raw", "Raw traces"),
            ("processed", "Processed traces (colour-separated)"),
            ("called", "Base-caller trace (its peaks and letters)"),
            ("esd", "Sequencing trace (ESD peaks)"),
            ("wrap", "Wrap (one well, N rows)"),
        ]:
            view_m.add_radiobutton(
                label=label, variable=self.view_mode, value=mode, command=self.redraw)
        view_m.add_separator()
        view_m.add_checkbutton(
            label="Show base letters on peaks", variable=self.show_letters,
            command=self.redraw)
        view_m.add_checkbutton(
            label="Show quality numbers (zoomed)", variable=self.show_qnum,
            command=self.redraw)
        view_m.add_checkbutton(
            label="Show quality profile (0-100)", variable=self.show_qcurve,
            command=self.redraw)
        view_m.add_checkbutton(
            label="Show instrument current (µA)", variable=self.show_current,
            command=lambda: (self._sync_current_btn(), self.redraw()))
        view_m.add_separator()
        yscale_m = tk.Menu(self, tearoff=0)
        for code, label in (("shared", "Shared by all graphs"),
                            ("each", "Each graph its own")):
            yscale_m.add_radiobutton(
                label=label, variable=self.y_scale, value=code,
                command=lambda: (self._view_y.__setitem__(slice(None), [0.0, 1.0]),
                                 self._sync_y_scale_cb(), self._view_option_changed()))
        view_m.add_cascade(label="Y scale", menu=yscale_m)
        view_m.add_checkbutton(label="Fit Y to view", variable=self.fit_y,
                               command=self._view_option_changed)
        view_m.add_checkbutton(label="Overlay runs of the same well",
                               variable=self.overlay_runs,
                               command=lambda: self._view_option_changed(redraw=True))
        view_m.add_checkbutton(label="Baseline correction", variable=self.baseline_corr,
                               command=self._baseline_changed)
        view_m.add_command(label="Baseline window…", command=self._ask_baseline_window)
        view_m.add_checkbutton(label="Smoothing", variable=self.smooth_on,
                               command=self._smooth_changed)
        view_m.add_cascade(label="Smoothing method", menu=self._smooth_menu(view_m))
        self.plate_map_on = tk.BooleanVar(
            value=bool(mark_library.load_prefs().get("plate_map_docked", False)))
        view_m.add_checkbutton(label="Plate map", variable=self.plate_map_on,
                               command=lambda: self.toggle_plate_map(self.plate_map_on.get()),
                               accelerator="Ctrl+P")
        view_m.add_command(label="Plate overlay (aligned on standard)…",
                           command=self.show_plate_overlay)
        view_m.add_cascade(label="Alignment", menu=self._alignment_menu(view_m))
        view_m.add_checkbutton(label="Always show table under graphs",
                               variable=self.always_table,
                               command=lambda: (self._save_view_prefs(),
                                                self._below_refresh()))
        view_m.add_checkbutton(label="Photo behind the empty view",
                               variable=self.bg_photo,
                               command=lambda: (self._save_view_prefs(), self.redraw()))
        view_m.add_separator()

        sort_m = tk.Menu(self, tearoff=0)
        for code, label in SORT_OPTIONS:
            sort_m.add_radiobutton(label=label, variable=self.sort_mode, value=code,
                                   command=self.refresh_file_list)
        view_m.add_cascade(label="Sort files", menu=sort_m)

        wrap_m = tk.Menu(self, tearoff=0)
        for r in (2, 3, 4, 5, 6, 8):
            wrap_m.add_radiobutton(label=f"{r} rows", variable=self.wrap_rows, value=r,
                                   command=self.redraw)
        view_m.add_cascade(label="Wrap rows", menu=wrap_m)

        tour_m = tk.Menu(self, tearoff=0)
        for ms, label in [(2000, "2 s"), (3000, "3 s"), (4000, "4 s"), (5000, "5 s")]:
            tour_m.add_radiobutton(label=label, value=ms, variable=self.cycle_ms)
        view_m.add_cascade(label="Tour interval", menu=tour_m)

        view_m.add_separator()
        view_m.add_command(label="Page backward", command=lambda: self._page_by(-1),
                           accelerator="PgUp")
        view_m.add_command(label="Page forward", command=lambda: self._page_by(1),
                           accelerator="PgDn")
        view_m.add_command(label="Start/stop auto-tour", command=self.toggle_tour,
                           accelerator="Space")
        view_m.add_command(label="Reset view (X & Y)", command=self._reset_zoom,
                           accelerator="Home")
        view_m.add_command(label="Zoom back", command=self.zoom_back,
                           accelerator="Backspace")
        view_m.add_command(label="Zoom forward", command=self.zoom_forward,
                           accelerator="Shift+Backspace")
        view_m.add_command(label="Redraw", command=self.redraw, accelerator="F5")
        view_m.add_command(label="Full screen", command=self._toggle_zoom,
                           accelerator="F11")
        size_m = tk.Menu(self, tearoff=0)
        size_m.add_command(label="Larger", command=lambda: self._text_size_step(1),
                           accelerator="Ctrl+=")
        size_m.add_command(label="Smaller", command=lambda: self._text_size_step(-1),
                           accelerator="Ctrl+-")
        size_m.add_command(label="Normal size", command=lambda: self._text_size_step(0),
                           accelerator="Ctrl+0")
        size_m.add_separator()
        for z in textsize.SIZES:
            size_m.add_radiobutton(label=f"{z} pt", variable=self.text_size, value=z,
                                   command=lambda z=z: self._apply_text_size(z))
        view_m.add_cascade(label="Text size", menu=size_m)

        chan_m = tk.Menu(self, tearoff=0)
        for i, base in enumerate(CHANNEL_ORDER):
            chan_m.add_checkbutton(
                label=f"Channel {base}", variable=self.chan_show[i],
                command=self.redraw)
        view_m.add_cascade(label="Channels", menu=chan_m)

        theme_m = tk.Menu(self, tearoff=0)
        for name in TRACE_THEMES:
            theme_m.add_radiobutton(
                label=name, variable=self.theme, value=name, command=self.redraw)
        view_m.add_cascade(label="Trace colours", menu=theme_m)

        basecall_m = tk.Menu(self, tearoff=0)
        basecall_m.add_command(label="Base-call selected wells", command=self.basecall_selected)
        basecall_m.add_command(label="Base-call all wells in the list", command=self.basecall_all)
        basecall_m.add_separator()
        basecall_m.add_command(label="⚙ Base-call settings…", command=self.open_settings)
        basecall_m.add_separator()
        basecall_m.add_radiobutton(
            label="Sequencing trace (ESD peaks)",
            variable=self.view_mode, value="esd", command=self.redraw)
        basecall_m.add_radiobutton(
            label="Processed traces (colour-separated)",
            variable=self.view_mode, value="processed", command=self.redraw)
        basecall_m.add_separator()
        basecall_m.add_command(label="QC report of selected wells…", command=self.qc_report)
        basecall_m.add_command(label="Remove base calls", command=self.clear_basecalls)

        # The picking workflow and the automated one used to share one menu,
        # with Auto genotyping buried under a cascade; an operator doing the
        # automated pass never found it.  They are two jobs, so they get two
        # top-level menus.
        genotyping_m = tk.Menu(self, tearoff=0)
        genotyping_m.add_command(label="Manual peak picking…",
                                 command=self.toggle_genotyping_picking)
        genotyping_m.add_command(label="Peak area by drag…",
                                 command=self.toggle_area_picking)
        genotyping_m.add_separator()
        genotyping_m.add_command(label="Mark peaks as standard…",
                                 command=self._gen_mark_std)
        genotyping_m.add_command(label="Mark standard in shown wells",
                                 command=self._gen_mark_std_batch)
        genotyping_m.add_command(label="Show marked standard wells…",
                                 command=self.report_marked_wells)
        genotyping_m.add_separator()
        genotyping_m.add_command(label="Undo last pick / measurement",
                                 command=self._gen_undo, accelerator="Ctrl+Z")
        genotyping_m.add_command(label="Clear picks / measurements in all wells…",
                                 command=lambda: self._gen_clear(confirm=True))
        genotyping_m.add_command(label="Save peaks table…", command=self._gen_save,
                                 accelerator="Ctrl+S")
        genotyping_m.add_separator()
        genotyping_m.add_cascade(label="Picking options…", menu=self._build_picking_opts(genotyping_m))
        genotyping_m.add_command(label="Exit peak picking",
                                 command=self.exit_genotyping_picking, accelerator="Esc")
        genotyping_m.add_separator()
        # the older hand route to a mutant fraction (the CTCE review does it
        # for a whole plate)
        genotyping_m.add_command(label="Tag duplex species for MF (hand picks)…",
                                 command=self._gen_mark_duplex)

        auto_m = tk.Menu(self, tearoff=0)
        auto_m.add_command(label="Semi-automatic standard…",
                           command=self.semi_auto_is)
        auto_m.add_command(label="Use a saved standard…",
                           command=self.auto_use_saved_model)
        auto_m.add_command(label="Forget learned standard…",
                           command=lambda: self.forget_plate_model(confirm=True))
        auto_m.add_separator()
        auto_m.add_command(label="Genotype plate (SNP engine)…",
                           command=self.genotype_plate_dialog, accelerator="Ctrl+G")
        auto_m.add_command(label="Auto-genotype sample window…",
                           command=self.auto_genotype_wells)
        auto_m.add_command(label="Channel roles (standard / sample)…",
                           command=self.auto_genotype_channels)
        auto_m.add_command(label="Minimum minor allele for a het…",
                           command=self.auto_genotype_min_frac)
        auto_m.add_separator()
        auto_m.add_command(label="Review queue…", command=self.review_queue,
                           accelerator="Ctrl+R")
        auto_m.add_command(label="Save genotyping table…",
                           command=self.auto_genotype_save, accelerator="Ctrl+S")
        auto_m.add_command(label="Export library for ML…",
                           command=self.library_export_ml)
        auto_m.add_command(label="Library contents…", command=self.library_show)
        auto_m.add_separator()
        auto_m.add_command(label="CTCE analysis…", command=self.show_ctce)
        auto_m.add_command(label="CTCE review (mutation engine)…", command=self.show_ctce_review)
        auto_m.add_command(label="CTCE pool review (two temperatures)…", command=self.show_pool_review)
        auto_m.add_separator()
        auto_m.add_command(label="Open MeltScope (melting profiles)…", command=self.open_meltscope)
        auto_m.add_command(label="Assay alleles (bases of Homo1 / Homo2)…",
                           command=self.assay_alleles_dialog)

        help_m = tk.Menu(self, tearoff=0)
        help_m.add_command(label="User manual…", command=self.show_help, accelerator="F1")
        help_m.add_command(label="Keyboard shortcuts…", command=self.show_shortcuts,
                           accelerator="Ctrl+/")
        help_m.add_command(label="About", command=self.show_about)

        comments_m = tk.Menu(self, tearoff=0)
        comments_m.add_command(label="Dye order of this run…",
                               command=self.set_run_dye_order)
        comments_m.add_command(label="Run comments…", command=self.edit_comments)
        comments_m.add_command(label="Run info…", command=self.show_run_info)
        comments_m.add_command(label="Optics card…", command=self.show_optics_card)

        # Fragment analysis (sizing against a ladder) is its own job, apart
        # from SNP / duplex genotyping: its own menu, with the ladder library,
        # the dye-overlap correction and how the sizes are shown.
        fragment_m = tk.Menu(self, tearoff=0)
        fragment_m.add_command(label="Size selected wells…",
                               command=self.size_selected_fragments)
        fragment_m.add_command(label="Mark picked peaks as ladder bands…",
                               command=self._gen_mark_ladder)
        fragment_m.add_command(label="Sized peaks table…", command=self.show_sizing_table)
        fragment_m.add_command(label="Save the last sizing table…",
                               command=self.save_last_sizing)
        fragment_m.add_separator()
        fragment_m.add_command(label="Size-standard ladders…",
                               command=self.manage_ladders)
        fragment_m.add_command(label="Import ladder…",
                               command=lambda: self.manage_ladders("import"))
        fragment_m.add_command(label="New custom ladder…",
                               command=lambda: self.manage_ladders("new"))
        fragment_m.add_separator()
        matrix_m = tk.Menu(fragment_m, tearoff=0)
        for label, value in (("Automatic (run calibration, else single-dye wells)", "auto"),
                             ("The run's Genetic Profiler calibration", "run"),
                             ("Measured from the plate's single-dye wells", "plate"),
                             ("None (raw channels)", "none")):
            matrix_m.add_radiobutton(label=label, variable=self.matrix_pref,
                                     value=value, command=self._matrix_pref_changed)
        fragment_m.add_cascade(label="Dye-overlap correction", menu=matrix_m)
        fragment_m.add_command(label="Dye-overlap matrix of this run…",
                               command=self.show_dye_matrix)
        fragment_m.add_separator()
        fragment_m.add_checkbutton(label="Show fragment sizes on traces",
                                   variable=self.show_sizes, command=self.redraw)
        fragment_m.add_checkbutton(label="Dye-corrected traces",
                                   variable=self.dye_corrected, command=self.redraw)
        quality_m = tk.Menu(fragment_m, tearoff=0)
        for q in (0, 30, 50, 70, 80):
            quality_m.add_radiobutton(label=f"{q}", variable=self.size_quality_var,
                                      value=q, command=self._size_quality_changed)
        fragment_m.add_cascade(label="Label peaks with quality ≥", menu=quality_m)

        self._menus = {"File": file_m, "View": view_m,
                       "Base calling": basecall_m,
                       "Manual genotyping": genotyping_m,
                       "Auto genotyping": auto_m,
                       "Fragment analysis": fragment_m,
                       "Comments": comments_m, "Help": help_m}

    def _build_picking_opts(self, parent):
        m = tk.Menu(parent, tearoff=0)
        m.add_checkbutton(
            label="Add +A (A-addition) peak",
            variable=self._gen_sh, command=self._sync_gen_opts)
        m.add_checkbutton(
            label="Mark start/end from the 2nd derivative",
            variable=self._gen_d2, command=self._sync_gen_opts)
        m.add_separator()
        m.add_radiobutton(
            label="Pick on any channel (auto)",
            variable=self._gen_lock_var, value="any",
            command=self._sync_gen_opts)
        for _ci in (1, 2, 3, 4):
            m.add_radiobutton(
                label=f"Lock picks to Ch{_ci}",
                variable=self._gen_lock_var, value=str(_ci),
                command=self._sync_gen_opts)
        return m

    # Alt+letter for each menu-bar title (the letter is underlined)
    MENU_KEYS = {"File": "f", "View": "v", "Base calling": "b",
                 "Manual genotyping": "m", "Auto genotyping": "a",
                 "Fragment analysis": "g", "Comments": "c", "Help": "h"}

    def _build_layout(self):
        # Menu bar.  The app's name sits at its right end as a small lime tag
        # with a lime line under the bar; the tall two-line banner that used
        # to sit above it took ~60 px from the graphs.
        mbar = tk.Frame(self, bg="#E8EBEF", bd=0, highlightthickness=0)
        mbar.pack(side=tk.TOP, fill=tk.X)
        self._menubuttons = {}
        for label, menu in self._menus.items():
            key = self.MENU_KEYS.get(label)
            mb = tk.Menubutton(
                mbar, text=f"  {label}  ", menu=menu, relief=tk.FLAT,
                underline=2 + label.lower().index(key) if key else -1,
                font="TkMenuFont", fg="#1A1C22", bg="#E8EBEF",
                activebackground="#D6DCE3", activeforeground="#0F3A6E",
                bd=0, padx=0, pady=2, takefocus=0, cursor="hand2")
            mb.pack(side=tk.LEFT, padx=2, pady=1)
            mb._has_tooltip = True          # menu titles: no hover note
            # Stock Menubutton posting misbehaves under this WM, and a menu
            # opened on press is closed again by the same click's release.
            # Open on release instead, with the default handling suppressed.
            mb.bind("<ButtonPress-1>", lambda e: "break")
            mb.bind("<ButtonRelease-1>",
                    lambda e, m=menu, b=mb: self._popup_menu(m, b))
            mb.bind("<Enter>",
                    lambda e, m=menu, b=mb: self._menu_title_enter(m, b), add="+")
            self._menubuttons[label] = mb
            if key:
                for k in (key, key.upper()):
                    self.bind(f"<Alt-{k}>", lambda e, lb=label: self._open_menu_key(lb))
        self.bind("<F10>", lambda e: self._open_menu_key(next(iter(self._menus))))
        tk.Label(mbar, text=" Limoncello CE Analyzer ", bg=LIMON_BAR, fg=LIMON_DRK,
                 font="LimBold", padx=6, pady=1
                 ).pack(side=tk.RIGHT, padx=6, pady=2)
        acc = tk.Frame(self, bg=LIMON_ACCENT, height=2)
        acc.pack(side=tk.TOP, fill=tk.X)
        acc.pack_propagate(False)
        self._open_menu = None
        self.bind_all("<Motion>", self._menu_pointer_moved, add="+")
        self.bind_all("<ButtonPress>", self._menu_click_elsewhere, add="+")

        # Status bar
        ttk.Label(self, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W).pack(
            side=tk.BOTTOM, fill=tk.X
        )

        body = ttk.Panedwindow(self, orient=tk.HORIZONTAL)
        body.pack(fill=tk.BOTH, expand=True)

        # ----- Left: folders + files -----
        left = ttk.Frame(body, width=380)
        body.add(left, weight=1)
        # The sidebar is three panes with draggable dividers -- Data folders,
        # the plate map (when open) and Samples -- so opening the plate map
        # on a small screen takes room the operator can give back, instead of
        # squeezing the Samples list to two rows.
        side = ttk.Panedwindow(left, orient=tk.VERTICAL)
        side.pack(fill=tk.BOTH, expand=True)
        self._side = side
        fpane = ttk.Frame(side)
        spane = ttk.Frame(side)
        side.add(fpane, weight=0)
        side.add(spane, weight=1)

        ttk.Label(fpane, text="⛁ Data folders", font="LimBold",
                  foreground="#0F3A6E").pack(anchor=tk.W, padx=4, pady=(4, 0))
        fbox = ttk.Frame(fpane)
        fbox.pack(fill=tk.BOTH, expand=True, padx=4, pady=2)
        self.folder_list = tk.Listbox(fbox, height=6, exportselection=False,
                                      selectmode=tk.EXTENDED,
                                      bg="#FFFFFF", highlightthickness=1,
                                      highlightbackground="#B9C2D2",
                                      activestyle="none")
        fvs = ttk.Scrollbar(fbox, orient=tk.VERTICAL, command=self.folder_list.yview)
        fvs.pack(side=tk.RIGHT, fill=tk.Y)
        self.folder_list.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.folder_list.bind("<<ListboxSelect>>", self._on_folder_select)
        self.folder_list.bind("<Double-Button-1>", self._on_folder_activate)
        fscroll = ttk.Scrollbar(fpane, orient=tk.HORIZONTAL,
                                command=self.folder_list.xview)
        fscroll.pack(fill=tk.X, padx=4)
        self.folder_list.configure(xscrollcommand=fscroll.set, yscrollcommand=fvs.set)
        self._folder_paths: List[Path] = []
        ToolTip(self.folder_list, self._folder_tip_text)
        fb = ttk.Frame(fpane)
        fb.pack(fill=tk.X, padx=4)
        ttk.Button(fb, text="⊕ Add…", command=self.add_folder).pack(side=tk.LEFT)
        ttk.Button(fb, text="▼ List files",
                   command=self.open_selected_runs).pack(side=tk.LEFT, padx=4)
        ttk.Button(fb, text="– Remove run", command=self.remove_folder).pack(side=tk.LEFT)
        self.folder_list.bind("<Return>", self.open_selected_runs)
        self.folder_list.bind("<KP_Enter>", self.open_selected_runs)

        shead = ttk.Frame(spane)
        shead.pack(fill=tk.X, padx=4, pady=(8, 0))
        self._samples_head = shead
        self._build_plate_dock(side)
        if getattr(self, "plate_map_on", None) is not None and self.plate_map_on.get():
            self.after_idle(lambda: self.toggle_plate_map(True))
        self.samples_label = ttk.Label(shead, text="◧ Samples / files",
                                       font="LimBold",
                                       foreground="#0F3A6E")
        self.samples_label.pack(side=tk.LEFT)
        sbtn = ttk.Frame(spane)
        sbtn.pack(fill=tk.X, padx=4, pady=(2, 0))
        self._broom_img = _broom_icon(self)
        ttk.Button(sbtn, text="Clear list", image=self._broom_img,
                   compound=tk.LEFT, command=self.clear_file_list
                   ).pack(side=tk.LEFT)
        ttk.Button(sbtn, text="Hide selected",
                   command=self.remove_samples).pack(side=tk.LEFT, padx=4)
        self._show_hidden_btn = ttk.Button(sbtn, text="Show hidden",
                                           command=self.show_hidden_samples,
                                           state=tk.DISABLED)
        self._show_hidden_btn.pack(side=tk.LEFT)

        # sort + filter row
        srow = ttk.Frame(spane)
        srow.pack(fill=tk.X, padx=4)
        ttk.Label(srow, text="Sort:").pack(side=tk.LEFT)
        self.sort_label_var = tk.StringVar(
            value=SORT_LABELS.get(self.sort_mode.get(), SORT_LABELS["well_row"]))
        self.sort_mode.trace_add(
            "write", lambda *_a: self.sort_label_var.set(
                SORT_LABELS.get(self.sort_mode.get(), self.sort_label_var.get())))
        self.sort_cb = ttk.Combobox(srow, textvariable=self.sort_label_var, width=18,
                                    values=list(SORT_LABELS.values()), state="readonly")
        self.sort_cb.pack(side=tk.LEFT, padx=(2, 4))
        self.sort_cb.bind("<<ComboboxSelected>>",
                          lambda e: (self.sort_mode.set(SORT_CODES[self.sort_label_var.get()]),
                                     self.refresh_file_list()))
        ttk.Label(srow, text="Jump/well:").pack(side=tk.LEFT)
        self.well_entry = ttk.Entry(srow, textvariable=self.filter_var, width=6)
        self.well_entry.pack(side=tk.LEFT, padx=2)
        self.filter_var.trace_add("write", lambda *a: self.refresh_file_list())

        lbox = ttk.Frame(spane)
        lbox.pack(fill=tk.BOTH, expand=True, padx=4, pady=2)
        self.file_list = tk.Listbox(lbox, selectmode=tk.EXTENDED, exportselection=False,
                                    bg="#FFFFFF", fg="#1A1C22",
                                    # lime marks the selection only: on a lime
                                    # list it could hardly be seen
                                    selectbackground=LIMON_BAR, selectforeground=LIMON_DRK,
                                    highlightthickness=1,
                                    highlightbackground="#B9C2D2",
                                    activestyle="none")
        lvs = ttk.Scrollbar(lbox, orient=tk.VERTICAL, command=self.file_list.yview)
        lvs.pack(side=tk.RIGHT, fill=tk.Y)
        self.file_list.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.file_list.configure(yscrollcommand=lvs.set)
        self.file_list.bind("<<ListboxSelect>>", self.on_file_select)
        # which kind of click made the selection: a Ctrl/Shift click is a
        # hand-picked set (shown exactly as picked), a plain click a start
        # point (the next files fill the remaining graphs)
        self._list_click = "plain"
        self.file_list.bind("<Button-1>", lambda e: setattr(self, "_list_click", "plain"))
        self.file_list.bind("<Control-Button-1>", lambda e: setattr(self, "_list_click", "pick"))
        self.file_list.bind("<Shift-Button-1>", lambda e: setattr(self, "_list_click", "pick"))
        self.file_list.bind("<Down>", self._page_key)
        self.file_list.bind("<Up>", self._page_key)
        self.file_list.bind("<Left>", self._page_key)
        self.file_list.bind("<Right>", self._page_key)
        self.file_list.bind("<Page_Down>", self._page_key)
        self.file_list.bind("<Page_Up>", self._page_key)
        # Help and README promise Delete removes the selected samples.
        self.file_list.bind("<Delete>", lambda e: self.remove_samples())
        # Ctrl+A selects every listed sample -- in the list, and anywhere in
        # the window except where Ctrl+A already means "all text"
        self.file_list.bind("<Control-a>", self.select_all_samples)
        self.file_list.bind("<Control-A>", self.select_all_samples)
        self.bind_all("<Control-a>", self._ctrl_a_anywhere, add="+")
        self.bind_all("<Control-A>", self._ctrl_a_anywhere, add="+")

        self.bind("<Down>", self._page_key_root)
        self.bind("<Up>", self._page_key_root)
        self.bind("<Left>", self._page_key_root)
        self.bind("<Right>", self._page_key_root)
        self.bind("<Page_Down>", self._page_key_root)
        self.bind("<Page_Up>", self._page_key_root)



        # ----- Center: plots -----
        center = ttk.Frame(body)
        self.center = center
        body.add(center, weight=5)

        chan_bar = ttk.Frame(center)
        chan_bar.pack(fill=tk.X, padx=4, pady=(4, 0))
        ttk.Label(chan_bar, text="Channels:").pack(side=tk.LEFT)
        self._chan_cbs = []
        for i in range(len(CHANNEL_ORDER)):
            # widget i drives chan_show[i], and chan_show is indexed by
            # physical channel -- so widget i IS Ch i+1 and the widgets are
            # already in order.  Only the label needs the dye order.
            cb = tk.Checkbutton(
                chan_bar, text=f" Ch{i + 1} {CHANNEL_ORDER[i]} ", variable=self.chan_show[i],
                command=self._chan_changed, bg="#F2F4F7",
                fg="#000000", activebackground="#F2F4F7",
                selectcolor="white")
            cb.pack(side=tk.LEFT, padx=2)
            self._chan_cbs.append(cb)
        # Ch5.. switches: built now, packed only when a file has those channels
        self._extra_cbs = []
        for i in range(len(CHANNEL_ORDER), MAX_CHANNELS):
            xcb = tk.Checkbutton(
                chan_bar, text=f" Ch{i + 1} ", variable=self.chan_show[i],
                command=self._chan_changed, bg="#F2F4F7", fg="#000000",
                activebackground="#F2F4F7", selectcolor="white")
            # packed now so the wrapping bar keeps them after Ch4; hidden
            # (taken out again below) until a file has that channel
            xcb.pack(side=tk.LEFT, padx=2)
            xcb._wrap_hidden = True
            self._extra_cbs.append(xcb)
        self._extra_shown = 0
        # the bar starts out indexed A,C,G,T; relabel to the run's dye order
        self._refresh_channel_labels()
        self.base_order_var.trace_add("write", self._on_base_order_changed)
        self._refresh_channel_buttons()
        self._cur_btn = tk.Checkbutton(
            chan_bar, text=" µA ", variable=self.show_current,
            bg="#DFF6DC", activebackground="#DFF6DC", fg="#14532D",
            selectcolor="white",
            command=lambda: (self._sync_current_btn(), self.redraw()))
        self._cur_btn.pack(side=tk.LEFT, padx=(8, 2))
        self._sync_current_btn()
        self._time_btn = tk.Checkbutton(
            chan_bar, text=" Time (min) ", variable=self.x_time,
            bg="#F2F4F7", activebackground="#F2F4F7", selectcolor="white",
            command=self.redraw)
        self._time_btn.pack(side=tk.LEFT, padx=(8, 2))
        # wide enough for the longest scheme name ("Seq ET primer (A·C·T·G)")
        self.theme_cb = ttk.Combobox(
            chan_bar, textvariable=self.theme, state="readonly",
            width=max(len(t) for t in TRACE_THEMES) + 1,
            values=list(TRACE_THEMES))
        self.theme_cb.pack(side=tk.RIGHT, padx=(2, 4))
        self.theme_cb.bind("<<ComboboxSelected>>", lambda e: self.redraw())
        _lbl = ttk.Label(chan_bar, text="Colours:")
        _lbl.pack(side=tk.RIGHT, pady=4)
        _lbl._wrap_glue = True
        self._chan_bar = chan_bar

        self._build_view_bar(center)
        self._build_mode_banner(center)
        # on a narrow window the bars wrap onto a second row instead of
        # cutting off Reset view, Plate map, Tour...
        for bar in (chan_bar, self.view_bar):
            _wrap_toolbar(bar)
        for xcb in self._extra_cbs:
            xcb.pack_forget()

        # Graphs above, the table for the current mode below, with a sash the
        # user can drag; the lower pane is taken away when it has nothing to
        # show (see _below_refresh).
        self.vsplit = ttk.Panedwindow(center, orient=tk.VERTICAL)
        self.vsplit.pack(fill=tk.BOTH, expand=True)
        plot_pane = ttk.Frame(self.vsplit)
        self.below = ttk.Frame(self.vsplit)
        self.vsplit.add(plot_pane, weight=4)
        self._below_shown = False
        self._below_sash = None

        # Axis bars: drag to pan, mouse-wheel to zoom. One bar per axis and it
        # drives every visible graph at once (shared X / shared Y).
        plotf = self.plotf = ttk.Frame(plot_pane)
        plotf.pack(fill=tk.BOTH, expand=True)
        plotf.rowconfigure(0, weight=1)
        plotf.columnconfigure(0, weight=1)

        # the screen's own resolution, so plot text keeps its size on HiDPI
        # screens (a fixed 100 dpi made it tiny there)
        try:
            dpi = max(72.0, min(220.0, float(self.winfo_fpixels("1i"))))
        except tk.TclError:
            dpi = 100.0
        self.fig = Figure(figsize=(9, 7), dpi=dpi, facecolor="#FFFFFF")
        self.canvas = FigureCanvasTkAgg(self.fig, master=plotf)
        self.canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        # On the graphs themselves: wheel zooms at the cursor (Ctrl: Y,
        # Shift: pan), drag zooms a box (Ctrl+drag while picking), middle-drag
        # pans, double-click resets, right-click opens the graph menu, the
        # mouse's back / forward buttons step through the zoom history.
        self.canvas.mpl_connect("resize_event", self._on_canvas_resize)
        self.canvas.mpl_connect("scroll_event", self._on_plot_scroll)
        self.canvas.mpl_connect("button_press_event", self._on_plot_press)
        self.canvas.mpl_connect("motion_notify_event", self._on_plot_motion)
        self.canvas.mpl_connect("button_release_event", self._on_plot_release)
        self.xbar = ttk.Scrollbar(plotf, orient=tk.HORIZONTAL)
        self.xbar.grid(row=1, column=0, sticky="ew")
        self.ybar = ttk.Scrollbar(plotf, orient=tk.VERTICAL)
        self.ybar.grid(row=0, column=1, sticky="ns")
        self.xbar.configure(command=lambda *a: self._bar_cmd("x", a))
        self.ybar.configure(command=lambda *a: self._bar_cmd("y", a))
        for bar, axis in ((self.xbar, "x"), (self.ybar, "y")):
            bar.bind("<Button-4>", lambda e, ax=axis: self._wheel_zoom(ax, 1))
            bar.bind("<Button-5>", lambda e, ax=axis: self._wheel_zoom(ax, -1))
            bar.bind("<MouseWheel>",
                     lambda e, ax=axis: self._wheel_zoom(ax, 1 if e.delta > 0 else -1))
            bar.bind("<Double-Button-1>", lambda e, ax=axis: self._reset_axis(ax))
            bar.bind("<Button-3>", self._on_right_click)
            bar.configure(cursor="hand2")

        # Below the graphs: the genotyping table for the wells being shown, so
        # a call and its standard can be checked while the traces are on
        # screen.  The basecalled sequence is one toggle away, and manual peak
        # picking / area measuring swap the same slot for their own table.
        hdr = ttk.Frame(self.below)
        hdr.pack(fill=tk.X, padx=4)
        self.seq_hdr = ttk.Label(hdr, text="Genotyping")
        self.seq_hdr.pack(side=tk.LEFT)
        self.seq_btn = ttk.Button(hdr, text="Show sequence",
                                  command=self._toggle_below, width=14)
        self.seq_btn.pack(side=tk.RIGHT)
        self.seq_text = scrolledtext.ScrolledText(self.below, height=4, wrap=tk.CHAR,
                                                  font="TkFixedFont")
        # not packed here: _below_refresh() decides which pane goes where
        self._build_auto_table()

        # ----- Advanced base-call parameters live in a menu dialog ----
        # (no right-hand knob panel → more room for plots, no flicker)
        self._build_settings_dialog()

    def _build_view_bar(self, parent):
        """Second toolbar row: what is on screen and how it is scaled."""
        bar = ttk.Frame(parent)
        bar.pack(fill=tk.X, padx=4, pady=(2, 0))
        self.view_bar = bar

        ttk.Label(bar, text="Graphs").pack(side=tk.LEFT)
        spin = tk.Spinbox(bar, from_=1, to=MAX_GRAPHS, textvariable=self.n_graphs,
                          width=3, command=self._graphs_changed, highlightthickness=0)
        spin.pack(side=tk.LEFT, padx=(2, 4))
        spin._wrap_glue = True
        spin.bind("<Return>", lambda e: (self._graphs_changed(), "break")[1])
        spin.bind("<FocusOut>", lambda e: self._graphs_changed())
        # a number typed into the box takes effect after a short pause, so the
        # graphs and the selection follow without needing Enter
        self.n_graphs.trace_add("write", lambda *_: self._graphs_typed())
        self._page_lbl = ttk.Label(bar, text="", foreground="#1E4E8C")
        self._page_lbl.pack(side=tk.LEFT, padx=(0, 10))
        self._page_lbl._wrap_glue = True

        ttk.Separator(bar, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=4)
        ttk.Label(bar, text="Zoom").pack(side=tk.LEFT)
        for txt, d in (("−", -1), ("+", 1)):
            zb = ttk.Button(bar, text=txt, width=2, command=lambda d=d: self._wheel_zoom("x", d))
            zb.pack(side=tk.LEFT, padx=1)
            zb._wrap_glue = True
        ttk.Label(bar, text="Scans").pack(side=tk.LEFT, padx=(8, 2))
        self.scan_from = tk.StringVar()
        self.scan_to = tk.StringVar()
        self._scan_from_entry = ttk.Entry(bar, textvariable=self.scan_from, width=6)
        self._scan_from_entry.pack(side=tk.LEFT)
        _dash = ttk.Label(bar, text="–")
        _dash.pack(side=tk.LEFT)
        _dash._wrap_glue = True
        self._scan_to_entry = ttk.Entry(bar, textvariable=self.scan_to, width=6)
        self._scan_to_entry.pack(side=tk.LEFT)
        for e in (self._scan_from_entry, self._scan_to_entry):
            e.bind("<Return>", self._scan_entry_go)
            e.bind("<KP_Enter>", self._scan_entry_go)
        go = ttk.Button(bar, text="Go", width=3, command=self._scan_entry_go)
        go.pack(side=tk.LEFT, padx=(2, 0))
        for w in (self._scan_from_entry, self._scan_to_entry, go):
            w._wrap_glue = True

        ttk.Separator(bar, orient=tk.VERTICAL).pack(side=tk.LEFT, fill=tk.Y, padx=8)
        ttk.Label(bar, text="Y scale").pack(side=tk.LEFT)
        ycb = ttk.Combobox(bar, state="readonly", width=12,
                           values=["Shared", "Each graph"])
        ycb.set("Each graph" if self.y_scale.get() == "each" else "Shared")
        ycb.pack(side=tk.LEFT, padx=(2, 6))
        ycb._wrap_glue = True

        def _y_pick(_e=None):
            self.y_scale.set("each" if ycb.get() == "Each graph" else "shared")
            self._view_y[:] = [0.0, 1.0]
            self._view_option_changed()
        ycb.bind("<<ComboboxSelected>>", _y_pick)
        self._y_scale_cb = ycb
        self.y_scale.trace_add("write", lambda *_a: self._sync_y_scale_cb())
        ttk.Checkbutton(bar, text="Fit Y to view", variable=self.fit_y,
                        command=self._view_option_changed).pack(side=tk.LEFT, padx=4)
        ttk.Checkbutton(bar, text="Overlay runs", variable=self.overlay_runs,
                        command=lambda: self._view_option_changed(redraw=True)
                        ).pack(side=tk.LEFT, padx=4)
        ttk.Checkbutton(bar, text="Baseline", variable=self.baseline_corr,
                        command=self._baseline_changed).pack(side=tk.LEFT, padx=4)
        # Smooth: the tick turns it on, the ▾ beside it picks how
        sm = ttk.Checkbutton(bar, text="Smooth", variable=self.smooth_on,
                             command=self._smooth_changed)
        sm.pack(side=tk.LEFT, padx=(4, 0))
        smb = ttk.Menubutton(bar, text="▾", width=2)
        smb["menu"] = self._smooth_menu(smb)
        smb.pack(side=tk.LEFT, padx=(0, 4))
        smb._wrap_glue = True
        self._smooth_btn = smb
        ToolTip(sm, lambda: self._smooth_text())
        ToolTip(smb, "Smoothing method and window (scans)")
        ttk.Button(bar, text="⟲ Reset view",
                   command=self._reset_zoom).pack(side=tk.RIGHT, padx=4)
        # Plate map and Align sit in the channel bar, which has room to spare;
        # the view bar is full at ordinary window widths.
        top = getattr(self, "_chan_bar", bar)
        ttk.Button(top, text="▦ Plate map",
                   command=lambda: self.toggle_plate_map()).pack(side=tk.RIGHT, padx=(2, 6))
        amb = ttk.Menubutton(top, text="Align")
        amb["menu"] = self._alignment_menu(amb)
        amb.pack(side=tk.RIGHT, padx=2)
        # the auto-tour: next to the other view tools, not tucked under the
        # samples list where nobody found it
        # shown in seconds, like View > Tour interval (it used to be ms here)
        self.cycle_s = tk.StringVar(value=f"{self.cycle_ms.get() / 1000:g}")

        def _s_to_ms(*_a):
            try:
                v = float(self.cycle_s.get().replace(",", "."))
            except ValueError:
                return
            ms = int(round(max(0.5, min(20.0, v)) * 1000))
            if ms != self.cycle_ms.get():
                self.cycle_ms.set(ms)

        def _ms_to_s(*_a):
            txt = f"{self.cycle_ms.get() / 1000:g}"
            if self.cycle_s.get() != txt:
                self.cycle_s.set(txt)
        self.cycle_s.trace_add("write", _s_to_ms)
        self.cycle_ms.trace_add("write", _ms_to_s)
        tour_ms = tk.Spinbox(top, from_=0.5, to=20, increment=0.5, format="%.1f",
                             textvariable=self.cycle_s, width=4,
                             highlightthickness=0)
        tour_ms.pack(side=tk.RIGHT, padx=(0, 4))
        self._tour_btn = ttk.Button(top, text="▶ Tour",
                                    command=self.toggle_tour)
        self._tour_btn.pack(side=tk.RIGHT, padx=(4, 2))
        ToolTip(tour_ms, lambda: "Auto-tour interval: seconds each page "
                                 "of graphs stays on screen.")
        ToolTip(spin, lambda: f"Graphs stacked at once (1–{MAX_GRAPHS})")
        ToolTip(ycb, lambda: "Shared: one height scale for all graphs (compare wells).\n"
                             "Each graph: every graph scaled to its own peaks.")
        ToolTip(self._scan_from_entry, lambda: "Type a scan range and press Enter")
        hint = ttk.Label(bar, text=" ⓘ ", foreground="#1E4E8C", cursor="question_arrow")
        hint.pack(side=tk.LEFT, padx=(2, 0))
        ToolTip(hint, lambda: (
            "On the graphs:\n"
            "  wheel = zoom at the cursor    Ctrl+wheel = zoom Y    Shift+wheel = pan\n"
            "  drag = zoom to a box (Ctrl+drag while picking peaks)\n"
            "  middle-drag = pan    double-click / Home = reset\n"
            "  Backspace = zoom back (Shift: forward)    right-click = graph menu"))

    def _sync_y_scale_cb(self):
        cb = getattr(self, "_y_scale_cb", None)
        if cb is not None:
            cb.set("Each graph" if self.y_scale.get() == "each" else "Shared")

    def _alignment_menu(self, parent):
        m = tk.Menu(parent, tearoff=0)
        m.add_command(label="Align shown graphs to the top one (scans in view)",
                      command=self.align_to_top)
        m.add_command(label="Align on internal standard", command=self.align_on_standard)
        m.add_separator()
        m.add_command(label="Reset this graph (Alt+Home)",
                      command=lambda: self._reset_alignment("hover"))
        m.add_command(label="Reset all alignments", command=lambda: self._reset_alignment("all"))
        return m

    def _build_mode_banner(self, parent):
        """A coloured strip saying the mouse now records peaks, with the
        actions that only make sense in that mode.  Hidden while viewing."""
        ban = tk.Frame(parent, bg="#FFE9A8", highlightthickness=0)
        self._mode_banner = ban
        # the buttons are packed first so they keep their full width; the
        # hint text is what gets cut on a narrow window
        ttk.Button(ban, text="Exit (Esc)",
                   command=self.exit_genotyping_picking).pack(side=tk.RIGHT, padx=6, pady=2)
        ttk.Button(ban, text="Clear shown wells",
                   command=self._gen_clear_shown).pack(side=tk.RIGHT, padx=2, pady=2)
        self._mode_banner_is = ttk.Button(ban, text="Mark standard in shown wells",
                                          command=self._gen_mark_std_batch)
        self._mode_banner_is.pack(side=tk.RIGHT, padx=2, pady=2)
        self._mode_banner_lbl = tk.Label(ban, bg="#FFE9A8", fg="#5A3E00", anchor="w",
                                         font="LimBold")
        self._mode_banner_lbl.pack(side=tk.LEFT, padx=8, pady=3)
        self._mode_banner_hint = tk.Label(ban, bg="#FFE9A8", fg="#5A3E00", anchor="w")
        self._mode_banner_hint.pack(side=tk.LEFT, padx=4)

    def _update_mode_banner(self):
        ban = getattr(self, "_mode_banner", None)
        if ban is None:
            return
        if not getattr(self, "genotyping_active", False):
            ban.pack_forget()
            return
        area = getattr(self, "area_mode", False)
        colour = "#D9ECFF" if area else "#FFE9A8"
        fg = "#0F3A6E" if area else "#5A3E00"
        title = ("● Peak area by drag" if area else "● Manual peak picking")
        hint = ("drag between two points to measure  ·  Ctrl+drag zooms  ·  Ctrl+Z undoes"
                if area else
                "click a peak to record it  ·  R+click removes  ·  Ctrl+drag zooms  ·  Ctrl+Z undoes")
        for w in (ban, self._mode_banner_lbl, self._mode_banner_hint):
            w.configure(bg=colour)
        self._mode_banner_lbl.configure(text=title, fg=fg)
        self._mode_banner_hint.configure(text=hint, fg=fg)
        if area:
            self._mode_banner_is.pack_forget()
        elif not self._mode_banner_is.winfo_ismapped():
            self._mode_banner_is.pack(side=tk.RIGHT, padx=2, pady=2,
                                      before=self._mode_banner_lbl)
        if not ban.winfo_ismapped():
            ban.pack(fill=tk.X, padx=4, pady=(2, 0), before=self.vsplit)

    # ----------------------------------------------------------- plate map
    PLATE_COLOURS = {
        "hom1": ("#3B82C4", "1"), "hom2": ("#E08A2E", "2"), "het": ("#3BA55C", "1/2"),
        "nocall": ("#9AA0A6", "–"), "other": ("#C9B458", "?"),
        "new": ("#7B3FB5", ""),            # an allele past 1 and 2: text is the genotype
        "unscored": ("#FFFFFF", ""), "missing": ("#ECEDEF", ""),
    }

    @staticmethod
    def _call_class(call):
        c = str(call or "").lower().replace("_", "-")
        if not c:
            return "unscored"
        if "no" in c and "call" in c:
            return "nocall"
        if c.startswith("het"):
            return "het"
        if c in ("hom-1", "hom1"):
            return "hom1"
        if c in ("hom-2", "hom2"):
            return "hom2"
        return "other"

    @staticmethod
    def _well_rc(name):
        """('A', 1) for 'A01' / 'a1' / '..._A01'; None if no well id."""
        m = re.fullmatch(r"([A-Pa-p])(\d{1,2})", name)
        if m:                                   # a bare well id, 96 or 384
            return m.group(1).upper(), int(m.group(2))
        m = WELL_RE.search(name)                # a well inside a longer name
        if m:
            w = m.group(1)
            return w[0].upper(), int(w[1:])
        return None

    def _plate_runs(self):
        runs = []
        for p in list(self.selected or []) + list(self.files or []):
            r = Path(p).parent.name
            if r not in runs:
                runs.append(r)
        return runs

    def _plate_files(self, run):
        """{(row, col): path} for every trace of *run* in the loaded folders."""
        cache = getattr(self, "_plate_files_cache", {})
        if run not in cache:
            files = [p for p in discover_files(self.folders) if p.parent.name == run]
            out = {}
            for p in files:
                rc = self._well_rc(p.stem)
                if rc and rc not in out:
                    out[rc] = p
            cache[run] = out
            self._plate_files_cache = cache
        return cache[run]

    PLATE_LEGEND = (("hom1", "1"), ("hom2", "2"), ("het", "1/2"), ("new", "new allele"),
                    ("nocall", "no-call"), ("unscored", "not scored"), ("missing", "no file"))

    def _build_plate_dock(self, parent):
        """The plate map, docked in the sidebar between Data folders and
        Samples.  Hidden until asked for (Ctrl+P, View ▸ Plate map, the ▦
        button); whether it is open is remembered."""
        dock = ttk.Frame(parent, padding=(4, 6, 4, 0))
        self._plate_dock = dock
        head = ttk.Frame(dock)
        head.pack(fill=tk.X)
        ttk.Label(head, text="▦ Plate map", font="LimBold",
                  foreground="#0F3A6E").pack(side=tk.LEFT)
        close = ttk.Button(head, text="✕", width=2,
                           command=lambda: self.toggle_plate_map(False))
        close.pack(side=tk.RIGHT)
        ToolTip(close, lambda: "Close the plate map (Ctrl+P opens it again).")
        self._plate_run = tk.StringVar(value="")
        cb = ttk.Combobox(head, textvariable=self._plate_run, values=[],
                          state="readonly", width=20)
        cb.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(6, 2))
        cb.bind("<<ComboboxSelected>>", lambda e: self._plate_map_refresh(force=True))
        self._plate_run_cb = cb
        self._plate_canvas = tk.Canvas(dock, bg="#FFFFFF", highlightthickness=0, height=140)
        self._plate_canvas.pack(fill=tk.BOTH, expand=True, pady=(2, 0))
        legend = ttk.Frame(dock)
        legend.pack(fill=tk.X)
        bg = self._plate_canvas.cget("bg")
        for n, (key, text) in enumerate(self.PLATE_LEGEND):
            col, _ = self.PLATE_COLOURS[key]
            cell = ttk.Frame(legend)
            cell.grid(row=n // 4, column=n % 4, sticky="w", padx=(0, 6))
            sw = tk.Canvas(cell, width=11, height=11, highlightthickness=0, bg=bg)
            sw.create_rectangle(1, 1, 10, 10, fill=col, outline="#888")
            sw.pack(side=tk.LEFT, padx=(0, 2))
            ttk.Label(cell, text=text, font="LimSmall").pack(side=tk.LEFT)
        marks = ttk.Label(dock, font="LimSmall", foreground="#555", text=(
            "◤ your correction · ● flagged · red outline = on screen · click a well, "
            "Ctrl-click to add, click a row/column label for all of it"))
        marks.pack(fill=tk.X)
        marks.bind("<Configure>", lambda e: marks.configure(wraplength=max(150, e.width - 4)))
        self._plate_canvas.bind("<Configure>", lambda e: self._plate_map_refresh(force=True))
        self._plate_canvas.bind("<Button-1>", lambda e: self._plate_click(e, add=False))
        self._plate_canvas.bind("<Control-Button-1>", lambda e: self._plate_click(e, add=True))

    def _plate_map_shown(self):
        dock = getattr(self, "_plate_dock", None)
        side = getattr(self, "_side", None)
        try:
            return dock is not None and side is not None and \
                str(dock) in [str(p) for p in side.panes()]
        except tk.TclError:
            return False

    def toggle_plate_map(self, show=None):
        """Open or close the docked plate map (Ctrl+P); remembered."""
        dock = getattr(self, "_plate_dock", None)
        if dock is None:
            return
        if show is None:
            show = not self._plate_map_shown()
        if show and not self._plate_map_shown():
            # open at the height a 96-well plate needs at the sidebar's width
            w = max(200, self._side.winfo_width())
            cell = min(30.0, (w - 30) / 12)
            self._plate_canvas.configure(height=int(14 + 8 * cell + 4))
            self._side.insert(1, dock, weight=0)
        elif not show and self._plate_map_shown():
            self._side.forget(dock)
        var = getattr(self, "plate_map_on", None)
        if var is not None and bool(var.get()) != bool(show):
            var.set(bool(show))
        try:
            prefs = mark_library.load_prefs()
            if bool(prefs.get("plate_map_docked")) != bool(show):
                prefs["plate_map_docked"] = bool(show)
                mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass
        if show:
            self._plate_map_refresh(force=True)

    def show_plate_map(self):
        """Open the docked plate map: a 96-well (or 384-well) map of one run,
        each well coloured by its genotype, the wells on screen outlined;
        click to show wells."""
        self.toggle_plate_map(True)

    def show_plate_overlay(self):
        """Every well of a run in one graph, aligned on its internal standard
        and coloured by the SNP engine's call (plate_overlay.py)."""
        import plate_overlay
        win = getattr(self, "_overlay_win", None)
        if win is not None and win.exists():
            win.lift()
            return
        if not self._plate_runs():
            messagebox.showinfo("Plate overlay", "Add a data folder first.")
            return
        self._overlay_win = plate_overlay.PlateOverlay(
            self, runs=self._plate_runs,
            files_for=lambda run: {p.stem: p for p in self._plate_files(run).values()},
            load=self._ensure_doc, order_for=self._doc_order,
            show=self._show_wells, status=self.status_var.set,
            rows_for=lambda run: (getattr(self, "_snp_rows", None) or {}).get(run),
            calls_for=self._overlay_calls)

    _OVERLAY_LABEL = {"hom1": "hom1", "hom2": "hom2", "het": "het", "nocall": "no-call"}

    def _overlay_calls(self, run):
        """{well: label} of the genotyping table for *run*, for the overlay:
        the same answer the table and plate map show."""
        out = {}
        for r in (getattr(self, "_geno_rows", None) or []):
            if r.get("run") != run or not r.get("well"):
                continue
            k = plate_class(r)
            if k == "new":
                out[str(r["well"])] = genotype_of(r)
            elif k in self._OVERLAY_LABEL:
                out[str(r["well"])] = self._OVERLAY_LABEL[k]
        return out

    def _overlay_follow(self, full=False):
        """Keep an open overlay in step with the table: recolour after an
        edit, draw again after the plate was genotyped anew."""
        ov = getattr(self, "_overlay_win", None)
        if ov is None or not ov.exists():
            return
        try:
            ov.refresh() if full else ov.recolour()
        except Exception as exc:                           # noqa: BLE001
            print(f"plate overlay: {exc}", file=sys.stderr)

    def _show_wells(self, paths):
        """Show *paths* in the main viewer, selected in the file list."""
        self.selected = list(paths)
        try:
            idx = {str(Path(p).resolve()): i for i, p in enumerate(self.files)}
            self.file_list.selection_clear(0, tk.END)
            for p in self.selected:
                i = idx.get(str(Path(p).resolve()))
                if i is not None:
                    self.file_list.selection_set(i)
                    self.file_list.see(i)
        except tk.TclError:
            pass
        self.redraw()

    def _plate_geometry(self, files):
        rows = "ABCDEFGH"
        ncol = 12
        if any(r > "H" for r, _c in files) or any(c > 12 for _r, c in files):
            rows, ncol = "ABCDEFGHIJKLMNOP", 24
        cv = self._plate_canvas
        # room for the row letters and column numbers in the label font
        f = tkfont.nametofont("LimSmallBold", root=self)
        x0 = f.measure("M") + 8
        y0 = f.metrics("linespace") + 2
        w = max(160, cv.winfo_width())
        h = cv.winfo_height()
        if h <= 1:
            h = int(cv.cget("height"))
        # the pane's size is the operator's (drag the dividers): fit in it
        cell = max(8.0, min(34.0, (w - x0 - 2) / ncol, (h - y0 - 2) / len(rows)))
        return rows, ncol, cell, x0, y0

    def _plate_map_refresh(self, force=False):
        if getattr(self, "_plate_canvas", None) is None or not self._plate_map_shown():
            return
        # the run box follows the runs listed; when the wells on screen move
        # to another run, the map goes with them
        runs = self._plate_runs()
        try:
            self._plate_run_cb.configure(values=runs)
        except tk.TclError:
            return
        sel_run = Path(self.selected[0]).parent.name if self.selected else ""
        if sel_run and sel_run != getattr(self, "_plate_follow", None):
            self._plate_follow = sel_run
            self._plate_run.set(sel_run)
        if self._plate_run.get() not in runs:
            self._plate_run.set(sel_run if sel_run in runs else (runs[0] if runs else ""))
        run = self._plate_run.get()
        files = self._plate_files(run) if run else {}
        cells = {}
        for r in (getattr(self, "_geno_rows", None) or []):
            if r.get("run") == run and r.get("well"):
                rc = self._well_rc(str(r["well"]))
                if rc:
                    cells[rc] = r
        shown = {self._well_rc(Path(p).stem) for p in (self.selected or [])[: self._graph_count() * 4]
                 if Path(p).parent.name == run}
        cv = self._plate_canvas
        cv.delete("all")
        rows, ncol, cell, x0, y0 = self._plate_geometry(files)
        self._plate_layout = (rows, ncol, cell, x0, y0)
        mark_font = tkfont.nametofont("LimSmallBold", root=self)
        for c in range(1, ncol + 1):
            cv.create_text(x0 + (c - 0.5) * cell, y0 / 2, text=str(c),
                           font="LimSmall", tags=("hdr", f"col{c}"))
        for ri, r in enumerate(rows):
            cv.create_text(x0 / 2, y0 + (ri + 0.5) * cell, text=r,
                           font="LimSmallBold", tags=("hdr", f"row{r}"))
            for c in range(1, ncol + 1):
                rc = (r, c)
                row = cells.get(rc)
                if rc not in files:
                    key = "missing"
                else:
                    key = plate_class(row) if row else "unscored"
                fill, mark = self.PLATE_COLOURS[key]
                if key == "new":
                    mark = genotype_of(row)
                xa, ya = x0 + (c - 1) * cell + 1, y0 + ri * cell + 1
                xb, yb = xa + cell - 2, ya + cell - 2
                on = rc in shown
                cv.create_rectangle(xa, ya, xb, yb, fill=fill,
                                    outline="#D62828" if on else "#B8BDC4",
                                    width=3 if on else 1, tags=(f"well{r}{c}", key))
                # the call is written in the well only if it fits at the
                # text size (never shrunk below it); the colour still says it
                if mark and mark_font.measure(mark) <= cell - 4:
                    cv.create_text((xa + xb) / 2, (ya + yb) / 2, text=mark,
                                   fill="#FFFFFF", font="LimSmallBold")
                if row and is_edited(row):
                    k = max(4, cell * 0.3)
                    cv.create_polygon(xa, ya, xa + k, ya, xa, ya + k, fill="#1A1C22",
                                      outline="", tags=("edited", f"edited{r}{c}"))
                if row and (row.get("flags") or "").strip():
                    d = max(2, cell * 0.12)
                    cv.create_oval(xb - 2 * d - 1, ya + 1, xb - 1, ya + 2 * d + 1,
                                   fill="#D62828", outline="#FFFFFF",
                                   tags=("flagged", f"flagged{r}{c}"))

    def _plate_click(self, event, add=False):
        layout = getattr(self, "_plate_layout", None)
        if not layout:
            return "break"
        rows, ncol, cell, x0, y0 = layout
        run = self._plate_run.get()
        files = self._plate_files(run)
        col = int((event.x - x0) // cell) + 1
        ri = int((event.y - y0) // cell)
        targets = []
        if event.x < x0 and 0 <= ri < len(rows):              # row header
            targets = [files[(rows[ri], c)] for c in range(1, ncol + 1) if (rows[ri], c) in files]
        elif event.y < y0 and 1 <= col <= ncol:                 # column header
            targets = [files[(r, col)] for r in rows if (r, col) in files]
        elif 0 <= ri < len(rows) and 1 <= col <= ncol and (rows[ri], col) in files:
            targets = [files[(rows[ri], col)]]
        if not targets:
            return "break"
        if self.overlay_runs.get():
            # the same wells in every run of this plate
            plate = self._plate_of(targets[0])
            wells = {self._well_label(p) for p in targets}
            targets = [p for p in self.files
                       if self._plate_of(p) == plate and self._well_label(p) in wells] or targets
        if add:
            sel = list(self.selected or [])
            keys = {str(Path(p).resolve()) for p in sel}
            for p in targets:
                k = str(Path(p).resolve())
                if k in keys:
                    sel = [s for s in sel if str(Path(s).resolve()) != k]
                else:
                    sel.append(p)
            targets = sel
        if len(targets) > 1 and not add:
            per = len({self._well_label(p) for p in targets}) if self.overlay_runs.get() else len(targets)
            self.n_graphs.set(min(MAX_GRAPHS, max(self._graph_count(), per)))
        self.selected = list(targets)
        try:
            idx = {str(Path(p).resolve()): i for i, p in enumerate(self.files)}
            self.file_list.selection_clear(0, tk.END)
            for p in self.selected:
                i = idx.get(str(Path(p).resolve()))
                if i is not None:
                    self.file_list.selection_set(i)
                    self.file_list.see(i)
        except tk.TclError:
            pass
        self.redraw()
        return "break"

    def _update_page_label(self, shown):
        """'Wells 5–8 of 192' -- and say so when the selection is bigger than
        what fits, instead of silently drawing only the first few."""
        lbl = getattr(self, "_page_lbl", None)
        if lbl is None:
            return
        sel = list(self.selected or [])
        if not sel:
            lbl.config(text="")
            return
        unit = "wells" if self.overlay_runs.get() and not getattr(
            self, "genotyping_active", False) else "graphs"
        if len(sel) > len(shown) and unit == "graphs":
            lbl.config(text=f"showing {len(shown)} of {len(sel)} selected — "
                            "raise Graphs or page with ↓/↑", foreground="#A33")
            return
        wells = [self._well_label(p) for p in shown]
        uniq = sorted(set(wells), key=lambda w: (w[:1], w[1:]))
        runs = len({Path(p).parent.name for p in shown})
        if not uniq:
            lbl.config(text="")
            return
        span = uniq[0] if len(uniq) == 1 else f"{uniq[0]}–{uniq[-1]}"
        extra = f" · {runs} runs" if runs > 1 else ""
        lbl.config(text=f"{span}{extra} · {len(shown)} of {len(self.files)} files",
                   foreground="#1E4E8C")

    def _build_settings_dialog(self):
        """Advanced base-call parameters in a separate (hidden) window."""
        win = tk.Toplevel(self)
        win.title("⚙ Base-call settings (advanced)")
        win.geometry("380x620")
        win.minsize(340, 420)
        win.withdraw()
        # the window's X and Ctrl+W hide it too: destroyed, it could not be
        # opened again (open_settings only shows this one window)
        win.protocol("WM_DELETE_WINDOW", win.withdraw)
        self.settings_win = win

        frm = ttk.Frame(win)
        # Packed only when the window is first opened: every shown Tk widget
        # costs time on some X/Wayland set-ups (~0.3 s each on Per's PC),
        # hidden or not, and this rarely-used window has ~50 of them.
        self._settings_frame = frm
        canvas = tk.Canvas(frm, highlightthickness=0, bg="#F2F4F7")
        sb = ttk.Scrollbar(frm, orient=tk.VERTICAL, command=canvas.yview)
        inner = ttk.Frame(canvas)
        inner.bind("<Configure>",
                   lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.create_window((0, 0), window=inner, anchor=tk.NW)
        canvas.configure(yscrollcommand=sb.set, bg="#F2F4F7")
        canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb.pack(side=tk.RIGHT, fill=tk.Y)

        ttk.Label(inner,
                  text="Tuned once per caller — normally you won't need to change "
                       "these.\nApply re-runs the selected wells with them.",
                  foreground="#666", wraplength=340).pack(anchor=tk.W, padx=8, pady=6)

        def section(title: str) -> ttk.LabelFrame:
            f = ttk.LabelFrame(inner, text=title, padding=4)
            f.pack(fill=tk.X, padx=6, pady=4)
            return f

        def check(parent, text, var, cmd=None):
            tk.Checkbutton(parent, text=text, variable=var, command=cmd,
                           bg="#F2F4F7", activebackground="#F2F4F7",
                           selectcolor="#FFFFFF").pack(anchor=tk.W)

        def scale(parent, var, lo, hi, res):
            tk.Scale(parent, from_=lo, to=hi, variable=var, orient=tk.HORIZONTAL,
                     resolution=res, showvalue=1, highlightthickness=0,
                     relief=tk.FLAT, length=280, troughcolor="#DCE4EF",
                     bg="#F2F4F7", activebackground="#DCE4EF", sliderrelief=tk.RAISED
                     ).pack(fill=tk.X)

        f = section("Caller")
        self.basecaller.set(CALLER_ALIASES.get(self.basecaller.get(), self.basecaller.get()))
        for key, name, desc in CALLER_CHOICES:
            tk.Radiobutton(f, text=name, variable=self.basecaller, value=key,
                           bg="#F2F4F7", activebackground="#F2F4F7",
                           selectcolor="#F2F4F7").pack(anchor=tk.W)
            ttk.Label(f, text=f"  {desc}", foreground="#555", wraplength=260
                      ).pack(anchor=tk.W)
        ttk.Label(f, text="MegaBACE 4000 runs use the same callers (no MB4000 "
                          "colour matrix is bundled yet).",
                  foreground="#777", wraplength=260).pack(anchor=tk.W, pady=(2, 0))

        f = section("Dye / channel")
        if not hasattr(self, "base_order_var"):        # keep the one traced
            self.base_order_var = tk.StringVar(value=self.settings.base_order)
        ttk.Label(f, text="Base order (instrument)").pack(anchor=tk.W)
        ttk.Combobox(f, textvariable=self.base_order_var, state="readonly",
                     values=["ACTG", "TGCA", "GATC", "CTAG"], width=12).pack(anchor=tk.W)
        ttk.Label(f, text="MegaBACE default is ACTG (Ch1=A, Ch2=C, Ch3=T, Ch4=G); "
                          "DYEnamic runs are TGCA. ABI uses its own FWO order.",
                  foreground="#777", wraplength=250).pack(anchor=tk.W)

        f = section("Baseline")
        self.bl_win = tk.IntVar(value=self.settings.baseline_window)
        ttk.Label(f, text="Baseline window (scans)").pack(anchor=tk.W)
        scale(f, self.bl_win, 51, 401, 1)

        f = section("Spectral & mobility")
        self.spec_en = tk.BooleanVar(value=True)
        self.spec_adapt = tk.BooleanVar(value=True)
        self.mob_en = tk.BooleanVar(value=True)
        check(f, "Colour separation", self.spec_en)
        check(f, "Colour separation adapts along the read", self.spec_adapt)
        check(f, "Dye mobility correction", self.mob_en)

        f = section("Peak sharpening")
        self.gauss_en = tk.BooleanVar(value=True)
        self.gauss_seg = tk.IntVar(value=384)
        self.gauss_reg = tk.DoubleVar(value=0.05)
        check(f, "Sharpen peaks (Gaussian deconvolution)", self.gauss_en)
        ttk.Label(f, text="Segment length (scans)").pack(anchor=tk.W)
        scale(f, self.gauss_seg, 128, 1024, 1)
        ttk.Label(f, text="Noise damping").pack(anchor=tk.W)
        scale(f, self.gauss_reg, 0.01, 0.2, 0.001)

        f = section("Base spacing")
        self.bonus = tk.DoubleVar(value=0.7)
        self.pullback = tk.DoubleVar(value=0.008)
        self.ema = tk.DoubleVar(value=0.08)
        self.wlo = tk.DoubleVar(value=0.70)
        self.whi = tk.DoubleVar(value=1.30)
        ttk.Label(f, text="Prefer a channel's own peak").pack(anchor=tk.W)
        scale(f, self.bonus, 0.0, 1.5, 0.1)
        ttk.Label(f, text="Pull towards the expected spacing").pack(anchor=tk.W)
        scale(f, self.pullback, 0.0, 0.03, 0.001)
        ttk.Label(f, text="How fast the expected spacing follows the read").pack(anchor=tk.W)
        scale(f, self.ema, 0.02, 0.25, 0.01)
        ttk.Label(f, text="Allowed spacing, lowest / highest (× expected)").pack(anchor=tk.W)
        scale(f, self.wlo, 0.5, 0.95, 0.01)
        scale(f, self.whi, 1.05, 1.6, 0.01)

        f = section("Scans shown")
        self.scan_start = tk.IntVar(value=0)
        self.scan_end = tk.IntVar(value=0)
        ttk.Label(f, text="Start (0=auto)").pack(anchor=tk.W)
        ttk.Entry(f, textvariable=self.scan_start, width=10).pack(anchor=tk.W)
        ttk.Label(f, text="End (0=full)").pack(anchor=tk.W)
        ttk.Entry(f, textvariable=self.scan_end, width=10).pack(anchor=tk.W)

        # The buttons sit below the scrolled settings, always in view -- at
        # the end of the scrolled page they were off screen.
        bf = ttk.Frame(frm, padding=(6, 6))
        bf.pack(side=tk.BOTTOM, fill=tk.X, before=canvas)
        ttk.Button(bf, text="Close", command=win.withdraw).pack(side=tk.RIGHT, padx=(4, 0))
        ttk.Button(bf, text="Apply + redraw",
                   command=self.apply_knobs_redraw).pack(side=tk.RIGHT, padx=(4, 0))
        ttk.Button(bf, text="Base-call selected",
                   command=self.basecall_selected).pack(side=tk.LEFT)

        def wheel(e):
            if getattr(e, "widget", None) is not None and \
                    e.widget.winfo_class() in ("Scale", "TCombobox", "Spinbox", "TSpinbox"):
                return None
            step = -1 if (getattr(e, "num", 0) == 4 or getattr(e, "delta", 0) > 0) else 1
            canvas.yview_scroll(step * 3, "units")
            return "break"
        for seq in ("<Button-4>", "<Button-5>", "<MouseWheel>"):
            win.bind(seq, wheel)
        win.bind("<Escape>", lambda e: win.withdraw())

    def open_settings(self):
        frm = getattr(self, "_settings_frame", None)
        if frm is not None and not frm.winfo_manager():
            frm.pack(fill=tk.BOTH, expand=True)
        self.settings_win.deiconify()
        self.settings_win.lift()

    # ------------------------------------------------------------------ data
    def _absorb_runs(self, root: Path, activate: bool = False):
        """Expand a root folder into its run folders and add them to Data
        folders.  Their files go to the Samples list only when a run is
        opened (double-click / Enter / List files), or at once with
        *activate*.  Returns (n_found, n_added)."""
        runs = find_run_folders(root)
        known = {str(p.resolve()) for p in self.folders}
        added = 0
        for p in runs:
            if activate:
                self.active_runs.add(str(p.resolve()))
            if str(p.resolve()) in known:
                continue
            self.folders.append(p)
            self._folder_paths.append(p)
            self.folder_list.insert(tk.END, p.name)
            added += 1
        self._mark_folders()
        return len(runs), added

    def _run_tint(self, run: Path) -> str:
        """The run's own pale colour (see RUN_TINTS), given in the order the
        runs were added and kept while the run stays in the list."""
        tints = self.__dict__.setdefault("_run_tints", {})
        key = str(Path(run).resolve())
        if key not in tints:
            tints[key] = RUN_TINTS[len(tints) % len(RUN_TINTS)]
        return tints[key]

    def _file_tint(self, f: Path, runs: dict) -> str:
        """The tint of the listed run *f* lies in (``runs``: resolved run
        path -> tint), white when none."""
        for parent in Path(f).resolve().parents:
            t = runs.get(str(parent))
            if t:
                return t
        return "#FFFFFF"

    def _mark_folders(self):
        """Data folders: runs whose files are in the Samples list are ticked
        and shown in their own colour (their files in Samples share it), the
        rest are only available."""
        fl = getattr(self, "folder_list", None)
        if fl is None:
            return
        for i, p in enumerate(self._folder_paths):
            on = str(p.resolve()) in self.active_runs
            text = ("✓ " if on else "   ") + p.name
            if fl.get(i) != text:
                sel = fl.selection_includes(i)
                fl.delete(i)
                fl.insert(i, text)
                if sel:
                    fl.selection_set(i)
            fl.itemconfig(i, bg=self._run_tint(p) if on else "#FFFFFF",
                          fg="#1A1C22" if on else "#555B66")

    def open_selected_runs(self, _evt=None):
        """List the files of the runs selected in Data folders (Enter /
        List files).  Runs already listed stay listed."""
        paths = self._selected_folder_paths()
        if not paths:
            self.status_var.set("Select run(s) in Data folders first "
                                "(Ctrl/Shift-click for several)")
            return "break"
        new = [p for p in paths if str(p.resolve()) not in self.active_runs]
        for p in paths:
            self.active_runs.add(str(p.resolve()))
        self._after_runs_changed(opened=new)
        return "break"

    def _after_runs_changed(self, opened=()):
        self._mark_folders()
        self.refresh_file_list()
        if opened and self.files:
            # show the first well of the first newly opened run
            first = str(Path(opened[0]).resolve())
            for i, f in enumerate(self.files):
                if str(f.parent.resolve()) == first:
                    self.file_list.selection_clear(0, tk.END)
                    self.file_list.selection_set(i)
                    self.file_list.activate(i)
                    self.file_list.see(i)
                    self.on_file_select(None)
                    break
        else:
            self.redraw()
        n = len(self.active_runs)
        self.status_var.set(f"{len(self.files)} file(s) from {n} run(s) in the "
                            "Samples list" if n else
                            "Samples list is empty: double-click a run in Data "
                            "folders to list its files")

    def clear_file_list(self):
        """The broom: empty the Samples list (the runs stay in Data folders,
        ready to be opened again).  Files hidden one by one come back too."""
        self.active_runs.clear()
        self.excluded.clear()
        self.selected = []
        self.file_list.selection_clear(0, tk.END)
        self._after_runs_changed()

    def _pick_folders(self, done) -> None:
        """Pick one or more folders and call ``done(paths)`` (an empty list
        when cancelled).  Prefer zenity (a proper picker where you can
        Ctrl-click several folders); fall back to the Tk chooser.

        zenity runs beside the window, not in its place: the main window
        keeps drawing and answering while the picker is open, and quitting
        closes the picker too (it used to freeze the window, and a click on
        Quit waited and quit just after a folder was picked)."""
        start = str(self._folder_paths[-1].parent) if self._folder_paths else ""
        if shutil.which("zenity"):
            cmd = ["zenity", "--file-selection", "--directory", "--multiple",
                   "--separator=\n",
                   "--title=Add data folder(s): select a run, or Ctrl-click several"]
            if start:
                cmd.append(f"--filename={start}/")
            try:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                        stderr=subprocess.DEVNULL, text=True)
            except Exception:                              # noqa: BLE001
                proc = None
            if proc is not None:
                self._folder_picker = proc
                self.status_var.set("Add data folder: choose in the folder window "
                                    "(Cancel there to stop)")

                def poll():
                    if getattr(self, "_folder_picker", None) is not proc:
                        return                  # closed by quitting
                    if proc.poll() is None:
                        self._picker_job = self.after(150, poll)
                        return
                    self._folder_picker = self._picker_job = None
                    out = proc.communicate()[0] or ""
                    if proc.returncode != 0:            # Cancel or the window closed
                        out = ""
                    if not out:
                        self.status_var.set("Add data folder: cancelled")
                    done([Path(x) for x in out.splitlines() if x.strip()])
                self._picker_job = self.after(150, poll)
                return
        d = filedialog.askdirectory(parent=self,
                                    title="Select a folder with run folders "
                                          "(rsd / scf / ab1 / text)")
        done([Path(d)] if d else [])

    def _close_folder_picker(self) -> bool:
        """Close the Add data folder window if it is open; True if it was."""
        proc = getattr(self, "_folder_picker", None)
        self._folder_picker = None
        job = getattr(self, "_picker_job", None)
        if job is not None:
            try:
                self.after_cancel(job)
            except tk.TclError:
                pass
            self._picker_job = None
        if proc is None or proc.poll() is not None:
            return False
        try:
            proc.terminate()
            proc.wait(timeout=2)
        except Exception:                                  # noqa: BLE001
            try:
                proc.kill()
            except Exception:                              # noqa: BLE001
                pass
        return True

    def add_folder(self):
        # A folder that holds many runs (e.g. an OY collection) loads every
        # run; selecting a single run folder loads just that run. Several
        # folders can be picked at once.
        proc = getattr(self, "_folder_picker", None)
        if proc is not None and proc.poll() is None:
            self.status_var.set("The Add data folder window is already open: pick "
                                "a folder there, or Cancel it")
            self.bell()
            return
        self._pick_folders(self._add_picked_folders)

    def _setup_drop(self) -> bool:
        """Accept folders dropped from the file manager anywhere on the main
        window: they are added as with Add data folder.  Needs the optional
        tkinterdnd2 package (it carries the tkdnd extension for Linux,
        Windows and macOS); without it the window works as before, with no
        drag and drop.  LIMONCELLO_NO_DND=1 turns it off."""
        if os.environ.get("LIMONCELLO_NO_DND", "") == "1":
            return False
        try:
            # a system tkdnd (apt install tkdnd) first, else the copy that
            # comes with the tkinterdnd2 package
            try:
                self.tk.call("package", "require", "tkdnd")
            except tk.TclError:
                from tkinterdnd2 import TkinterDnD
                TkinterDnD.require(self)
            self.tk.call("tkdnd::drop_target", "register", self._w,
                         ("DND_Files",))
        except Exception:                                  # noqa: BLE001
            print("Drag and drop of folders is off: this Python has neither "
                  "tkinterdnd2 (pip install tkinterdnd2) nor tkdnd "
                  f"(apt install tkdnd). Python: {sys.executable}",
                  file=sys.stderr)
            return False
        # tkdnd fills in %D (the dropped paths, a Tcl list) itself
        self.tk.call("bind", self._w, "<<DropEnter>>",
                     self.register(self._on_drop_enter))
        self.tk.call("bind", self._w, "<<DropLeave>>",
                     self.register(self._on_drop_leave))
        self.tk.call("bind", self._w, "<<Drop>>",
                     self.register(self._on_drop) + " %D")
        return True

    def _on_drop_enter(self, *_):
        fl = getattr(self, "folder_list", None)
        if fl is not None and not hasattr(self, "_drop_old_bg"):
            self._drop_old_bg = fl.cget("bg")
            fl.configure(bg="#E3F0FF")
        self._drop_old_status = self.status_var.get()
        self.status_var.set("Drop run folders (or a folder of runs) to add them "
                            "to Data folders")
        return "copy"

    def _on_drop_leave(self, *_):
        fl = getattr(self, "folder_list", None)
        old = self.__dict__.pop("_drop_old_bg", None)
        if fl is not None and old is not None:
            fl.configure(bg=old)
        old_status = self.__dict__.pop("_drop_old_status", None)
        if old_status is not None:
            self.status_var.set(old_status)

    def _on_drop(self, data=""):
        """Folders dropped on the window: a run folder adds that run, a
        folder of runs adds every run in it (as Add data folder).  A dropped
        trace file adds the run folder it sits in."""
        self._on_drop_leave()
        roots: List[Path] = []
        for item in self.tk.splitlist(data):
            if item.startswith("file://"):              # some file managers
                from urllib.parse import unquote, urlparse
                item = unquote(urlparse(item).path)
            p = Path(item)
            if p.is_file():
                p = p.parent
            if p.is_dir() and p not in roots:
                roots.append(p)
        if roots:
            self._add_picked_folders(roots)
        else:
            self.status_var.set("Drop: nothing to add (drop run folders)")
        return "copy"

    def _add_picked_folders(self, roots):
        if not roots:
            return
        total_added = 0
        nofiles = []
        for root in roots:
            n_found, added = self._absorb_runs(root)
            total_added += added
            if n_found == 0:
                nofiles.append(root)
        self.refresh_file_list()
        if nofiles:
            messagebox.showwarning(
                "No trace files",
                "No trace files found under:\n"
                + "\n".join(str(p) for p in nofiles), parent=self)
        if total_added:
            self.status_var.set(
                f"Added {total_added} run folder(s) to Data folders — double-"
                "click a run (or select several and press Enter) to list its files")

    def _folder_tip_text(self) -> str:
        if not self._folder_paths:
            return ""
        i = self.folder_list.nearest(self.winfo_pointery() - self.folder_list.winfo_rooty())
        if not 0 <= i < len(self._folder_paths):
            return ""
        return str(self._folder_paths[i])

    def _on_folder_select(self, _evt=None):
        sel = self.folder_list.curselection()
        if sel:
            idx = sel[0]
            if 0 <= idx < len(self._folder_paths):
                p = self._folder_paths[idx]
                on = str(p.resolve()) in self.active_runs
                self.status_var.set(
                    f"Run {p.name} — " + ("listed; double-click to take its files "
                                          "out of the Samples list" if on else
                                          "double-click to list its files") +
                    f"   ({p})")

    def _on_folder_activate(self, event=None):
        """Double-click a run: list its files, or take them out of the
        Samples list again if they are there."""
        i = self.folder_list.nearest(event.y) if event is not None else None
        if i is None or not 0 <= i < len(self._folder_paths):
            return self.open_selected_runs()
        p = self._folder_paths[i]
        key = str(p.resolve())
        if key in self.active_runs:
            self.active_runs.discard(key)
            self._after_runs_changed()
        else:
            self.active_runs.add(key)
            self._after_runs_changed(opened=[p])
        return "break"

    def _selected_folder_paths(self) -> List[Path]:
        return [self._folder_paths[i] for i in self.folder_list.curselection()
                if 0 <= i < len(self._folder_paths)]

    def remove_folder(self):
        sel = list(self.folder_list.curselection())
        if not sel:
            self.status_var.set("Select a folder/run in the list above first")
            return
        removed = []
        for i in sorted(sel, reverse=True):
            if i < len(self._folder_paths):
                path = self._folder_paths.pop(i)
                self.folder_list.delete(i)
                removed.append(path)
                try:
                    self.folders.remove(path)
                except ValueError:
                    pass
        # any file-level hides under a removed run no longer apply
        for p in removed:
            rp = str(p.resolve())
            self.excluded = {e for e in self.excluded
                             if not e.startswith(rp + "/") and e != rp}
        gone = {str(p.resolve()) for p in removed}
        self.active_runs -= gone
        self.selected = [p for p in self.selected
                         if str(p.resolve()) not in gone]
        self.folder_list.selection_clear(0, tk.END)
        self.refresh_file_list()
        self.redraw()
        self.status_var.set(f"Removed {len(removed)} run folder(s)")

    def remove_samples(self):
        idxs = self.file_list.curselection()
        if not idxs:
            self.status_var.set("Select sample(s) in the list below first")
            return
        n = 0
        for i in idxs:
            if i < len(self.files):
                self.excluded.add(str(self.files[i].resolve()))
                n += 1
        self.file_list.selection_clear(0, tk.END)
        self.selected = []
        self.refresh_file_list()
        self.redraw()
        self.status_var.set(f"Removed {n} sample file(s) from the list")

    def show_hidden_samples(self):
        """Bring back the wells hidden with Hide selected / Delete; the runs
        listed stay as they are."""
        n = len(self.excluded)
        self.excluded.clear()
        self.refresh_file_list()
        self.status_var.set(f"Showing {n} hidden file(s) again" if n else "Nothing is hidden")

    def clear_folders(self, confirm: bool = False):
        if confirm and self._folder_paths and not self._confirm(
                "Clear folders",
                f"Remove all {len(self._folder_paths)} run folder(s) from the list?\n"
                "The files on disk and your marks are not touched."):
            return
        self.folders.clear()
        self._folder_paths.clear()
        self._session_missing = []
        self._session_missing_open = set()
        self._run_tints = {}                # colours start again from the first
        self.active_runs.clear()
        self.excluded.clear()
        self.selected = []
        self.folder_list.delete(0, tk.END)
        self.refresh_file_list()
        self.redraw()

    # ------------------------------------------------------------- session
    def _session_state(self) -> dict:
        """What reopens at the next start: every run folder in Data folders
        (also those not found this time, e.g. a disk not mounted), the runs
        opened into the Samples list, files hidden one by one, and the well
        on screen."""
        folders = [str(p) for p in self.folders]
        # a missing folder added again by hand is an ordinary one now
        self._session_missing = [m for m in self._session_missing if m not in folders]
        self._session_missing_open &= set(self._session_missing)
        folders += self._session_missing
        shown = str(self.selected[0]) if self.selected else ""
        return {"folders": folders,
                "open": sorted(self.active_runs | self._session_missing_open),
                "hidden": sorted(self.excluded),
                "shown": shown}

    def _save_session(self):
        """Save the session at once, on every change, so a crash or a power
        cut loses nothing of it.  Skipped when it has not changed."""
        if not self._session_on:
            return
        state = self._session_state()
        if state == self._session_last:
            return
        self._session_last = state
        try:
            prefs = mark_library.load_prefs()
            prefs["session"] = state
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass

    def _reopen_changed(self):
        try:
            prefs = mark_library.load_prefs()
            prefs["reopen_folders"] = bool(self.reopen_folders.get())
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass

    def restore_session(self):
        """Put back the Data folders, opened runs, hidden files and the well
        on screen of the last session (File > Reopen last folders at start),
        then keep saving the session as it changes.  Folders that are not
        there now are named in the status line and kept for the next start;
        File > Clear folders… forgets them."""
        state = mark_library.load_prefs().get("session") or {}
        if self.folders or not self.reopen_folders.get() or not state.get("folders"):
            self._session_on = True
            self._save_session()
            return
        opened = set(state.get("open") or [])
        known = set()
        for f in state.get("folders") or []:
            p = Path(f)
            try:
                ok = p.is_dir()
            except OSError:
                ok = False
            if not ok:
                if f not in self._session_missing:
                    self._session_missing.append(f)
                    if f in opened or str(p) in opened:
                        self._session_missing_open.add(f)
                continue
            key = str(p.resolve())
            if key in known:
                continue
            known.add(key)
            self.folders.append(p)
            self._folder_paths.append(p)
            self.folder_list.insert(tk.END, p.name)
            if key in opened or f in opened:
                self.active_runs.add(key)
        self.excluded = set(state.get("hidden") or [])
        self._mark_folders()
        self.refresh_file_list()
        shown = state.get("shown") or ""
        for i, f in enumerate(self.files):
            if str(f) == shown:
                self.file_list.selection_clear(0, tk.END)
                self.file_list.selection_set(i)
                self.file_list.activate(i)
                self.file_list.see(i)
                self.on_file_select(None)
                break
        msg = (f"Reopened the last session: {len(self.folders)} run folder(s), "
               f"{len(self.active_runs)} listed")
        if self._session_missing:
            msg += (f"; {len(self._session_missing)} not found (disk not mounted?), "
                    "kept for the next start: "
                    + ", ".join(Path(m).name for m in self._session_missing[:4])
                    + (" …" if len(self._session_missing) > 4 else ""))
        self.status_var.set(msg)
        self._session_on = True
        self._save_session()

    def _well_parts(self, name: str):
        m = WELL_RE.search(name)
        if not m:
            return "", 9999
        w = m.group(1).upper()
        letter = w[:1] if w[:1] in "ABCDEFGH" else "Z"
        nums = re.findall(r"\d+", w)
        num = int(nums[0]) if nums else 9999
        return letter, num

    def _sort_key(self, f: Path):
        letter, num = self._well_parts(f.stem)
        mode = self.sort_mode.get()
        if mode == "well_col":
            return (num, letter, f.parent.name, f.name)
        if mode == "well_row":
            return (letter, num, f.parent.name, f.name)
        if mode == "name":
            return (f.name.lower(), f.parent.name)
        return (f.parent.name, f.name)

    def refresh_file_list(self):
        # The Samples list holds the files of the runs opened from Data
        # folders (double-click / Enter / List files), not of every run added.
        folders = [p for p in self.folders if str(p.resolve()) in self.active_runs]
        files = [f for f in discover_files(folders)
                 if str(f.resolve()) not in self.excluded]
        filt = self.filter_var.get().strip().lower()
        if filt:
            files = [f for f in files
                     if filt in f.stem.lower()
                     or WELL_RE.search(f.stem) and filt in WELL_RE.search(f.stem).group(1).lower()
                     or filt in f.parent.name.lower()]
        self.files = sorted(files, key=self._sort_key)
        self.file_list.delete(0, tk.END)
        if self.files:
            self.file_list.insert(tk.END, *(f"{f.parent.name}/{f.name}"
                                            for f in self.files))
        colorize = len(self.files) <= 5000  # keep huge runs fast
        tints = {str(p.resolve()): self._run_tint(p) for p in folders}
        vis: dict = {}
        for i, f in enumerate(self.files):
            if colorize:
                ext = f.suffix.lower().lstrip(".")
                # the text says the file type, the row the run it is from
                self.file_list.itemconfig(i, fg=SRC_FG.get(ext, "#000"),
                                          bg=self._file_tint(f, tints))
            vis[str(f.resolve())] = i
        # keep a selection if possible
        sel_idxs = []
        for p in self.selected:
            i = vis.get(str(p.resolve()))
            if i is not None:
                sel_idxs.append(i)
        if sel_idxs:
            for i in sel_idxs:
                self.file_list.selection_set(i)
        exts = " ".join(sorted({f".{f.suffix.lower().lstrip('.')}" for f in self.files}))
        scope = f"{len(folders)} of {len(self.folders)} run folder(s)"
        if hasattr(self, "samples_label"):
            hidden = len(self.excluded)
            self.samples_label.configure(
                text=f"◧ Samples / files  ({len(self.files)})"
                     + (f"  · {hidden} hidden" if hidden else ""))
        btn = getattr(self, "_show_hidden_btn", None)
        if btn is not None:
            btn.configure(state=tk.NORMAL if self.excluded else tk.DISABLED)
        self.status_var.set(f"{len(self.files)} files ({exts or 'none'}) in {scope}"
                            + ("  [filtered]" if filt else ""))
        # The genotyping table shows the library's calls for the runs in
        # play, so refill it when that set of runs changes (a folder added at
        # start-up or later, or cleared) -- not on every filter keystroke.
        runs = frozenset(f.parent.name for f in self.files)
        if runs != getattr(self, "_geno_runs_shown", None):
            self._geno_runs_shown = runs
            self._plate_files_cache = {}        # folders changed: re-scan
            self._sync_geno_table()
            self._plate_map_refresh()
        self._save_session()

    def select_all_samples(self, _evt=None):
        """Select every sample in the list (Ctrl+A)."""
        n = self.file_list.size()
        if n:
            self.file_list.selection_set(0, tk.END)
            self.file_list.activate(0)
            self.on_file_select()
            self.status_var.set(f"Selected all {len(self.selected)} sample(s)")
        return "break"

    def _ctrl_a_anywhere(self, event):
        """Ctrl+A outside the sample list: select all samples, unless the
        focus is a text field (there Ctrl+A keeps its own meaning)."""
        w = event.widget
        if w is self.file_list:
            return None                    # its own binding has handled it
        try:
            cls = w.winfo_class()
        except Exception:                                  # noqa: BLE001
            return None
        if cls in ("Entry", "TEntry", "Text", "Spinbox", "TSpinbox",
                   "TCombobox", "Listbox"):
            return None
        try:
            if w.winfo_toplevel() is not self:
                return None                # a dialog, not the main window
        except Exception:                                  # noqa: BLE001
            return None
        return self.select_all_samples()

    def on_file_select(self, _evt=None):
        idxs = self.file_list.curselection()
        self.selected = [self.files[i] for i in idxs if i < len(self.files)]
        if self.selected:
            self.cycle_pos = 0  # manual selection resets any tour position
        # Ctrl/Shift-click: exactly the files picked (A01, B03, G05, H12 ...),
        # one graph each; a plain click starts a run of files instead
        self._hand_picked = getattr(self, "_list_click", "plain") == "pick"
        self._list_click = "plain"
        if self._hand_picked and self.selected:
            if self.overlay_runs.get():
                n = len({(self._plate_of(p), self._well_label(p)) for p in self.selected})
            else:
                n = len(self.selected)
            self.n_graphs.set(max(1, min(MAX_GRAPHS, n)))
        self._save_session()
        self.redraw()

    # ------------------------------------------------------------------ page
    def _current_page_start(self) -> int:
        if self.selected:
            key = str(self.selected[0].resolve())
            for i, p in enumerate(self.files):
                if str(p.resolve()) == key:
                    return i
        return self.cycle_pos

    def _page_by(self, delta: int, defer: bool = False):
        """Manual paging: advance/retreat the selection window by n graphs."""
        m = len(self.files)
        if m == 0:
            return
        n = self._graph_count()
        if self.overlay_runs.get() and not getattr(self, "genotyping_active", False):
            idxs = self._overlay_page(delta, n)
        elif m <= n:
            idxs = list(range(m))
        else:
            start = self._current_page_start() + delta * n
            if start >= m:
                start = 0
            elif start < 0:
                start = m - n
            if start + n > m:
                start = m - n
            idxs = list(range(start, start + n))
        self.cycle_pos = idxs[0] if idxs else 0
        self._hand_picked = False
        self.selected = [self.files[i] for i in idxs]
        self._save_session()
        self.file_list.selection_clear(0, tk.END)
        for i in idxs:
            self.file_list.selection_set(i)
        if idxs:
            self.file_list.see(idxs[-1])
        if idxs:
            self.status_var.set("Page: " + "  ".join(
                f"{p.parent.name}/{p.name}" for p in self.selected))
        if defer:
            self._request_redraw()
        else:
            self.redraw()

    def _request_redraw(self):
        """Redraw once the queued events are handled.  A held ↓ sends a key
        repeat every ~30 ms while a page takes far longer to draw: each
        repeat only moves the selection, and the graphs are drawn once for
        where the paging ends instead of once per key."""
        if getattr(self, "_redraw_job", None) is not None:
            return
        def run():
            self._redraw_job = None
            self.redraw()
        self._redraw_job = self.after_idle(run)

    def _overlay_page(self, delta, n):
        """List indices of the next/previous n wells (every run of each), for
        paging while "Overlay runs" draws one graph per well of a plate."""
        m = len(self.files)
        key = lambda i: (self._plate_of(self.files[i]), self._well_label(self.files[i]))
        byp = {str(p.resolve()): i for i, p in enumerate(self.files)}
        shown = sorted(byp[str(p.resolve())] for p in (self.selected or [])
                       if str(p.resolve()) in byp)
        if delta > 0:
            start = (shown[-1] + 1) if shown else 0
            if start >= m:
                start = 0
        else:
            j = (shown[0] - 1) if shown else m - 1
            if j < 0:
                j = m - 1
            wells = []
            while j >= 0:
                w = key(j)
                if w not in wells:
                    if len(wells) == n:
                        break
                    wells.append(w)
                j -= 1
            start = j + 1
        idxs, wells = [], []
        for i in range(start, m):
            w = key(i)
            if w not in wells:
                if len(wells) == n:
                    break
                wells.append(w)
            idxs.append(i)
        return idxs

    def _page_key(self, event):
        if int(getattr(event, "state", 0) or 0) & 0x0008:     # Alt: alignment nudge
            return None
        keys = event.keysym
        if keys in ("Down", "Right", "Page_Down"):
            self._page_by(1, defer=True)
        else:
            self._page_by(-1, defer=True)
        return "break"

    TEXT_CLASSES = ("Entry", "TEntry", "Text", "Spinbox", "TSpinbox",
                    "Combobox", "TCombobox")

    def _typing(self):
        """True while the keyboard focus is in a text field."""
        try:
            w = self.focus_get()
        except (tk.TclError, KeyError):
            return False
        return w is not None and w.winfo_class() in self.TEXT_CLASSES

    def _dialog_of(self, event):
        """The dialog window *event* happened in, or None for the main
        window, menus, tooltips, combobox lists and message boxes."""
        try:
            top = event.widget.winfo_toplevel()
            if top is self or top.winfo_class() != "Toplevel":
                return None
            if top.wm_overrideredirect() or top.state() == "withdrawn":
                return None
            return top
        except (tk.TclError, AttributeError, KeyError):
            return None

    def _dialog_close_key(self, event):
        """Esc / Ctrl+W in a dialog: close it the way its own close button
        (or the window's X) does, so dialogs that only hide stay reusable."""
        top = self._dialog_of(event)
        if top is None:
            return None
        if event.keysym == "Escape" and getattr(event.widget, "winfo_class", lambda: "")() \
                in ("TCombobox", "Combobox"):
            return None                               # Esc closes its list first
        try:
            cmd = top.protocol("WM_DELETE_WINDOW")
            if cmd:
                top.tk.eval(cmd)
            else:
                top.destroy()
        except tk.TclError:
            pass
        return "break"

    def _dialog_help_key(self, event):
        if self._dialog_of(event) is None:
            return None
        self.show_help()
        return "break"

    def _space_key(self, event=None):
        """Space starts / stops the auto-tour anywhere in the main window --
        not in a text field, and not on a button, where Space presses it."""
        try:
            w = self.focus_get()
            cls = w.winfo_class() if w is not None else ""
        except (tk.TclError, KeyError):
            cls = ""
        if cls in self.TEXT_CLASSES or cls in (
                "Button", "TButton", "Checkbutton", "TCheckbutton", "Radiobutton",
                "TRadiobutton", "Menubutton", "TMenubutton"):
            return None
        self.toggle_tour()
        return "break"

    def _page_key_root(self, event):
        if int(getattr(event, "state", 0) or 0) & 0x0008:     # Alt: alignment nudge
            return None
        keys = event.keysym
        if keys not in ("Down", "Up", "Left", "Right", "Page_Down", "Page_Up"):
            return None
        w = self.focus_get()
        cls = w.winfo_class() if w is not None else ""
        # A text field owns all four arrows: they move the caret, not the page.
        if cls in ("Entry", "TEntry", "Text", "Spinbox", "TSpinbox",
                   "Combobox", "TCombobox"):
            return None
        # Everything else -- the file list, a graph canvas, and the pick and
        # result tables -- pages the graphs.  The tables are the point: while
        # picking, the pick table holds focus, and its own Up/Down binding ate
        # the key before this toplevel one ever saw it, so the arrows felt dead
        # exactly where the operator was working.
        if keys in ("Down", "Right", "Page_Down"):
            self._page_by(1, defer=True)
        else:
            self._page_by(-1, defer=True)
        return None

    # ------------------------------------------------------------------ tour
    def _sync_current_btn(self):
        self.cur_btn_on = self.show_current.get()
        if getattr(self, "_cur_btn", None) is not None:
            if self.cur_btn_on:
                self._cur_btn.configure(bg="#DFF6DC", activebackground="#DFF6DC",
                                        fg="#14532D")
            else:
                self._cur_btn.configure(bg="#F2F4F7", activebackground="#F2F4F7",
                                        fg="#777777")

    def toggle_tour(self):
        self.touring = not self.touring
        btn = getattr(self, "_tour_btn", None)
        if btn is not None:
            btn.config(text="■ Stop" if self.touring else "▶ Tour")
        if self.touring:
            self.cycle_pos = 0
            self._tour_tick()
        else:
            if self._tour_job:
                self.after_cancel(self._tour_job)
                self._tour_job = None

    def _tour_tick(self):
        if not self.touring:
            return
        m = len(self.files)
        if m == 0:
            self.toggle_tour()
            return
        n = self._graph_count()
        paths = [self.files[(self.cycle_pos + i) % m] for i in range(n)]
        self.selected = paths[:n]
        idxs = []
        byp = {str(p.resolve()): i for i, p in enumerate(self.files)}
        for p in paths:
            i = byp.get(str(p.resolve()))
            if i is not None:
                idxs.append(i)
        self.file_list.selection_clear(0, tk.END)
        for i in idxs:
            self.file_list.selection_set(i)
        if idxs:
            self.file_list.see(idxs[-1])
        self.cycle_pos = (self.cycle_pos + n) % m
        self.redraw()
        self._tour_job = self.after(max(300, self.cycle_ms.get()), self._tour_tick)

    # ------------------------------------------------------------------ analysis
    def _settings_from_ui(self) -> AnalysisSettings:
        s = AnalysisSettings(
            basecaller=self.basecaller.get(),
            base_order=self.base_order_var.get(),
            baseline_window=int(self.bl_win.get()),
            spectral_enable=self.spec_en.get(),
            position_adaptive_spectral=self.spec_adapt.get(),
            mobility_enable=self.mob_en.get(),
            use_gaussian_reconstruction=self.gauss_en.get(),
            gaussian_recon_segment_size=int(self.gauss_seg.get()),
            gaussian_recon_noise_reg=float(self.gauss_reg.get()),
            channel_peak_bonus=float(self.bonus.get()),
            pullback_weight=float(self.pullback.get()),
            ema_alpha=float(self.ema.get()),
            window_frac_lo=float(self.wlo.get()),
            window_frac_hi=float(self.whi.get()),
            view_mode=self.view_mode.get(),
            baseline_correct=bool(self.baseline_corr.get()),
            baseline_correct_window=self._baseline_window(),
            display_smooth=bool(self.smooth_on.get()),
            display_smooth_method=self.smooth_method.get(),
            display_smooth_window=int(self.smooth_window.get()),
            signal_start=int(self.scan_start.get()),
            signal_end=int(self.scan_end.get()),
        )
        return s

    def apply_knobs_redraw(self):
        self.settings = self._settings_from_ui()
        # re-load docs so the dye order / base_order takes effect on fresh loads
        self._refresh_channel_buttons()
        self.redraw()

    def _ensure_doc(self, path: Path) -> TraceDocument:
        key = str(path.resolve())
        if key not in self.docs:
            prev_status = self.status_var.get()
            self.status_var.set(f"Loading {path.name}…")
            self.update_idletasks()
            try:
                order, src = self._order_for(path)
                doc = load_trace(path, base_order=order)
                declared = declared_dye_order(getattr(doc, "footer_fields", None))
                if src == "default" and declared and declared != order:
                    # The file says how its channels are dyed; believe it
                    # over the general setting (a run-specific choice still
                    # wins -- see Comments ▸ Dye order of this run…).
                    order, src = declared, "file"
                    doc = load_trace(path, base_order=order)
                elif src == "default" and declared:
                    src = "file"
                doc.dye_order = order
                doc.dye_order_source = src
                self.docs[key] = doc
                self._restore_alignment(path)
                if self.status_var.get().startswith("Loading "):
                    self.status_var.set(prev_status)
            except RuntimeError as e:
                messagebox.showerror("Load error", f"{path.name}:\n{e}")
                raise
            if len(self.docs) > DOC_CACHE_MAX:
                sel = {str(p.resolve()) for p in self.selected}
                for k in list(self.docs):
                    if k not in sel:
                        del self.docs[k]
                        if len(self.docs) <= DOC_CACHE_MAX:
                            break
        return self.docs[key]

    def basecall_selected(self):
        if not self.selected:
            messagebox.showinfo("Base-call", "Select one or more wells in the list.")
            return
        if self._busy:
            return
        self._busy = True
        self._cancel = False
        self.settings = self._settings_from_ui()
        total = len(self.selected)
        done = 0
        try:
            for path in self.selected:
                if self._cancel or not self.winfo_exists():
                    break
                try:
                    doc = self._ensure_doc(path)
                except Exception:
                    break
                try:
                    if doc.source == "rsd":
                        self.status_var.set(f"Base calling {done + 1}/{total}: "
                                            f"{path.name} ({self.settings.basecaller})…")
                        run_basecall(doc, self._settings_for(doc, self.settings))
                    else:
                        self.status_var.set(f"{path.name}: no {self.basecaller.get()} "
                                            f"params for {doc.source} files — "
                                            f"showing container bases")
                except Exception as e:
                    messagebox.showerror("Base-call error", f"{path.name}:\n{e}")
                    break
                done += 1
                # keep the window (and the whole desktop) responsive on big jobs
                if total > 50 or done % 10 == 0:
                    if self.winfo_exists():
                        self.update()
            if self.winfo_exists():
                self.status_var.set(
                    f"Cancelled after {done} well(s)" if self._cancel
                    else f"Base-called {total} well(s)")
                self.redraw()
                self._show_sequence()
        finally:
            self._busy = False

    def basecall_all(self):
        if not self.files:
            return
        n = len(self.files)
        if n > 96 and not messagebox.askyesno(
                "Base-call all",
                f"Base-call all {n} wells?\n\nThis runs for a long time and uses "
                "a lot of CPU/memory. You can press Esc to cancel.", parent=self):
            return
        self.selected = list(self.files)
        self.basecall_selected()

    def clear_basecalls(self):
        """Undo a base call: drop sequence/peaks/qualities so a run that was
        mistakenly call-ed (e.g. genotyping/fragment data) shows clean traces
        again.  Only the in-memory documents are touched; data files stay
        as they are."""
        if not self.selected:
            messagebox.showinfo("Clear base calls",
                                "Select one or more wells in the list first.")
            return
        cleared = 0
        for path in self.selected:
            doc = self.docs.get(str(path.resolve()))
            if doc is not None and doc.sequence:
                doc.sequence = ""
                doc.peak_positions = []
                doc.qualities = []
                doc.processed = None
                doc.settings_used = None
                cleared += 1
        self.status_var.set(
            f"Cleared base calls for {cleared} well(s)" if cleared
            else "No base calls to clear on the selected wells")
        self.redraw()
        self._show_sequence()

    def toggle_genotyping_picking(self):
        """Main-window manual peak picking: the viewer stays exactly as it is
        (zoom bars, µA, Channels), but clicks on a subplot pick peaks for that
        well and the sequence pane shows the picked-peaks table instead.
        Calling it again (or Exit peak picking) returns to the viewer."""
        if self.genotyping_active and not self.area_mode:
            self.exit_genotyping_picking()
            return
        self.enter_genotyping_picking()

    def enter_genotyping_picking(self):
        if not self.selected:
            messagebox.showinfo("Genotyping",
                                "Select the wells to genotype in the list first.")
            return
        if self.genotyping_active:
            self.exit_genotyping_picking()     # switching between the two modes
        self.area_mode = False
        self._mode_pick.set(True)
        self._mode_area.set(False)
        self._build_pick_table()
        self._pick_cid = self.canvas.mpl_connect("button_press_event",
                                                 self._on_gen_pick)
        self._gen_motion_cid = self.canvas.mpl_connect(
            "motion_notify_event", self._on_gen_motion)
        self.genotyping_active = True
        self._below_refresh()          # the pick table takes the slot
        self.status_var.set("Manual peak picking — click each peak you want "
                            "(Ctrl+drag zooms), page on with ↓ / ↑ and pick the "
                            "next wells. R+click (or right-click ▸ Remove) removes a pick; Esc leaves.")
        self.redraw()

    def toggle_area_picking(self):
        """Drag-to-measure, in the same window and the same mode plumbing as
        manual peak picking.  Holding the left button and dragging between two
        points measures the area above the straight line between them, so there
        is no second window to keep in sync with this one."""
        if self.genotyping_active and self.area_mode:
            self.exit_genotyping_picking()
            return
        self.enter_area_picking()

    def enter_area_picking(self):
        if not self.selected:
            messagebox.showinfo("Area measure",
                                "Select the wells to measure in the list first.")
            return
        if self.genotyping_active:
            self.exit_genotyping_picking()
        self.area_mode = True
        self._mode_area.set(True)
        self._mode_pick.set(False)
        self._build_pick_table(area=True)
        self._pick_cid = self.canvas.mpl_connect("button_press_event",
                                                 self._on_gen_pick)
        self._gen_motion_cid = self.canvas.mpl_connect(
            "motion_notify_event", self._on_gen_motion)
        self._area_release_cid = self.canvas.mpl_connect(
            "button_release_event", self._on_area_release)
        self.genotyping_active = True
        self._below_refresh()          # the area table takes the slot
        self.status_var.set("Drag to measure — hold the left button and drag "
                            "between the two points the baseline should pass "
                            "through, then release. Drag right-to-left works "
                            "too; page the batch as usual.")
        self.redraw()

    def exit_genotyping_picking(self):
        if not self.genotyping_active:
            return
        for attr in ("_pick_cid", "_gen_motion_cid", "_area_release_cid"):
            cid = getattr(self, attr, None)
            if cid is not None:
                try:
                    self.canvas.mpl_disconnect(cid)
                except Exception:
                    pass
                setattr(self, attr, None)
        self._gen_cursors = []
        self._area_cursors = []
        self._area_drag = None
        if self.pick_table is not None:
            try:
                self.pick_table.destroy()
            except Exception:
                pass
            self.pick_table = None
            self.pick_tree = None
        self.genotyping_active = False
        self.area_mode = False
        self._mode_pick.set(False)
        self._mode_area.set(False)
        self._below_refresh()          # hand the slot back to the table/sequence
        self.status_var.set("Back to the trace viewer.")
        self.redraw()

    def _build_pick_table(self, area=False):
        if self.pick_table is not None:
            # rebuilds used to leave the previous table packed below the new
            # one, so every mark-all or semi-automatic pass stacked a second
            # copy of the table into the window
            try:
                self.pick_table.destroy()
            except Exception:
                pass
            self.pick_table = None
            self.pick_tree = None
        tblf = ttk.Frame(self.below)
        tblf.pack(fill=tk.BOTH, expand=True, padx=4, pady=2)
        if area:
            cols = ("run", "well", "ch", "start", "stop", "mid", "h V", "area")
            widths = {"run": 90, "well": 58, "ch": 34, "start": 48, "stop": 48,
                      "mid": 50, "h V": 62, "area": 64}
            left_anchor = ("run", "well")
            stretch = ("run", "well")
        else:
            cols = ("well", "scan", "duplex", "ch", "kind", "h V", "area",
                    "frac", "MF", "call")
            widths = {"well": 60, "scan": 54, "duplex": 58, "ch": 34,
                      "kind": 62, "h V": 66, "area": 66, "frac": 50,
                      "MF": 52, "call": 110}
            left_anchor = ("well", "kind", "call")
            stretch = ("scan", "kind", "call")
        self.pick_tree = ttk.Treeview(tblf, columns=cols, show="headings",
                                      height=4)
        for c in cols:
            self.pick_tree.heading(c, text=c)
            self.pick_tree.column(c, width=widths[c],
                                  anchor="w" if c in left_anchor else "e",
                                  stretch=(c in stretch))
        _scrolled(tblf, self.pick_tree)
        # The pick table takes focus when the operator clicks a peak; give it
        # the same arrow paging as the file list so the arrows keep working.
        for seq in ("<Up>", "<Down>", "<Left>", "<Right>",
                    "<Page_Up>", "<Page_Down>"):
            self.pick_tree.bind(seq, self._page_key)
        self.pick_table = tblf

    def _ensure_area_picker(self, path):
        """One DragAreaPicker per displayed well, built on first use."""
        from genotyping import DragAreaPicker
        key = str(path.resolve())
        pk = self._area_pickers.get(key)
        if pk is None:
            doc = self._ensure_doc(path)
            col2chan = self._col_to_chan(self._doc_order(doc))
            pk = DragAreaPicker(doc, path, colors=self._theme_colors(),
                                base_order=self._doc_order(doc),
                                theme_mode=self._theme_mode(),
                                show=lambda c: self.chan_show[
                                    col2chan.get(c, c)].get(),
                                run_name=path.parent.name,
                                trace=lambda d=doc: self._drag_trace(d))
            self._area_pickers[key] = pk
        return pk

    def _run_orders(self):
        """Dye orders chosen per run (folder name -> order), from the prefs."""
        cache = getattr(self, "_run_orders_cache", None)
        if cache is None:
            try:
                cache = dict(mark_library.load_prefs().get("run_dye_orders", {}))
            except Exception:                              # noqa: BLE001
                cache = {}
            self._run_orders_cache = cache
        return cache

    def _order_for(self, path):
        """(dye order, where it came from) for the run *path* belongs to.

        "run": chosen for this run; "default": the general setting.  _ensure_doc
        upgrades "default" to the order the file declares, when it declares one.
        """
        run = Path(path).parent.name
        chosen = self._run_orders().get(run)
        if chosen:
            return chosen.upper(), "run"
        return (self.base_order_var.get() or "ACTG").upper(), "default"

    def _doc_order(self, doc):
        return (getattr(doc, "dye_order", None) or self.base_order_var.get()
                or "ACTG").upper()

    def _settings_for(self, doc, settings):
        """*settings* with the dye order of *doc*'s own run."""
        import dataclasses
        order = self._doc_order(doc)
        if (settings.base_order or "").upper() == order:
            return settings
        return dataclasses.replace(settings, base_order=order)

    def _display_order(self):
        """The order the channel bar is labelled with: the first well on
        screen, else the general setting."""
        for p in self._shown_files(self._graph_count()):
            doc = self.docs.get(str(Path(p).resolve()))
            if doc is not None:
                return self._doc_order(doc)
        return (self.base_order_var.get() or "ACTG").upper()

    def set_run_dye_order(self):
        """Comments ▸ Dye order of this run…: fix the order for one run."""
        paths = list(self.selected or [])
        if not paths:
            messagebox.showinfo("Dye order of this run", "Select a well of the run first.")
            return
        run = Path(paths[0]).parent.name
        doc = self.docs.get(str(Path(paths[0]).resolve()))
        declared = declared_dye_order(getattr(doc, "footer_fields", None)) if doc else ""
        win = tk.Toplevel(self)
        win.title("Dye order of this run")
        win.transient(self)
        body = ttk.Frame(win, padding=12)
        body.pack(fill=tk.BOTH, expand=True)
        ttk.Label(body, text=f"Run: {run}", font="LimBold").pack(anchor=tk.W)
        ttk.Label(body, wraplength=360, justify=tk.LEFT, text=(
            (f"The file declares {declared}." if declared else
             "The file does not declare a dye order (normal for genotyping runs).")
            + f"\nGeneral setting: {(self.base_order_var.get() or 'ACTG').upper()}."
        )).pack(anchor=tk.W, pady=(4, 8))
        choices = ["Automatic (file, else general setting)", "ACTG", "TGCA", "GATC", "CTAG"]
        cur = self._run_orders().get(run)
        var = tk.StringVar(value=cur if cur in choices else choices[0])
        ttk.Combobox(body, textvariable=var, values=choices, state="readonly",
                     width=36).pack(anchor=tk.W)

        def save():
            v = var.get()
            orders = self._run_orders()
            if v == choices[0]:
                orders.pop(run, None)
            else:
                orders[run] = v
            try:
                prefs = mark_library.load_prefs()
                prefs["run_dye_orders"] = dict(orders)
                mark_library.save_prefs(prefs)
            except Exception:                              # noqa: BLE001
                pass
            # drop this run's traces (and its pickers, unless they hold picks)
            for key in [k for k in self.docs if Path(k).parent.name == run]:
                self.docs.pop(key, None)
            for store in (self._gen_pickers, self._area_pickers):
                for key in [k for k, pk in store.items()
                            if Path(k).parent.name == run and not getattr(pk, "records", None)]:
                    store.pop(key, None)
            win.destroy()
            self.redraw()
            self.status_var.set(f"{run}: dye order {v}")
        btns = ttk.Frame(body)
        btns.pack(fill=tk.X, pady=(10, 0))
        ttk.Button(btns, text="Cancel", command=win.destroy).pack(side=tk.RIGHT)
        ttk.Button(btns, text="Save", command=save).pack(side=tk.RIGHT, padx=6)
        self._grab_soon(win)

    def _gen_paths(self):
        return [Path(p) for p in self._shown_files(self._graph_count())]

    def _ensure_picker(self, path):
        from genotyping import PeakPicker
        key = str(path.resolve())
        pk = self._gen_pickers.get(key)
        if pk is None:
            doc = self._ensure_doc(path)
            # the picker is handed acgt columns, the checkboxes are indexed by
            # physical channel -- translate, or a non-ACTG run hides one trace
            # and picks from another
            col2chan = self._col_to_chan(self._doc_order(doc))
            pk = PeakPicker(doc, path, colors=self._theme_colors(),
                            base_order=self._doc_order(doc),
                            theme_mode=self._theme_mode(),
                            show=lambda c: self.chan_show[
                                col2chan.get(c, c)].get(),
                            include_sh=self._gen_sh.get(),
                            show_d2=self._gen_d2.get())
            self._gen_pickers[key] = pk
            self._library_apply(path, pk)
        return pk

    def _library_wells(self, run):
        """One run's saved entries: read from disk the first time they are
        wanted, kept in memory after that."""
        wells = self._library_cache.get(run)
        if wells is None:
            wells = mark_library.load_run(run)
            self._library_cache[run] = wells
        return wells

    def _library_apply(self, path, pk):
        """Hand a picker back the marks this well was saved with, so a restart
        does not cost the operator the plate they already marked.  A library
        problem must never stop a well from opening."""
        try:
            entry = self._library_wells(path.parent.name).get(path.stem)
            if entry:
                mark_library.apply_picker(pk, entry, default_col=self._is_col(path))
        except Exception:
            pass

    def _is_col(self, path=None):
        """The ACGT column the internal standard lives on (in *path*'s run),
        or None if the settings are not readable yet."""
        try:
            import genotyping
            order = (self._order_for(path)[0] if path is not None
                     else self.base_order_var.get())
            doc = self.docs.get(str(Path(path).resolve())) if path is not None else None
            if doc is not None:
                order = self._doc_order(doc)
            return genotyping.acgt_index_for_channel(
                order, int(self._auto_is_channel.get()))
        except Exception:                              # noqa: BLE001
            return None

    def _library_store(self, *pairs):
        """Save marked wells, one file write per run.

        Only wells that carry a standard are stored: peaks picked but not yet
        marked a standard stay in the session, because the library is a record
        of answers, not of half-finished clicks.
        """
        dirty = {}
        items = []
        # Accept either (path, pk, ...) flat or ((path, pk), ...) tuples
        if len(pairs) == 2 and not isinstance(pairs[0], tuple):
            items = [(pairs[0], pairs[1])]
        else:
            for p in pairs:
                if isinstance(p, tuple) and len(p) >= 2:
                    items.append((p[0], p[1]))
                # else skip malformed
        for path, pk in items:
            if not pk.std:
                continue
            run = Path(path).parent.name
            wells = self._library_wells(run)
            entry = dict(wells.get(Path(path).stem) or {})
            entry.update(mark_library.entry_from_picker(pk))
            wells[Path(path).stem] = entry
            dirty[run] = wells
        for run, wells in dirty.items():
            try:
                mark_library.save_run(run, wells)
            except Exception as exc:                      # noqa: BLE001
                # A lost write means the operator's marks vanish on restart
                # and nothing on screen says so, so it goes to the log.
                print(f"library: could not save {run}: {exc}", file=sys.stderr)

    def _library_store_results(self, rows, label_source="engine"):
        """Save what auto-genotype measured and called for each well -- the
        labelled half of the machine-learning export.  ``label_source`` says
        whose call it is, so an operator's correction is never confused with
        the engine's guess."""
        dirty = {}
        for row in rows:
            run, well = row.get("run"), row.get("well")
            if not run or not well:
                continue
            wells = self._library_wells(run)
            entry = dict(wells.get(well) or {})
            entry.update(mark_library.entry_from_row(row, label_source))
            wells[well] = entry
            dirty[run] = wells
        for run, wells in dirty.items():
            try:
                mark_library.save_run(run, wells)
            except Exception as exc:                      # noqa: BLE001
                # A lost write means the operator's marks vanish on restart
                # and nothing on screen says so, so it goes to the log.
                print(f"library: could not save {run}: {exc}", file=sys.stderr)

    def _gen_axes_hit(self, event):
        """Resolve a mouse event to (index, trace axes, scan, volts).

        matplotlib reports ``event.inaxes`` as the last axes sharing the hit
        point, which is the uA twin when the current overlay is on -- so the
        event's own ``ydata`` would be microamps, not volts.  When display
        coords are available, match against the stacked trace axes and invert
        that axes' own transform instead.  Synthetic events (tests) without
        display coords fall back to the ``inaxes`` identity."""
        ex = getattr(event, "x", None)
        ey = getattr(event, "y", None)
        x = getattr(event, "xdata", None)
        y = getattr(event, "ydata", None)
        ax = None
        if ex is not None and ey is not None:
            for i, candidate in enumerate(self._plot_axes):
                try:
                    inside = candidate.get_window_extent().contains(ex, ey)
                except Exception:
                    inside = False
                if inside:
                    ax = candidate
                    try:
                        x, y = ax.transData.inverted().transform((ex, ey))
                    except Exception:
                        return None
                    break
            if ax is None:
                return None
        else:
            try:
                i = self._plot_axes.index(event.inaxes)
            except (ValueError, AttributeError):
                return None
            ax = self._plot_axes[i]
        if x is None or y is None:
            return None
        try:
            if not (np.isfinite(x) and np.isfinite(y)):
                return None
        except TypeError:
            return None
        return i, ax, x, y

    def _on_remove_key(self, _event=None):
        """R held: arm remove-on-click, unless a text field has focus."""
        w = self.focus_get()
        cls = w.winfo_class() if w is not None else ""
        if cls in ("Entry", "TEntry", "Text", "Spinbox", "TSpinbox",
                   "Combobox", "TCombobox"):
            return None
        self._remove_mod = True
        if getattr(self, "genotyping_active", False) and not self.area_mode:
            self.status_var.set("Remove: click a picked peak to delete it (with "
                                "its +A tag). Release R to go back to picking.")
        return None

    def _on_remove_release(self, _event=None):
        self._remove_mod = False
        return None

    def _on_gen_pick(self, event):
        if not self.genotyping_active:
            return
        if event.inaxes is None or event.xdata is None:
            return
        if getattr(event, "button", 1) != 1:
            return
        ctrl, shift = _event_mods(event)
        if ctrl or shift:
            return              # Ctrl+drag zooms, Shift+drag slides the graph
        hit = self._gen_axes_hit(event)
        if hit is None:
            return
        i, _ax, xs, vs = hit
        if not (0 <= i < len(self._gen_paths())):
            return
        if self.area_mode:
            # arm a span on this subplot; _on_area_release commits it
            self._area_drag = {"i": i, "start": int(round(xs)),
                               "stop": int(round(xs))}
            return
        self._gen_pick_at(i, xs, vs, remove=getattr(self, "_remove_mod", False))

    def _gen_pick_at(self, i, xs, vs, remove=False):
        """Pick (or with *remove*, take out) the peak at scan *xs*, height
        *vs* of graph *i*: the left click, hold-R click and the graph menu."""
        paths = self._gen_paths()
        if not (0 <= i < len(paths)):
            return
        path = paths[i]
        try:
            pk = self._ensure_picker(path)
        except Exception as e:
            self.status_var.set(f"Could not load {path.name}: {e}")
            return
        if remove:
            gone = pk.remove_at(xs, col=self._gen_lock_col(), vol=vs)
            if gone is None:
                self.status_var.set(f"No picked peak near that scan on "
                                    f"{path.name} — click closer to a mark.")
                return
            self._gen_active_path = path
            self._library_store(path, pk)
            self.status_var.set(
                f"{path.parent.name}/{path.name} · well {pk.doc.well}: "
                f"removed peak scan {gone['scan']} · {gone['base']}. "
                "Pick the correct peak, then Mark standard in shown wells.")
            self.redraw()
            self._sync_pick_table()
            return
        rec = pk.pick(xs, vol=vs, only_col=self._gen_lock_col())
        if rec is None:
            if getattr(pk, "_reject", None) == "area":
                self.status_var.set(f"That area is already picked on {path.name} "
                                    "— undo it first to pick it again.")
            else:
                self.status_var.set(f"No peak found near that scan on {path.name} — "
                                    "try again closer to a hump.")
            return
        self._gen_active_path = path
        self.status_var.set(f"{path.parent.name}/{path.name} · well {pk.doc.well}: "
                            f"peak scan {rec['scan']} · {rec['base']} "
                            f"height {rec['height']:.3f} V")
        self.redraw()
        self._sync_pick_table()

    def _make_area_markers(self, ax):
        """Live preview artists for the span being dragged on one subplot.

        Persistent artists updated with set_data/set_xdata rather than a full
        figure rebuild, because this runs on every motion event and a redraw of
        eight stacked traces would stutter badly.
        """
        line = ax.plot([], [], color="#B00020", lw=1.2, ls="--", alpha=0.9,
                       zorder=23, visible=False)[0]
        left = ax.axvline(0, color="#B00020", lw=0.7, ls=":", alpha=0.7,
                          zorder=23, visible=False)
        right = ax.axvline(0, color="#B00020", lw=0.7, ls=":", alpha=0.7,
                           zorder=23, visible=False)
        ann = ax.annotate("", xy=(0.5, 0.90), xycoords="axes fraction",
                          ha="center", va="top", fontsize=pt(7), color="#111",
                          zorder=25, visible=False,
                          bbox=dict(boxstyle="round,pad=0.3", fc="#FFF9C4",
                                    ec="#999", lw=0.6, alpha=0.9))
        return (ax, line, left, right, ann)

    def _area_preview(self, event):
        """Follow the pointer with the dashed baseline and a live area readout."""
        from genotyping import DRAG_MIN_SPAN, region_area
        drag = self._area_drag
        if drag is None or not self._area_cursors:
            return
        if getattr(event, "xdata", None) is None:
            return
        drag["stop"] = int(round(event.xdata))
        i = drag["i"]
        if not (0 <= i < len(self._area_cursors)):
            return
        ax, line, left, right, ann = self._area_cursors[i]
        a, b = sorted((drag["start"], drag["stop"]))
        for art in self._area_cursors:
            for k in art[1:]:
                k.set_visible(False)
        if b - a < DRAG_MIN_SPAN:
            self.canvas.draw_idle()
            return
        paths = self._gen_paths()
        if not (0 <= i < len(paths)):
            return
        try:
            pk = self._ensure_area_picker(paths[i])
        except Exception:
            return
        col = pk.best_col(a, b)
        if col is None:
            return
        y = np.asarray(pk.doc.acgt[:, col], dtype=float)
        a = int(np.clip(a, 0, y.size - 1))
        b = int(np.clip(b, a, y.size - 1))
        xs = np.arange(a, b + 1)
        bl = np.linspace(float(y[a]), float(y[b]), b - a + 1)
        line.set_data(xs, bl)
        line.set_visible(True)
        left.set_xdata([a, a])
        right.set_xdata([b, b])
        left.set_visible(True)
        right.set_visible(True)
        res = region_area(y, a, b)
        if res is not None:
            ann.set_text(f"mid {res['midpoint']} · {res['area']:.1f} V·scan")
            ann.set_visible(True)
        self.canvas.draw_idle()

    def _on_area_release(self, event):
        """Commit the dragged span as one measurement."""
        from genotyping import DRAG_MIN_SPAN
        drag = self._area_drag
        if not self.area_mode or drag is None:
            return
        self._area_drag = None
        for art in self._area_cursors:
            for k in art[1:]:
                k.set_visible(False)
        if getattr(event, "button", 1) != 1:
            self.canvas.draw_idle()
            return
        # The release position is the reliable end of the span: a brisk drag
        # can finish before any motion event arrives.
        x = getattr(event, "xdata", None)
        stop = int(round(x)) if x is not None else drag["stop"]
        i = drag["i"]
        paths = self._gen_paths()
        if not (0 <= i < len(paths)):
            self.canvas.draw_idle()
            return
        path = paths[i]
        a, b = sorted((drag["start"], stop))
        if b - a < DRAG_MIN_SPAN:
            self.status_var.set(f"Drag at least {DRAG_MIN_SPAN} scans to "
                                f"measure a peak on {path.name}.")
            self.canvas.draw_idle()
            return
        try:
            pk = self._ensure_area_picker(path)
        except Exception as e:
            self.status_var.set(f"Could not load {path.name}: {e}")
            return
        rec = pk.add(a, b)
        if rec is None:
            # Two quite different reasons nothing came back, and "nothing rises
            # above the baseline" is simply false when every channel is off.
            if not any(v.get() for v in self.chan_show):
                self.status_var.set(
                    "No channel is switched on, so there is nothing to measure "
                    f"on {path.name} — tick at least one in the Channels row.")
            else:
                self.status_var.set(f"Nothing rises above the baseline between "
                                    f"those scans on {path.name} — try a wider "
                                    f"or better-placed span.")
        else:
            self._gen_active_path = path
            self.status_var.set(
                f"{path.parent.name}/{path.name} · well {rec['well']}: "
                f"{rec['base']} mid {rec['midpoint']} (peak {rec['peak_scan']}) "
                f"height {rec['height_V']:.3f} V, area "
                f"{rec['area_Vscan']:.1f} V·scan")
        self.redraw()
        self._sync_pick_table()

    def _make_gen_cursor(self, ax):
        """Readout + crosshair for one stacked subplot: shows the scan under the
        pointer, its voltage, and the nearest real peak (picked or not) so the
        user can tell which hump they are aiming at before clicking."""
        ann = ax.annotate(
            "", xy=(0.996, 0.985), xycoords="axes fraction", ha="right",
            va="top", fontsize=pt(7), color="#111", zorder=25, visible=False,
            bbox=dict(boxstyle="round,pad=0.3", fc="#FFF9C4", ec="#999",
                      lw=0.6, alpha=0.9))
        vline = ax.axvline(0, color="#B00020", lw=0.7, ls="--", alpha=0.65,
                           zorder=24, visible=False)
        hline = ax.axhline(0, color="#B00020", lw=0.7, ls=":", alpha=0.55,
                           zorder=24, visible=False)
        return (ax, ann, vline, hline)

    def _hide_gen_cursor(self):
        for (_ax, ann, vline, hline) in self._gen_cursors:
            ann.set_visible(False)
            vline.set_visible(False)
            hline.set_visible(False)

    def _gen_nearest_peak(self, pk, scan, vol):
        """The dominant local max within one base on any visible channel, as a
        short label.  Ranked by height (what the user is aiming at), not by
        scan distance, so a flat-channel wobble cannot win over the real peak.
        """
        if vol is None or scan is None:
            return None
        best = None
        rad = max(6, int(round(pk._spacing())))
        col2chan = self._col_to_chan(pk.base_order)
        for col in sorted(pk.col_color):
            try:
                if not self.chan_show[col2chan.get(col, col)].get():
                    continue
            except Exception:
                pass
            for (s, y) in pk._window_peaks(col, scan - rad, scan + rad):
                key = (-y, abs(s - scan))
                if best is None or key < best[0]:
                    best = (key, col, s, y)
        if best is None:
            return None
        (_k, col, s, y) = best
        picked = any(r["col"] == col and abs(r["scan"] - s) <= 2
                     for r in pk.records)
        return (f"peak  Ch{col2chan.get(col, col) + 1} "
                f"{CHANNEL_ORDER[col]}  scan {s} · {y:.0f} V"
                + ("  [picked]" if picked else ""))

    def _on_gen_motion(self, event):
        if not self.genotyping_active:
            return
        if self.area_mode:
            # area mode keeps its own preview artists, so the crosshair guard
            # below must not apply to it
            if self._area_cursors:
                self._area_preview(event)
            return
        if not self._gen_cursors:
            return
        hit = self._gen_axes_hit(event)
        if hit is None:
            if any(ann.get_visible() for (_a, ann, _v, _h) in self._gen_cursors):
                self._hide_gen_cursor()
                self.canvas.draw_idle()
            return
        i, ax, xs, vs = hit
        paths = self._gen_paths()
        if not (0 <= i < len(paths)):
            return
        try:
            pk = self._ensure_picker(paths[i])
        except Exception:
            self._hide_gen_cursor()
            return
        scan = int(round(xs))
        vol = float(vs)
        text = f"cursor  scan {scan} · {vol:.0f} V"
        near = self._gen_nearest_peak(pk, scan, vol)
        if near:
            text += "\n" + near
        for (cax, ann, vline, hline) in self._gen_cursors:
            if cax is ax:
                ann.set_text(text)
                ann.set_visible(True)
                vline.set_xdata([scan, scan])
                vline.set_visible(True)
                hline.set_ydata([vol, vol])
                hline.set_visible(True)
            else:
                ann.set_visible(False)
                vline.set_visible(False)
                hline.set_visible(False)
        self.canvas.draw_idle()

    def _redraw_genotyping(self):
        """Stack the current batch and draw each well's raw channels plus the
        picked-peak overlays, so zoom / µA / Reset view keep working while the
        user picks peaks on the main window"""
        self.fig.clear()
        self._plot_axes = []
        self._axes_keys = []
        self._axes_titles = []
        self._gen_cursors = []
        self._area_cursors = []
        self._full_xlim = None
        self._full_ylim = None
        self._wrap_active = False
        paths = self._gen_paths()
        self._update_page_label(paths)
        if not paths:
            self.canvas.draw_idle()
            self._sync_pick_table()
            return
        gx0 = gx1 = gy0 = gy1 = None
        for i, path in enumerate(paths):
            ax = self.fig.add_subplot(len(paths), 1, i + 1)
            try:
                pk = (self._ensure_area_picker(path) if self.area_mode
                      else self._ensure_picker(path))
                doc = pk.doc
            except Exception as e:
                ax.text(0.5, 0.5, f"Load error: {e}",
                        ha="center", transform=ax.transAxes)
                continue
            n = doc.acgt.shape[0]
            x = np.arange(n)
            plotted = False
            # draw by PHYSICAL channel (run dye order) so pick mode shows the
            # same legend, colours, stacking and show/hide as the viewer
            for ci, base, col, color in self._channel_lines(
                    self._settings_for(doc, self._settings_from_ui())):
                if not self.chan_show[ci].get():
                    continue
                seg = doc.acgt[:, col]
                ax.plot(x, seg, color=color, lw=0.7,
                        label=f"Ch{ci + 1} {base}")
                m0 = float(np.nanmin(seg))
                m1 = float(np.nanmax(seg))
                gy0 = m0 if gy0 is None else min(gy0, m0)
                gy1 = m1 if gy1 is None else max(gy1, m1)
                plotted = True
            for ci, dye, seg, color in self._extra_lines(
                    doc, self._settings_for(doc, self._settings_from_ui())):
                ax.plot(x, seg, color=color, lw=0.7,
                        label=f"Ch{ci + 1} {dye}".strip())
                if seg.size:
                    gy0 = float(np.nanmin(seg)) if gy0 is None else min(gy0, float(np.nanmin(seg)))
                    gy1 = float(np.nanmax(seg)) if gy1 is None else max(gy1, float(np.nanmax(seg)))
                plotted = True
            if n:
                gx0 = 0 if gx0 is None else 0
                gx1 = n if gx1 is None else max(gx1, n)
            self._plot_axes.append(ax)
            self._axes_keys.append(self._akey(path))
            if not plotted:
                ax.text(0.5, 0.5, "(all channels hidden)", ha="center",
                        va="center", transform=ax.transAxes, color="#888")
            if self.show_current.get() and doc.current_ua is not None:
                axc = ax.twinx()
                cu = doc.current_ua
                axc.plot(np.arange(n), cu, color=CURRENT_COLOR, lw=0.8,
                         alpha=0.8, linestyle=":", label="I (µA)")
                axc.set_ylabel("µA", color=CURRENT_COLOR, fontsize=pt(SMALL_PT))
                axc.tick_params(axis="y", labelcolor=CURRENT_COLOR, labelsize=pt(SMALL_PT))
            if self.area_mode:
                ap = self._area_pickers.get(str(path.resolve()))
                if ap is not None:
                    ap.plot_overlay(ax)
                self._area_cursors.append(self._make_area_markers(ax))
            else:
                pk.plot_overlay(ax)
            self._draw_ctce_marks(ax, path)          # CTCE species, hump, block baselines
            ax.tick_params(labelsize=pt(TICK_PT))
            base_title = self._graph_title(path, doc.path.parent.name)
            self._axes_titles.append((ax.text(
                0.004, 0.995, base_title, transform=ax.transAxes, ha="left",
                va="top", fontsize=pt(8), color="#222", zorder=6), base_title))
            if not self.area_mode:
                self._gen_cursors.append(self._make_gen_cursor(ax))
            self._style_x_axis(ax, i == len(paths) - 1)
        if gx1 is not None and gy0 is not None and gx1 > gx0:
            pad = 0.02 * (gy1 - gy0) or 1.0
            self._full_xlim = (float(gx0), float(gx1))
            self._full_ylim = (float(gy0 - pad), float(gy1 + pad))
        self._data_full = self._full_xlim
        self._update_ref_full()
        self._refresh_align_titles()
        self._tight_layout(rect=(0.045, 0, 1, 1), h_pad=0.25, pad=0.3)
        self._add_volt_label()
        self._apply_zoom()
        self.canvas.draw_idle()
        self._sync_pick_table()

    def _sync_pick_table(self):
        if getattr(self, "pick_tree", None) is None:
            return
        self.pick_tree.delete(*self.pick_tree.get_children())
        if self.area_mode:
            for path in self._gen_paths():
                pk = self._area_pickers.get(str(path.resolve()))
                if pk is None:
                    continue
                for r in sorted(pk.records,
                                key=lambda r: (int(r["start_scan"]),
                                               int(r["channel"]))):
                    self.pick_tree.insert("", tk.END, values=(
                        r["run"] or "-", r["well"], r["base"],
                        r["start_scan"], r["end_scan"], r["midpoint"],
                        f"{r['height_V']:.3f}", f"{r['area_Vscan']:.1f}"))
            return
        import scorer
        for path in self._gen_paths():
            pk = self._gen_pickers.get(str(path.resolve()))
            if pk is None:
                continue
            # the genotype the picks add up to (scorer.score_rows, the same
            # rules as `scorer.py peaks`); export_rows has this scan order
            try:
                calls = [x.get("call", "") for x in scorer.score_rows(pk.export_rows())]
            except Exception:                              # noqa: BLE001
                calls = []
            recs = sorted(pk.records, key=lambda r: (int(r["scan"]), int(r["col"]),
                                                     int(r.get("gid", 0))))
            for j, r in enumerate(recs):
                fr = pk.clust_frac(r) if r["kind"] == "main" else None
                ma = pk.mass_action(r) if r["kind"] == "main" else None
                self.pick_tree.insert("", tk.END, values=(
                    pk.doc.well, r["scan"], pk.duplex_of(r), r["base"],
                    r["kind"], f"{r['height']:.3f}", f"{r['area']:.1f}",
                    f"{fr:.3f}" if fr else "",
                    f"{ma['mf']:.3f}" if ma else "",
                    calls[j] if j < len(calls) else ""))

    def _gen_picker_active(self):
        """The picker to act on: the well of the last click, else the first
        displayed well that already has picks, else the first displayed well."""
        if self._gen_active_path is not None:
            pk = self._gen_pickers.get(str(self._gen_active_path.resolve()))
            if pk is not None:
                return pk
        for path in self._gen_paths():
            pk = self._gen_pickers.get(str(path.resolve()))
            if pk is not None and pk.records:
                return pk
        for path in self._gen_paths():
            pk = self._gen_pickers.get(str(path.resolve()))
            if pk is not None:
                return pk
        return None

    def _sync_gen_opts(self):
        for pk in self._gen_pickers.values():
            pk.include_sh = bool(self._gen_sh.get())
            pk.show_d2 = bool(self._gen_d2.get())
        self.redraw()

    def _gen_undo(self):
        if not self._require_picking("Undo last pick"):
            return
        if self.area_mode:
            rec = None
            if self._gen_active_path is not None:
                pk = self._area_pickers.get(str(self._gen_active_path.resolve()))
                if pk is not None:
                    rec = pk.undo_last()
            if rec is None:
                for path in self._gen_paths():
                    pk = self._area_pickers.get(str(path.resolve()))
                    if pk is not None and pk.records:
                        rec = pk.undo_last()
                        self._gen_active_path = path
                        break
            if rec is None:
                self.status_var.set("Nothing to undo.")
                return
            self.status_var.set(f"Removed {rec['base']} at mid "
                                f"{rec['midpoint']}.")
            self.redraw()
            self._sync_pick_table()
            return
        pk = self._gen_picker_active()
        if pk is None or not pk.undo_last():
            self.status_var.set("Nothing to undo.")
            return
        self.status_var.set("Removed last picked peak.")
        self.redraw()
        self._sync_pick_table()

    def _gen_clear(self, confirm: bool = False):
        if not self._require_picking("Clear picks"):
            return
        store = self._area_pickers if self.area_mode else self._gen_pickers
        n = sum(len(getattr(pk, "records", []) or []) for pk in store.values())
        what = "measurement(s)" if self.area_mode else "pick(s)"
        if confirm and n and not self._confirm(
                "Clear picks", f"Remove all {n} {what} in every well?\n"
                "This cannot be undone. (To clear only the wells on screen, "
                "use the button in the picking bar.)"):
            return
        if store:
            store.clear()
            self._gen_active_path = None
            self.status_var.set("Measurements cleared." if self.area_mode
                                else "Picks cleared.")
        self.redraw()
        self._sync_pick_table()

    def _gen_clear_shown(self):
        """Remove the picks / measurements of the wells on screen only, so a
        well can be picked or dragged again from scratch (the menu's Clear
        removes them everywhere)."""
        if not self._require_picking("Clear shown wells"):
            return
        store = self._area_pickers if self.area_mode else self._gen_pickers
        n = 0
        for path in self._gen_paths():
            pk = store.pop(str(Path(path).resolve()), None)
            n += len(getattr(pk, "records", []) or []) if pk is not None else 0
        self._gen_active_path = None
        what = "measurement(s)" if self.area_mode else "pick(s)"
        self.status_var.set(f"Cleared {n} {what} in the shown wells.")
        self.redraw()
        self._sync_pick_table()

    def _gen_mark_std_batch(self):
        """Place the IS in every displayed well from the plate's learned shape.

        96 wells is 384 clicks; nobody does that twice.  This uses the geometry
        fitted by "Semi-automatic standard…", so the wells are placed the way
        the operator's own marks say rather than by whatever spacing detection
        happens to guess on each trace -- the guess is wrong often enough
        (it locks onto noise in a third of the ABCC2 wells) that leaning on it
        for all 96 is not the same thing as semi-automatic.

        Picked-but-unmarked wells are marked straight away; only a displayed
        well with nothing picked and no shape learned refuses, and it says so
        rather than guessing.  Every mark this places is tagged ``std_auto``,
        so it shows up in the table as detection rather than as something the
        operator picked.
        """
        import genotyping
        if not self._require_picking("Mark standard in shown wells"):
            return
        paths = self._gen_paths()
        if not paths:
            self.status_var.set("Select the wells to mark first.")
            return

        # The operator's own clicks are the authority: any displayed well that
        # carries picked mains but no standard yet is marked right now, so
        # "pick four peaks on five wells, then Mark standard in shown wells"
        # works as written instead of refusing until a model exists.
        picked = []
        for path in paths:
            try:
                pk = self._ensure_picker(path)
            except Exception:
                continue
            mains = [r for r in pk.records if r["kind"] == "main"]
            if not mains:
                continue
            if pk.std:
                # Adding a forgotten IS peak to an already-marked well has to
                # work.  If the operator has picked a main the mark does not
                # cover, re-mark from the picks so the new peak joins the
                # standard; an untouched mark (its mains are exactly the ones
                # already in ``std``) is left alone.
                std_scans = [int(x) for x, _ in pk.std]
                if not any(min(abs(m["scan"] - s) for s in std_scans) > 2
                           for m in mains):
                    continue
            picked.append(pk)
        if picked:
            marked, failed, pairs = [], [], []
            for pk in picked:
                try:
                    pk.mark_std(col=self._gen_std_col())
                    marked.append(pk.doc.well)
                    pairs.append((Path(pk.path), pk))
                except ValueError as e:
                    failed.append((pk.doc.well, str(e)))
            self._library_store(*pairs)
            self._build_pick_table()
            self.redraw()
            msg = (f"Marked {len(marked)} of {len(picked)} picked well(s) "
                   "as the internal standard.")
            if failed:
                msg += ("\nCould not mark: "
                        + ", ".join(f"{w} ({why})" for w, why in failed[:12]))
            msg += ("\n\nThese are saved in the library. Run Auto genotyping ▸ "
                    "Auto-genotype sample window…\nto genotype the plate — "
                    "it learns the standard from these marks itself.")
            messagebox.showinfo("Mark standard in shown wells", msg)
            return

        channel = simpledialog.askinteger(
            "Standard channel",
            "Which physical channel carries the internal standard?\n\n"
            f"(dye order {self._display_order()}: "
            + ", ".join(f"Ch{c + 1}={b}" for c, b in
                        enumerate(self._display_order()[:4])) + ")",
            initialvalue=int(self._auto_is_channel.get()),
            minvalue=1, maxvalue=4, parent=self)
        if channel is None:
            return
        model = self._model_for(paths[0])
        if model is None:
            messagebox.showinfo(
                "Mark standard in shown wells",
                "Mark a few wells by hand first (or let Auto-genotype learn "
                "from marks\nit already has), then use this. Nothing is "
                "placed without a shape to\nplace it with, because the "
                "spacing is what varies between fragments.")
            return
        marked, failed, skipped, pairs = [], [], [], []
        self._gen_std_batch_progress = (0, len(paths))
        for path in paths:
            try:
                pk = self._ensure_picker(path)
            except Exception as e:
                failed.append((path.stem, str(e)))
                continue
            if pk.std:
                skipped.append(path.stem)
                continue
            try:
                col = genotyping.acgt_index_for_channel(
                    self._doc_order(pk.doc), channel)
                self._model_mark(pk, self._model_for(path), col)
                marked.append(path.stem)
                pairs.append((path, pk))
            except ValueError as e:
                failed.append((path.stem, str(e)))
            self._gen_std_batch_progress = (len(marked) + len(failed),
                                            len(paths))
            self.update_idletasks()
        self._library_store(*pairs)
        self._build_pick_table()
        self.redraw()
        msg = (f"Marked {len(marked)} of {len(paths)} wells from this plate's "
               f"learned standard.")
        if skipped:
            msg += f"  {len(skipped)} already had an IS set (left alone)."
        if failed:
            msg += f"  {len(failed)} had no quartet found — click those by hand."
            messagebox.showwarning(
                "Mark standard in shown wells",
                msg + "\n\nNo standard found in:\n"
                + ", ".join(w for w, _ in failed[:24])
                + ("\n…" if len(failed) > 24 else "")
                + "\n\nTurn on Manual peak picking… and click the four IS peaks "
                  "on the standard channel, then Mark peaks as standard…")
        else:
            messagebox.showinfo("Mark standard in shown wells", msg)

    def report_marked_wells(self):
        """List the wells carrying an IS mark, and say what the model knows.

        Marks live in the pick tables (and the mark library on disk), so this
        is the one place to count them before running Auto over the plate: Auto will learn the
        standard from these marks when none has been learned yet, so what is
        marked here is what the whole plate is fitted to.
        """
        by_run = {}
        for pk in self._gen_pickers.values():
            if not pk.std:
                continue
            run = Path(pk.path).parent.name
            how = pk.std_auto or "hand-marked"
            by_run.setdefault(run, []).append(
                f"{pk.doc.well} ({len(pk.std)} peak"
                f"{'s' if len(pk.std) != 1 else ''}, {how})")
        total = sum(len(v) for v in by_run.values())
        self.status_var.set(f"{total} well(s) marked as the internal standard.")
        if not total:
            messagebox.showinfo(
                "Marked standard wells",
                "No wells are marked as the internal standard in this "
                "session.\n\nTurn on Manual genotyping ▸ Manual peak picking…, click "
                "the four IS peaks\nin a well, then Manual genotyping ▸ Mark peaks as "
                "standard…\nDo that in at least two wells, then Auto-genotype "
                "learns the\nstandard from them and finds it in the rest.")
            return
        lines = []
        for run in sorted(by_run):
            marks = by_run[run]
            lines.append(f"\n{run} — {len(marks)} marked:")
            lines.append("  " + ", ".join(marks))
        model = (f"Learned: {self._auto_is_model_note}"
                 if self._auto_is_model is not None else
                 "Not learned yet — Auto-genotype will fit it from these marks.")
        messagebox.showinfo(
            "Marked standard wells",
            f"{total} well{'' if total == 1 else 's'} marked as the internal "
            f"standard in this session:\n" + "".join(lines) +
            f"\n\nPlate standard: {model}\n")

    def library_show(self):
        """What the library on disk holds: which runs are marked, how much of
        each has a call."""
        try:
            rows = mark_library.summary()
        except Exception:
            rows = []
        head = f"Library: {mark_library.LIBRARY_DIR}"
        if not rows:
            messagebox.showinfo(
                "Standard library",
                head + "\n\n(empty)\n\nMarked internal standards and "
                "auto-genotype calls are saved\nthere as you make them, so a "
                "restart never costs a marked plate.")
            return
        lines = [head, ""]
        for run, marked, results, updated in rows[:20]:
            bits = f"{marked} marked"
            if results:
                bits += f", {results} with a call"
            lines.append(f"  {run}\n      {bits}   {str(updated)[:16]}")
        if len(rows) > 20:
            lines.append(f"  … and {len(rows) - 20} more runs")
        messagebox.showinfo("Standard library", "\n".join(lines))

    def library_export_ml(self):
        """Write the library's labelled rows out as training data.

        One row per genotyped well: what was measured (peak heights, SNRs,
        the standard's scans) plus the call and whose call it is, so the
        operator's corrections can be used as labels and the engine's own
        calls filtered out.
        """
        wells = {}
        try:
            for data in mark_library.runs():
                wells[str(data.get("run", "?"))] = data.get("wells") or {}
        except Exception:
            pass
        for run, entries in getattr(self, "_library_cache", {}).items():
            wells.setdefault(run, {}).update(entries)
        rows = mark_library.ml_rows(wells)
        if not rows:
            messagebox.showinfo(
                "Export library (ML)",
                "Nothing to export yet.\n\nRun Auto-genotype over a plate "
                "first — every call it makes,\nalong with your corrections to "
                "it, becomes one training row.")
            return
        try:
            mark_library.LIBRARY_DIR.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
        try:
            path = self._ask_save("ml_library", "Export library (ML)",
                                  [("CSV", "*.csv"), ("JSON Lines", "*.jsonl")],
                                  name=f"limoncello_library_{datetime.now():%Y%m%d}")
        except tk.TclError:
            path = ""
        if not path:
            return
        try:
            n = mark_library.write_ml(path, rows)
        except OSError as e:
            messagebox.showerror("Export library (ML)", str(e))
            return
        self.status_var.set(f"Exported {n} library rows to {path}")
        messagebox.showinfo("Export library (ML)", f"Wrote {n} rows to\n{path}")

    def _gen_std_col(self):
        """The acgt column of the standard channel set in Channel roles:
        the standard is read from the picks there (see PeakPicker._std_col)."""
        try:
            return self._col_to_chan().get(int(self._auto_is_channel.get()) - 1)
        except (TypeError, ValueError, tk.TclError):
            return None

    def _gen_lock_col(self):
        """The locked acgt column for picking, or None to let the picker guess."""
        v = (self._gen_lock_var.get() or "any").strip()
        if not v.isdigit():
            return None
        return self._col_to_chan().get(int(v) - 1)

    def _require_picking(self, what):
        """Guard for the manual picking commands.

        These all used to ``return`` silently when picking was off, so the menu
        item looked dead with no explanation -- worst right after a restart,
        where picking starts off and every manual command silently no-ops.
        """
        if self.genotyping_active:
            return True
        messagebox.showinfo(
            what,
            "Turn on Manual genotyping ▸ Manual peak picking… first.\n\n"
            + ("Then click the ladder's peaks on the ladder channel,\n"
               "then Fragment analysis ▸ Mark picked peaks as ladder bands…"
               if "ladder" in what.lower() else
               "Then click the standard's peaks on the standard channel,\n"
               "then Manual genotyping ▸ Mark peaks as standard…"))
        return False

    def _gen_mark_std(self, ask_roles=True):
        """Mark the standard in every well the operator picked peaks in.
        The role of each peak (H/X) is asked in one dialog, filled in with
        the run's roles or an ordinary standard's (*ask_roles* is kept for
        old callers; the dialog always shows).

        Not just the last well clicked: picking four peaks on four wells and
        pressing this once has to mark four wells, otherwise the operator
        gets one mark and three silent wells and has no way to tell that
        anything was left out.  A well that already carries a mark is left
        alone unless it is the one being worked on, so re-marking is still
        possible without disturbing the rest of the plate.
        """
        if not self._require_picking("Mark peaks as standard"):
            return
        active = self._gen_picker_active()
        targets = []
        # Every loaded well with picks, not just the ones drawn: with the
        # Graphs box at 3, picking on 12 wells used to mark only the three on
        # screen and leave the other nine wells' picks silently unmarked.
        for pk in list(self._gen_pickers.values()):
            mains = [r for r in pk.records if r["kind"] == "main"]
            if not mains:
                continue
            if pk.std and pk is not active:
                # An operator's mark is never overwritten -- unless they have
                # picked a main it does not cover, which is how a forgotten IS
                # peak gets added back to an already-marked well.
                std_scans = [int(x) for x, _ in pk.std]
                if not any(min(abs(m["scan"] - s) for s in std_scans) > 2
                           for m in mains):
                    continue
            targets.append(pk)
        if not targets:
            self.status_var.set("Select wells first.")
            return
        col = self._gen_std_col()
        many = max((pk.standard_peak_count(col) for pk in targets), default=0)
        # one dialog, filled in: the roles already marked on this run when
        # the number of peaks matches (one well with roles is enough), else
        # an ordinary standard's (H H X X for four); Enter accepts, and only a
        # standard like H H H X needs typing
        known = ()
        try:
            import std_marks
            known, _ = std_marks.pattern_bands(Path(targets[0].path).parent.name)
        except Exception:                                       # noqa: BLE001
            known = ()
        first = next(pk for pk in targets if pk.standard_peak_count(col) == many)
        plain = first.default_roles(col) if many <= 4 else []
        start_roles = (["H" if r == "HOM" else "X" for r in known]
                       if known and len(known) == many else plain)
        where = (self._channel_label(int(self._auto_is_channel.get()))
                 if col is not None and first._std_col(col) == col else "the channel of your last pick")
        text = simpledialog.askstring(
            "Internal standard",
            f"{many} standard peaks picked on {where}.\n"
            "Role of each peak in scan order: H homoduplex, X heteroduplex.\n"
            "Enter keeps the roles shown; change them for a standard of more\n"
            "alleles (e.g. H H H X X X X: three alleles, four heteroduplexes).",
            initialvalue=" ".join(start_roles), parent=self)
        if text is None:
            return
        tok = [t for t in re.split(r"[\s,;]+", text.strip().upper()) if t]
        if len(tok) == 1 and len(tok[0]) == many:
            tok = list(tok[0])
        if not tok:
            tok = list(start_roles)
        if not tok:
            messagebox.showwarning("Internal standard",
                                   f"Give the role of each of the {many} peaks (H or X).")
            return
        roles = ["HOM" if t in ("H", "HOM", "HOMO") else "HET" if t in ("X", "HET", "HETERO") else t
                 for t in tok]
        if tok == plain and not (known and len(known) == many):
            roles = None                  # an ordinary standard: its usual names (HOM1 HOM2 HET1 HET2)
        # no length asked: a CTCE standard's bands are one fragment (one
        # length) told apart by melting, and no engine reads a length --
        # lengths in bp are fragment sizing's, against a ladder
        length_bp = None
        done, failed, pairs = [], [], []
        for pk in targets:
            try:
                pk.mark_std(length_bp, roles=roles if pk.standard_peak_count(col) == many else None,
                            col=col)
            except ValueError as e:
                failed.append(f"{pk.doc.well}: {e}")
                continue
            done.append(pk.doc.well)
            self._gen_active_path = Path(pk.path)
            pairs.append((Path(pk.path), pk))
        self._library_store(*pairs)
        self._sync_pick_table()
        if len(done) == 1 and not failed:
            self.status_var.set(f"Well {done[0]}: Standard set.")
        elif done:
            self.status_var.set(
                f"Standard set in {len(done)} well(s): {', '.join(done)}.")
        else:
            self.status_var.set("No standard set.")
        if failed:
            messagebox.showwarning("Internal standard",
                                   "\n".join(failed[:12]))

    def _gen_mark_ladder(self):
        """Name the active well's picked ladder peaks by their lengths (bp):
        fragment sizing then keeps them as anchors and matches the rest of the
        ladder around them, and the plate's other wells are guided by them
        (std_marks.ladder_bands).  A home-made ladder that matches no kit is
        sized with the marked lengths themselves."""
        if not self._require_picking("Mark peaks as ladder bands"):
            return
        pk = self._gen_picker_active()
        if pk is None:
            self.status_var.set("Select wells first.")
            return
        mains = [r for r in pk.records if r["kind"] == "main"]
        n = len([m for m in mains if mains and m["col"] == mains[-1]["col"]])
        text = simpledialog.askstring(
            "Ladder bands",
            f"Lengths (bp) of the {n} peak(s) you picked on that channel,\n"
            "smallest first, separated by commas (e.g. 100, 150, 200, 250).",
            parent=self)
        if text is None:
            return
        try:
            lengths = [float(x) for x in re.split(r"[,;\s]+", text.strip()) if x]
            msg = pk.mark_ladder(lengths)
        except ValueError as e:
            messagebox.showwarning("Ladder bands", str(e) or "Give the lengths as numbers.")
            return
        self._gen_active_path = Path(pk.path)
        self._library_store((Path(pk.path), pk))
        self._sync_pick_table()
        self.status_var.set(f"Well {pk.doc.well}: {msg}.  Size the wells again to use them.")
        self.redraw()

    def _gen_mark_duplex(self):
        """Tag the active well's picked mains as the duplex species of one
        allelic position, so it reports the CTCE mass-action MF."""
        if not self._require_picking("Tag duplex species for MF"):
            return
        pk = self._gen_picker_active()
        if pk is None:
            self.status_var.set("Select wells first.")
            return
        try:
            msg = pk.mark_duplex()
        except ValueError as e:
            messagebox.showwarning("Duplex species", str(e))
            return
        self._gen_active_path = Path(pk.path)
        ma = next((pk.mass_action(m) for m in pk.labelled_species()), None)
        if ma:
            msg += f"   MF {ma['mf']:.3f}"
        self.status_var.set(f"Well {pk.doc.well}: {msg}")
        self._sync_pick_table()
        self.redraw()

    # ------------------------------------------------------- auto-genotyping
    def _auto_targets(self):
        """The wells to score: the selection, or the whole sample window.

        Selecting files one at a time to genotype a plate was pure friction --
        the sample list already shows exactly the run being worked on, so with
        nothing selected the whole window is taken instead.
        """
        picked = [Path(p) for p in (self.selected or []) if Path(p).is_file()]
        if picked:
            return picked
        return [Path(p) for p in getattr(self, "files", [])
                if Path(p).is_file()]

    def _model_for(self, path):
        """The learned internal standard of the run this file belongs to."""
        return (self._auto_models.get(Path(path).parent.name)
                or self._auto_is_model)

    def auto_genotype_channels(self):
        """Ask which physical channels carry the standard and the sample.

        The engine needs to know which trace holds the internal-standard
        quartet and which holds the sample's four duplexes.  That is a property
        of the assay on the plate, not of the dye order, so it is asked for
        explicitly rather than assumed.  The pairing is checked here, before
        any well is scored: if the two land on the same acgt column the engine
        would compare a channel against itself and every well would come back
        "no standard quartet" for no visible reason.
        """
        win = tk.Toplevel(self)
        win.title("Auto genotyping — channel roles")
        win.transient(self)
        win.resizable(False, False)
        body = ttk.Frame(win, padding=12)
        body.pack(fill="both", expand=True)
        ttk.Label(
            body,
            text="Which physical channel carries what on this run?\n"
                 "The dye order only says which base sits on Ch1–Ch4; it "
                 "does not\nsay which channel holds the standard.",
            justify="left").grid(row=0, column=0, columnspan=2, sticky="w",
                                 pady=(0, 10))
        for row, (var, label) in enumerate(
                ((self._auto_is_channel, "Internal-standard channel"),
                 (self._auto_sample_channel, "Sample channel")), start=1):
            text = f"{label} ({self._channel_label(var.get())}):"
            ttk.Label(body, text=text).grid(row=row, column=0, sticky="w",
                                             pady=3)
            box = ttk.Combobox(body, textvariable=var, state="readonly",
                               values=[1, 2, 3, 4], width=6)
            box.grid(row=row, column=1, sticky="w", padx=(8, 0), pady=3)
            var.trace_add(
                "write",
                lambda *_a, var=var, row=row: self._auto_label_text(body, row, var))
        self._auto_hint = ttk.Label(body, text="", foreground="#8A2A0A")
        self._auto_hint.grid(row=3, column=0, columnspan=2, sticky="w",
                             pady=(8, 0))
        btns = ttk.Frame(body)
        btns.grid(row=4, column=0, columnspan=2, sticky="e", pady=(12, 0))
        ttk.Button(btns, text="Cancel",
                   command=win.destroy).pack(side="right", padx=(6, 0))
        ttk.Button(btns, text="Save", command=self._auto_save_channels).pack(
            side="right")

        def check(*_a):
            is_c = int(self._auto_is_channel.get())
            sa_c = int(self._auto_sample_channel.get())
            if is_c == sa_c:
                self._auto_hint.config(
                    text=f"Pick two different channels — Ch{is_c} cannot be "
                         "both the standard and the sample.")
            else:
                self._auto_hint.config(text="")

        self._auto_is_channel.trace_add("write", check)
        self._auto_sample_channel.trace_add("write", check)
        check()

    def auto_genotype_min_frac(self):
        """Ask how big the minor allele has to be before a het counts.

        A bump beside a strong peak is called a het by any threshold that has
        never seen this operator's instrument, and the caller had no way to
        say "not on my plate" -- the ``ai`` flag only said the balance was
        odd.  So the floor is asked for: 0 keeps the engine's own behaviour,
        anything above it stops a small second band being read as a second
        allele.  It is remembered with the marks, because a plate scored under
        one floor should not quietly be rescored under another.
        """
        current = float(self._auto_min_het_frac.get())
        value = simpledialog.askfloat(
            "Heterozygote floor",
            "Smallest minor-allele fraction still called a het:\n\n"
            "0 keeps the engine's own behaviour -- every het is called and\n"
            "an off-balance one is flagged \"ai\".  0.10, say, asks that the\n"
            "smaller allele carry at least 10% of the position; below that\n"
            "the well falls through to the homozygote tests and is flagged\n"
            "\"het-floor\" so the table says why it is not a het.\n\n"
            "Applies from the next Auto-genotype on.",
            parent=self, initialvalue=current, minvalue=0.0, maxvalue=0.5)
        if value is None:                                 # cancelled
            return
        value = float(value)
        self._auto_min_het_frac.set(value)
        prefs = mark_library.load_prefs()
        prefs["min_het_frac"] = value
        try:
            mark_library.save_prefs(prefs)
        except Exception as exc:                          # noqa: BLE001
            print(f"library: could not save prefs: {exc}", file=sys.stderr)
        self.status_var.set(
            "Het floor: " + ("engine default (0)" if value <= 0
                             else f"minor allele {value:.2f}")
            + " — applies from the next Auto-genotype")

    def _auto_label_text(self, body, row, var):
        """Keep each channel row's label showing the base that channel holds."""
        labels = ("Internal-standard channel", "Sample channel")
        name = labels[row - 1]
        for w in body.winfo_children():
            if isinstance(w, ttk.Label) and w.cget("text").startswith(name):
                w.config(text=f"{name} ({self._channel_label(var.get())}):")
                break

    def _channel_label(self, channel):
        """'Ch3 NED' for the given physical channel: the dye the run's file
        names for it (with the base on a sequencing run, 'Ch2 G (ET-R110)').
        Base letters alone mean nothing on genotyping/CTCE runs, so a base is
        shown only when the file names no dye."""
        import megabace_channels as MC
        for p in self._shown_files(self._graph_count()):
            doc = self.docs.get(str(Path(p).resolve()))
            if doc is not None:
                optics = MC.run_optics(doc)
                i = channel - 1
                dye = optics["dyes"][i] if 0 <= i < 4 else ""
                base = optics["bases"][i] if 0 <= i < 4 else ""
                if dye:
                    return f"Ch{channel} ({base}, {dye})" if base else f"Ch{channel} ({dye})"
                break
        from genotyping import acgt_index_for_channel
        try:
            base = "ACGT"[acgt_index_for_channel(
                self._display_order(), channel)]
        except Exception:
            base = "?"
        return f"Ch{channel} ({base})"

    def _auto_save_channels(self):
        is_c = int(self._auto_is_channel.get())
        sa_c = int(self._auto_sample_channel.get())
        if is_c == sa_c:
            messagebox.showerror(
                "Auto genotyping — channel roles",
                f"Ch{is_c} is set as both the internal standard and the "
                "sample.\n\nPick two different channels: the engine locates "
                "the standard quartet\non one channel and measures the "
                "sample's duplexes on another.")
            return
        for w in self.winfo_children():
            if isinstance(w, tk.Toplevel) and w.title().startswith(
                    "Auto genotyping"):
                w.destroy()
        self.status_var.set(
            f"Auto genotyping: internal standard Ch{is_c}, sample Ch{sa_c} "
            f"({self.base_order_var.get()}).")

    def semi_auto_is(self):
        """Learn the plate's internal standard from a few marked wells, then
        place it in the rest.

        This is the semi-automatic mode.  There is deliberately no automatic
        fallback to any built-in geometry: the internal standard's spacing is a
        property of the fragment and the run, and one assay's numbers are wrong
        for another.  So the operator marks it where they can see it, and this
        propagates that knowledge to the wells they did not mark -- reporting
        how each well was matched, so the ones found only by position can be
        spotted and corrected rather than trusted blindly.

        Every well the model places is written back into the pick table as an
        ordinary IS mark, so it can be reviewed, moved or cleared like any
        hand mark.  Nothing here overwrites a mark the operator made.
        """
        import genotyping
        targets = self._auto_targets()
        if not targets:
            messagebox.showinfo(
                "Semi-automatic internal standard",
                "Select the wells of one run in the list first.\n\nThe "
                "standard is learned per plate, so pick one run's worth of "
                "wells (or a subset of it).")
            return
        is_c = int(self._auto_is_channel.get())
        sa_c = int(self._auto_sample_channel.get())
        try:
            run_order = self._doc_order(self._ensure_doc(Path(targets[0])))
            is_col = genotyping.acgt_index_for_channel(run_order, is_c)
            samp_col = genotyping.acgt_index_for_channel(run_order, sa_c)
        except ValueError as e:
            messagebox.showerror("Semi-automatic internal standard", str(e))
            return

        runs = {p.parent.name for p in targets}
        if len(runs) > 1:
            messagebox.showerror(
                "Semi-automatic internal standard",
                f"The selection spans {len(runs)} runs:\n"
                f"{', '.join(sorted(runs)[:4])}"
                f"{'…' if len(runs) > 4 else ''}\n\n"
                "Each run has its own capillary drift and needs its own marks, "
                "so\nlearn one run at a time.")
            return

        # Seeds = wells the operator already marked, by hand or by IS.csv.
        seeds, traces, load_errors = {}, {}, []
        for path in targets:
            try:
                doc = self._ensure_doc(path)
            except Exception as e:
                load_errors.append(f"{path.stem}: {e}")
                continue
            traces[path.stem] = np.asarray(doc.acgt, dtype=float)
            try:
                pk = self._ensure_picker(path)
            except Exception:
                continue
            if pk.std:
                seeds[path.stem] = [int(pair[0]) for pair in pk.std]
        if load_errors:
            self.status_var.set(
                f"{len(load_errors)} of {len(targets)} wells could not be "
                f"read; skipped.")
        if len(seeds) < 2:
            if seeds:
                where = "Only " + ", ".join(sorted(seeds))
            else:
                where = "No marked wells found"
            messagebox.showinfo(
                "Semi-automatic internal standard",
                f"{where}.\n\n"
                "Mark the internal standard in at least two wells first.\n\n"
                "On the standard channel, pick the standard's main peaks and "
                "hit\nManual genotyping ▸ Mark peaks as standard… for each well. "
                "Two is\nthe minimum and three to five is better: the more "
                "you mark, the\ntighter the learned shape and the fewer wells "
                "need checking.")
            self.status_var.set(
                f"Semi-automatic: {len(seeds)} marked well"
                f"{'s' if len(seeds) != 1 else ''}, need at least 2.")
            return

        self.status_var.set(
            f"Learning the standard on {Path(targets[0]).parent.name} from "
            f"{len(seeds)} marked well{'' if len(seeds) == 1 else 's'}…")
        self.update_idletasks()
        try:
            model, found = genotyping.semi_auto_plate_model(
                traces, seeds, is_col, samp_col=samp_col)
        except ValueError as e:
            messagebox.showerror("Semi-automatic internal standard", str(e))
            return

        # Write the learned standards back into the pickers, as ordinary marks.
        names4 = ["HOM1", "HOM2", "HET1", "HET2"]
        names3 = ["HOM1", "HOM2", "HET"]
        added, pairs = 0, []
        for well, (scans, how, label, _score) in found.items():
            path = next((p for p in targets if p.stem == well), None)
            if path is None:
                continue
            pk = self._ensure_picker(path)
            if pk.std:
                continue            # an operator mark is never overwritten
            names = names4 if len(scans) >= 4 else names3
            pk.std = [(x, names[i]) for i, x in enumerate(scans[:len(names)])]
            pk.length_bp = None
            pk.std_auto = how
            for x in scans[:len(names)]:
                pk.add_std_mark(x, is_col)
            pairs.append((path, pk))
            added += 1

        run = Path(targets[0]).parent.name
        self._library_store(*pairs)
        self._remember_model(run, model)
        self._auto_is_model = model
        self._auto_is_model_note = model.describe_plate()
        self._build_pick_table()
        self.redraw()

        counts = {}
        for _s, how, label, _sc in found.values():
            counts[label] = counts.get(label, 0) + 1
        summary = ", ".join(f"{v} {k}" for k, v in sorted(counts.items()))
        msg = (f"Learned the standard on {Path(targets[0]).parent.name}:\n\n"
               f"  {model.describe_plate()}\n\n"
               f"Placed it in {len(found)} of {len(traces)} wells "
               f"({summary}).\n"
               f"{added} of them are now marked in the pick table.\n\n")
        if counts.get("positional"):
            msg += (f"{counts['positional']} well(s) matched on position "
                    "only --\nequimolar peaks near where this plate's "
                    "standards always are,\nwithout a shape to confirm them. "
                    "Check those by eye; they carry a\nstd-positional flag in "
                    "the auto-genotype table.\n\n")
        if counts.get("fair") or counts.get("weak"):
            msg += ("A few wells are weak; they carry std-weak and are worth "
                    "a look.\n\n")
        msg += "Now run Auto genotyping ▸ Auto-genotype sample window…."
        messagebox.showinfo("Semi-automatic internal standard", msg)

    def _model_mark(self, pk, model, col):
        """Place the plate's learned standard on one picker, as a tagged mark.

        Writes ``std`` and ``std_auto``, so the mark behaves like any other:
        reviewable, movable and clearable in the pick table, but distinguishable
        from something the operator picked.  Raises ValueError with a reason
        when the well has no standard at that position.
        """
        import genotyping
        y = np.asarray(pk.doc.acgt[:, col], dtype=float)
        found = model.find(y, cut=genotyping.DEFAULT_IS_CUT)
        if found is None:
            raise ValueError("no standard at this well's usual position")
        scans, _heights, how = found
        names = (["HOM1", "HOM2", "HET1", "HET2"] if len(scans) >= 4
                 else ["HOM1", "HOM2", "HET"][:len(scans)])
        pk.std = [(x, names[i]) for i, x in enumerate(scans[:len(names)])]
        pk.length_bp = None
        pk.std_auto = how
        for x in scans[:len(names)]:
            pk.add_std_mark(x, col)

    def _remember_model(self, run, model):
        """Register a fitted standard under its run and write it to the library.

        The in-memory copy is what the current session uses; the library copy is
        what lets the fit seed a later plate and survive a restart.  The write
        is best-effort -- a model that cannot be saved costs a re-fit, never a
        plate, so :mod:`mark_library` swallows the failure itself.
        """
        self._auto_models[run] = model
        try:
            mark_library.save_model(run, model.to_dict())
        except Exception as exc:                          # noqa: BLE001
            print(f"library: could not save model {run}: {exc}", file=sys.stderr)

    def forget_plate_model(self, confirm: bool = False):
        """Drop the learned plate model and its marks, back to hand-marking.

        The learned IS marks stay in the pick table until they are cleared
        there; this only forgets the model that propagates to other wells, so
        the operator can teach it again from a different set of seeds.
        """
        if confirm and not self._confirm(
                "Forget learned standard",
                "Forget the learned standard for this plate?\n"
                "You will have to teach it again from marked wells."):
            return
        self._auto_is_model = None
        self._auto_is_model_note = ""
        self._auto_models = {}
        self._auto_saved_model = None
        self._auto_saved_run = ""
        self.status_var.set(
            "Forgot the learned plate model. The IS marks already written to "
            "the pick table\nremain until you clear them there.")

    def auto_use_saved_model(self):
        """Load a standard fitted on an earlier plate, to seed this one.

        Every fitted standard is written to the library, so a shape learned
        once can be handed to a later plate of the same assay without
        re-marking the wells it took to fit it.  It is used only for a run that
        has no marks of its own to fit from -- a plate the operator has already
        marked always wins -- and is applied by the next Auto-genotype.
        "Forget learned standard" drops it again.
        """
        try:
            stored = mark_library.saved_models()
        except Exception:                                 # noqa: BLE001
            stored = []
        import genotyping
        picks = []
        for run, updated, data in reversed(stored):        # newest first
            try:
                model = genotyping.PlateISModel.from_dict(data)
            except Exception:                              # noqa: BLE001
                model = None
            if model is not None:
                picks.append((run, str(updated)[:16], model))
        if not picks:
            messagebox.showinfo(
                "Use a saved standard",
                "No standard is stored yet.\n\nA plate's standard is saved "
                "the first time it is\nlearned (Semi automatic, or Auto "
                "genotype on a marked\nplate) and can then seed a later "
                "plate here.")
            return
        lines = [f"{i}) {run}   ({updated})\n      {model.describe_plate()}"
                 for i, (run, updated, model) in enumerate(picks, start=1)]
        choice = simpledialog.askinteger(
            "Use a saved standard",
            "Seed this plate with a standard fitted earlier.\nA run with marks "
            "of its own still fits them first.\n\n"
            + "\n".join(lines) + "\n\nNumber:",
            parent=self, minvalue=1, maxvalue=len(picks))
        if not choice:
            return
        run, _updated, model = picks[choice - 1]
        self._auto_saved_model = model
        self._auto_saved_run = run
        self._auto_is_model = model
        self._auto_is_model_note = f"seeded from {run}: {model.describe_plate()}"
        self.status_var.set(
            f"Saved standard from {run} loaded — the next Auto-genotype on a "
            f"run with no marks uses it ({model.describe_plate()}).")

    def _auto_learn_from_marks(self, targets, is_c, sa_c, base):
        """Fit the plate model from the marks on this plate, when there are any.

        Marking a few wells and then hitting Auto is the workflow people
        actually use, so the model is fitted here too rather than only by the
        separate Semi automatic item -- otherwise those marks silently protect
        only the marked wells and the rest of the plate falls back to the
        no-standard path, which is how a plate comes back as a handful of calls
        and ninety-some no-calls.

        The geometry still comes from nowhere but the operator's marks: this
        fits exactly what Semi automatic would have fitted, from the same
        seeds, and writes the placements into the pick table the same way.
        Marks restored from the library count like hand marks -- that is the
        point of saving them.  Nothing is invented when there is nothing (or
        almost nothing) to learn from: it just returns and the plate is
        genotyped as marked.  ``targets`` must be one run's wells; the model
        is fitted per run and registered under it.
        """
        import genotyping
        runs = {p.parent.name for p in targets}
        if len(runs) != 1:
            return
        run = next(iter(runs))
        try:
            is_col = genotyping.acgt_index_for_channel(base, is_c)
            samp_col = genotyping.acgt_index_for_channel(base, sa_c)
        except ValueError:
            return
        seeds, traces = {}, {}
        for path in targets:
            try:
                doc = self._ensure_doc(path)
                pk = self._ensure_picker(path)
            except Exception:
                continue
            traces[path.stem] = np.asarray(doc.acgt, dtype=float)
            if pk.std:
                seeds[path.stem] = [int(pair[0]) for pair in pk.std]
        if len(seeds) < 2:
            return
        self.status_var.set(
            f"Learning the standard from {len(seeds)} marked well"
            f"{'s' if len(seeds) != 1 else ''}…")
        self.update_idletasks()
        try:
            model, found = genotyping.semi_auto_plate_model(
                traces, seeds, is_col, samp_col=samp_col)
        except ValueError:
            return
        added, pairs = 0, []
        for well, (scans, how, label, _score) in found.items():
            path = next((p for p in targets if p.stem == well), None)
            if path is None:
                continue
            pk = self._ensure_picker(path)
            if pk.std:
                continue            # an operator mark is never overwritten
            names = ["HOM1", "HOM2", "HET1", "HET2"] if len(scans) >= 4 \
                else ["HOM1", "HOM2", "HET"]
            pk.std = [(x, names[i]) for i, x in enumerate(scans[:len(names)])]
            pk.length_bp = None
            pk.std_auto = how
            for x in scans[:len(names)]:
                pk.add_std_mark(x, is_col)
            pairs.append((path, pk))
            added += 1
        self._library_store(*pairs)
        self._remember_model(run, model)
        self._auto_is_model = model
        self._auto_is_model_note = model.describe_plate()
        self._build_pick_table()
        self.redraw()
        self.status_var.set(
            f"Learned the standard from {len(seeds)} marked well(s): "
            f"{model.describe_plate()} — found in {len(found)} well(s), "
            f"{added} newly marked.")
        return model

    def auto_genotype_wells(self):
        """Score the sample window with no clicking, and show the results.

        Only the selection is taken when there is one; otherwise every file in
        the sample list, because selecting 96 files one at a time was pure
        friction.  Progress goes to the status bar as it goes and the rows land
        in their own table, separate from the manual pick/area table, so the
        two never overwrite each other.
        """
        import genotyping
        targets = self._auto_targets()
        if not targets:
            messagebox.showinfo(
                "Auto-genotype sample window",
                "The sample window is empty — add a data folder or run first.")
            return
        is_c = int(self._auto_is_channel.get())
        sa_c = int(self._auto_sample_channel.get())
        if is_c == sa_c:
            messagebox.showerror(
                "Auto-genotype sample window",
                f"Ch{is_c} is set as both the internal standard and the "
                "sample.\n\nUse Auto genotyping ▸ Channel "
                "roles to\npoint them at two different channels.")
            return
        # One standard shape per run: fit each run's from its own marks (marks
        # restored from the library count), so a window holding several runs
        # gets all of them genotyped instead of one run's shape applied
        # everywhere.  Marking a few wells and pressing Auto is the way this
        # gets used, so the fitting happens here and not in a separate step.
        groups = {}
        for p in targets:
            groups.setdefault(p.parent.name, []).append(p)
        models = {}
        for run, paths in groups.items():
            # each run in its own dye order (declared by its files, or chosen)
            run_base = self._doc_order(self._ensure_doc(paths[0]))
            models[run] = (self._auto_learn_from_marks(paths, is_c, sa_c, run_base)
                           or self._auto_models.get(run)
                           or self._auto_saved_model)
        new_rows = []
        self.status_var.set(f"Auto genotyping {len(targets)} wells…")
        self.update_idletasks()
        for i, path in enumerate(targets, start=1):
            try:
                doc = self._ensure_doc(path)
            except Exception as e:            # unreadable file, not fatal
                new_rows.append(
                    {"run": path.parent.name, "well": path.stem,
                     "call": "no-call", "frac": 0.0, "flags": "load-error",
                     "hom1": 0.0, "hom2": 0.0, "het1": 0.0, "het2": 0.0,
                     "snr1": 0.0, "snr2": 0.0, "snr3": 0.0, "snr4": 0.0,
                     "is_channel": is_c, "sample_channel": sa_c,
                     "std_scans": "", "reason": str(e)})
            else:
                # Hand over the operator's own STD picks for this well when they
                # exist.  find_is_quartet accepts any equimolar set, so on a
                # weak-IS plate it can prefer four equal noise ripples to the
                # real standard; the operator's marks are authoritative.
                #
                # Marks the semi-automatic pass wrote are NOT treated as manual.
                # They came out of the plate model, so re-detecting them through
                # it is what produces the source and confidence columns -- and
                # feeding them back as "manual" would report every learned well
                # as an operator mark and hide exactly the wells worth checking.
                manual_std = None
                try:
                    pk = self._ensure_picker(path)
                    if pk.std and not pk.std_auto:
                        # pk.std is [(scan, name), ...]; the engine wants scans.
                        manual_std = [int(pair[0]) for pair in pk.std]
                except Exception:
                    manual_std = None
                new_rows.append(genotyping.auto_genotype(
                    doc, is_channel=is_c, sample_channel=sa_c,
                    base_order=self._doc_order(doc), cut=genotyping.DEFAULT_IS_CUT,
                    run_name=path.parent.name,
                    std_scans_manual=manual_std,
                    is_model=models.get(path.parent.name),
                    min_het_frac=float(self._auto_min_het_frac.get())))
            if i % 8 == 0 or i == len(targets):
                self.status_var.set(f"Auto genotyping… {i}/{len(targets)}")
                self.update_idletasks()
        # What was measured and called goes to the library as it stands, so
        # the machine-learning export has a labelled row for every well the
        # plate produced -- not only the ones with marks.
        # Through the same funnel as Genotype plate: a well the operator
        # corrected keeps the correction (the new engine answer is kept
        # beside it), and other runs' rows stay in the table.
        kept = self._adopt_results(new_rows)
        calls = {}
        for r in new_rows:
            calls[r["call"]] = calls.get(r["call"], 0) + 1
        summary = ", ".join(f"{v} {k}" for k, v in sorted(calls.items()))
        # Without a learned model, wells with no hand mark cannot be scored at
        # all -- there is no built-in geometry to fall back on, deliberately.
        # Say so up front rather than returning a table of no-calls the user has
        # to work out the meaning of.
        unplaced = sum(1 for r in new_rows
                       if r.get("std_source") in ("none", ""))
        note = ""
        if unplaced and self._auto_is_model is None:
            note = (f"  {unplaced} well(s) had no hand-marked standard: run "
                    "Auto genotyping ▸\n  Semi automatic "
                    "standard first.")
        elif unplaced:
            note = f"  {unplaced} well(s) had no standard placed."
        if self._auto_is_model_note:
            note = f"  {self._auto_is_model_note}" + note
        self.status_var.set(
            f"Auto-genotyped {len(new_rows)} wells "
            f"(standard Ch{is_c}, sample Ch{sa_c}): {summary}.{note}"
            + (f"  {kept} corrected well(s) kept your call." if kept else ""))
        self.redraw()

    # ------------------------------------------------- one engine, one result
    def genotype_plate_runs(self, runs, assay="plate vote", is_ch=None, sa_ch=None,
                            matrix=None):
        """Genotype whole runs with the SNP engine
        (:func:`snp_genotyping.genotype_plate`) and make its rows the result
        set every view reads: the table, the plate map, the overlay, Save.

        *assay* is "plate vote" (the standard found by the plate's own
        agreement) or a template name in ``ctce_standard.TEMPLATES`` (REV3L
        #668/#672...), which also names alleles past Homo2 ("2/4").  A well
        the operator corrected keeps the correction: the new engine call is
        recorded beside it, not over it."""
        import snp_genotyping as sg
        import ctce_standard as cs
        tpl = None if assay == "plate vote" else cs.TEMPLATES[assay]
        if tpl is not None and tpl.channels:
            is_ch = is_ch or tpl.channels[0]
            sa_ch = sa_ch or tpl.channels[1]
        self._snp_rows = getattr(self, "_snp_rows", {})
        new_rows = []
        for run in runs:
            files = self._plate_files(run)
            docs = {}
            for i, (rc, path) in enumerate(sorted(files.items())):
                if i % 12 == 0:
                    self.status_var.set(f"Genotype plate: loading {run} "
                                        f"({i + 1}/{len(files)})…")
                    self.update_idletasks()
                try:
                    docs[path.stem] = self._ensure_doc(path)
                except Exception:                          # noqa: BLE001
                    continue
            if not docs:
                continue
            self.status_var.set(f"Genotype plate: calling {run}…")
            self.update_idletasks()
            order = self._doc_order(next(iter(docs.values())))
            raw = sg.genotype_plate(docs, base_order=order, is_channel=is_ch,
                                    sample_channel=sa_ch, run_name=run,
                                    matrix=matrix, template=assay if tpl else None)
            self._snp_rows[run] = raw
            for w in sorted(raw):
                new_rows.append(snp_table_row(raw[w], run, assay, is_ch or 0, sa_ch or 0))
        done = {r["run"] for r in new_rows}
        kept = self._adopt_results(new_rows, replace_runs=done)
        counts = {}
        for r in new_rows:
            g = genotype_of(r) or "no-call"
            counts[g] = counts.get(g, 0) + 1
        summary = ", ".join(f"{n}× {g}" for g, n in sorted(counts.items(), key=lambda kv: -kv[1]))
        self.status_var.set(
            f"Genotyped {len(new_rows)} wells in {len(done)} run(s) ({assay}): {summary}"
            + (f"; {kept} corrected well(s) kept your call" if kept else ""))
        self.redraw()
        return new_rows

    def _adopt_results(self, new_rows, replace_runs=()):
        """Take an engine's fresh rows into the one result set the table,
        plate map, overlay and Save read -- for every engine alike.

        Corrections are carried over (:meth:`_keep_edits`); the rows replace
        the same wells (or, with *replace_runs*, those whole runs) in the
        session; the library stores engine answers and corrections under
        their own label.  Returns how many corrections were kept."""
        kept = self._keep_edits(new_rows)
        keys = {(r.get("run"), r.get("well")) for r in new_rows}
        replace_runs = set(replace_runs)
        self._auto_rows = [r for r in (getattr(self, "_auto_rows", None) or [])
                           if r.get("run") not in replace_runs
                           and (r.get("run"), r.get("well")) not in keys] + list(new_rows)
        self._library_store_results([r for r in new_rows if not is_edited(r)])
        self._library_store_results([r for r in new_rows if is_edited(r)],
                                    label_source="edited")
        self._overlay_full_pending = True
        if getattr(self, "_auto_tree", None) is None:
            self._build_auto_table()
        else:
            self._sync_geno_table()
        return kept

    def _keep_edits(self, new_rows):
        """Carry the operator's corrections onto freshly genotyped rows.  The
        engine's new answer is kept beside the correction (``engine_call``,
        ``engine_genotype``), so a later Revert goes to what it says now."""
        kept = 0
        index = {(x.get("run"), x.get("well")): x
                 for x in (getattr(self, "_auto_rows", None) or [])}
        for r in new_rows:
            old = index.get((r.get("run"), r.get("well")))
            if old is None:
                old = ((self._library_wells(r["run"]) or {}).get(r["well"]) or {}).get("result")
            if old and old.get("reviewed") and not is_edited(old):
                if (old.get("call"), genotype_of(old)) == (r.get("call"), genotype_of(r)):
                    r["reviewed"] = old["reviewed"]
                    r["history"] = list(old.get("history") or [])
                continue
            if not old or not is_edited(old):
                continue
            r["engine_call"], r["engine_genotype"] = r.get("call", ""), genotype_of(r)
            r["call"], r["genotype"] = old.get("call", r.get("call", "")), genotype_of(old)
            r["history"] = list(old.get("history") or [])
            r["edited"] = True
            kept += 1
        return kept

    def genotype_plate_dialog(self):
        """Auto genotyping ▸ Genotype plate…: pick runs and the assay."""
        import ctce_standard as cs
        runs = self._plate_runs()
        if not runs:
            messagebox.showinfo("Genotype plate", "Add a data folder first.")
            return None
        win = tk.Toplevel(self)
        win.title("Genotype plate")
        win.transient(self)
        frm = ttk.Frame(win, padding=12)
        frm.pack(fill=tk.BOTH, expand=True)
        ttk.Label(frm, text="Runs").grid(row=0, column=0, sticky="nw")
        lb = tk.Listbox(frm, selectmode=tk.EXTENDED, height=min(8, len(runs)),
                        exportselection=False, width=40)
        for r in runs:
            lb.insert(tk.END, r)
        active = {p.parent.name for p in (self.selected or [])} or {runs[0]}
        for i, r in enumerate(runs):
            if r in active:
                lb.selection_set(i)
        lb.grid(row=0, column=1, columnspan=3, sticky="ew", pady=(0, 8))
        lvs = ttk.Scrollbar(frm, orient=tk.VERTICAL, command=lb.yview)
        lvs.grid(row=0, column=4, sticky="ns", pady=(0, 8))
        lb.configure(yscrollcommand=lvs.set)
        prefs = mark_library.load_prefs()
        assays = ["plate vote"] + list(cs.TEMPLATES)
        assay = tk.StringVar(value=prefs.get("snp_assay") if prefs.get("snp_assay") in assays
                             else "plate vote")
        ttk.Label(frm, text="Assay").grid(row=1, column=0, sticky="w")
        acb = ttk.Combobox(frm, textvariable=assay, values=assays, state="readonly", width=16)
        acb.grid(row=1, column=1, sticky="w")
        note = ttk.Label(frm, foreground="#555", wraplength=360, justify=tk.LEFT)
        note.grid(row=2, column=1, columnspan=3, sticky="w", pady=(2, 8))
        chans = ["auto", "1", "2", "3", "4"]
        is_v, sa_v = tk.StringVar(value="auto"), tk.StringVar(value="auto")
        ttk.Label(frm, text="Standard on").grid(row=3, column=0, sticky="w")
        ttk.Combobox(frm, textvariable=is_v, values=chans, state="readonly",
                     width=6).grid(row=3, column=1, sticky="w")
        ttk.Label(frm, text="Sample on").grid(row=3, column=2, sticky="e", padx=(8, 4))
        ttk.Combobox(frm, textvariable=sa_v, values=chans, state="readonly",
                     width=6).grid(row=3, column=3, sticky="w")
        mat = tk.BooleanVar(value=False)
        ttk.Checkbutton(frm, text="Remove dye overlap (the plate's own matrix)",
                        variable=mat).grid(row=4, column=1, columnspan=3, sticky="w", pady=(8, 0))

        def on_assay(_e=None):
            a = assay.get()
            if a == "plate vote":
                note.configure(text="The standard is found by the plate's own wells "
                                    "agreeing on its spacing.")
                is_v.set("auto"), sa_v.set("auto")
            else:
                t = cs.TEMPLATES[a]
                extra = ", ".join(n for n, _ in t.alleles)
                note.configure(text=f"Template {a}: band proportions from marked wells"
                               + (f"; names allele {extra} past Homo2" if extra else "") + ".")
                if t.channels:
                    is_v.set(str(t.channels[0])), sa_v.set(str(t.channels[1]))
        acb.bind("<<ComboboxSelected>>", on_assay)
        on_assay()
        result = {}

        def go(_e=None):
            picked = [runs[i] for i in lb.curselection()]
            if not picked:
                return
            prefs = mark_library.load_prefs()
            prefs["snp_assay"] = assay.get()
            mark_library.save_prefs(prefs)
            result["runs"] = picked
            win.destroy()
            result["rows"] = self.genotype_plate_runs(
                picked, assay.get(),
                None if is_v.get() == "auto" else int(is_v.get()),
                None if sa_v.get() == "auto" else int(sa_v.get()),
                "peaks" if mat.get() else None)
        btns = ttk.Frame(frm)
        btns.grid(row=5, column=0, columnspan=4, sticky="e", pady=(12, 0))
        ttk.Button(btns, text="Genotype", command=go).pack(side=tk.RIGHT)
        ttk.Button(btns, text="Cancel", command=win.destroy).pack(side=tk.RIGHT, padx=6)
        win.bind("<Return>", go)
        win.bind("<Escape>", lambda e: win.destroy())
        win._go = go
        return win

    def _build_auto_table(self):
        """The genotyping table under the graphs.

        Every row the plate has, with the call, the standard it was read
        against and the peaks the call came from -- the three things an
        operator needs to judge a well, in one place under the traces that
        show them.

        It must not replace the pick table.  Manual STD picks are the ground
        truth for this assay -- auto-genotyping defers to them -- and the pick
        table is what ``_gen_save`` writes, so manual picking takes this slot
        over while it is on and hands it back on exit, rather than the two
        tables fighting for the same space.

        Built once and refilled by ``_sync_geno_table``; the rows come from
        this session's auto-genotype overlaid on the library, so a restart
        still shows the plate that was scored before it.
        """
        if self._auto_tree is not None:
            try:
                self._auto_tree.master.destroy()
            except tk.TclError:
                pass
            self._auto_tree = None
            self._auto_table = None
        cols = ("well", "call", "genotype", "bases", "frac", "hom1", "hom2", "het1", "het2",
                "snr1", "snr2", "snr3", "snr4", "ispeaks", "called", "conf",
                "flags", "reason")
        self._auto_cols = cols              # the editors address columns by
        #                                name, so a new column cannot shift one
        tblf = ttk.Frame(self.below)
        bar = ttk.Frame(tblf)
        bar.pack(fill=tk.X, padx=2, pady=(2, 0))
        ttk.Label(bar, text="double-click a call, genotype or the IS peaks to "
                            "correct them · yellow = your correction").pack(side=tk.LEFT)
        ttk.Button(bar, text="Save table\u2026",
                   command=self.auto_genotype_save).pack(side=tk.RIGHT)
        # The pick table has to exist and be visible for manual picks to stay
        # saveable, so build it if auto-genotyping is the first thing run.
        if self.pick_tree is None and self.genotyping_active and not self.area_mode:
            self._build_pick_table()
        tree = ttk.Treeview(tblf, columns=cols, show="headings", height=8)
        widths = {"well": 56, "call": 74, "genotype": 64, "bases": 52, "frac": 48, "hom1": 56, "hom2": 56,
                  "het1": 56, "het2": 56, "snr1": 46, "snr2": 46, "snr3": 46,
                  "snr4": 46, "ispeaks": 104, "called": 104, "conf": 76,
                  "flags": 90, "reason": 200}
        left = ("well", "call", "genotype", "bases", "ispeaks", "called", "conf", "flags", "reason")
        headings = {"ispeaks": "IS peaks", "called": "called peaks"}
        for c in cols:
            tree.heading(c, text=headings.get(c, c))
            tree.column(c, width=widths[c],
                        anchor="w" if c in left else "e",
                        stretch=(c in ("reason", "flags", "ispeaks", "called")))
        # The operator's own standard marks are the ground truth this assay
        # defers to; tint those rows so they stand apart from learned ones.
        tree.tag_configure("manual", background="#EAF4FF")
        # A flagged well is the one worth a second look.  As plain text in a
        # column of mostly-blank cells it was easy to miss, so the row itself
        # turns red.
        tree.tag_configure("flagged", foreground="#B00020")
        # The operator's own corrections: a pale yellow, so a reviewed plate
        # shows at a glance which calls are a person's and which the engine's.
        tree.tag_configure("edited", background="#FFF6CC")
        # Double-click opens the editor for call or IS
        tree.bind("<Double-1>", self._auto_edit_call)
        # Selecting a line navigates: the table is a second view of the same
        # wells, so it moves the graphs rather than only highlighting itself.
        tree.bind("<<TreeviewSelect>>", self._geno_row_select)
        # Same arrow paging as the pick table, so the graph keeps moving under
        # the cursor whichever table the operator is reading from.
        for seq in ("<Up>", "<Down>", "<Left>", "<Right>",
                    "<Page_Up>", "<Page_Down>"):
            tree.bind(seq, self._page_key)
        box = ttk.Frame(tblf)                 # the bar above is packed: grid apart
        box.pack(fill=tk.BOTH, expand=True)
        _scrolled(box, tree)
        self._auto_tree = tree
        self._auto_table = tblf
        # Which pane owns the slot underneath the graphs is decided in one
        # place, so building the table -- after a run, or on a restart's first
        # load -- can never leave it sitting there unattached while a manual
        # mode has already claimed the space.
        self._below_refresh()
        self._sync_geno_table()

    def _geno_row_source(self):
        """The table's rows: this session's results over the library's.

        The library half is what makes a restart still show the plate -- the
        scored calls live on disk -- and this session's own rows win where
        they overlap, because they are what the engine just measured.  Only
        the runs in play are read, so an unrelated plate in the library does
        not appear under whichever traces are open.
        """
        rows, index = [], {}
        runs = {r.get("run") for r in self._auto_rows if r.get("run")}
        runs |= {p.parent.name for p in (self.files or [])}
        runs |= {p.parent.name for p in (self.selected or [])}
        for run in sorted(x for x in runs if x):
            wells = self._library_wells(run) or {}
            for well in sorted(wells):
                res = (wells.get(well) or {}).get("result")
                if not res:
                    continue
                row = dict(res)
                row["run"], row["well"] = run, well
                rows.append(row)
                index[(run, well)] = row
        for r in self._auto_rows:
            key = (r.get("run"), r.get("well"))
            old = index.get(key)
            if old is None:
                rows.append(r)
            else:
                for j, existing in enumerate(rows):
                    if existing is old:
                        rows[j] = r
                        break
            index[key] = r
        return rows

    def _sync_geno_table(self):
        """Refill the table -- after a run, an edit, or a restart's load."""
        tree = getattr(self, "_auto_tree", None)
        if tree is None:
            return
        tree.delete(*tree.get_children())
        self._geno_rows = self._geno_row_source()
        self._auto_iids = {}
        bases = self._assay_bases()
        for i, r in enumerate(self._geno_rows):
            # IS peak column: where the standard was found, so the operator can
            # eyeball it against the traces -- ``std_scans`` is set for both
            # detection and manual marks, ``std_scans_manual`` backs it up.
            ispeaks = r.get("std_scans", "") or r.get("std_scans_manual", "")
            conf = " ".join(x for x in (
                r.get("std_source", ""),
                r.get("std_conf", ""),
                (f"{r.get('std_score', 0.0):.2f}" if r.get("std_score") else ""),
            ) if x)
            iid = str(i)
            tree.insert("", tk.END, iid=iid, values=(
                r.get("well", ""), r.get("call", ""), genotype_of(r),
                bases(r),
                f"{r.get('frac', 0.0):.3f}",
                f"{r.get('hom1', 0.0):.0f}", f"{r.get('hom2', 0.0):.0f}",
                f"{r.get('het1', 0.0):.0f}", f"{r.get('het2', 0.0):.0f}",
                f"{r.get('snr1', 0.0):.0f}", f"{r.get('snr2', 0.0):.0f}",
                f"{r.get('snr3', 0.0):.0f}", f"{r.get('snr4', 0.0):.0f}",
                ispeaks, r.get("sample_scans", ""), conf,
                r.get("flags", ""), r.get("reason", "")))
            tags = []
            if r.get("std_source") == "manual":
                tags.append("manual")
            if (r.get("flags") or "").strip():
                tags.append("flagged")
            if is_edited(r):
                tags.append("edited")
            if tags:
                tree.item(iid, tags=tuple(tags))
            self._auto_iids[(r.get("run"), r.get("well"))] = iid
        self._plate_map_refresh()
        self._overlay_follow(full=getattr(self, "_overlay_full_pending", False))
        self._overlay_full_pending = False
        # the refill cleared the tree's selection: let the rows of the wells
        # on screen be marked again even though the wells did not change
        self._followed = None
        self._below_refresh()
        self._below_follow()

    def _below_target(self):
        """Which pane belongs under the graphs right now, or None."""
        if getattr(self, "genotyping_active", False):
            return "pick"
        if getattr(self, "_below_mode", "geno") == "sequence":
            return "seq"
        if getattr(self, "_auto_table", None) is None:
            return "seq"
        shown_runs = {Path(p).parent.name
                      for p in self._shown_files(self._graph_count())}
        if self.always_table.get() or any(
                r.get("run") in shown_runs for r in (getattr(self, "_geno_rows", None) or [])):
            return "geno"
        # Nothing genotyped for these runs: the table would be an empty strip.
        # Show the called sequence if a shown well has one, else nothing.
        for p in self._shown_files(self._graph_count()):
            doc = self.docs.get(str(Path(p).resolve()))
            if doc is not None and getattr(doc, "sequence", ""):
                return "seq"
        return None

    def _set_below_visible(self, show):
        """Add or take away the lower pane, keeping the height it was given."""
        vs = getattr(self, "vsplit", None)
        if vs is None or show == self._below_shown:
            return
        if show:
            self.vsplit.add(self.below, weight=1)
            self._below_shown = True

            def _restore():
                try:
                    total = self.vsplit.winfo_height()
                    want = self._below_sash or max(120, int(total * 0.24))
                    self.vsplit.sashpos(0, max(80, total - want))
                except tk.TclError:
                    pass
            self.after_idle(_restore)
        else:
            try:
                total = self.vsplit.winfo_height()
                self._below_sash = max(60, total - self.vsplit.sashpos(0))
            except tk.TclError:
                pass
            self.vsplit.forget(self.below)
            self._below_shown = False

    def _below_refresh(self):
        """Pack exactly one pane under the graphs, and title the slot.

        Manual picking and area measuring take the slot for their own table;
        otherwise it is the genotyping table, or the basecalled sequence when
        the toggle asks for it.  One place decides this so entering a mode,
        leaving it and swapping the toggle can never leave two panes stacked.
        When none of them has anything to say, the slot is removed and the
        graphs get the room.
        """
        target = self._below_target()
        upd = getattr(self, "_update_mode_banner", None)
        if upd is not None:
            upd()
        self._set_below_visible(target is not None)
        pick = getattr(self, "pick_table", None)
        geno = getattr(self, "_auto_table", None)
        seq = getattr(self, "seq_text", None)
        want = {"pick": pick, "geno": geno, "seq": seq}.get(target)
        if want is None or getattr(self, "_below_packed", None) is not want:
            for w in (pick, geno, seq):
                if w is None or w is want:
                    continue
                try:
                    w.pack_forget()
                except tk.TclError:
                    pass
            if want is not None:
                try:
                    want.pack(fill=tk.BOTH, expand=True, padx=4, pady=2)
                except tk.TclError:
                    want = None
            self._below_packed = want
        title = {"pick": ("Measured areas" if getattr(self, "area_mode", False)
                          else "Picked peaks"),
                 "seq": "Called sequence", "geno": "Genotyping"}.get(target, "")
        hdr = getattr(self, "seq_hdr", None)
        if hdr is not None:
            try:
                hdr.config(text=title)
            except tk.TclError:
                pass
        btn = getattr(self, "seq_btn", None)
        if btn is not None:
            try:
                btn.config(text=("Show sequence" if getattr(
                    self, "_below_mode", "geno") == "geno"
                    else "Show genotyping"))
            except tk.TclError:
                pass

    def _toggle_below(self):
        """Swap the pane under the graphs between the genotyping table and the
        basecalled sequence.  Manual picking owns the slot while it is on."""
        if getattr(self, "genotyping_active", False):
            return
        self._below_mode = ("sequence"
                            if getattr(self, "_below_mode", "geno") == "geno"
                            else "geno")
        self._below_refresh()
        if self._below_mode == "sequence":
            self._show_sequence()
        else:
            self._below_follow()

    def _below_follow(self):
        """Move the table to the wells the graphs are showing.

        Paging through the traces should not leave the operator hunting for
        matching rows: the table scrolls to the batch on screen and marks it,
        so the two always describe the same wells.
        """
        tree = getattr(self, "_auto_tree", None)
        iids = getattr(self, "_auto_iids", None)
        if tree is None or not iids:
            return
        if getattr(self, "_below_mode", "geno") != "geno":
            return
        if getattr(self, "genotyping_active", False):
            return                       # the pick table owns this slot
        paths = list((getattr(self, "selected", None) or
                      [])[: self._graph_count()])
        shown = [iids[(p.parent.name, p.stem)]
                 for p in paths
                 if (p.parent.name, p.stem) in iids]
        if not shown or tuple(shown) == getattr(self, "_followed", None):
            return
        self._followed = tuple(shown)
        # Remember what this marking is, so the selection handler can tell the
        # table's own batch mark from an operator clicking a line: the two look
        # identical to <<TreeviewSelect>>, and mistaking one for the other
        # would drag the graphs to whichever row the batch happened to start
        # at every time the page moved.
        self._geno_programmatic = tuple(shown)
        self._geno_selecting = True
        try:
            tree.selection_set(shown)
            first = tree.index(shown[0]) if shown else 0
            total = max(1, len(tree.get_children()))
            tree.yview_moveto(float(first) / total)
            # keep selection
            tree.selection_set(shown)
        except tk.TclError:
            pass
        finally:
            self._geno_selecting = False

    def _geno_row_select(self, _evt=None):
        """Clicking a line in the table brings that well's trace up, first.

        The table and the graphs describe the same wells, so picking a line
        should show the trace it is about instead of making the operator hunt
        for it in the file list; with several traces on screen it goes to the
        top, which is the slot the eye is already on.  The rest of the window
        stays as it was -- the point is to look at one well more closely, not
        to turn the page.
        """
        if getattr(self, "_geno_selecting", False):
            return                      # our own marking, mid-flight
        if getattr(self, "genotyping_active", False):
            return                      # manual picking owns this slot
        tree = getattr(self, "_auto_tree", None)
        if tree is None:
            return
        sel = tuple(tree.selection())
        if not sel or sel == getattr(self, "_geno_programmatic", None):
            return                      # a batch mark, not an operator's click
        try:
            row = self._geno_row(int(sel[0]))
        except (TypeError, ValueError):
            return
        if row is None:
            return
        well = row.get("well", "")
        path = self._path_for_run_well(row.get("run"), well)
        if path is None:
            self.status_var.set(
                f"{well or 'That well'}'s trace is not open in this window.")
            return
        n = self._graph_count()
        current = [Path(p) for p in (getattr(self, "selected", None) or [])]
        if path in current:
            window = [path] + [p for p in current if p != path][:n - 1]
        else:
            files = [Path(p) for p in (getattr(self, "files", None) or [])]
            if path in files:
                k = files.index(path)
                window = [files[(k + j) % len(files)] for j in range(n)]
            else:
                window = [path] + current[:n - 1]
        if window == current:
            return                      # already at the top of the window
        self.selected = window
        # The file list has to agree with the graphs, or the next page starts
        # from where the old selection was and the two drift apart.
        idxs = []
        for p in window:
            for i, q in enumerate(getattr(self, "files", None) or []):
                if Path(q) == p:
                    idxs.append(i)
                    break
        if idxs:
            try:
                self.file_list.selection_clear(0, tk.END)
                for i in idxs:
                    self.file_list.selection_set(i)
                self.file_list.see(idxs[0])
            except tk.TclError:
                pass
            self.cycle_pos = idxs[0]
        self.status_var.set(f"{well}: top of the graphs "
                            f"({len(window)} shown)")
        self.redraw()

    def _geno_row(self, i):
        """The table's row *i*: the dict the table is showing.

        The table is this session's rows laid over the library's, so its index
        is not an index into ``_auto_rows`` -- editing through the session list
        reached the wrong well as soon as any library-only row was on screen.
        """
        rows = getattr(self, "_geno_rows", None) or []
        return rows[i] if 0 <= i < len(rows) else None

    def _adopt_row(self, row):
        """Take *row* into this session, so edits and Save can reach it.

        A row only the library has is a copy of what is on disk; changing it
        would change nothing anyone can reload.  Adopting swaps it in under
        its own (run, well), so the next save carries the operator's version
        instead of the engine's.
        """
        key = (row.get("run"), row.get("well"))
        rows = getattr(self, "_auto_rows", None)
        if rows is None:
            rows = self._auto_rows = []
        for j, existing in enumerate(rows):
            if (existing.get("run"), existing.get("well")) == key:
                rows[j] = row
                return row
        rows.append(row)
        return row

    def _path_for_run_well(self, run, well):
        """The open trace file for (run, well), or None when it is not loaded."""
        for p in list(self.selected or []) + list(self.files or []):
            p = Path(p)
            if p.parent.name == run and p.stem == well:
                return p
        return None

    def _geno_col(self, name):
        """Treeview column id for a named table column (``"#2"`` is call)."""
        cols = getattr(self, "_auto_cols", None) or ()
        if name not in cols:
            return ""
        return f"#{cols.index(name) + 1}"

    def _std_scans_of(self, row):
        """A row's standard as four ints, empty when it has none."""
        val = row.get("std_scans") or row.get("std_scans_manual") or ""
        parts = (val.replace(",", "/").split("/") if isinstance(val, str)
                 else list(val))
        try:
            return [int(float(p)) for p in parts if str(p).strip()][:4]
        except (TypeError, ValueError):
            return []

    def _auto_edit_call(self, event):
        """Double-click a table cell to correct it.

        The engine's call is a suggestion scored from one plate's noise and one
        well's standard; the operator's eye and the clinical context override
        it.  The override edits the row in place -- the same dict the Save
        button writes -- so a corrected call survives export instead of living
        only on screen.  A small dialog (not an inline widget) is used because
        the combobox popdown steals focus and would clobber an inline editor.

        Which column was hit picks the editor: the call, or the standard's four
        scans (which re-read the well against them).
        """
        if getattr(self, "_auto_tree", None) is None or \
                getattr(self, "_auto_edit_win", None) is not None:
            return
        rowid = self._auto_tree.identify_row(event.y)
        if not rowid:
            return
        i = int(rowid)
        if self._geno_row(i) is None:
            return
        colid = self._auto_tree.identify_column(event.x)
        if colid in (self._geno_col("call"), self._geno_col("genotype")):
            self._auto_edit_call_at(i, event)
        elif colid == self._geno_col("ispeaks"):
            self._auto_edit_is_at(i, event)

    def _auto_edit_call_at(self, i, event=None):
        """Build the genotype-edit dialog for table row *i*.

        Positioned over the clicked cell when the table is really on screen;
        near the pointer otherwise (headless runs have no cell geometry)."""
        row = self._geno_row(i)
        if row is None or getattr(self, "_auto_edit_win", None) is not None:
            return
        from scorer import CALLS
        x = y = 0
        if event is not None:
            try:
                bbox = self._auto_tree.bbox(str(i), self._geno_col("call"))
                if bbox:
                    # bbox() is tree-relative; geometry() takes root-relative
                    # coordinates, so without the offset the dialog lands at
                    # the top-left corner of the screen instead of on the cell.
                    x = self._auto_tree.winfo_rootx() + bbox[0]
                    y = self._auto_tree.winfo_rooty() + bbox[1]
            except tk.TclError:
                pass
            if not x:
                x, y = int(event.x_root), int(event.y_root)
        win = tk.Toplevel(self)
        self._auto_edit_win = win
        win.title(f"Genotype \u2014 {row.get('well', '')}")
        win.transient(self)
        # Closing with the window-manager X has to release the editor slot,
        # or the next double-click is refused and the table looks dead.
        win.protocol("WM_DELETE_WINDOW", self._auto_edit_close)
        frm = ttk.Frame(win, padding=(8, 6))
        frm.pack(fill=tk.BOTH, expand=True)
        ttk.Label(frm, text="Genotype:").grid(row=0, column=0, sticky="w", padx=(0, 4))
        # A genotype in allele numbers ("2/4") or one of the scorer's calls;
        # the box is editable, so an allele the list does not offer can be typed.
        var = tk.StringVar(value=genotype_of(row) or row.get("call", ""))
        om = ttk.Combobox(frm, textvariable=var, width=12,
                          values=list(GENOTYPE_CHOICES) + [c for c in CALLS if c not in
                                                           ("hom-1", "hom-2", "het")])
        om.grid(row=0, column=1, sticky="w")
        note = tk.StringVar(value="")
        ttk.Label(frm, text="Note:").grid(row=1, column=0, sticky="w", padx=(0, 4), pady=(4, 0))
        ttk.Entry(frm, textvariable=note, width=28).grid(
            row=1, column=1, columnspan=4, sticky="ew", pady=(4, 0))
        win._apply = lambda: self._auto_edit_apply(i, var, note)
        win._revert = lambda: self._auto_edit_revert(i, note)
        win._var, win._note = var, note
        ttk.Button(frm, text="Apply", command=win._apply).grid(row=0, column=2, padx=(6, 2))
        ttk.Button(frm, text="Cancel", command=self._auto_edit_close).grid(row=0, column=3, padx=2)
        if "engine_call" in row:
            said = row.get("engine_genotype") or row.get("engine_call") or "no-call"
            ttk.Label(frm, foreground="#555", text=f"Engine said: {said}").grid(
                row=2, column=0, columnspan=2, sticky="w", pady=(4, 0))
            ttk.Button(frm, text="Revert to engine", command=win._revert).grid(
                row=2, column=2, columnspan=2, sticky="e", pady=(4, 0))
        hist = history_text(row)
        if hist:
            ttk.Label(frm, foreground="#555", text=hist.replace("; ", "\n"),
                      justify=tk.LEFT, wraplength=360).grid(
                row=3, column=0, columnspan=4, sticky="w", pady=(4, 0))
        # Enter commits the typed value and picking one applies at once,
        # the same single-gesture rhythm as a spreadsheet dropdown.
        om.bind("<Return>", lambda _e: win._apply())
        om.bind("<<ComboboxSelected>>", lambda _e: win._apply())
        win.bind("<Escape>", lambda _e: self._auto_edit_close())
        win.geometry(f"+{max(0, int(x))}+{max(0, int(y))}")
        om.focus_set()
        om.select_range(0, tk.END)
        self._grab_when_viewable(win)

    @staticmethod
    def _parse_genotype_entry(text):
        """(call, genotype) for what the operator typed, or None.

        "2/4" or "4" are genotypes; a scorer call ("het", "no-call") gives
        the genotype it stands for ("1/2", "")."""
        from scorer import CALLS
        t = str(text or "").strip().replace(" ", "")
        if is_genotype(t):
            alleles = t.split("/")
            if len(alleles) == 2 and alleles[0] == alleles[1]:
                t = alleles[0]
            elif len(alleles) == 2 and int(alleles[0]) > int(alleles[1]):
                t = f"{alleles[1]}/{alleles[0]}"
            return call_for_genotype(t), t
        c = t.lower().replace("_", "-")
        if c in CALLS:
            return c, genotype_of({"call": c})
        return None

    def _auto_edit_apply(self, i, var, note=None):
        """Commit the operator's override into the row that Save writes.

        The library records whose call it is: an operator's answer is a label
        worth training on, the engine's guess only a prediction.  The first
        change keeps the engine's answer beside it, and every change is
        logged in the row's history, so Revert and the export can say what
        the engine said and who changed it when.
        """
        row = self._geno_row(i)
        if row is None:
            self._auto_edit_close()
            return
        parsed = self._parse_genotype_entry(var.get())
        if parsed is None:
            messagebox.showerror(
                "Genotype", f"{var.get()!r} is not a genotype.\n"
                "Type allele numbers such as 2, 1/2 or 2/4, or pick a call.")
            return
        call, geno = parsed
        before = genotype_of(row) or row.get("call", "") or "no-call"
        after = geno or call
        if (call, geno) == (row.get("call", ""), genotype_of(row)):
            self._auto_edit_close()
            return
        record_edit(row, "genotype", before, after,
                    (note.get().strip() if note is not None else ""))
        row["call"], row["genotype"] = call, geno
        self._adopt_row(row)
        self._library_store_results([row], label_source="edited")
        self._auto_edit_close()
        self._sync_geno_table()

    def _auto_edit_revert(self, i, note=None):
        """Put the engine's own answer back on a corrected well.  The history
        keeps the correction and the revert, so nothing is lost."""
        row = self._geno_row(i)
        if row is None or "engine_call" not in row:
            self._auto_edit_close()
            return
        before = genotype_of(row) or row.get("call", "") or "no-call"
        call = row.get("engine_call") or "no-call"
        geno = row.get("engine_genotype") or ""
        record_edit(row, "revert", before, geno or call,
                    (note.get().strip() if note is not None else ""))
        row["call"], row["genotype"] = call, geno
        row["edited"] = False
        row["label_source"] = "engine"
        self._adopt_row(row)
        self._library_store_results([row], label_source="engine")
        self._auto_edit_close()
        self._sync_geno_table()

    def _auto_edit_close(self):
        win = getattr(self, "_auto_edit_win", None)
        if win is None:
            return
        self._auto_edit_win = None
        try:
            win.grab_release()
        except tk.TclError:
            pass
        try:
            win.destroy()
        except tk.TclError:
            pass

    # ------------------------------------------------------ review queue
    # Auto genotyping ▸ Review queue… (Ctrl+R): a strip above the genotyping
    # table walks through the wells worth a second look.  J / K next /
    # previous, 1 / 2 / H / N set the call (hom 1, hom 2, het 1/2, no-call),
    # E or F2 the full editor (for 2/4 and the like), Enter accepts the
    # engine's call, U undoes the last step, Esc closes the strip.  The list
    # is fixed when the queue starts (or the filter changes), so a well does
    # not vanish under the cursor when it is answered.
    def _rq_rows_by_key(self):
        return {(r.get("run"), r.get("well")): r
                for r in (getattr(self, "_geno_rows", None) or [])}

    def review_queue(self, which=None):
        """Open the review queue over the genotyping table."""
        if getattr(self, "genotyping_active", False):
            self.exit_genotyping_picking()
        if getattr(self, "_auto_tree", None) is None:
            self._build_auto_table()
        rows = getattr(self, "_geno_rows", None) or []
        if not rows:
            messagebox.showinfo(
                "Review queue", "Nothing genotyped to review yet.\n"
                "Run Auto genotyping ▸ Genotype plate… (Ctrl+G) first.")
            return None
        rq = getattr(self, "_rq", None) or {"undo": []}
        rq["filter"] = which or rq.get("filter") or "To check"
        self._rq = rq
        self._below_mode = "geno"
        self._rq_build_strip()
        self._rq_refilter(rq["filter"])
        return rq

    def _rq_refilter(self, which):
        rq = self._rq
        rq["filter"] = which
        shown = {Path(p).parent.name for p in (self.files or [])}
        rows = [r for r in (self._geno_rows or [])
                if (not shown or r.get("run") in shown) and in_review(r, which)]
        rq["keys"] = [(r.get("run"), r.get("well")) for r in rows]
        rq["pos"] = 0
        try:
            self._rq_filter_cb.set(which)
        except (AttributeError, tk.TclError):
            pass
        if not rq["keys"]:
            self._rq_info.set(f"{which}: nothing to go through. "
                              "Pick another list on the left, or Esc to close.")
            self.status_var.set(f"Review queue ({which}): no wells.")
            return
        self._rq_show()

    def _rq_build_strip(self):
        old = getattr(self, "_rq_strip", None)
        tbl = getattr(self, "_auto_table", None)
        try:
            if old is not None and old.winfo_exists() and old.master is tbl:
                return
        except tk.TclError:
            pass
        strip = tk.Frame(tbl, background="#EAF2D3", padx=4, pady=2)
        kids = tbl.pack_slaves()
        strip.pack(fill=tk.X, padx=2, pady=(2, 0), before=kids[0] if kids else None)
        tk.Label(strip, text="Review", background="#EAF2D3",
                 font="LimBold").pack(side=tk.LEFT, padx=(2, 4))
        cb = ttk.Combobox(strip, state="readonly", width=12, values=REVIEW_FILTERS)
        cb.set(self._rq.get("filter", "To check"))
        cb.pack(side=tk.LEFT)
        cb.bind("<<ComboboxSelected>>",
                lambda _e: (self._rq_refilter(cb.get()),
                            self.canvas.get_tk_widget().focus_set()))
        self._rq_filter_cb = cb
        # packed from the right: they read ◀ K · J ▶ · Accept · Undo · ✕
        for text, cmd, tip in (
                ("✕", self.review_queue_close, "Close the review queue (Esc)"),
                ("Undo U", self._rq_undo, "Undo the last answer (U)"),
                ("Accept ↵", self._rq_accept, "The call stands (Enter)"),
                ("J ▶", lambda: self._rq_step(1), "Next well (J)"),
                ("◀ K", lambda: self._rq_step(-1), "Previous well (K)")):
            b = ttk.Button(strip, text=text, command=cmd, width=len(text) + 1)
            b.pack(side=tk.RIGHT, padx=1)
            ToolTip(b, lambda t=tip: t)
        self._rq_info = tk.StringVar(value="")
        info = tk.Label(strip, textvariable=self._rq_info, background="#EAF2D3",
                        anchor="w")
        info.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=6)
        ToolTip(info, lambda: "J / K next / previous well · 1 hom 1 · 2 hom 2 · H het 1/2 · "
                      "N no-call · E or F2 the full editor (2/4, a note) · "
                      "Enter accept · U undo · Esc close")
        self._rq_strip = strip
        if not getattr(self, "_rq_bound", False):
            for seq in ("<KeyPress-j>", "<KeyPress-k>", "<KeyPress-J>", "<KeyPress-K>",
                        "<KeyPress-1>", "<KeyPress-2>", "<KeyPress-h>", "<KeyPress-H>",
                        "<KeyPress-n>", "<KeyPress-N>", "<KeyPress-e>", "<KeyPress-E>",
                        "<KeyPress-u>", "<KeyPress-U>", "<F2>", "<Return>", "<KP_Enter>"):
                self.bind(seq, self._rq_key, add="+")
            self._rq_bound = True

    def review_queue_close(self):
        strip = getattr(self, "_rq_strip", None)
        self._rq_strip = None
        if strip is not None:
            try:
                strip.destroy()
            except tk.TclError:
                pass
        if getattr(self, "_rq", None) is not None:
            self._rq = None
            self.status_var.set("Review queue closed.")

    def _rq_active(self):
        strip = getattr(self, "_rq_strip", None)
        try:
            return (getattr(self, "_rq", None) is not None and strip is not None
                    and strip.winfo_exists())
        except tk.TclError:
            return False

    def _rq_key(self, event):
        if not self._rq_active() or self._typing():
            return None
        if getattr(self, "_auto_edit_win", None) is not None:
            return None
        w = getattr(event, "widget", None)
        if w is not None and w is not self and not str(w).startswith(str(self.canvas.get_tk_widget())):
            try:
                if w.winfo_toplevel() is not self:
                    return None                  # a dialog's own keys
            except (tk.TclError, AttributeError):
                return None
            if w in (getattr(self, "folder_list", None), getattr(self, "file_list", None)) \
                    and event.keysym in ("Return", "KP_Enter"):
                return None                      # Enter opens runs / files there
        k = event.keysym.lower() if len(event.keysym) == 1 else event.keysym
        if k == "j":
            self._rq_step(1)
        elif k == "k":
            self._rq_step(-1)
        elif k in REVIEW_KEYS:
            self._rq_set(REVIEW_KEYS[k])
        elif k in ("e", "F2"):
            self._rq_edit()
        elif k in ("Return", "KP_Enter"):
            self._rq_accept()
        elif k == "u":
            self._rq_undo()
        else:
            return None
        return "break"

    def _rq_current(self):
        rq = getattr(self, "_rq", None)
        if not rq or not rq.get("keys"):
            return None, None
        key = rq["keys"][rq["pos"]]
        return key, self._rq_rows_by_key().get(key)

    def _rq_step(self, d):
        rq = getattr(self, "_rq", None)
        if not rq or not rq.get("keys"):
            return
        n = len(rq["keys"])
        new = rq["pos"] + d
        if not 0 <= new < n:
            self.status_var.set("End of the review queue." if d > 0
                                else "Start of the review queue.")
            return
        rq["pos"] = new
        self._rq_show()

    def _rq_show(self):
        """Bring the current well to the top of the graphs, zoomed on its
        standard, mark its table row and say why it is in the queue."""
        rq = self._rq
        key, row = self._rq_current()
        if row is None:
            self._rq_info.set(f"{key[1] if key else '?'}: no longer in the table")
            return
        self._show_geno_row(row)
        tree, iid = self._auto_tree, self._auto_iids.get(key)
        if tree is not None and iid is not None:
            self._geno_selecting = True
            try:
                tree.selection_set(iid)
                tree.see(iid)
            except tk.TclError:
                pass
            finally:
                self._geno_selecting = False
            self._geno_programmatic = (iid,)
        std = self._std_scans_of(row)
        if std and self._plot_axes and self._full_xlim is not None:
            lo, hi = min(std), max(std)
            pad = max(60.0, 0.6 * (hi - lo))
            self._zoom_to_scans(self._to_ref(0, lo - pad), self._to_ref(0, hi + pad))
        done = sum(1 for k in rq["keys"] if is_reviewed(self._rq_rows_by_key().get(k)))
        why = ", ".join(x for x in review_reasons(row)
                        if not (x == "no-call" and not genotype_of(row)))
        state = " · ✎ corrected" if is_edited(row) else (
            " · ✓ accepted" if row.get("reviewed") else "")
        geno = genotype_of(row) or row.get("call") or "no-call"
        self._rq_info.set(
            f"{rq['pos'] + 1} of {len(rq['keys'])} ({done} done) · {row.get('well')} "
            f"· {geno}" + (f" · {why}" if why else "") + state
            + "   ·   1 2 H N set · E edit")

    def _show_geno_row(self, row):
        """Put *row*'s well at the top of the graphs (see _geno_row_select)."""
        well = row.get("well", "")
        path = self._path_for_run_well(row.get("run"), well)
        if path is None:
            self.status_var.set(f"{well or 'That well'}'s trace is not open in this window.")
            return False
        n = self._graph_count()
        current = [Path(p) for p in (getattr(self, "selected", None) or [])]
        if path in current:
            window = [path] + [p for p in current if p != path][:n - 1]
        else:
            files = [Path(p) for p in (getattr(self, "files", None) or [])]
            if path in files:
                k = files.index(path)
                window = [files[(k + j) % len(files)] for j in range(n)]
            else:
                window = [path] + current[:n - 1]
        if window == current:
            return True
        self.selected = window
        idxs = []
        for p in window:
            for i, q in enumerate(getattr(self, "files", None) or []):
                if Path(q) == p:
                    idxs.append(i)
                    break
        if idxs:
            try:
                self.file_list.selection_clear(0, tk.END)
                for i in idxs:
                    self.file_list.selection_set(i)
                self.file_list.see(idxs[0])
            except tk.TclError:
                pass
            self.cycle_pos = idxs[0]
        self.redraw()
        return True

    @staticmethod
    def _rq_snapshot(row):
        return {k: (list(row[k]) if isinstance(row.get(k), list) else row[k])
                for k in _REVIEW_FIELDS if k in row}

    def _rq_commit(self, row, label_source):
        self._adopt_row(row)
        self._library_store_results([row], label_source=label_source)
        self._sync_geno_table()

    def _rq_set(self, text, note=""):
        """Set the current well's call from the queue, then go on."""
        key, row = self._rq_current()
        if row is None:
            return
        parsed = self._parse_genotype_entry(text)
        if parsed is None:
            return
        call, geno = parsed
        if (call, geno) == (row.get("call", ""), genotype_of(row)):
            self._rq_accept()
            return
        self._rq["undo"].append((key, self._rq_snapshot(row)))
        before = genotype_of(row) or row.get("call", "") or "no-call"
        record_edit(row, "genotype", before, geno or call, note or "review queue")
        row["call"], row["genotype"] = call, geno
        row["reviewed"] = datetime.now().isoformat(timespec="seconds")
        self._rq_commit(row, "edited")
        self.status_var.set(f"{key[1]}: {before} → {geno or call}")
        self._rq_advance()

    def _rq_accept(self):
        """Enter: the call stands as it is; noted in the history."""
        key, row = self._rq_current()
        if row is None:
            return
        self._rq["undo"].append((key, self._rq_snapshot(row)))
        now = datetime.now().isoformat(timespec="seconds")
        g = genotype_of(row) or row.get("call", "") or "no-call"
        row["history"] = list(row.get("history") or []) + [
            {"time": now, "what": "accepted", "from": g, "to": g, "note": "review queue"}]
        row["reviewed"] = now
        self._rq_commit(row, "edited" if is_edited(row) else "reviewed")
        self.status_var.set(f"{key[1]}: {g} accepted")
        self._rq_advance()

    def _rq_advance(self):
        rq = self._rq
        if rq["pos"] + 1 < len(rq["keys"]):
            rq["pos"] += 1
            self._rq_show()
        else:
            self._rq_show()
            done = sum(1 for k in rq["keys"] if is_reviewed(self._rq_rows_by_key().get(k)))
            self.status_var.set(f"End of the review queue: {done} of "
                                f"{len(rq['keys'])} done. Save table… (Ctrl+S) to export.")

    def _rq_undo(self):
        rq = getattr(self, "_rq", None)
        if not rq or not rq["undo"]:
            self.status_var.set("Nothing to undo in the review queue.")
            return
        key, snap = rq["undo"].pop()
        row = self._rq_rows_by_key().get(key)
        if row is None:
            return
        for k in _REVIEW_FIELDS:
            if k in snap:
                row[k] = snap[k]
            else:
                row.pop(k, None)
        src = row.get("label_source") or "engine"
        self._rq_commit(row, src)
        if key in rq["keys"]:
            rq["pos"] = rq["keys"].index(key)
        self._rq_show()
        self.status_var.set(f"{key[1]}: undone ({genotype_of(row) or row.get('call') or 'no-call'})")

    def _rq_edit(self):
        """E / F2: the full genotype editor for the current well."""
        key, _row = self._rq_current()
        iid = (getattr(self, "_auto_iids", None) or {}).get(key)
        if iid is not None:
            self._auto_edit_call_at(int(iid))

    def _auto_edit_is_at(self, i, event=None):
        """Build the standard-editor dialog for table row *i*.

        The standard is four scan numbers -- one per band -- which is exactly
        how it reads on the trace, so the operator can correct it straight from
        the peaks they are looking at instead of re-picking all four by hand.
        """
        row = self._geno_row(i)
        if row is None or getattr(self, "_auto_edit_win", None) is not None:
            return
        scans = self._std_scans_of(row)
        x = y = 0
        if event is not None:
            try:
                bbox = self._auto_tree.bbox(str(i), self._geno_col("ispeaks"))
                if bbox:
                    # bbox() is tree-relative; geometry() is root-relative,
                    # so the cell's own position needs the window offset or
                    # the dialog opens at the screen's top-left corner.
                    x = self._auto_tree.winfo_rootx() + bbox[0]
                    y = self._auto_tree.winfo_rooty() + bbox[1]
            except tk.TclError:
                pass
            if not x:
                x, y = int(event.x_root), int(event.y_root)
        win = tk.Toplevel(self)
        self._auto_edit_win = win
        win.title(f"Standard \u2014 {row.get('well', '')}")
        win.transient(self)
        win.protocol("WM_DELETE_WINDOW", self._auto_edit_close)
        ttk.Label(win, text="IS scans:").pack(side=tk.LEFT, padx=(8, 4),
                                              pady=6)
        vars_ = []
        first = None
        for n in range(4):
            var = tk.StringVar(value=str(scans[n]) if n < len(scans) else "")
            entry = ttk.Entry(win, textvariable=var, width=7)
            entry.pack(side=tk.LEFT, padx=2, pady=6)
            if first is None:
                first = entry
            vars_.append(var)
        win._is_vars = vars_
        win._apply = lambda: self._auto_edit_is_apply(i, vars_)
        btn = ttk.Button(win, text="Apply", command=win._apply)
        btn.pack(side=tk.LEFT, padx=2, pady=6)
        btn = ttk.Button(win, text="Cancel", command=self._auto_edit_close)
        btn.pack(side=tk.LEFT, padx=2, pady=6)
        win.bind("<Return>", lambda _e: win._apply())
        win.bind("<Escape>", lambda _e: self._auto_edit_close())
        if event is not None and not x:
            x, y = int(event.x_root), int(event.y_root)
        win.geometry(f"+{max(0, int(x))}+{max(0, int(y))}")
        if first is not None:
            first.focus_set()
        self._grab_when_viewable(win)

    def _grab_soon(self, win, tries=60):
        """``grab_set`` for any popup, retried until the window is mapped.

        Same XWayland "window not viewable" story as ``_grab_when_viewable``,
        without tying the popup to the table editor's slot."""
        try:
            if not win.winfo_exists():
                return
            win.grab_set()
        except tk.TclError:
            if tries > 0:
                try:
                    win.after(50, lambda: self._grab_soon(win, tries - 1))
                except tk.TclError:
                    pass

    def _grab_when_viewable(self, win, tries=60):
        """Make a freshly built popup modal once the window manager maps it.

        ``grab_set()`` on a brand-new ``Toplevel`` raises
        ``TclError: grab failed: window not viewable`` under XWayland because
        the window is not on screen yet.  That error used to escape *before*
        the dialog's widgets were built, leaving an empty grey box with no
        controls; and because the editor slot stayed claimed, every later
        double-click was refused.  Retrying from the event loop keeps the
        original modal behaviour without depending on map timing, and a popup
        that never becomes viewable still works, just non-modally.
        """
        if getattr(self, "_auto_edit_win", None) is not win:
            return
        try:
            if not win.winfo_exists():
                return
        except tk.TclError:
            return
        try:
            win.grab_set()
        except tk.TclError:
            if tries > 0:
                try:
                    win.after(50, lambda: self._grab_when_viewable(win,
                                                                   tries - 1))
                except tk.TclError:
                    pass

    def _auto_edit_is_apply(self, i, vars_):
        """Re-read the well against the four scans the operator typed.

        The scans become the well's standard mark -- the picker carries them
        so the next Auto-genotype defers to them, the library keeps them so a
        restart does not lose them -- and the well is scored again against
        exactly those peaks, which is what makes the row's call and features
        describe the standard now on screen rather than the one before.
        """
        row = self._geno_row(i)
        if row is None:
            self._auto_edit_close()
            return
        try:
            scans = [int(round(float(v.get()))) for v in vars_]
        except (TypeError, ValueError):
            scans = []
        if len(scans) != 4 or any(s < 0 for s in scans) or \
                scans != sorted(scans) or len(set(scans)) != 4:
            messagebox.showerror(
                "Standard",
                "A standard is four different, increasing scan numbers,\n"
                "one per band: hom1, het1, het2, hom2.")
            return
        run, well = row.get("run"), row.get("well")
        path = self._path_for_run_well(run, well)
        if path is None:
            messagebox.showerror(
                "Standard",
                f"{well or 'This well'}'s trace is not open in this window.\n"
                "Open the run first, then correct the standard.")
            return
        try:
            doc = self._ensure_doc(path)
            pk = self._ensure_picker(path)
        except Exception as exc:                       # noqa: BLE001
            messagebox.showerror("Standard", f"{well}: {exc}")
            return
        try:
            pk.std = [(s, "") for s in scans]
            pk.std_auto = False                        # the operator's mark
            self._library_store(path, pk)
        except Exception as exc:                       # noqa: BLE001
            print(f"library: could not save {run}/{well}: {exc}", file=sys.stderr)
        import genotyping
        models = getattr(self, "_auto_models", None) or {}
        try:
            new = genotyping.auto_genotype(
                doc, is_channel=int(self._auto_is_channel.get()),
                sample_channel=int(self._auto_sample_channel.get()),
                base_order=self._doc_order(doc),
                cut=genotyping.DEFAULT_IS_CUT, run_name=run,
                std_scans_manual=list(scans),
                is_model=models.get(run) or getattr(self, "_auto_is_model",
                                                    None),
                min_het_frac=float(self._auto_min_het_frac.get()))
        except Exception as exc:                       # noqa: BLE001
            messagebox.showerror("Standard", f"{well}: {exc}")
            return
        # the re-read row inherits the well's story: what the engine said
        # first, every earlier correction, and now this new standard
        for k in ("history", "engine_call", "engine_genotype"):
            if k in row:
                new[k] = row[k]
        before_std = str(row.get("std_scans") or row.get("std_scans_manual") or "")
        record_edit(new, "standard", before_std, "/".join(str(s) for s in scans))
        self._adopt_row(new)
        self._library_store_results([new], label_source="edited")
        if getattr(self, "_auto_tree", None) is not None:
            self._sync_geno_table()
        self.status_var.set(
            f"{well}: standard set to " + "/".join(str(s) for s in scans))
        self._auto_edit_close()

    def auto_genotype_save(self):
        """Write the auto-genotype rows out through the shared save_table, so
        they land in the same CSV/XLSX/JSON shapes as the manual pick table."""
        if getattr(self, "_auto_tree", None) is not None:
            self._sync_geno_table()
        rows = list(getattr(self, "_geno_rows", None) or self._geno_row_source())
        if not rows:
            messagebox.showinfo(
                "Save genotyping table",
                "Nothing genotyped yet: run Auto genotyping ▸ Genotype plate "
                "(Ctrl+G) first.")
            return
        from genotyping import save_table
        path = self._ask_save("genotypes", "Save genotyping table", self._table_types())
        if not path:
            return
        out = export_rows(rows)
        bases = self._assay_bases()
        for r in out:
            r["bases"] = bases(r)
        try:
            save_table(Path(path), out)
        except Exception as e:
            messagebox.showerror("Save genotyping table", str(e))
            return
        self.status_var.set(f"Saved {len(rows)} genotyping rows to {Path(path).name}.")

    def _gen_save(self):
        from genotyping import save_table
        rows = []
        if self.area_mode:
            # run folder first, then well, then left-to-right along the trace
            for key, pk in sorted(self._area_pickers.items(),
                                  key=lambda kv: (kv[1].run_name, kv[1].well,
                                                  str(kv[1].path))):
                if pk.records:
                    rows.extend(pk.export_rows())
        else:
            # group by sample first (run folder, then well name) so one
            # sample's peaks are never interleaved with another's, then scan
            # order inside
            for key, pk in sorted(self._gen_pickers.items(),
                                  key=lambda kv: str(kv[1].path)):
                if pk.records:
                    rows.extend(pk.export_rows())
        if not rows:
            messagebox.showinfo(
                "Save peaks table" if not self.area_mode else "Save areas",
                "Pick some peaks first, then save." if not self.area_mode
                else "Measure something first, then save.")
            return
        types = self._table_types()
        if not self.area_mode:
            # the picks scored into calls, as `scorer.py peaks` does
            import scorer
            try:
                rows = scorer.score_rows(rows)
            except Exception as e:                         # noqa: BLE001
                print(f"scorer: {e}", file=sys.stderr)
            types = types + [("HTML report (call per well)", "*.html")]
        path = self._ask_save("areas" if self.area_mode else "peaks",
                              "Save areas" if self.area_mode else "Save peaks table",
                              types)
        if not path:
            return
        try:
            if path.lower().endswith((".html", ".htm")):
                import scorer
                Path(path).write_text(scorer.html_report(
                    summary_rows=scorer.well_summary(rows),
                    title="Limoncello genotypes from picked peaks"), encoding="utf-8")
            else:
                save_table(path, rows)
        except Exception as e:
            messagebox.showerror("Save peaks table",
                                 f"Could not write file:\n{e}")
            return
        self._saved_picks = dict(getattr(self, "_saved_picks", {}))
        self._saved_picks[bool(self.area_mode)] = self._picks_signature(bool(self.area_mode))
        wells = sorted({r["well"] for r in rows})
        unit = "area" if self.area_mode else "peak"
        self.status_var.set(f"Saved {len(rows)} {unit} rows ({len(wells)} well"
                            f"{'s' if len(wells) != 1 else ''}) to {path}")

    def manage_ladders(self, action=None):
        """The ladder library: bundled size standards and the user's own
        (new, import, edit, duplicate, delete, export).  *action* "import" /
        "new" opens straight into that."""
        import ladder_gui
        ladder_gui.open_manager(self, action=action)

    def _matrix_pref_changed(self):
        """Fragment analysis ▸ Dye-overlap correction: remembered, used by the
        next sizing (as its default) and by the dye-corrected view."""
        try:
            prefs = mark_library.load_prefs()
            fsp = dict(prefs.get("fragment_sizing", {}))
            fsp["matrix"] = self.matrix_pref.get()
            prefs["fragment_sizing"] = fsp
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass
        self.redraw()

    def _size_quality_changed(self):
        self.size_min_quality = int(self.size_quality_var.get())
        self.redraw()

    def _crosstalk_text(self, path, m):
        """Leftover crosstalk on this run's clean single-dye peaks, with and
        without the correction: how well the matrix works."""
        import spectral
        chans = {}
        for p in self._plate_files(path.parent.name).values():
            try:
                chans[p.stem] = np.asarray(self._ensure_doc(p).channels, float)
            except Exception:                              # noqa: BLE001
                continue
        try:
            before = spectral.leftover_crosstalk(chans, None)
            after = spectral.leftover_crosstalk(chans, m)
        except Exception as e:                             # noqa: BLE001
            return f"Leftover crosstalk: could not be measured ({e})."
        if not before or not after:
            return "Leftover crosstalk: no clean single-dye peaks on this run to measure it."
        return ("Leftover crosstalk on clean single-dye peaks (strongest other channel, "
                "own channel = 1; lower is better):\n"
                f"  without correction  median {before[0]:.3f}   90 % {before[1]:.3f}\n"
                f"  with this matrix    median {after[0]:.3f}   90 % {after[1]:.3f}"
                f"   ({after[2]} peaks in {len(chans)} wells)")

    def show_dye_matrix(self):
        """The dye-overlap matrix for the selected well's run: where it comes
        from, the dye on each channel, and how much of each dye every
        channel sees."""
        if not self.selected:
            messagebox.showinfo("Dye-overlap matrix", "Select a well first.")
            return
        path = Path(self.selected[0])
        self.status_var.set("Finding the dye-overlap correction…")
        self.update_idletasks()
        m = self._matrix_for(path)
        try:
            from analyzer_core import channel_dye
            doc = self._ensure_doc(path)
            dyes = [channel_dye(doc, c) or f"Ch{c}" for c in range(1, (m.n if m else 4) + 1)]
        except Exception:                                  # noqa: BLE001
            dyes = []
        if m is None or m.is_identity():
            text = (f"Run {path.parent.name}: no dye-overlap correction.\n\n"
                    "Neither a Genetic Profiler calibration (xtm/xtalk.tdb) nor "
                    "single-dye matrix-standard wells were found, or correction "
                    "is switched off (Fragment analysis ▸ Dye-overlap correction).")
        else:
            head = "channel \\ dye   " + "  ".join(f"{d[:7]:>7}" for d in dyes)
            lines = [head]
            for c in range(m.n):
                lines.append(f"Ch{c + 1} {dyes[c][:9] if c < len(dyes) else '':<10}  "
                             + "  ".join(f"{m.m[c, d]:7.3f}" for d in range(m.n)))
            text = (f"Run {path.parent.name}\nMatrix: {m.name}\nFrom: {m.source}\n\n"
                    "How much of each dye (column) every channel (row) sees; the "
                    "dye's own channel is 1.  Sizing removes this overlap.\n\n"
                    + "\n".join(lines) + "\n\n" + self._crosstalk_text(path, m))
        self.status_var.set("Ready")
        win = tk.Toplevel(self)
        win.title("Dye-overlap matrix")
        tf = ttk.Frame(win)
        tf.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        t = tk.Text(tf, width=78, height=16, wrap=tk.NONE, font="TkFixedFont")
        t.insert("1.0", text)
        t.configure(state="disabled")
        _scrolled(tf, t)
        ttk.Button(win, text="Close", command=win.destroy).pack(pady=(0, 8))

    SIZING_COLS = ("well", "channel", "dye", "scan", "length_bp", "height", "area",
                   "snr", "quality", "flags", "ladder_ok")

    def show_sizing_table(self):
        """Fragment analysis ▸ Sized peaks table…: the last sizing on screen --
        every sized peak, the ladder bands on request, and each well's
        warnings -- instead of only in the saved file.  Double-click a row
        to show that well."""
        res_list = list(getattr(self, "_last_sizing", None) or [])
        if not res_list:
            messagebox.showinfo("Sized peaks", "Nothing has been sized yet: "
                                "Fragment analysis ▸ Size selected wells… first.", parent=self)
            return None
        win = tk.Toplevel(self)
        win.title(f"Sized peaks — {len(res_list)} well(s)")
        win.transient(self)
        win.geometry("980x560")
        top = ttk.Frame(win, padding=(8, 8, 8, 2))
        top.pack(fill=tk.X)
        bands = tk.BooleanVar(value=False)
        good = tk.BooleanVar(value=False)
        ttk.Checkbutton(top, text="Show the ladder bands too", variable=bands,
                        command=lambda: fill()).pack(side=tk.LEFT)
        ttk.Checkbutton(top, text="Only quality ≥ 50", variable=good,
                        command=lambda: fill()).pack(side=tk.LEFT, padx=8)
        count = ttk.Label(top, foreground="#555")
        count.pack(side=tk.RIGHT)
        mid = ttk.Frame(win)
        mid.pack(fill=tk.BOTH, expand=True, padx=8)
        cols = ("kind",) + self.SIZING_COLS
        tree = ttk.Treeview(mid, columns=cols, show="headings", height=14)
        widths = {"kind": 70, "well": 60, "channel": 60, "dye": 70, "scan": 60,
                  "length_bp": 80, "height": 70, "area": 80, "snr": 60, "quality": 60,
                  "flags": 260, "ladder_ok": 70}
        for c in cols:
            tree.heading(c, text={"length_bp": "size (bp)", "snr": "S/N",
                                  "ladder_ok": "ladder ok"}.get(c, c),
                         command=lambda c=c: sort_by(c))
            tree.column(c, width=widths.get(c, 70), stretch=(c == "flags"),
                        anchor="w" if c in ("kind", "well", "dye", "flags") else "e")
        tree.tag_configure("std", foreground="#666")
        tree.tag_configure("low", foreground="#B00020")
        _scrolled(mid, tree)
        warn = scrolledtext.ScrolledText(win, height=5, wrap=tk.WORD)
        warn.pack(fill=tk.X, padx=8, pady=(6, 0))
        lines = [f"{r.well or r.file}: {w}" for r in res_list for w in r.warnings]
        warn.insert("1.0", "\n".join(lines) if lines else "No sizing warnings.")
        warn.configure(state="disabled")
        bot = ttk.Frame(win, padding=8)
        bot.pack(fill=tk.X)
        ttk.Button(bot, text="Close", command=win.destroy).pack(side=tk.RIGHT)
        ttk.Button(bot, text="Save table…", command=self.save_last_sizing).pack(side=tk.RIGHT, padx=4)
        paths = {}
        state = {"sort": None, "rev": False}

        def rows():
            out = []
            for r in res_list:
                paths[str(r.well or r.file)] = r.path
                if bands.get():
                    for b in r.standards:
                        out.append(("standard", {**b, "well": b.get("well", r.well)}))
                for x in r.rows:
                    if good.get() and float(x.get("quality") or 0) < 50:
                        continue
                    out.append(("sample", x))
            return out

        def fmt(v):
            return f"{v:g}" if isinstance(v, float) else ("" if v is None else str(v))

        def fill():
            data = rows()
            if state["sort"]:
                c = state["sort"]

                def key(kr):
                    v = kr[1].get(c)
                    return (0, float(v)) if isinstance(v, (int, float)) else (1, str(v or ""))
                data.sort(key=key, reverse=state["rev"])
            tree.delete(*tree.get_children())
            for kind, r in data:
                tags = ("std",) if kind == "standard" else (
                    ("low",) if float(r.get("quality") or 0) < 50 else ())
                tree.insert("", tk.END, values=[kind] + [fmt(r.get(c)) for c in self.SIZING_COLS],
                            tags=tags)
            n = sum(1 for k, _r in data if k == "sample")
            count.configure(text=f"{n} sized peak(s) · {len(lines)} warning(s)")

        def sort_by(c):
            state["rev"] = (state["sort"] == c) and not state["rev"]
            state["sort"] = c
            fill()

        def show(_e=None):
            sel = tree.selection()
            if not sel:
                return
            well = tree.set(sel[0], "well")
            p = paths.get(well)
            if p:
                self._show_wells([Path(p)])
        tree.bind("<Double-1>", show)
        tree.bind("<Return>", show)
        fill()
        win._tree, win._fill, win._bands, win._good, win._show = tree, fill, bands, good, show
        return win

    def save_last_sizing(self):
        """Save the last sizing again (CSV / JSON table, or an HTML report)."""
        if not self._last_sizing:
            messagebox.showinfo("Fragment sizing", "Nothing has been sized yet.")
            return
        out = self._ask_save("sizing", "Save sizing", [
            ("CSV (standards + sized peaks)", "*.csv"), ("JSON", "*.json"),
            ("HTML report", "*.html")])
        if not out:
            return
        from scorer import sizing_html, write_rows
        from fragment_sizing import table_rows
        try:
            if out.lower().endswith((".html", ".htm")):
                Path(out).write_text(sizing_html(self._last_sizing), encoding="utf-8")
            else:
                write_rows(out, table_rows(self._last_sizing))
        except Exception as e:                              # noqa: BLE001
            messagebox.showerror("Fragment sizing", f"Could not write file:\n{e}")
            return
        self.status_var.set(f"Sized and saved {len(self._last_sizing)} well(s) → {out}")

    def size_selected_fragments(self):
        """Size the selected wells against a size-standard ladder.

        Sizing is a *different* analysis from peak picking -- no internal
        standard, no prior sample knowledge -- so it works on any selection
        and writes a fresh sized-peak table (CSV/JSON) or an HTML report.  The
        channels are physical (1-4 in the run's dye order) and are asked for
        explicitly because the ladder/sample pair is a property of the kit.
        """
        if not self.selected:
            messagebox.showinfo("Fragment sizing",
                                "Select one or more wells first.")
            return
        import ladder_gui

        # the last ladder and channels used: a lab sizes plate after plate
        # with the same kit, so retyping them each time is only a chance to
        # get one wrong
        try:
            last = dict(mark_library.load_prefs().get("fragment_sizing", {}))
        except Exception:                                  # noqa: BLE001
            last = {}
        # how many channels the selection has: five on a LIZ instrument
        n_ch = 4
        try:
            from analyzer_core import n_channels
            n_ch = max(n_channels(self._ensure_doc(Path(p)))
                       for p in list(self.selected)[:8])
        except Exception:                                  # noqa: BLE001
            pass
        setup = ladder_gui.ask_sizing_setup(self, last, n_channels=n_ch)
        if setup is None:
            return
        ladder = setup["ladder"]
        ladder_channel = setup["ladder_channel"]
        sample_channel = setup["sample_channel"]
        matrix_pref = setup.get("matrix", "auto")
        try:
            prefs = mark_library.load_prefs()
            prefs["fragment_sizing"] = {"ladder": setup["key"],
                                        "ladder_channel": ladder_channel,
                                        "sample_channel": sample_channel,
                                        "matrix": matrix_pref}
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass
        from fragment_sizing import size_files

        failures = []
        if not hasattr(self, "_matrix_cache"):
            self._matrix_cache = {}
        self.status_var.set("Sizing… (finding each run's size standard; the first "
                            "time a run is sized this reads all of its wells)")
        self.update_idletasks()

        def load(p):
            return self._ensure_doc(Path(p))

        # wells grouped by the dye order the GUI uses for their run
        by_order: dict = {}
        for p in sorted(Path(x) for x in self.selected):
            try:
                order = self._doc_order(self._ensure_doc(p))
            except Exception as e:                          # noqa: BLE001
                failures.append(f"{p.name}: {e}")
                continue
            by_order.setdefault(order, []).append(p)
        profiles: dict = {}
        results = []
        # the same engine as `scorer.py size`: each run's ladder is worked out
        # once from all its wells (and cached), then the selection is sized
        for order, paths in by_order.items():
            results += size_files(
                paths, ladder if ladder is not None else "auto",
                ladder_channel=ladder_channel,
                sample_channels=[sample_channel] if sample_channel else None,
                base_order=order, matrix=matrix_pref, load=load,
                matrix_cache=self._matrix_cache, profiles=profiles,
                on_error=lambda p, e: failures.append(f"{Path(p).name}: {e}"))
        for res in results:
            if res.path:
                self._sizing[str(Path(res.path).resolve())] = res
        if not results:
            messagebox.showerror(
                "Fragment sizing",
                "No wells could be sized." +
                ("\n" + "\n".join(failures) if failures else ""))
            return
        # The sizing is shown first and saved after, on request: asking for a
        # file before anything ran meant Cancel there threw the whole run away.
        self._last_sizing = list(results)
        n_peaks = sum(len(res.rows) for res in results)
        n_good = sum(1 for res in results for r in res.rows if r["quality"] >= 50)
        mats = sorted({res.matrix for res in results if res.matrix})
        self.show_sizes.set(True)
        self.redraw()
        n_warn = sum(len(res.warnings) for res in results)
        warned = [res.well or res.file for res in results if res.warnings]
        if len(warned) > 12:
            warned = warned[:12] + [f"… {len(warned) - 12} more"]
        self.status_var.set(
            f"Sized {n_peaks} peak(s) in {len(results)} well(s); "
            "Fragment analysis ▸ Save the last sizing to keep it")
        save_now = messagebox.askyesno(
            "Fragment sizing",
            f"Sized {n_peaks} peak(s) across {len(results)} well(s) "
            f"({n_good} with quality >= 50).\n" +
            "".join(f"{Path(f).name}: {prof.note or prof.ladder.name + ' in channel ' + str(prof.channel)}"
                    f" — {prof.wells_clean} of {prof.wells} wells with a clean ladder"
                    f"{' (cached)' if prof.from_cache else ''}.\n"
                    for f, prof in profiles.items()) +
            f"Dye-overlap correction: {', '.join(mats) or 'none'}.\n"
            "The sizes are now marked on the traces (Fragment analysis ▸ "
            "Show fragment sizes on traces) and listed in Fragment analysis ▸ "
            "Sized peaks table….\n" +
            (f"{n_warn} warning(s) in well(s) {', '.join(warned)} — their "
             "rows have ladder_ok = False; the Sized peaks table lists "
             "them.\n" if n_warn else "") +
            (f"{len(failures)} well(s) skipped.\n" if failures else "") +
            "\nSave the sizing table (CSV / JSON / HTML report) now?",
            parent=self)
        if save_now:
            self.save_last_sizing()

    def _col_to_chan(self, order=None):
        """acgt matrix column -> physical channel index of that trace.

        The matrix is always stored A,C,G,T, but the *instrument* channel a
        dye sits on follows the run's base order, so physical Ch1 is not
        necessarily the A column.  Everything that keys off a channel number
        (the show/hide checkboxes, the labels) must go through this map."""
        order = (order or self.base_order_var.get() or "ACTG").upper()
        out: dict = {}
        for ci, base in enumerate(order[:4]):
            if base in CHANNEL_ORDER:
                out[CHANNEL_ORDER.index(base)] = ci
        return out

    def _on_base_order_changed(self, *_args):
        """Dye order changed: the channel bar, the legends and the peak colours
        all follow it.  Pickers and traces baked in the old order, so drop them
        -- but never silently throw away peaks the user has already picked."""
        self._refresh_channel_labels()
        if any(pk.records for pk in self._gen_pickers.values()):
            self.status_var.set(
                f"Dye order is now {self.base_order_var.get()} — the already "
                "picked peaks keep the colours they were picked with. Clear "
                "picks to rebuild them in the new order.")
            return
        self._gen_pickers = {}
        # Every cached trace mapped its columns with the old order, and the
        # cache is keyed by path alone, so reload them.  Area pickers hold the
        # same docs; keep them (and their docs) only when they carry regions.
        if not any(getattr(pk, "records", None)
                   for pk in self._area_pickers.values()):
            self._area_pickers = {}
            self.docs.clear()
        self.redraw()

    def channel_bar_order(self, order=None):
        """The channel checkboxes as (channel, label), left to right.

        Widget k drives chan_show[k], and chan_show is indexed by *physical
        channel*, so widget k is already Ch k+1 and the widgets are already in
        the right order.  The only thing that was ever wrong is the label: it
        was keyed off the matrix column the widget was born with rather than
        off the channel, which is what put "Ch4" to the left of "Ch3".  So this
        relabels in place and never re-packs -- the checkboxes share their
        parent with side=RIGHT siblings, and re-packing them would move the
        whole group to the end of the toolbar, away from its "Channels:"
        label.  Free of Tk so it can be tested.
        """
        order = (order or self._display_order() or "ACTG").upper()[:4]
        return [(ci, f" Ch{ci + 1} {order[ci]} ")
                for ci in range(min(len(order), len(CHANNEL_ORDER)))]

    def _refresh_channel_labels(self):
        """Relabel the channel checkboxes to match the run's dye order."""
        cbs = getattr(self, "_chan_cbs", [])
        for ci, text in self.channel_bar_order():
            if ci < len(cbs):
                try:
                    cbs[ci].config(text=text)
                except Exception:
                    pass

    def _chan_changed(self):
        """Channel on/off toggles refresh the viewer (and the picked-peak
        overlays when main-window picking is active)."""
        self.redraw()

    def _show_sequence(self):
        self.seq_text.delete("1.0", tk.END)
        for path in self.selected[: self._graph_count()]:
            key = str(path.resolve())
            doc = self.docs.get(key)
            if not doc:
                continue
            comment = self._comment_summary(path, doc)
            if not doc.sequence:
                head = f">{doc.well} ({doc.source}) — use Base calling ▸ Base-call selected wells"
                if comment:
                    head += "\n" + "\n".join(f"; {ln}" for ln in comment.splitlines())
                self.seq_text.insert(tk.END, head + "\n\n")
                continue
            head = f">{doc.well} {self._well_stats(doc)}  [{doc.source}]"
            if comment:
                head += "\n" + "\n".join(f"; {ln}" for ln in comment.splitlines())
            self.seq_text.insert(
                tk.END, f"{head}\n{doc.sequence}\n\n")
        self._below_follow()       # the table follows the batch either way

    # ------------------------------------------------------- comments / info
    def _comment_file(self, path: Path) -> Path:
        """Older per-file notes, kept beside the data as '<file>.comment.txt'
        (read still; new notes are kept per run, see _run_note_file)."""
        return Path(str(path) + ".comment.txt")

    @staticmethod
    def _run_note_file(path: Path) -> Path:
        """Your note for a run: one text file in the run folder, beside the
        data -- the binary .rsd/.fsa files are never touched."""
        return Path(path).parent / "limoncello-run-note.txt"

    def _read_comment(self, path: Path) -> str:
        """Your note for *path*'s run (or an older per-file note)."""
        for cf in (self._run_note_file(path), self._comment_file(path)):
            try:
                if cf.exists():
                    return cf.read_text(encoding="utf-8", errors="replace").strip()
            except OSError:
                pass
        return ""

    @staticmethod
    def _instrument_comment(doc) -> str:
        """The comment typed on the instrument when the run was started
        (MegaBACE: the .rsd footer's COMMENT), with its line breaks."""
        fld = getattr(doc, "footer_fields", None) or {}
        text = str(fld.get("COMMENT") or "")
        return "\n".join(ln.strip() for ln in text.replace("\r\n", "\n")
                         .replace("\r", "\n").split("\n") if ln.strip())

    def _comment_summary(self, path: Path, doc) -> str:
        """Instrument comment plus your note, for the text under the graphs."""
        key = str(Path(path).parent.resolve())
        if key not in self._comment_cache:
            self._comment_cache[key] = self._read_comment(path)
        parts = [self._instrument_comment(doc), self._comment_cache.get(key, "")]
        return "\n".join(p for p in parts if p)

    def edit_comments(self):
        """The selected well's run: the comment entered on the instrument
        (read from the file) and your own note for the run (editable)."""
        if not self.selected:
            messagebox.showinfo("Run comments", "Select a well/file first.")
            return
        path = self.selected[0]
        key = str(path.parent.resolve())
        if key not in self._comment_cache:
            self._comment_cache[key] = self._read_comment(path)
        note = self._comment_cache.get(key, "")
        try:
            instrument = self._instrument_comment(self._ensure_doc(path))
        except Exception:                                  # noqa: BLE001
            instrument = ""

        win = tk.Toplevel(self)
        win.title(f"Run comments — {path.parent.name}")
        win.geometry("640x460")
        win.minsize(420, 320)
        win.transient(self)
        self._grab_soon(win)
        # buttons first, at the bottom, so a small window never hides them
        bar = ttk.Frame(win)
        bar.pack(side=tk.BOTTOM, fill=tk.X, padx=10, pady=8)
        tk.Label(win, text=f"Run {path.parent.name}", anchor=tk.W,
                 font="LimBold").pack(fill=tk.X, padx=10, pady=(8, 2))
        tk.Label(win, text="Comment entered on the instrument (read from the run's "
                           "files):", anchor=tk.W).pack(fill=tk.X, padx=10)
        inst = tk.Text(win, wrap=tk.WORD, height=4, background="#F2F4F7",
                       relief="flat")
        inst.insert("1.0", instrument or "(none)")
        inst.configure(state="disabled")
        inst.pack(fill=tk.X, padx=10, pady=(2, 8))
        tk.Label(win, text="Your note for this run:", anchor=tk.W).pack(fill=tk.X, padx=10)
        box = scrolledtext.ScrolledText(win, wrap=tk.WORD, undo=True, height=6)
        box.insert("1.0", note)
        box.pack(fill=tk.BOTH, expand=True, padx=10, pady=2)
        tk.Label(win, text=f"Kept in the run folder as {self._run_note_file(path).name}; "
                           "the data files are not touched. Both are shown under the "
                           "graphs and in Run info.",
                 fg="#555", justify=tk.LEFT, anchor=tk.W, wraplength=600
                 ).pack(fill=tk.X, padx=10, pady=(2, 0))

        def save():
            text = box.get("1.0", "end-1c").strip()
            self._comment_cache[key] = text
            nf = self._run_note_file(path)
            try:
                if text:
                    nf.write_text(text + "\n", encoding="utf-8")
                elif nf.exists():
                    nf.unlink()
                self.status_var.set(f"Note saved for run {path.parent.name}")
            except OSError as e:
                messagebox.showerror("Run comments", f"Could not write the note:\n{e}",
                                     parent=win)
                return
            win.destroy()
            self._show_sequence()

        ttk.Button(bar, text="Save", command=save).pack(side=tk.RIGHT)
        for k in ("<Control-s>", "<Control-S>"):
            win.bind(k, lambda e: (save(), "break")[1])
        ttk.Button(bar, text="Discard", command=win.destroy).pack(side=tk.RIGHT, padx=6)
        box.focus_set()

    def show_optics_card(self):
        """Comments ▸ Optics card…: the selected well's run, measured from its
        traces, with the operator's confirmations."""
        if not self.selected:
            messagebox.showinfo("Optics card", "Select a well/file first.")
            return
        import optics_card_dialog
        optics_card_dialog.show(self, Path(self.selected[0]).parent)

    def show_run_info(self):
        """Read-only rundown of the selected well's run parameters."""
        if not self.selected:
            messagebox.showinfo("Run info", "Select a well/file first.")
            return
        path = self.selected[0]
        key = str(path.resolve())
        try:
            doc = self._ensure_doc(path)
        except Exception as e:
            messagebox.showerror("Run info", f"{path.name}:\n{e}")
            return
        comment = self._read_comment(path)

        def add(k, v):
            # multi-line values (a run comment) stay aligned under the value
            lines = str(v).replace("\r\n", "\n").replace("\r", "\n").split("\n")
            chunks.append(f"{k:<20} {lines[0]}")
            chunks.extend(f"{'':<20} {ln}" for ln in lines[1:] if ln.strip())
        chunks = ["Run info", "   " + str(path), ""]
        add("Well", doc.well)
        add("Source", doc.source)
        add("Scans", f"{doc.n_scans}  ({doc.n_scans / SCAN_RATE_HZ / 60:.1f} min "
                     f"at {SCAN_RATE_HZ:.2f} Hz)")
        # The instrument's own run fields, decoded from the RSD footer. These
        # are the record of what was actually run: plate, sample, machine,
        # method and base caller. Anything already in `meta` is redundant now.
        fld = getattr(doc, "footer_fields", None) or {}
        if fld:
            chunks.append("")
            add("Run", fld.get("R CODE") or fld.get("PLATE ID") or "-")
            for key in ("PLATE ID", "SAMPLE NAME", "WELL ID", "MACHINE ID",
                        "APPLICATION", "BASE CALLER", "NAME",
                        "LASER MODE", "BEAMSPLITTER A", "BEAMSPLITTER B",
                        "FILTER"):
                if fld.get(key):
                    add(key, fld[key])
            if fld.get("COMMENT"):
                add("Run comment", self._instrument_comment(doc))
            for key, label in (("CHANNEL DYES", "Dyes (Ch1–Ch4)"),
                               ("CHANNEL BASES", "Bases (Ch1–Ch4)")):
                vals = fld.get(key) or []
                if any(vals):
                    add(label, " · ".join(v or "–" for v in vals))
        src = {"run": "chosen for this run (Comments ▸ Dye order of this run…)",
               "file": "declared by the file",
               "default": "general setting (⚙ Base-call settings…)"}.get(
                   getattr(doc, "dye_order_source", "default"), "")
        add("Dye order (channels)", f"{self._doc_order(doc)}  — {src}")
        # Run voltage / time / temperature / PMT come out of the .rsd itself;
        # a text export is merged in only for the extras it adds.
        rp = getattr(doc, "run_params", None) or {}
        rp_rows = run_params_summary(rp)
        chunks.append("")
        if rp_rows:
            chunks.append("Run conditions (read from the .rsd)")
            for k, v in rp_rows:
                if "\n" in v:
                    first, *rest = v.splitlines()
                    add(k, first)
                    for extra in rest:
                        chunks.append(f"{'':<20} {extra}")
                else:
                    add(k, v)
            # The export is also the authoritative per-run dye order; flag a
            # disagreement with the current setting rather than hiding it.
            exp_order = ""
            for key, val in rp.items():
                if key.strip().lower() == "base order":
                    exp_order = val.strip().upper()
                    break
            cur = self._doc_order(doc)
            if exp_order and exp_order != cur:
                add("Dye order note", f"run says {exp_order}, using {cur}")
            nl = ""
            for key, val in rp.items():
                if key.strip().lower() == "number of lines" and val.strip().isdigit():
                    nl = val.strip()
                    break
            if nl and int(nl) != doc.n_scans:
                add("Scan count note",
                    f"export says {nl} lines, trace has {doc.n_scans}")
        else:
            chunks.append("Run conditions")
            add("Voltage / time / temp", "not recoverable from this file")
        cyc, score, per = temperature_cycling(getattr(doc, "current", None))
        if cyc != "unknown":
            add("Temperature cycling", {
                "cycling": f"yes -- the current ripples every ~{per} scans (CTCE)",
                "constant": "no -- one temperature (current declines in plain steps)",
                "check": f"unclear (score {score:.2f}) -- look at the current trace"}[cyc])
        add("Column layout", doc.base_order)
        add("Basecaller", self.basecaller.get())
        if doc.sequence:
            n = len(doc.sequence)
            qa = np.asarray(doc.qualities[:n], dtype=float)
            sp = np.median(np.diff(np.asarray(doc.peak_positions[:n], float)))
            add("Sequence length", str(n))
            add("Quality mean", f"{qa.mean():.1f}" if qa.size else "-")
            add("Quality min", f"{qa.min():.0f}" if qa.size else "-")
            add("N count", str(doc.sequence.count("N")))
            add("Peak spacing", f"{sp:.2f} scans" if np.isfinite(sp) else "-")
        else:
            add("Sequence", "not base-called yet")
        tr = doc.acgt
        if tr.size:
            # Report per *channel*, not per matrix column: doc.base_order is
            # the A,C,G,T matrix layout, so pairing it with tr[:, c] would
            # label the columns as channels and disagree with the channel bar.
            order = self._doc_order(doc)[:4]
            col2chan = self._col_to_chan(order)
            per = ", ".join(
                f"Ch{ci + 1} {order[ci]}={float(np.nanmax(tr[:, col])):.3f} V"
                for col, ci in sorted(col2chan.items(), key=lambda kv: kv[1]))
            add("Signal max (V)", per)
        cu = doc.current_ua
        if cu is not None and cu.size:
            add("Current (µA)", f"mean {np.nanmean(cu):.2f}, max {np.nanmax(cu):.2f}")
        if comment:
            chunks.append("")
            add("Your note", comment)
        # What the data says the optics really were (filters are changed by
        # hand and never recorded; a green laser can be left off).
        try:
            import optics_card as OC
            card = OC.load(path.parent)
            chunks.append("")
            chunks.extend(OC.lines(card))
            chunks.append("(Comments ▸ Optics card… to confirm or correct)")
        except Exception as exc:                           # noqa: BLE001
            chunks.append("")
            add("Optics card", f"not available ({exc})")

        win = tk.Toplevel(self)
        win.title("Run info")
        win.geometry("680x420")
        win.transient(self)
        self._grab_soon(win)
        txt = scrolledtext.ScrolledText(
            win, wrap=tk.WORD, font="TkFixedFont")
        txt.insert("1.0", "\n".join(chunks))
        txt.config(state=tk.DISABLED)
        txt.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        ttk.Button(win, text="Close", command=win.destroy).pack(anchor=tk.E, padx=10, pady=6)

    # ------------------------------------------------------------------ plot
    def _theme_colors(self) -> dict:
        return dict(TRACE_THEMES.get(self.theme.get(), "Classic"))

    def _theme_mode(self) -> str:
        """'base' themes paint each trace by the colour of its base letter
        (MegaBACE SA sequencing colours are fixed per base); 'channel' themes
        paint Channel1..4 by position (genotyping dye sets)."""
        return TRACE_THEME_MODE.get(self.theme.get(), "base")

    def _channel_lines(self, settings):
        """Physical channel order Ch1..Ch4 -> (channel_idx, base letter,
        acgt column, colour), so traces render exactly as MegaBACE SA shows
        them: channels in run order, each coloured by the base it carries."""
        order = (settings.base_order or "ACTG").upper()
        colors = self._theme_colors()
        mode = self._theme_mode()
        lines = []
        for ci, base in enumerate(order[:4]):
            try:
                col = CHANNEL_ORDER.index(base)
            except ValueError:
                continue
            color = colors[CHANNEL_ORDER[ci]] if mode == "channel" else colors.get(base, "#000000")
            lines.append((ci, base, col, color))
        return lines

    def _matrix_for(self, path):
        """The dye-overlap matrix for *path*'s run, as sizing chose it
        (the run's GP calibration, else the plate's single-dye wells)."""
        from fragment_sizing import plate_matrix_for
        if not hasattr(self, "_matrix_cache"):
            self._matrix_cache = {}
        try:
            pref = mark_library.load_prefs().get("fragment_sizing", {}).get("matrix", "auto")
        except Exception:                                  # noqa: BLE001
            pref = "auto"
        try:
            return plate_matrix_for([Path(path)], prefer=pref or "auto",
                                    cache=self._matrix_cache)
        except Exception:                                  # noqa: BLE001
            return None

    def _dye_corrected_view(self, path, doc, dset, tr):
        """*tr* with the four dye channels spectrally separated, when the
        View option is on and the file keeps its physical channels."""
        if not self.dye_corrected.get() or dset.view_mode not in ("raw", "processed", "called"):
            return tr
        if dset.view_mode == "called" and getattr(doc, "processed", None) is not None:
            return tr                     # the caller's trace is colour-separated already
        chans = getattr(doc, "channels", None)
        m = self._matrix_for(path) if chans is not None else None
        if m is None or m.is_identity() or np.shape(chans)[1] < m.n:
            return tr
        from analyzer_core import acgt_index_for_channel
        corr = m.correct(np.asarray(chans, float))
        out = np.array(tr, float, copy=True)
        order = (dset.base_order or "ACTG").upper()
        for c in range(1, min(4, m.n) + 1):
            out[:, acgt_index_for_channel(order, c)] = corr[:, c - 1]
        return out

    def _draw_size_marks(self, ax, path, doc, dset, tr, s0, s1, xmap=None):
        """Label the ladder bands (bp) and the sized peaks (size, coloured by
        quality) of a sized well on its traces."""
        res = self._sizing.get(str(Path(path).resolve()))
        if res is None or not self.show_sizes.get():
            return
        from analyzer_core import acgt_index_for_channel, display_extra_channels
        order = (dset.base_order or "ACTG").upper()
        extra = None

        def y_at(ch, scan):
            nonlocal extra
            if ch <= 4:
                return float(tr[scan, acgt_index_for_channel(order, ch)])
            if extra is None:
                extra = display_extra_channels(doc, dset)
            k = ch - 5
            return float(extra[scan, k]) if 0 <= k < extra.shape[1] else 0.0

        xm = xmap or (lambda v: v)
        kw = dict(textcoords="offset points", ha="center", va="bottom",
                  fontsize=pt(6), rotation=90, clip_on=True, zorder=8)
        ch = res.ladder_channel
        if 0 < ch <= len(self.chan_show) and self.chan_show[ch - 1].get():
            # the ladder bands, labelled with their length so the standard
            # can be read off the trace: dark red, orange where the curve
            # through the other bands puts this one off (> LADDER_FLAG_BP),
            # grey for a band left out of the curve
            std_kw = dict(kw, fontsize=pt(7.5), fontweight="bold")
            for r in res.standards:
                sc = r["scan"]
                if not s0 <= sc < s1:
                    continue
                y = y_at(ch, sc)
                off = r.get("residual_bp")
                if not r["used_in_curve"]:
                    col = "#999999"
                elif off is not None and abs(off) > LADDER_FLAG_BP:
                    col = "#d35400"
                else:
                    col = "#7a1f1f"
                ax.plot([xm(sc)], [y], marker="v", ms=5, color=col, zorder=8)
                ax.annotate(f"{r['band_bp']:g}", (xm(sc), y), xytext=(0, 6),
                            color=col, **std_kw)
        for r in res.rows:
            sc, ch = r["scan"], r["channel"]
            if r["quality"] < self.size_min_quality or not s0 <= sc < s1:
                continue
            if not (0 < ch <= len(self.chan_show) and self.chan_show[ch - 1].get()):
                continue
            y = y_at(ch, sc)
            col = "#1b7f3a" if r["quality"] >= 80 else "#c46a00"
            ax.plot([xm(sc)], [y], marker="o", ms=2.5, mfc="none", mec=col, zorder=8)
            ax.annotate(f"{r['length_bp']:.1f}", (xm(sc), y), xytext=(0, 4),
                        color=col, **kw)

    def _extra_lines(self, doc, settings):
        """Channels beyond the four A,C,G,T ones (Ch5.., e.g. LIZ):
        (channel_idx, label, (n,) trace, colour) for each switched on."""
        from analyzer_core import display_extra_channels, channel_dye
        self._sync_extra_channel_buttons()
        try:
            extra = display_extra_channels(doc, settings)
        except Exception:                                  # noqa: BLE001
            return []
        lines = []
        for k in range(extra.shape[1]):
            ci = len(CHANNEL_ORDER) + k
            if ci >= MAX_CHANNELS or not self.chan_show[ci].get():
                continue
            dye = channel_dye(doc, ci + 1)
            lines.append((ci, dye or "", extra[:, k], _dye_color(dye)))
        return lines

    def _sync_extra_channel_buttons(self):
        """Show a Ch5.. switch for every extra channel a loaded file has,
        labelled with its dye; hide the rest."""
        from analyzer_core import n_channels, channel_dye
        cbs = getattr(self, "_extra_cbs", [])
        if not cbs:
            return
        n, dyes = len(CHANNEL_ORDER), {}
        for doc in list(self.docs.values()):
            try:
                k = n_channels(doc)
            except Exception:                              # noqa: BLE001
                continue
            n = max(n, k)
            for ci in range(len(CHANNEL_ORDER) + 1, k + 1):
                dyes.setdefault(ci, channel_dye(doc, ci))
        want = max(0, min(n, MAX_CHANNELS) - len(CHANNEL_ORDER))
        for j, cb in enumerate(cbs):
            ci = len(CHANNEL_ORDER) + j + 1
            if j < want:
                dye = dyes.get(ci) or ""
                cb.config(text=f"Ch{ci} {dye}".strip(),
                          fg=_dye_color(dye) if dye else "#000000")
                cb._wrap_hidden = False
            else:
                cb._wrap_hidden = True
        if want != self._extra_shown:
            reflow = getattr(self._chan_bar, "_wrap_reflow", None)
            if reflow is not None:
                reflow()
        self._extra_shown = want

    def _refresh_channel_buttons(self):
        """Label/colour the Channel checkbuttons in the run's physical channel
        order (Ch1 = first tick, always shown first), using the colour of the
        base each channel carries (Classic: Ch1 green, Ch2 blue, Ch3 red, Ch4
        black, whatever the chemistry)."""
        cbs = getattr(self, "_chan_cbs", None)
        if not cbs:
            return
        order = (self._display_order() or "ACTG").upper()
        colors = self._theme_colors()
        mode = self._theme_mode()
        for ci, base in enumerate(order[:4]):
            if ci >= len(cbs):
                break
            color = colors[CHANNEL_ORDER[ci]] if mode == "channel" else colors.get(base, "#000000")
            cbs[ci].config(text=f"  Ch{ci + 1} {base}  ", fg=color)

    def _well_stats(self, doc) -> str:
        seq, q = doc.sequence, doc.qualities
        n = len(seq)
        if n == 0:
            return "not basecalled"
        qa = np.asarray(q[:n], dtype=float) if q else np.array([], dtype=float)
        qmean = float(qa.mean()) if qa.size else 0.0
        qmin = float(qa.min()) if qa.size else 0.0
        nN = seq.count("N")
        gc = 100.0 * (seq.count("G") + seq.count("C")) / n if n else 0.0
        pos = np.asarray(doc.peak_positions[:n], dtype=float)
        sp = float(np.median(np.diff(pos))) if pos.size > 1 else 0.0
        return (f"len={n} Qmean={qmean:.1f} Qmin={qmin:.1f} "
                f"GC={gc:.1f}% N={nN} sp={sp:.2f} scans  [{doc.source}]")

    def _q100(self, q: np.ndarray) -> np.ndarray:
        """Map band-height qualities to a 0–100 score (manual-style profile)."""
        if q.size == 0:
            return q
        qq = np.asarray(q, dtype=float)
        scale = float(np.percentile(qq, 95))
        if scale <= 0:
            scale = float(qq.max()) or 1.0
        return np.clip(qq / scale * 100.0, 0.0, 100.0)

    def _draw_wrap(self, paths, settings, colors):
        rows = max(1, min(8, self.wrap_rows.get()))
        shows = [p for p in paths]
        total = len(shows) * rows
        cap = 20
        if total > cap:
            shows = shows[: max(1, cap // rows)]
            total = len(shows) * rows
        axes = self.fig.subplots(total, 1, sharex=True)
        if total == 1:
            axes = [axes]
        self._plot_axes = list(axes)
        gy0 = gy1 = None
        gx1 = 0
        for k, path in enumerate(shows):
            try:
                doc = self._ensure_doc(path)
            except Exception:
                ax = axes[k * rows]
                ax.text(0.5, 0.5, f"Load error: {path.name}", ha="center", transform=ax.transAxes)
                continue
            dset = self._settings_for(doc, settings)
            tr = display_trace(doc, dset)
            n = tr.shape[0]
            gx1 = max(gx1, n)
            segs = np.array_split(np.arange(n), rows)
            for r in range(rows):
                ax = axes[k * rows + r]
                sel = segs[r]
                for ci, base, col, color in self._channel_lines(dset):
                    if self.chan_show[ci].get():
                        y = tr[sel, col]
                        ax.plot(sel, y, color=color, lw=0.6,
                                label=f"Ch{ci + 1} {base}" if r == 0 else None)
                        if y.size:
                            m0 = float(np.nanmin(y)); m1 = float(np.nanmax(y))
                            gy0 = m0 if gy0 is None else min(gy0, m0)
                            gy1 = m1 if gy1 is None else max(gy1, m1)
                for ci, dye, full, color in self._extra_lines(doc, dset):
                    y = full[sel]
                    ax.plot(sel, y, color=color, lw=0.6,
                            label=f"Ch{ci + 1} {dye}".strip() if r == 0 else None)
                    if y.size:
                        m0 = float(np.nanmin(y)); m1 = float(np.nanmax(y))
                        gy0 = m0 if gy0 is None else min(gy0, m0)
                        gy1 = m1 if gy1 is None else max(gy1, m1)
                # current overlay (µA) in row 0 only
                if self.show_current.get() and r == 0 and doc.current_ua is not None:
                    cu = doc.current_ua
                    axc = ax.twinx()
                    axc.plot(np.arange(n), cu, color=CURRENT_COLOR, lw=0.8,
                             alpha=0.7, linestyle=":", label="I (µA)")
                    axc.set_ylabel("µA", color=CURRENT_COLOR, fontsize=pt(SMALL_PT))
                    axc.tick_params(axis="y", labelcolor=CURRENT_COLOR, labelsize=pt(SMALL_PT))
                ax.set_ylabel("", fontsize=pt(7))
                if r == 0:
                    ax.text(0.004, 0.995, f"{doc.path.parent.name}/{doc.path.name}",
                            transform=ax.transAxes, ha="left", va="top",
                            fontsize=pt(6), color="#333", zorder=6)
                ax.tick_params(labelsize=pt(TICK_PT))
                self._style_x_axis(ax, r == rows - 1,
                                   label=(r == rows - 1 and k == len(shows) - 1))
                if self.show_letters.get():
                    self._draw_letters(ax, doc, sel[0], sel[-1] + 1, colors, force=True)
        for ax in axes:
            ax.grid(True, alpha=0.15)
        self.fig.suptitle(f"Wrap view — {len(shows)} well(s) × {rows} rows", fontsize=pt(9))
        if gy0 is not None and gx1 > 0:
            pad = 0.02 * (gy1 - gy0) or 1.0
            self._full_xlim = (0.0, float(gx1))
            self._full_ylim = (float(gy0 - pad), float(gy1 + pad))
        return total

    def _draw_letters(self, ax, doc, s0, s1, colors, force=False, tr=None):
        if not doc.sequence or not doc.peak_positions:
            return
        seq = doc.sequence
        pos = np.asarray(doc.peak_positions, dtype=float)
        med_sp = float(np.median(np.diff(pos))) if pos.size > 1 else 0.0
        tr = doc.acgt if tr is None else tr
        ytop = float(np.nanmax(tr[max(0, s0):min(tr.shape[0], s1)])) if s1 > s0 else 1.0
        tight = (s1 - s0) > 1400
        draw_let = force or (not tight) or med_sp >= 10
        for pi, base_ in enumerate(seq):
            if pi >= len(pos) or base_ not in colors:
                continue
            p = int(pos[pi])
            if not (s0 <= p < s1):
                continue
            if draw_let:
                ax.text(p, ytop + 0.015 * ytop, base_, color=colors[base_],
                        ha="center", va="bottom", fontsize=pt(6.5), zorder=5, clip_on=True)
        return med_sp

    def _snp_measured_scans(self, doc):
        """The scans the SNP engine measured in *doc*'s well -- the standard's
        bands and the same bands moved by the sample's offset -- or None when
        its run has not been genotyped."""
        try:
            row = (getattr(self, "_snp_rows", {}) or {}).get(doc.path.parent.name, {}).get(doc.path.stem)
        except AttributeError:
            return None
        if not row or not row.get("std_scans"):
            return None
        try:
            std = [int(float(x)) for x in str(row["std_scans"]).split("/") if x]
        except ValueError:
            return None
        off = float(row.get("offset") or 0.0)
        return sorted(set(std + [int(round(x + off)) for x in std]))

    def _draw_esd_peaks(self, ax, doc, s0, s1, channel_lines, tr=None):
        """ESD-style view — the MegaBACE basecaller's processed picture: the
        four dye traces with a clear mark on every peak.  When the run is
        base-called the marks sit at the CALLER's peaks, coloured like the
        trace that carries them; a heterozygous position then shows as two
        rings at one scan and a mutation as a ring in an unexpected channel.
        Nothing called yet?  Falls back to simple per-channel peak detection
        so the pattern still reads like an ESD."""
        tr = doc.acgt if tr is None else tr
        if tr is None or tr.size == 0 or s1 <= s0:
            return
        col_color = {col: color for ci, base, col, color in channel_lines}
        colors = self._theme_colors()
        if doc.sequence and doc.peak_positions:
            pos = np.asarray(doc.peak_positions, dtype=float)
            for pi, base_ in enumerate(doc.sequence):
                if pi >= len(pos):
                    break
                if base_ not in CHANNEL_ORDER:
                    continue
                p = int(pos[pi])
                if not (s0 <= p < s1) or p >= tr.shape[0]:
                    continue
                col = CHANNEL_ORDER.index(base_)
                color = col_color.get(col, colors.get(base_, "#444"))
                ax.scatter([p], [tr[p, col]], s=18, marker="o",
                           facecolors="none", edgecolors=color, linewidths=0.8,
                           zorder=5, rasterized=True, clip_on=True)
            return
        measured = self._snp_measured_scans(doc)
        if measured is not None:
            # the run is genotyped: ring only what the engine measured (the
            # standard's bands and the sample's peaks on them), not primers
            for x in measured:
                if not (s0 <= x < s1) or x >= tr.shape[0]:
                    continue
                best = max(channel_lines, key=lambda cl: float(tr[x, cl[2]]))
                lo, hi = max(0, x - 3), min(tr.shape[0], x + 4)
                p = lo + int(np.argmax(tr[lo:hi, best[2]]))
                ax.scatter([p], [tr[p, best[2]]], s=18, marker="o", facecolors="none",
                           edgecolors=best[3], linewidths=0.8, zorder=5, rasterized=True,
                           clip_on=True)
            return
        seg = tr[s0:s1]
        for ci, base, col, color in channel_lines:
            y = seg[:, col]
            if y.size < 3:
                continue
            y0 = float(np.nanmin(y))
            y1 = float(np.nanmax(y))
            if not np.isfinite(y1 - y0) or y1 - y0 <= 1e-9:
                continue
            rng = y1 - y0
            # strict local maxima lifted off the noise floor (>5% of range)
            cand = np.flatnonzero(
                (y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:])
                & (y[1:-1] - y0 >= 0.05 * rng))
            cand += 1
            keep = []
            for p in cand:
                if not keep or p - keep[-1] >= 3:
                    keep.append(p)
            if not keep:
                continue
            kp = np.asarray(keep, dtype=int)
            peak_v = y[kp]
            ax.scatter(s0 + kp, peak_v, s=14, marker="o",
                       facecolors="none", edgecolors=color, linewidths=0.7,
                       zorder=5, rasterized=True, clip_on=True)

    def _draw_quality(self, ax, doc, s0, s1):
        if not doc.sequence or not doc.qualities:
            return
        pos = np.asarray(doc.peak_positions, dtype=float)
        q = np.asarray(doc.qualities[: len(pos)], dtype=float)
        if q.size and q.max() > 0:
            q = self._q100(q)
        m = (pos >= s0) & (pos < s1)
        if not m.any():
            return
        x, y = pos[m], q[m]
        # poor (brown) everywhere, good (teal) overlaid on runs above threshold
        axb = ax.twinx()
        axb.plot(x, y, color=QUALITY_COLOR, lw=0.8, alpha=0.55, zorder=2)
        axb.fill_between(x, 0, y, color=QUALITY_COLOR, alpha=0.06, zorder=1)
        thresh = 32.0
        good = y >= thresh
        cross = np.zeros_like(good)
        cross[1:] = good[:-1]
        starts = np.where(good & ~cross)[0]
        ends = np.where(~good & (cross))[0]
        for st in starts:
            en = ends[ends > st]
            en = en[0] if len(en) else len(x)
            xt = x[st:en + 1]
            yt = y[st:en + 1]
            if len(xt) > 1:
                axb.plot(xt, yt, color=QUALITY_GOOD, lw=1.0, alpha=0.9, zorder=3)
        axb.set_ylim(0, 100)
        axb.set_ylabel("Q (0–100)", color="#555", fontsize=pt(SMALL_PT))
        axb.tick_params(axis="y", labelsize=pt(SMALL_PT), colors="#555")

    def _empty_view_text(self) -> str:
        """What to do next, for the empty view."""
        if not self._folder_paths:
            first = "Add a run folder:  File ▸ Add data folder…  (Ctrl+O)"
            if getattr(self, "drop_enabled", False):
                first += "\nor drag run folders from the file manager and drop them here"
        elif not self.files:
            first = "Double-click a run in Data folders to list its wells"
        else:
            first = "Select wells in the Samples list"
        return (first + "\n\nPgDn / PgUp pages through the wells  ·  "
                "Ctrl+P plate map  ·  F1 manual")

    def _background_image(self):
        """A Background*/BG* picture shipped with the app (its own folder) or
        sitting next to it, chosen at random for the empty view.  Only the
        chosen picture is read (decoding all of them cost ~2 s at start-up);
        own-folder copies win, so a shared/zipped copy is self-contained."""
        if not self._bg_checked:
            self._bg_checked = True
            here = Path(__file__).resolve().parent
            seen, self._bg_paths = set(), []
            for root in (here, here.parent):
                if not root.is_dir():
                    continue
                for p in sorted(root.iterdir()):
                    stem = p.stem.lower()
                    if not (p.is_file() and (stem.startswith("background") or stem.startswith("bg"))):
                        continue
                    if p.suffix.lower() not in (".jpg", ".jpeg", ".png", ".gif", ".bmp", ".webp"):
                        continue
                    if p.name.lower() not in seen:
                        seen.add(p.name.lower())
                        self._bg_paths.append(p)
        paths = list(getattr(self, "_bg_paths", []))
        random.shuffle(paths)
        cache = getattr(self, "_bg_cache", None)
        if cache is None:
            cache = self._bg_cache = {}
        for p in paths:
            if p in cache:
                return cache[p]
            try:
                from PIL import Image, ImageOps
                img = ImageOps.exif_transpose(Image.open(p)).convert("RGB")
                img.thumbnail((1600, 1600))
                cache[p] = np.array(img)
                return cache[p]
            except Exception:
                continue
        return None

    def _on_right_click(self, _evt=None):
        """Right-click on an axis bar resets the shared view (on the graphs
        themselves it opens the context menu, see _plot_context_menu)."""
        self._reset_zoom()
        return "break"

    # --- zoom history: Backspace / Shift+Backspace, mouse back / forward ---
    # A view is kept as the reference-scan window on screen plus the Y view
    # fraction, so it survives a redraw, a page change or a re-alignment
    # (the fractions of _full_xlim would not).  A burst of wheel steps, or
    # one scroll-bar drag, is one step back.
    ZOOM_HISTORY = 50
    ZOOM_BURST_S = 0.8

    def _view_state(self):
        if self._full_xlim is None or not self._plot_axes:
            return None
        lo, hi = self._ref_window()
        return (float(lo), float(hi), float(self._view_y[0]), float(self._view_y[1]))

    @staticmethod
    def _same_view(a, b):
        if a is None or b is None:
            return a is b
        span = max(1e-9, abs(a[1] - a[0]))
        return (abs(a[0] - b[0]) < 1e-3 * span and abs(a[1] - b[1]) < 1e-3 * span
                and abs(a[2] - b[2]) < 1e-4 and abs(a[3] - b[3]) < 1e-4)

    def _remember_view(self, kind="jump"):
        """Called just before the view changes.  *kind* other than "jump"
        (a wheel axis, a scroll bar, a pan) is folded into one step while
        the same kind keeps coming within ZOOM_BURST_S."""
        import time
        st = self._view_state()
        if st is None:
            return
        now = time.monotonic()
        last_kind, last_t = getattr(self, "_zoom_last", (None, 0.0))
        self._zoom_last = (kind, now)
        if kind != "jump" and kind == last_kind and now - last_t < self.ZOOM_BURST_S:
            return
        back = self._zoom_back
        if back and self._same_view(back[-1], st):
            return
        back.append(st)
        del back[:-self.ZOOM_HISTORY]
        self._zoom_fwd.clear()

    def _set_view_state(self, st):
        x0, x1 = self._full_xlim
        span = max(1e-9, x1 - x0)
        f0 = min(max(0.0, (st[0] - x0) / span), 1.0)
        f1 = min(max(f0 + 1e-6, (st[1] - x0) / span), 1.0)
        self._view_x[:] = [f0, f1]
        self._view_y[:] = [st[2], st[3]]
        self._zoom_last = (None, 0.0)
        self._apply_zoom()

    def _zoom_step(self, back=True):
        src, dst = ((self._zoom_back, self._zoom_fwd) if back
                    else (self._zoom_fwd, self._zoom_back))
        cur = self._view_state()
        if cur is None:
            return "break"
        while src and self._same_view(src[-1], cur):
            src.pop()                    # a step that changed nothing
        if not src:
            self.status_var.set("No earlier view." if back else "No later view.")
            return "break"
        dst.append(cur)
        st = src.pop()
        self._set_view_state(st)
        self.status_var.set(f"{'Back' if back else 'Forward'} to scans "
                            f"{st[0]:.0f}–{st[1]:.0f}   ({len(self._zoom_back)} back, "
                            f"{len(self._zoom_fwd)} forward)")
        return "break"

    def zoom_back(self):
        return self._zoom_step(back=True)

    def zoom_forward(self):
        return self._zoom_step(back=False)

    def _zoom_key(self, event, back):
        if self._typing():
            return None
        return self._zoom_step(back=back)

    def _reset_axis(self, axis):
        self._remember_view()
        (self._view_x if axis == "x" else self._view_y)[:] = [0.0, 1.0]
        self._apply_zoom()

    def _reset_zoom(self):
        self._remember_view()
        self._view_x[:] = [0.0, 1.0]
        self._view_y[:] = [0.0, 1.0]
        if self._full_xlim is None:
            # Empty/background view: rebuild it so the picture is restored.
            self.redraw()
        else:
            self._apply_zoom()

    def _wheel_zoom(self, axis, direction, anchor=None):
        """Zoom one axis in (direction > 0) or out, keeping *anchor* -- a
        fraction of the full range, e.g. the point under the mouse -- where it
        is on screen.  Without an anchor the view zooms about its centre."""
        self._remember_view(f"wheel-{axis}")
        v = self._view_x if axis == "x" else self._view_y
        lo, hi = v
        width = max(1e-9, hi - lo)
        new_w = min(1.0, max(width / 1000.0, width * (0.8 if direction > 0 else 1.25)))
        if anchor is None:
            anchor = 0.5 * (lo + hi)
        rel = 0.5 if width <= 0 else min(1.0, max(0.0, (anchor - lo) / width))
        lo2 = anchor - rel * new_w
        lo2 = min(max(0.0, lo2), 1.0 - new_w)
        v[:] = [lo2, lo2 + new_w]
        self._apply_zoom()

    def _graph_count(self) -> int:
        """The Graphs box, clamped to 1..MAX_GRAPHS (and safe while the box
        is being edited and holds no number)."""
        try:
            n = int(self.n_graphs.get())
        except (tk.TclError, ValueError):
            n = 1
        return max(1, min(MAX_GRAPHS, n))

    def _save_view_prefs(self, *_):
        try:
            prefs = mark_library.load_prefs()
            prefs["view"] = {"y_scale": self.y_scale.get(),
                             "fit_y": bool(self.fit_y.get()),
                             "overlay_runs": bool(self.overlay_runs.get()),
                             "always_table": bool(self.always_table.get()),
                             "bg_photo": bool(self.bg_photo.get()),
                             "baseline_correct": bool(self.baseline_corr.get()),
                             "baseline_window": int(self._baseline_window()),
                             "smooth": bool(self.smooth_on.get()),
                             "smooth_method": self.smooth_method.get(),
                             "smooth_window": int(self.smooth_window.get()),
                             "n_graphs": int(self._graph_count()),
                             "text_size": int(self.text_size.get())}
            mark_library.save_prefs(prefs)
        except Exception:                                  # noqa: BLE001
            pass

    def _graphs_typed(self):
        job = getattr(self, "_graphs_job", None)
        if job is not None:
            self.after_cancel(job)
        self._graphs_job = self.after(400, self._graphs_changed)

    def _graphs_changed(self):
        """The Graphs box changed: remember it, and show that many files
        (the next ones in line fill the graphs beyond the selection, and the
        file list selects them)."""
        job = getattr(self, "_graphs_job", None)
        if job is not None:
            try:
                self.after_cancel(job)
            except tk.TclError:
                pass
            self._graphs_job = None
        try:
            int(self.n_graphs.get())
        except (tk.TclError, ValueError):
            return                      # box being edited, no number yet
        if self._graph_count() == getattr(self, "_graphs_drawn", None):
            return
        self._hand_picked = False           # more graphs: fill from the selection
        self._save_view_prefs()
        self.redraw()

    def _baseline_window(self) -> int:
        try:
            return max(11, min(1001, int(self.baseline_win.get())))
        except (tk.TclError, ValueError):
            return 101

    def _baseline_changed(self):
        """Baseline correction on/off (or a new window): every trace is
        redrawn, and the drags already made are measured again on what is
        now shown, so the table always matches the screen."""
        self._bc_cache.clear()
        self._save_view_prefs()
        n = 0
        for pk in list(getattr(self, "_area_pickers", {}).values()):
            try:
                n += pk.remeasure()
            except Exception:                              # noqa: BLE001
                pass
        on = self.baseline_corr.get()
        self.status_var.set(
            (f"Baseline correction on (background broader than {self._baseline_window()} "
             f"scans taken off)" if on else "Baseline correction off")
            + (f"; {n} drag(s) measured again" if n else ""))
        self.redraw()
        try:
            self._sync_pick_table()
        except Exception:                                  # noqa: BLE001
            pass

    def _smooth_menu(self, parent):
        """Method (radio) and window (radio) of the display smoothing;
        picking either turns smoothing on."""
        from analyzer_core import SMOOTH_METHODS, SMOOTH_WINDOWS
        m = tk.Menu(parent, tearoff=0)
        for name, what in SMOOTH_METHODS.items():
            m.add_radiobutton(label=f"{name}  -  {what}", variable=self.smooth_method,
                              value=name, command=lambda: self._smooth_changed(turn_on=True))
        m.add_separator()
        sub = tk.Menu(m, tearoff=0)
        for w in SMOOTH_WINDOWS:
            sub.add_radiobutton(label=f"{w} scans", variable=self.smooth_window, value=w,
                                command=lambda: self._smooth_changed(turn_on=True))
        m.add_cascade(label="Window", menu=sub)
        m.add_separator()
        m.add_checkbutton(label="Smoothing on", variable=self.smooth_on,
                          command=self._smooth_changed)
        return m

    def _smooth_text(self) -> str:
        if not self.smooth_on.get():
            return "Smooth the shown traces (off). ▾ picks the method and window."
        return (f"Smoothing on: {self.smooth_method.get()}, {self.smooth_window.get()} scans. "
                "Only the picture and drag areas; base calls and genotypes use the raw trace.")

    def _smooth_changed(self, turn_on=False):
        """Smoothing on/off or a new method/window: like the baseline, the
        traces are redrawn and the drags measured again on what is shown."""
        if turn_on:
            self.smooth_on.set(True)
        self._bc_cache.clear()
        self._save_view_prefs()
        n = 0
        for pk in list(getattr(self, "_area_pickers", {}).values()):
            try:
                n += pk.remeasure()
            except Exception:                              # noqa: BLE001
                pass
        self.status_var.set(
            (f"Smoothing on: {self.smooth_method.get()}, {self.smooth_window.get()} scans"
             if self.smooth_on.get() else "Smoothing off")
            + (f"; {n} drag(s) measured again" if n else ""))
        self.redraw()
        try:
            self._sync_pick_table()
        except Exception:                                  # noqa: BLE001
            pass

    def _ask_baseline_window(self):
        from tkinter import simpledialog
        v = simpledialog.askinteger(
            "Baseline window",
            "Background broader than this many scans is taken off\n"
            "(wider than a peak with its stutter and tail; CTCE: 101).",
            initialvalue=self._baseline_window(), minvalue=11, maxvalue=1001, parent=self)
        if v:
            self.baseline_win.set(v)
            self._baseline_changed()

    def _drag_trace(self, doc):
        """(channels, label) a drag measures: the loaded channels, baseline
        corrected exactly as displayed when that is on."""
        bl, sm = bool(self.baseline_corr.get()), bool(self.smooth_on.get())
        if not bl and not sm:
            return doc.acgt, "none"
        from analyzer_core import baseline_correct, smooth_display
        w = self._baseline_window()
        how = (self.smooth_method.get(), int(self.smooth_window.get())) if sm else None
        key = (id(doc), w if bl else None, how)
        y = self._bc_cache.get(key)
        if y is None:
            y = np.asarray(doc.acgt, float)
            if how:
                y = smooth_display(y, *how)
            if bl:
                y = baseline_correct(y, w)
            self._bc_cache[key] = y
        label = "; ".join(([f"window {w}"] if bl else [])
                          + ([f"smoothed {how[0]} {how[1]}"] if how else []))
        return y, label

    def _view_option_changed(self, redraw=False):
        self._save_view_prefs()
        if redraw:
            self.redraw()
        else:
            self._apply_zoom()

    @staticmethod
    def _trace_yrange(ax, xlo, xhi):
        """Min/max of the trace lines (labelled "Ch…") drawn on *ax* within
        [xlo, xhi], or None when there are none.  X data is the scan axis,
        ascending, so the window is a slice, not a scan of every point."""
        lo = hi = None
        for line in ax.get_lines():
            if not str(line.get_label()).startswith("Ch"):
                continue
            xd = np.asarray(line.get_xdata(), dtype=float)
            yd = np.asarray(line.get_ydata(), dtype=float)
            if xd.size == 0:
                continue
            a = int(np.searchsorted(xd, xlo, side="left"))
            b = int(np.searchsorted(xd, xhi, side="right"))
            seg = yd[a:b]
            seg = seg[np.isfinite(seg)] if seg.size else seg
            if seg.size == 0:
                continue
            m0, m1 = float(seg.min()), float(seg.max())
            lo = m0 if lo is None else min(lo, m0)
            hi = m1 if hi is None else max(hi, m1)
        return None if lo is None else (lo, hi)

    def _y_references(self, xlo, xhi):
        """Per-graph Y range the vertical view fraction applies to.

        Shared: every graph uses one range, so heights compare across wells.
        Each graph: every graph uses its own, so a weak well is not flattened
        by a strong one.  With "Fit Y to view" the range is taken over the
        scans on screen, so zooming into a region also scales to its peaks.
        """
        full = self._full_ylim
        if self._wrap_active:
            return [full] * len(self._plot_axes)
        if not self.fit_y.get():
            xlo, xhi = self._full_xlim
        # each graph over its OWN scans for that reference window (alignment)
        ranges = [self._trace_yrange(ax, self._from_ref(i, xlo), self._from_ref(i, xhi))
                  for i, ax in enumerate(self._plot_axes)]
        out = []
        if self.y_scale.get() == "each":
            for r in ranges:
                out.append(full if r is None else r)
        else:
            got = [r for r in ranges if r is not None]
            shared = (min(r[0] for r in got), max(r[1] for r in got)) if got else None
            out = [shared or full] * len(self._plot_axes)
        padded = []
        for r in out:
            lo, hi = r
            pad = 0.04 * (hi - lo) or 1.0
            padded.append((lo - pad * 0.5, hi + pad))
        return padded

    def _zoom_to_scans(self, a, b):
        """Show scans a..b (on the full X range of the graphs)."""
        if self._full_xlim is None:
            return
        x0, x1 = self._full_xlim
        a, b = sorted((float(a), float(b)))
        a, b = max(x0, a), min(x1, b)
        if b - a < 2:
            return
        span = x1 - x0
        self._remember_view()
        self._view_x[:] = [(a - x0) / span, (b - x0) / span]
        self._apply_zoom()

    def _scan_entry_go(self, *_):
        try:
            a = float(self.scan_from.get())
            b = float(self.scan_to.get())
        except (tk.TclError, ValueError):
            self.status_var.set("Scan range: type two scan numbers, e.g. 1800 and 2700")
            return "break"
        k = len(self._plot_axes) - 1               # typed in the bottom graph's scans
        self._zoom_to_scans(self._to_ref(k, a), self._to_ref(k, b))
        self.canvas.get_tk_widget().focus_set()
        return "break"

    # --- mouse on the graphs: wheel zooms at the cursor, drag zooms a box ---
    def _on_canvas_resize(self, _event=None):
        """Margins were fitted for the old size; refit once resizing pauses,
        so axis labels are not clipped after the table pane is dragged."""
        job = getattr(self, "_relayout_job", None)
        if job is not None:
            try:
                self.after_cancel(job)
            except tk.TclError:
                pass
        self._relayout_job = self.after(150, self._relayout)

    def _relayout(self):
        self._relayout_job = None
        if not self._plot_axes:
            return
        try:
            if self._wrap_active:
                self._tight_layout(rect=(0.045, 0, 1, 1), h_pad=0.3, w_pad=0.2, pad=0.4)
            else:
                self._tight_layout(rect=(0.045, 0, 1, 1), h_pad=0.25, pad=0.3)
            self.canvas.draw_idle()
        except Exception:                                  # noqa: BLE001
            pass

    def _plot_hit(self, event):
        """(graph axes, x, y) under the mouse, in that graph's data units.

        The µA overlay is a twin axes drawn on top, so matplotlib reports the
        twin as ``inaxes``; resolve by position to the graph underneath."""
        for ax in self._plot_axes:
            try:
                if ax.get_window_extent().contains(event.x, event.y):
                    xd, yd = ax.transData.inverted().transform((event.x, event.y))
                    return ax, float(xd), float(yd)
            except Exception:                              # noqa: BLE001
                continue
        return None

    def _on_plot_scroll(self, event):
        """Wheel: zoom X at the cursor.  Ctrl+wheel: zoom Y.  Shift+wheel: pan."""
        hit = self._plot_hit(event) if self._full_xlim is not None else None
        if hit is None:
            return
        hax, hx, hy = hit
        up = getattr(event, "step", 0) > 0 or getattr(event, "button", "") == "up"
        ctrl, shift = _event_mods(event)
        x0, x1 = self._full_xlim
        if shift:
            self._remember_view("pan")
            lo, hi = self._view_x
            w = hi - lo
            step = 0.15 * w * (-1 if up else 1)
            lo2 = min(max(0.0, lo + step), 1.0 - w)
            self._view_x[:] = [lo2, lo2 + w]
            self._apply_zoom()
        elif ctrl:
            ylo, yhi = hax.get_ylim()
            frac_in_view = (hy - ylo) / max(1e-9, yhi - ylo)
            vlo, vhi = self._view_y
            self._wheel_zoom("y", 1 if up else -1,
                             anchor=vlo + frac_in_view * (vhi - vlo))
        else:
            hr = self._to_ref(self._ax_index(hax), hx)
            self._wheel_zoom("x", 1 if up else -1,
                             anchor=(hr - x0) / max(1e-9, x1 - x0))

    def _box_zoom_allowed(self, event):
        """Plain drag zooms in the viewer; while picking or measuring, the
        left button belongs to that tool, so box-zoom needs Ctrl."""
        ctrl, _shift = _event_mods(event)
        if getattr(self, "genotyping_active", False):
            return ctrl
        return True

    def _graph_label(self, i):
        """'run/well' of graph *i*, or '' when it has none (wrap rows)."""
        if getattr(self, "genotyping_active", False):
            paths = self._gen_paths()
            p = paths[i] if i is not None and 0 <= i < len(paths) else None
        else:
            keys = getattr(self, "_axes_keys", None) or []
            p = keys[i] if i is not None and 0 <= i < len(keys) else None
        return f"{Path(p).parent.name}/{Path(p).stem}" if p else ""

    def _plot_menu_items(self, event):
        """The graph menu for a right-click at *event*: a list of
        (label, command, accelerator) with command None for a disabled line
        and a None entry for a separator.  Kept apart from the popup so the
        tests can read and run it."""
        hit = self._plot_hit(event) if self._plot_axes else None
        items = []
        idx = x = y = None
        if hit is not None:
            ax, x, y = hit
            idx = self._ax_index(ax)
            name = self._graph_label(idx)
            items.append(((f"{name} · " if name else "")
                          + f"scan {x:.0f} · {y:.0f} V", None, ""))
            items.append(None)
            picking = getattr(self, "genotyping_active", False)
            if picking and not self.area_mode:
                items.append(("Pick the peak here",
                              lambda: self._gen_pick_at(idx, x, y), "click"))
                items.append(("Remove the pick here",
                              lambda: self._gen_pick_at(idx, x, y, remove=True),
                              "R+click"))
                items.append(None)
        items.append(("Zoom back", self.zoom_back if self._zoom_back else None,
                      "Backspace"))
        items.append(("Zoom forward", self.zoom_forward if self._zoom_fwd else None,
                      "Shift+Backspace"))
        if hit is not None and self._full_xlim is not None:
            ref = self._to_ref(idx, x)
            lo, hi = self._ref_window()
            w = (hi - lo) / 4.0
            items.append(("Zoom in here",
                          lambda: self._zoom_to_scans(ref - w / 2, ref + w / 2), "wheel"))
        zoomed = (self._view_x != [0.0, 1.0] or self._view_y != [0.0, 1.0])
        items.append(("Reset view", self._reset_zoom if zoomed else None, "Home"))
        if hit is not None:
            items.append(None)
            items.append(("Copy scan and height",
                          lambda: self._copy_point(idx, x, y), ""))
            keys = getattr(self, "_axes_keys", None) or []
            if idx is not None and idx < len(keys) and keys[idx]:
                a, b = self._ab(idx)
                if abs(a - 1.0) > 1e-9 or abs(b) > 1e-9:
                    def _reset_this(i=idx):
                        self._hover_idx = i
                        self._reset_alignment("hover")
                    items.append((f"Reset this graph's alignment ({b:+.0f} scans)",
                                  _reset_this, "Alt+Home"))
        items.append(None)
        items.append(("Save graph image…", self.save_figure, "Ctrl+Shift+S"))
        return items

    def _copy_point(self, idx, x, y):
        name = self._graph_label(idx)
        text = "\t".join(([name] if name else []) + [f"{x:.0f}", f"{y:.1f}"])
        self.clipboard_clear()
        self.clipboard_append(text)
        self.status_var.set(f"Copied: {text.replace(chr(9), '  ')}")

    def _plot_context_menu(self, event):
        """Right-click on the graphs: zoom history, pick / remove while
        picking, copy the point, reset the graph's alignment, save."""
        if getattr(self, "genotyping_active", False) and not self.area_mode:
            try:                       # the hover readout would stay behind
                self._hide_gen_cursor()
                self.canvas.draw_idle()
            except Exception:                              # noqa: BLE001
                pass
        menu = tk.Menu(self, tearoff=0)
        for it in self._plot_menu_items(event):
            if it is None:
                menu.add_separator()
                continue
            label, cmd, acc = it
            menu.add_command(label=label, accelerator=acc,
                             command=cmd or (lambda: None),
                             state=tk.NORMAL if cmd else tk.DISABLED)
        gui = getattr(event, "guiEvent", None)
        try:
            if gui is not None and hasattr(gui, "x_root"):
                xr, yr = gui.x_root, gui.y_root
            else:
                xr, yr = self.winfo_pointerxy()
            menu.tk_popup(xr, yr)
        finally:
            menu.grab_release()
        self._plot_menu = menu
        return menu

    def _on_plot_press(self, event):
        if event.button in (8, 9):                      # mouse back / forward
            self._zoom_step(back=event.button == 8)
            return
        if event.button == 3:
            self._plot_context_menu(event)
            return
        hit = self._plot_hit(event) if self._full_xlim is not None else None
        if hit is None:
            return
        hax, hx, hy = hit
        ctrl, shift = _event_mods(event)
        idx = self._ax_index(hax)
        if event.button == 2:                           # middle drag: pan
            self._remember_view()
            self._plot_drag = {"kind": "pan", "ax": hax,
                               "px": event.x, "view": list(self._view_x)}
        elif event.button == 1 and shift and not ctrl:  # slide this graph
            key = self._axes_keys[idx] if idx is not None and idx < len(self._axes_keys) else None
            if key is None:
                self.status_var.set("This view cannot be aligned (wrap rows).")
                return
            self._plot_drag = {"kind": "align", "ax": hax, "key": key, "idx": idx,
                               "px": event.x,
                               "base": {k: self._align.get(k, (1.0, 0.0))
                                        for k in self._group_keys(idx)},
                               "window": self._ref_window()}
        elif event.button == 1 and self._box_zoom_allowed(event):
            if getattr(event, "dblclick", False):
                self._reset_zoom()
                return
            from matplotlib.patches import Rectangle
            ax = hax
            rect = Rectangle((hx, hy), 0, 0, fill=True,
                             facecolor="#2F6FB5", alpha=0.12,
                             edgecolor="#2F6FB5", lw=0.8, zorder=20)
            ax.add_patch(rect)
            self._plot_drag = {"kind": "box", "ax": ax, "x": hx,
                               "y": hy, "px": event.x, "py": event.y,
                               "rect": rect}

    def _on_plot_motion(self, event):
        d = self._plot_drag
        if d is None:
            hit = self._plot_hit(event) if self._plot_axes else None
            self._hover_idx = self._ax_index(hit[0]) if hit else None
            return
        if d["kind"] == "align":
            lo, hi = d["window"]
            bbox = d["ax"].get_window_extent()
            shift_ref = (event.x - d["px"]) / max(1.0, bbox.width) * (hi - lo)
            self._shift_group(d["idx"], shift_ref, base=d["base"])
            self._update_ref_full(keep=d["window"])
            self._refresh_align_titles()
            self._apply_zoom()
            return
        if d["kind"] == "pan":
            x0, x1 = self._full_xlim
            ax = d["ax"]
            bbox = ax.get_window_extent()
            lo, hi = d["view"]
            w = hi - lo
            dfrac = (event.x - d["px"]) / max(1.0, bbox.width) * w
            lo2 = min(max(0.0, lo - dfrac), 1.0 - w)
            self._view_x[:] = [lo2, lo2 + w]
            self._apply_zoom()
            return
        ax = d["ax"]
        ex, ey = ax.transData.inverted().transform((event.x, event.y))
        xlo, xhi = ax.get_xlim()
        ylo, yhi = ax.get_ylim()
        ex = min(max(ex, xlo), xhi)
        ey = min(max(ey, ylo), yhi)
        x_only = abs(event.y - d["py"]) < 15
        r = d["rect"]
        r.set_x(min(d["x"], ex))
        r.set_width(abs(ex - d["x"]))
        if x_only:
            r.set_y(ylo)
            r.set_height(yhi - ylo)
        else:
            r.set_y(min(d["y"], ey))
            r.set_height(abs(ey - d["y"]))
        self.canvas.draw_idle()

    def _on_plot_release(self, event):
        d, self._plot_drag = self._plot_drag, None
        if d is not None and d["kind"] == "align":
            self._persist_alignment(list(d["base"]))
            a, b = self._align.get(d["key"], (1.0, 0.0))
            self.status_var.set(f"{Path(d['key']).parent.name}/{Path(d['key']).stem}: "
                                f"shifted {b:+.0f} scans  (Alt+Home resets this graph)")
            return
        if d is None or d["kind"] != "box":
            return
        r = d["rect"]
        xa, w = r.get_x(), r.get_width()
        ya, h = r.get_y(), r.get_height()
        try:
            r.remove()
        except (ValueError, AttributeError):
            pass
        if abs(event.x - d["px"]) < 6 or w <= 0:
            self.canvas.draw_idle()        # a click, not a drag
            return
        ylo, yhi = d["ax"].get_ylim()
        box_y = h > 0 and (ya > ylo + 1e-9 or ya + h < yhi - 1e-9)
        x0, x1 = self._full_xlim
        k_ax = self._ax_index(d["ax"])
        ra, rb = sorted((self._to_ref(k_ax, xa), self._to_ref(k_ax, xa + w)))
        a, b = max(x0, ra), min(x1, rb)
        if b - a < 2:
            self.canvas.draw_idle()
            return
        self._remember_view()
        self._view_x[:] = [(a - x0) / (x1 - x0), (b - x0) / (x1 - x0)]
        if box_y:
            # The Y reference may itself follow the new X window ("Fit Y to
            # view"), so take the drawn band against the range it will have.
            try:
                k = self._plot_axes.index(d["ax"])
            except ValueError:
                k = 0
            ref_lo, ref_hi = self._y_references(a, b)[k]
            span = max(1e-9, ref_hi - ref_lo)
            self._view_y[:] = [min(max(0.0, (ya - ref_lo) / span), 1.0),
                               min(1.0, max(0.0, (ya + h - ref_lo) / span))]
            if self._view_y[1] - self._view_y[0] < 1e-6:
                self._view_y[:] = [0.0, 1.0]
        self._apply_zoom()

    # ---------------------------------------------------------- alignment
    @staticmethod
    def _akey(path):
        return str(Path(path).resolve())

    def _ax_index(self, ax):
        try:
            return self._plot_axes.index(ax)
        except ValueError:
            return None

    def _ab(self, i):
        keys = getattr(self, "_axes_keys", None) or []
        key = keys[i] if i is not None and 0 <= i < len(keys) else None
        return self._align.get(key, (1.0, 0.0)) if key else (1.0, 0.0)

    def _to_ref(self, i, s):
        a, b = self._ab(i)
        return a * s + b

    def _from_ref(self, i, r):
        a, b = self._ab(i)
        return (r - b) / a

    def _ref_window(self):
        x0, x1 = self._full_xlim
        f0, f1 = self._view_x
        return x0 + (x1 - x0) * f0, x0 + (x1 - x0) * f1

    def _update_ref_full(self, keep=None):
        """The shared X range is the union of every graph's aligned range;
        with *keep* (a reference window) the visible scans stay put."""
        if self._data_full is None:
            return
        g0, g1 = self._data_full
        ends = [self._to_ref(i, s) for i in range(len(self._plot_axes)) for s in (g0, g1)]
        self._full_xlim = (min(ends), max(ends)) if ends else (g0, g1)
        if keep is not None:
            x0, x1 = self._full_xlim
            lo, hi = keep
            span = max(1e-9, x1 - x0)
            f0 = min(max(0.0, (lo - x0) / span), 1.0)
            f1 = min(max(f0 + 1e-6, (hi - x0) / span), 1.0)
            self._view_x[:] = [f0, f1]

    def _set_alignment(self, key, ab, keep=None, redraw=False):
        a, b = ab
        if abs(a - 1.0) < 1e-9 and abs(b) < 1e-9:
            self._align.pop(key, None)
        else:
            self._align[key] = (float(a), float(b))
        if redraw:
            self.redraw()
            return
        self._update_ref_full(keep=keep if keep is not None else self._ref_window())
        self._refresh_align_titles()
        self._apply_zoom()

    def _restore_alignment(self, path):
        """Give a freshly loaded trace back the alignment saved for its well
        (library/<run>.json, key "align": [a, b]).  A session change wins."""
        key = self._akey(path)
        if key in self._align:
            return
        try:
            entry = (self._library_wells(Path(path).parent.name) or {}).get(Path(path).stem) or {}
            a, b = entry.get("align") or (1.0, 0.0)
            a, b = float(a), float(b)
        except Exception:                                  # noqa: BLE001
            return
        if a > 0 and (abs(a - 1.0) > 1e-9 or abs(b) > 1e-9):
            self._align[key] = (a, b)

    def _persist_alignment(self, keys):
        """Write the alignments of *keys* to the library -- batched, so a run
        of Alt-nudges or an auto-align is one write per run, not one per step."""
        pending = getattr(self, "_align_pending", None)
        if pending is None:
            pending = self._align_pending = set()
        pending.update(k for k in keys if k)
        job = getattr(self, "_align_save_job", None)
        if job is not None:
            try:
                self.after_cancel(job)
            except tk.TclError:
                pass
        try:
            self._align_save_job = self.after(500, self._flush_alignment)
        except tk.TclError:
            self._flush_alignment()

    def _flush_alignment(self):
        self._align_save_job = None
        pending, self._align_pending = getattr(self, "_align_pending", set()) or set(), set()
        by_run = {}
        for key in pending:
            by_run.setdefault(Path(key).parent.name, []).append(key)
        for run, keys in by_run.items():
            try:
                wells = self._library_wells(run)
                for key in keys:
                    well = Path(key).stem
                    entry = dict(wells.get(well) or {})
                    ab = self._align.get(key)
                    if ab is None:
                        entry.pop("align", None)
                    else:
                        entry["align"] = [round(ab[0], 8), round(ab[1], 4)]
                    if entry:
                        wells[well] = entry
                    else:
                        wells.pop(well, None)
                mark_library.save_run(run, wells)
            except Exception as exc:                      # noqa: BLE001
                print(f"library: could not save alignment for {run}: {exc}", file=sys.stderr)

    def _refresh_align_titles(self):
        for i, (artist, base) in enumerate(getattr(self, "_axes_titles", []) or []):
            a, b = self._ab(i)
            suffix = ""
            if abs(a - 1.0) > 1e-6 or abs(b) > 0.05:
                suffix = f"   ⇄ {b:+.0f} scans"
                if abs(a - 1.0) > 1e-6:
                    suffix += f" ×{a:.4f}"
            try:
                artist.set_text(base + suffix)
            except Exception:                              # noqa: BLE001
                pass

    def _group_keys(self, i):
        """Every file drawn in graph *i*: with Overlay runs, all its runs (so
        moving the graph moves them together); otherwise just its own file."""
        keys = self._axes_keys
        if i is None or i >= len(keys) or keys[i] is None:
            return []
        if self.overlay_runs.get() and not getattr(self, "genotyping_active", False):
            groups = self._view_groups(self._graph_count())
            if i < len(groups):
                return [self._akey(p) for p in groups[i]]
        return [keys[i]]

    def _shift_group(self, i, delta, base=None):
        """Move graph *i* (and its overlaid runs) by *delta* reference scans,
        from *base* ({key: (a, b)}, default: the current alignments)."""
        for k in self._group_keys(i):
            a, b = (base or {}).get(k, self._align.get(k, (1.0, 0.0)))
            if abs(a - 1.0) < 1e-9 and abs(b + delta) < 1e-9:
                self._align.pop(k, None)
            else:
                self._align[k] = (a, b + delta)

    def _nudge(self, scans):
        """Alt+←/→ (Alt+Shift: ×10): move the graph under the mouse."""
        i = self._hover_idx
        keys = self._axes_keys
        if i is None or i >= len(keys) or keys[i] is None or self._full_xlim is None:
            self.status_var.set("Point at a graph, then Alt+← / Alt+→ to move it.")
            return "break"
        win = self._ref_window()
        self._shift_group(i, scans)
        self._update_ref_full(keep=win)
        self._refresh_align_titles()
        self._apply_zoom()
        self._persist_alignment(self._group_keys(i))
        return "break"

    def _reset_alignment(self, which="hover"):
        if which == "all":
            keys = {k for i in range(len(self._plot_axes)) for k in self._group_keys(i)}
            for k in list(self._align):
                if k in keys:
                    self._align.pop(k)
            self._persist_alignment(keys)
            self.redraw()
            self.status_var.set("Alignment reset for the graphs on screen.")
            return "break"
        i = self._hover_idx
        if i is not None and i < len(self._axes_keys) and self._axes_keys[i]:
            keys = self._group_keys(i)
            for k in keys:
                self._align.pop(k, None)
            self._persist_alignment(keys)
            self.redraw()
        return "break"

    def _envelope(self, i, grid, own_runs_only=True, run=None):
        """Summed trace signal of graph *i* sampled at reference positions."""
        ax = self._plot_axes[i]
        a, b = self._ab(i)
        own = (grid - b) / a                      # this graph's own scans
        total = np.zeros_like(grid, dtype=float)
        for line in ax.get_lines():
            lab = str(line.get_label())
            if not lab.startswith("Ch"):
                continue
            if run is None and own_runs_only and "(" in lab:
                continue                         # an overlaid run, not this graph's own
            if run is not None and f"({run})" not in lab:
                continue
            xd = np.asarray(line.get_xdata(), float)
            yd = np.asarray(line.get_ydata(), float)
            if xd.size < 2:
                continue
            total += np.interp(own, xd, yd, left=np.nan, right=np.nan)
        return total

    @staticmethod
    def _best_lag(e0, e1, max_lag):
        """Samples to move *e1* right so its features sit on *e0*'s."""
        ok = np.isfinite(e0) & np.isfinite(e1)
        if ok.sum() < 10:
            return None
        a = np.where(ok, e0, 0.0)
        b = np.where(ok, e1, 0.0)
        a = (a - a[ok].mean()) / (a[ok].std() or 1.0)
        b = (b - b[ok].mean()) / (b[ok].std() or 1.0)
        a[~ok] = 0.0
        b[~ok] = 0.0
        n = a.size
        c = np.correlate(a, b, mode="full")
        lags = np.arange(-(n - 1), n)
        keep = np.abs(lags) <= max_lag
        return int(lags[keep][np.argmax(c[keep])])

    def align_to_top(self):
        """Line up what is in view by cross-correlation of the summed traces.

        With Overlay runs: first each overlaid run onto its graph's first run,
        then every graph (with all its runs) onto the top graph; without it,
        every graph onto the top one."""
        if len(self._plot_axes) < 1 or self._full_xlim is None:
            return
        lo, hi = self._ref_window()
        n = int(min(6000, max(50, hi - lo)))
        grid = np.linspace(lo, hi, n)
        step = (hi - lo) / max(1, n - 1)
        max_lag = int(0.3 * n)
        moved = []
        overlay = self.overlay_runs.get() and not getattr(self, "genotyping_active", False)
        if overlay:
            # 1) runs within each graph onto the graph's first run
            for i, group in enumerate(self._view_groups(self._graph_count())):
                if i >= len(self._plot_axes):
                    break
                own = self._envelope(i, grid)
                a0 = self._ab(i)[0]
                for other in group[1:]:
                    lag = self._best_lag(own, self._envelope(i, grid, run=other.parent.name), max_lag)
                    if lag:
                        k = self._akey(other)
                        a, b = self._align.get(k, (1.0, 0.0))
                        self._align[k] = (a, b + lag * step * a0)
                        moved.append(f"{other.parent.name[-5:]}/{other.stem} {lag * step:+.0f}")
        # 2) every graph (all its runs) onto the top one
        e0 = self._envelope(0, grid)
        for i in range(1, len(self._plot_axes)):
            if self._axes_keys[i] is None:
                continue
            lag = self._best_lag(e0, self._envelope(i, grid), max_lag)
            if lag:
                self._shift_group(i, lag * step)
                moved.append(f"{Path(self._axes_keys[i]).stem} {lag * step:+.0f}")
        keys = [k for i in range(len(self._plot_axes)) for k in self._group_keys(i)]
        self._persist_alignment(keys)
        self.redraw()
        self.status_var.set("Aligned on the scans in view: " + (", ".join(moved) or "already aligned"))

    def _is_scans(self, key):
        pk = self._gen_pickers.get(key) if hasattr(self, "_gen_pickers") else None
        if pk is not None and getattr(pk, "std", None):
            return sorted(float(s) for s, _n in pk.std)
        path = Path(key)
        try:
            entry = (self._library_wells(path.parent.name) or {}).get(path.stem) or {}
        except Exception:                                  # noqa: BLE001
            entry = {}
        pairs = entry.get("std") or []
        return sorted(float(p[0]) for p in pairs if p)

    def align_on_standard(self):
        """Line the graphs up on their marked internal standard: the bands of
        each well are mapped onto the top marked well's (offset, plus stretch
        when three or more bands agree on it)."""
        keys = [k for k in self._axes_keys if k]
        marks = {k: self._is_scans(k) for k in keys}
        ref = next((k for k in keys if len(marks[k]) >= 2), None)
        if ref is None:
            messagebox.showinfo("Align on internal standard",
                                "None of the graphs on screen has a marked internal standard.")
            return
        r = np.asarray(marks[ref])
        a0, b0 = self._align.get(ref, (1.0, 0.0))
        done, skipped = [], []
        for k in keys:
            if k == ref:
                continue
            s = np.asarray(marks[k])
            n = min(len(s), len(r))
            if n < 2 or len(s) != len(r):
                skipped.append(Path(k).stem)
                continue
            m, c = np.polyfit(s, r, 1) if n >= 3 else (1.0, float(np.median(r - s)))
            if not (0.9 < m < 1.1):
                m, c = 1.0, float(np.median(r - s))
            self._align[k] = (a0 * m, a0 * c + b0)
            done.append(Path(k).stem)
        self._persist_alignment(keys)
        self.redraw()
        msg = f"Aligned on the internal standard of {Path(ref).stem}: {', '.join(done) or 'nothing to move'}"
        if skipped:
            msg += f" · skipped (no matching IS marks): {', '.join(skipped)}"
        self.status_var.set(msg)

    def _bar_cmd(self, axis, args):
        """ttk scrollbar -> pan that axis (grab the thumb and slide)."""
        if not args:
            return
        self._remember_view(f"bar-{axis}")
        v = self._view_x if axis == "x" else self._view_y
        lo, hi = v
        width = hi - lo
        cmd = args[0]
        if cmd == "moveto" and len(args) > 1:
            new_lo = min(max(0.0, float(args[1])), max(0.0, 1.0 - width))
            v[:] = [new_lo, new_lo + width]
        elif cmd == "scroll" and len(args) > 1:
            n = float(args[1])
            step = width * (0.1 if len(args) > 2 and args[2] == "units" else 1.0)
            new_lo = min(max(0.0, lo + n * step), max(0.0, 1.0 - width))
            v[:] = [new_lo, new_lo + width]
        self._apply_zoom()


    def _apply_zoom(self, *_):
        """Push the X/Y view onto every visible graph + both bars."""
        if self._full_xlim is None or not self._plot_axes:
            # Empty/background view: make sure nothing (e.g. a toolbar zoom)
            # has pushed the picture out of frame.
            if self._full_xlim is None and self.fig.axes:
                for ax in self.fig.axes:
                    ax.set_xlim(0, 1)
                    ax.set_ylim(0, 1)
                    ax.set_autoscale_on(False)
                if hasattr(self, "xbar"):
                    self.xbar.set(0.0, 1.0)
                    self.ybar.set(0.0, 1.0)
                self.canvas.draw_idle()
            return
        x0, x1 = self._full_xlim
        fx0, fx1 = self._view_x
        fy0, fy1 = self._view_y
        w = (x1 - x0) * max(1e-9, fx1 - fx0)
        xlo = x0 + (x1 - x0) * fx0
        refs = self._y_references(xlo, xlo + w)
        for i, (ax, (y0, y1)) in enumerate(zip(self._plot_axes, refs)):
            h = (y1 - y0) * max(1e-9, fy1 - fy0)
            ax.set_xlim(self._from_ref(i, xlo), self._from_ref(i, xlo + w))
            ax.set_ylim(y0 + (y1 - y0) * fy0, y0 + (y1 - y0) * fy0 + h)
        if hasattr(self, "xbar"):
            self.xbar.set(fx0, fx1)
            self.ybar.set(fy0, fy1)
        self._show_scan_range(xlo, xlo + w)
        self.canvas.draw_idle()

    def _show_scan_range(self, a, b):
        """Mirror the visible scans in the range boxes (unless being typed in)."""
        if not hasattr(self, "scan_from"):
            return
        try:
            focus = self.focus_get()
        except (KeyError, tk.TclError):
            focus = None
        if focus in (getattr(self, "_scan_from_entry", None),
                     getattr(self, "_scan_to_entry", None)):
            return
        k = len(self._plot_axes) - 1
        self.scan_from.set(str(int(round(self._from_ref(k, a)))))
        self.scan_to.set(str(int(round(self._from_ref(k, b)))))

    def _fmt_time(self, scan, _pos=None):
        """Scan number -> minutes:seconds label (whole seconds)."""
        total = int(round(float(scan) / SCAN_RATE_HZ))
        return f"{total // 60}:{total % 60:02d}"

    def _style_x_axis(self, ax, is_bottom, label=True):
        """Show x tick labels on the bottom pane only; label scans or time."""
        ax.tick_params(axis="x", labelbottom=bool(is_bottom))
        if not is_bottom:
            return
        if self.x_time.get():
            ax.xaxis.set_major_formatter(FuncFormatter(self._fmt_time))
        if label:
            ax.set_xlabel("Time (min)" if self.x_time.get() else "Scan")

    def _add_volt_label(self):
        """One shared Y-axis label, centred on the whole stack with some air."""
        caller = self.view_mode.get() == "called" and any(
            getattr(self.docs.get(str(Path(p).resolve())), "processed", None) is not None
            for p in self._shown_files(self._graph_count()))
        self.fig.supylabel("Base-caller signal (normalised)" if caller else "Volt",
                           fontsize=pt(8), x=0.014, color="#333")

    def redraw(self):
        """Repaint the graphs, then move the table to match them.

        Paging, list selection, the tour -- everything that changes which
        wells are on screen arrives here, so the table follows the figures
        rather than being scrolled separately and left behind.  One funnel is
        what makes the two read as one view instead of two lists.
        """
        self._redraw_plots()
        self._sync_list_to_view()
        self._plate_map_refresh()
        order = self._display_order()
        if order != getattr(self, "_labelled_order", None):
            # the channel bar names each channel's base for the wells on
            # screen, which may be a run with its own dye order
            self._labelled_order = order
            self._refresh_channel_labels()
            self._refresh_channel_buttons()
        self._below_refresh()
        self._below_follow()

    def _tight_layout(self, **kw):
        """``fig.tight_layout`` with the answer remembered.

        It costs most of a page change (measured ~60 %), yet for the same
        graph grid, window size and tick-label widths it always gives the
        same margins -- so those are stored and applied directly next time.
        A resize, another graph count or wider tick labels compute anew."""
        fig = self.fig
        try:
            w, h = self.canvas.get_width_height()
        except Exception:                                  # noqa: BLE001
            w = h = 0
        grid, widths = [], []
        for ax in fig.axes:
            ss = ax.get_subplotspec()
            grid.append(ss.get_geometry() if ss is not None else None)
            for axis in (ax.yaxis,):
                try:
                    if not axis.get_visible() or not ax.get_visible():
                        continue
                    labels = axis.get_major_formatter().format_ticks(
                        [t for t in axis.get_majorticklocs()])
                    widths.append(max((len(x) for x in labels), default=0))
                except Exception:                          # noqa: BLE001
                    widths.append(-1)
        key = (tuple(grid), w, h, tuple(sorted(kw.items())), tuple(widths),
               bool(getattr(self, "show_current", None) and self.show_current.get()))
        cache = getattr(self, "_layout_cache", None)
        if cache is None:
            cache = self._layout_cache = {}
        sp = cache.get(key)
        if sp is not None:
            fig.subplots_adjust(**sp)
            return
        fig.tight_layout(**kw)
        p = fig.subplotpars
        if len(cache) > 64:
            cache.clear()
        cache[key] = {"left": p.left, "right": p.right, "bottom": p.bottom,
                      "top": p.top, "hspace": p.hspace, "wspace": p.wspace}

    def _redraw_plots(self):
        if self.genotyping_active:
            self._redraw_genotyping()
            return
        self.fig.clear()
        self._plot_axes = []
        self._axes_keys = []
        self._axes_titles = []
        self._data_full = None
        self._full_xlim = None
        self._full_ylim = None
        colors = self._theme_colors()
        n = self._graph_count()
        groups = self._view_groups(n)
        paths = [p for g in groups for p in g]
        if not paths:
            ax = self.fig.add_subplot(111)
            bg = self._background_image() if self.bg_photo.get() else None
            box = dict(boxstyle="round,pad=0.6", fc="#FFFFFF", ec="#C9D1DC", alpha=0.92)
            if bg is not None:
                ax.set_position([0, 0, 1, 1])
                ax.imshow(bg, extent=[0, 1, 0, 1], aspect="auto")
                # the same next-step hint as without the photo, at the top
                ax.text(0.5, 0.96, self._empty_view_text(),
                        ha="center", va="top", fontsize=pt(12), color="#1A1A1A",
                        linespacing=1.5, bbox=box)
            else:
                ax.text(0.5, 0.5, self._empty_view_text(),
                        ha="center", va="center", fontsize=pt(12), color="#1A1C22",
                        linespacing=1.6, bbox=box)
            ax.set_axis_off()
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_autoscale_on(False)
            self._wrap_active = False
            self._update_page_label([])
            self.canvas.draw_idle()
            self.seq_text.delete("1.0", tk.END)
            return

        settings = self._settings_from_ui()
        wrap = settings.view_mode == "wrap"

        self._wrap_active = bool(wrap)
        self._update_page_label(paths)
        if wrap:
            self._draw_wrap(paths, settings, colors)
            # wrap rows are slices of one well: nothing to align
            self._axes_keys = [None] * len(self._plot_axes)
            self._data_full = self._full_xlim
            self._tight_layout(rect=(0.045, 0, 1, 1), h_pad=0.3, w_pad=0.2, pad=0.4)
            self._add_volt_label()
            self._apply_zoom()
            self.canvas.draw_idle()
            self._show_sequence()
            return

        gx0 = gx1 = gy0 = gy1 = None
        n_ax = len(groups)
        for i, group in enumerate(groups):
            ax = self.fig.add_subplot(n_ax, 1, i + 1)
            path = group[0]
            try:
                doc = self._ensure_doc(path)
            except Exception as e:
                ax.text(0.5, 0.5, f"Load error: {e}", ha="center", transform=ax.transAxes)
                continue
            for k, other in enumerate(group[1:], start=1):
                gy = self._overlay_run(ax, other, settings, RUN_STYLES[k % len(RUN_STYLES)],
                                       primary=self._akey(path))
                if gy is not None:
                    gy0 = gy[0] if gy0 is None else min(gy0, gy[0])
                    gy1 = gy[1] if gy1 is None else max(gy1, gy[1])
                    gx1 = gy[2] if gx1 is None else max(gx1, gy[2])
                    gx0 = 0 if gx0 is None else min(gx0, 0)
            dset = self._settings_for(doc, settings)
            tr = self._dye_corrected_view(path, doc, dset, display_trace(doc, dset))
            s0 = max(0, settings.signal_start)
            s1 = settings.signal_end if settings.signal_end > 0 else tr.shape[0]
            s1 = min(tr.shape[0], s1)
            x = np.arange(s0, s1)
            plotted = False
            for ci, base, col, color in self._channel_lines(dset):
                if not self.chan_show[ci].get():
                    continue
                seg = tr[s0:s1, col]
                ax.plot(x, seg, color=color, lw=0.7, label=f"Ch{ci + 1} {base}")
                if seg.size:
                    m0 = float(np.nanmin(seg)); m1 = float(np.nanmax(seg))
                    gy0 = m0 if gy0 is None else min(gy0, m0)
                    gy1 = m1 if gy1 is None else max(gy1, m1)
                plotted = True
            for ci, dye, full, color in self._extra_lines(doc, dset):
                seg = full[s0:s1]
                ax.plot(x[:seg.size], seg, color=color, lw=0.7,
                        label=f"Ch{ci + 1} {dye}".strip())
                if seg.size:
                    m0 = float(np.nanmin(seg)); m1 = float(np.nanmax(seg))
                    gy0 = m0 if gy0 is None else min(gy0, m0)
                    gy1 = m1 if gy1 is None else max(gy1, m1)
                plotted = True
            try:
                self._draw_size_marks(ax, path, doc, dset, tr, s0, s1)
            except Exception:                              # noqa: BLE001
                pass
            if s1 > s0:
                gx0 = s0 if gx0 is None else min(gx0, s0)
                gx1 = s1 if gx1 is None else max(gx1, s1)
            self._plot_axes.append(ax)
            self._axes_keys.append(self._akey(path))
            if not plotted:
                ax.text(0.5, 0.5, "(all channels hidden)",
                        ha="center", va="center", transform=ax.transAxes, color="#888")

            if self.show_current.get() and doc.current_ua is not None:
                axc = ax.twinx()
                cu = doc.current_ua
                axc.plot(np.arange(s0, s1), cu[s0:s1], color=CURRENT_COLOR, lw=0.8,
                         alpha=0.8, linestyle=":", label="I (µA)")
                axc.set_ylabel("µA", color=CURRENT_COLOR, fontsize=pt(SMALL_PT))
                axc.tick_params(axis="y", labelcolor=CURRENT_COLOR, labelsize=pt(SMALL_PT))

            ax.tick_params(labelsize=pt(TICK_PT))
            if len(group) > 1:
                # one plate per graph: name it once, then each run's own part
                plate = self._plate_of(path)
                names = "   ".join(
                    f"{'━' if k == 0 else {'--': '╍', ':': '┈', '-.': '┄'}.get(RUN_STYLES[k % len(RUN_STYLES)], '━')} "
                    f"{g.parent.name[len(plate):].lstrip('_- ') or g.parent.name}"
                    for k, g in enumerate(group))
                label = self._graph_title(path, f"{plate}    {names}")
            else:
                label = self._graph_title(path, doc.path.parent.name)
            self._axes_titles.append((ax.text(
                0.004, 0.995, label, transform=ax.transAxes, ha="left", va="top",
                fontsize=pt(8), color="#222", zorder=6), label))
            self._draw_ctce_marks(ax, path)
            self._style_x_axis(ax, i == n_ax - 1)

            if settings.view_mode == "esd":
                self._draw_esd_peaks(
                    ax, doc, s0, s1, self._channel_lines(dset))
            elif doc.sequence and settings.view_mode == "called" and doc.peak_positions:
                # the caller's own processed trace is drawn (display_trace):
                # a ring on every called peak, the letter above it
                self._draw_esd_peaks(ax, doc, s0, s1, self._channel_lines(dset), tr=tr)
                if self.show_letters.get():
                    self._draw_letters(ax, doc, s0, s1, colors, force=False, tr=tr)
                ytop = float(np.nanmax(tr[s0:s1])) if s1 > s0 else 1.0
                if self.show_qnum.get():
                    q = doc.qualities or []
                    pos = np.asarray(doc.peak_positions, dtype=float)
                    for pi, base_ in enumerate(doc.sequence):
                        if pi >= len(pos):
                            break
                        p = int(pos[pi])
                        if not (s0 <= p < s1) or pi >= len(q):
                            continue
                        ax.text(p, -0.02 * ytop, f"{q[pi]:.1f}", color=QUALITY_COLOR,
                                ha="center", va="top", fontsize=pt(6), zorder=5, clip_on=True)

            if (self.show_qcurve.get() and doc.sequence and doc.qualities
                    and settings.view_mode not in ("raw", "esd")):
                self._draw_quality(ax, doc, s0, s1)
        if gx0 is not None and gy0 is not None and gx1 > gx0:
            pad = 0.02 * (gy1 - gy0) or 1.0
            self._full_xlim = (float(gx0), float(gx1))
            self._full_ylim = (float(gy0 - pad), float(gy1 + pad))
        self._data_full = self._full_xlim
        self._update_ref_full()
        self._refresh_align_titles()
        self._tight_layout(rect=(0.045, 0, 1, 1), h_pad=0.25, pad=0.3)
        self._add_volt_label()
        self._apply_zoom()
        self.canvas.draw_idle()
        self._show_sequence()

    def _well_label(self, path):
        m = WELL_RE.search(Path(path).stem)
        if not m:
            return Path(path).stem
        w = m.group(1).upper()
        return f"{w[0]}{int(w[1:]):02d}"

    @staticmethod
    def _plate_of(path):
        """The plate a run folder belongs to: its name without a trailing
        run number, so ..._270910Run01 and ..._270910Run02 are one plate."""
        return re.sub(r"[_\- ]?run\s*\d+$", "", Path(path).parent.name, flags=re.I)

    def _graph_title(self, path, rest):
        """Graph corner label: the well in bold, then *rest* (run name or the
        overlay's run legend).  Only a clean well id goes through mathtext."""
        well = self._well_label(path)
        if re.fullmatch(r"[A-Za-z0-9]+", well or ""):
            return f"$\\bf{{{well}}}$   {str(rest).replace('$', '')}"
        return f"{well}   {str(rest).replace('$', '')}"

    def _sync_list_to_view(self):
        """The file list highlights exactly the files on screen.

        With more graphs than files selected, the graphs are filled with the
        next files in line (see :meth:`_shown_files`; with "Overlay runs" the
        next wells, each with all its runs); those become the selection too,
        counted from the first selected file down, so the list, the graphs
        and every "selected files" action agree."""
        n = self._graph_count()
        self._graphs_drawn = n
        if getattr(self, "_hand_picked", False):
            return                      # a hand-picked set stays exactly as picked
        if getattr(self, "genotyping_active", False):
            shown = self._shown_files(n)
        else:
            shown = [p for g in self._view_groups(n) for p in g]
        if not shown:
            return
        keys = [str(Path(p).resolve()) for p in shown]
        if keys == [str(Path(p).resolve()) for p in (self.selected or [])]:
            return
        self.selected = list(shown)
        try:
            idx = {str(Path(p).resolve()): i for i, p in enumerate(self.files)}
            self.file_list.selection_clear(0, tk.END)
            rows = [idx[k] for k in keys if k in idx]
            for i in rows:
                self.file_list.selection_set(i)
            if rows:
                self.file_list.see(rows[-1])
                self.file_list.see(rows[0])
        except tk.TclError:
            pass

    def _shown_files(self, n):
        """The n files on screen: the selected ones, and -- when fewer are
        selected than there are graphs -- the files next in the list after
        the last selected one, so raising Graphs adds the next file in line."""
        sel = list(self.selected or [])[:n]
        if not sel or len(sel) >= n or getattr(self, "_hand_picked", False):
            return sel
        keys = {str(Path(p).resolve()) for p in sel}
        idx = {str(Path(p).resolve()): i for i, p in enumerate(self.files)}
        last = max((idx[k] for k in keys if k in idx), default=None)
        if last is None:
            return sel
        for p in self.files[last + 1:]:
            if len(sel) >= n:
                break
            if str(Path(p).resolve()) not in keys:
                sel.append(p)
        return sel

    def _view_groups(self, n):
        """What the viewer draws: n graphs, one file each -- or, with
        "Overlay runs", n wells, each holding every selected run of it."""
        sel = list(self.selected or [])
        if not (self.overlay_runs.get() and not getattr(self, "genotyping_active", False)):
            return [[p] for p in self._shown_files(n)]
        groups, index = [], {}
        for p in sel:
            key = (self._plate_of(p), self._well_label(p))
            if key in index:
                groups[index[key]].append(p)
            elif len(groups) < n:
                index[key] = len(groups)
                groups.append([p])
        if groups and len(groups) < n and not getattr(self, "_hand_picked", False):
            # more graphs than wells selected: the next wells in the list,
            # each with every run of it, fill the rest
            pos = {str(Path(p).resolve()): i for i, p in enumerate(self.files)}
            last = max((pos.get(str(Path(p).resolve()), -1) for p in sel), default=-1)
            for p in self.files[last + 1:]:
                if len(groups) >= n:
                    break
                key = (self._plate_of(p), self._well_label(p))
                if key in index:
                    continue
                index[key] = len(groups)
                groups.append([q for q in self.files
                               if (self._plate_of(q), self._well_label(q)) == key])
        return groups

    def _overlay_run(self, ax, path, settings, style, primary=None):
        """Another run of the same well on *ax*: channel traces only, in the
        run's own line style, placed through its own alignment into the
        primary run's scan coordinates.  Returns (ymin, ymax, scans) or None."""
        try:
            doc = self._ensure_doc(path)
        except Exception:                                  # noqa: BLE001
            return None
        dset = self._settings_for(doc, settings)
        tr = display_trace(doc, dset)
        s0 = max(0, settings.signal_start)
        s1 = settings.signal_end if settings.signal_end > 0 else tr.shape[0]
        s1 = min(tr.shape[0], s1)
        x = np.arange(s0, s1)
        if primary is not None:
            a_k, b_k = self._align.get(self._akey(path), (1.0, 0.0))
            a_0, b_0 = self._align.get(primary, (1.0, 0.0))
            x = (a_k * x + b_k - b_0) / a_0
        lo = hi = None
        for ci, base, col, color in self._channel_lines(dset):
            if not self.chan_show[ci].get():
                continue
            seg = tr[s0:s1, col]
            ax.plot(x, seg, color=color, lw=0.7, linestyle=style, alpha=0.85,
                    label=f"Ch{ci + 1} {base} ({path.parent.name})")
            if seg.size:
                lo = float(np.nanmin(seg)) if lo is None else min(lo, float(np.nanmin(seg)))
                hi = float(np.nanmax(seg)) if hi is None else max(hi, float(np.nanmax(seg)))
        for ci, dye, full, color in self._extra_lines(doc, dset):
            seg = full[s0:s1]
            ax.plot(x[:seg.size], seg, color=color, lw=0.7, linestyle=style, alpha=0.85,
                    label=f"Ch{ci + 1} {dye} ({path.parent.name})".replace("  ", " "))
            if seg.size:
                lo = float(np.nanmin(seg)) if lo is None else min(lo, float(np.nanmin(seg)))
                hi = float(np.nanmax(seg)) if hi is None else max(hi, float(np.nanmax(seg)))
        if primary is not None:
            a_k, b_k = self._align.get(self._akey(path), (1.0, 0.0))
            a_0, b_0 = self._align.get(primary, (1.0, 0.0))
            self._draw_ctce_marks(ax, path, xmap=lambda s: (a_k * s + b_k - b_0) / a_0,
                                  run=path.parent.name)
        else:
            self._draw_ctce_marks(ax, path, run=path.parent.name)
        return None if lo is None else (lo, hi, s1)

    # ------------------------------------------------------------------ I/O
    # ------------------------------------------------------------- CTCE
    CTCE_STYLE = {"melting": ("v", "#C62828", 9), "satellite": ("v", "#EF8A17", 6),
                  "static": ("o", "#8A8F98", 5)}

    def _draw_ctce_marks(self, ax, path, xmap=None, run=None):
        """Mark the CTCE classes of *path*'s peaks on *ax*: peaks of interest
        (red, with their template label), satellites (orange), static (grey).
        *xmap* places an overlaid run's scans into the graph's coordinates."""
        marks = (getattr(self, "_ctce_marks", None) or {}).get(self._akey(path))
        if not marks:
            return
        lines = [ln for ln in ax.get_lines() if str(ln.get_label()).startswith("Ch")
                 and ((run is not None and f"({run})" in str(ln.get_label()))
                      or (run is None and "(" not in str(ln.get_label())))]
        ov = (getattr(self, "_ctce_overlay", None) or {}).get(self._akey(path))
        if ov and xmap is None:
            self._draw_ctce_overlay(ax, ov, lines)
        for raw, role, label in marks:
            style = self.CTCE_STYLE.get(role)
            if style is None:
                continue
            x = xmap(raw) if xmap else raw
            y = max((float(np.interp(x, ln.get_xdata(), ln.get_ydata())) for ln in lines),
                    default=0.0)
            m, col, size = style
            ax.plot([x], [y], marker=m, color=col, markersize=size, linestyle="none",
                    zorder=8, markerfacecolor=col if role != "static" else "none",
                    label="_ctce")
            if label:
                ax.annotate(label, (x, y), xytext=(0, 7), textcoords="offset points",
                            ha="center", fontsize=pt(7), color=col, zorder=9)

    def _draw_ctce_overlay(self, ax, ov, lines):
        """What the species measurement took away and kept, on the sample
        channel's own trace: the hump under the species (blue, not counted),
        and each block's straight baseline (red) -- its area is what lies
        between that line and the trace."""
        ch = ov.get("channel")
        ln = next((ln for ln in lines if str(ln.get_label()).startswith(f"Ch{ch} ")), None)
        blocks = ov.get("blocks") or []
        if ln is None or not blocks:
            return
        xd = np.asarray(ln.get_xdata(), float)
        yd = np.asarray(ln.get_ydata(), float)
        yq, hump = np.asarray(ov["yq"], float), np.asarray(ov["hump"], float)
        lo = max(0, int(blocks[0][1]) - 60)
        hi = min(len(yq) - 1, int(blocks[-1][2]) + 60)
        x = np.arange(lo, hi + 1)
        disp = np.interp(x, xd, yd)
        q = yq[lo:hi + 1]
        # the display may carry its own baseline / scale: fit display = k*yq + floor
        dd, dq = np.diff(disp), np.diff(q)
        ok = (q[1:] < 0.9 * q.max()) & (q[:-1] < 0.9 * q.max())   # not the clipped tops
        k = float((dd[ok] * dq[ok]).sum() / max((dq[ok] ** 2).sum(), 1e-9)) if ok.any() else 1.0
        if not 0.5 < k < 2.0:
            k = 1.0
        floor = disp - k * q
        good = q < 0.9 * q.max()
        if good.sum() > 5:                                 # bridge clipped stretches
            floor = np.interp(x, x[good], floor[good])
        from scipy.ndimage import median_filter
        floor = median_filter(floor, size=9)
        top = floor + k * hump[lo:hi + 1]
        ax.fill_between(x, floor, top, color="#1E88E5", alpha=0.28, lw=0, zorder=3,
                        label="_ctce_hump")
        ax.plot(x, top, color="#1E88E5", lw=0.9, ls="--", zorder=4, label="_ctce_hump")
        ax.annotate("hump (not counted)", (x[0], top[0]), xytext=(2, 4), textcoords="offset points",
                    fontsize=pt(7), color="#1E88E5", zorder=9)
        for name, b0, b1, a, b in blocks:
            b0, b1 = int(b0), int(b1)
            xs = np.arange(b0, b1 + 1)
            fl = np.interp(xs, x, floor)
            base = fl + k * np.linspace(a, b, len(xs))
            tr = np.interp(xs, xd, yd)
            ax.fill_between(xs, base, np.maximum(tr, base), color="#C62828", alpha=0.12,
                            lw=0, zorder=3, label="_ctce_block")
            ax.plot([b0, b1], [base[0], base[-1]], color="#C62828", lw=1.1, zorder=5,
                    label="_ctce_block")
            ax.plot([b0, b0], [base[0], tr[0]], color="#C62828", lw=0.6, zorder=5, label="_ctce_block")
            ax.plot([b1, b1], [base[-1], tr[-1]], color="#C62828", lw=0.6, zorder=5, label="_ctce_block")

    def _ctce_plates(self):
        """{plate: [run folders]} for the runs in the file list."""
        import ctce
        return ctce.group_runs(sorted({Path(p).parent for p in (self.files or [])}))

    def _ctce_picks(self, run_folders):
        """Peaks picked in Manual peak picking on this plate's runs: the
        template seeds, {trace path: [scans]}."""
        folders = {str(Path(f).resolve()) for f in run_folders}
        picks = {}
        for pk in (getattr(self, "_gen_pickers", None) or {}).values():
            for rec in getattr(pk, "records", []) or []:
                if rec.get("kind", "main") != "main":
                    continue
                f = Path(rec.get("file", ""))
                if str(f.parent.resolve()) in folders:
                    picks.setdefault(str(f), []).append(float(rec["scan"]))
        return picks

    def show_ctce(self):
        """Auto genotyping ▸ CTCE analysis…: find the peaks of interest of a
        plate from how they move between runs at different temperatures (or
        by shape at one temperature, or from picked peaks), and quantify."""
        import ctce
        plates = self._ctce_plates()
        if not plates:
            messagebox.showinfo("CTCE analysis", "Add the run folders of a plate first.")
            return
        win = tk.Toplevel(self)
        win.title("CTCE analysis")
        win.geometry("1180x620")
        self._ctce_win = win
        top = ttk.Frame(win, padding=8)
        top.pack(fill=tk.X)

        def label_for(plate):
            temps = []
            for f in plates[plate]:
                try:
                    rp = load_trace(next(Path(f).glob("*.rsd"))).run_params or {}
                    temps.append(str(rp.get("Temperature", "?")))
                except Exception:                          # noqa: BLE001
                    temps.append("?")
            return f"{plate}   ({len(plates[plate])} runs: {' / '.join(temps)} °C)"
        names = {label_for(k): k for k in sorted(plates)}
        ttk.Label(top, text="Plate").grid(row=0, column=0, sticky="w")
        plate_var = tk.StringVar(value=next(iter(names)))
        ttk.Combobox(top, textvariable=plate_var, values=list(names), state="readonly",
                     width=70).grid(row=0, column=1, columnspan=5, sticky="w", padx=6)
        ttk.Label(top, text="Sample channel").grid(row=1, column=0, sticky="w", pady=(6, 0))
        ch_var = tk.StringVar(value="Auto (strongest)")
        ttk.Combobox(top, textvariable=ch_var, state="readonly", width=16,
                     values=["Auto (strongest)", "1", "2", "3", "4"]).grid(row=1, column=1, sticky="w", padx=6, pady=(6, 0))
        ttk.Label(top, text="Internal standard").grid(row=1, column=2, sticky="w", pady=(6, 0))
        is_var = tk.StringVar(value="None")
        ttk.Combobox(top, textvariable=is_var, state="readonly", width=16,
                     values=["None", "Auto (clearest)", "1", "2", "3", "4"]).grid(row=1, column=3, sticky="w", padx=6, pady=(6, 0))
        merge_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="Add stutter to its parent peak", variable=merge_var).grid(
            row=1, column=4, sticky="w", padx=(12, 0), pady=(6, 0))
        tpl_var = tk.BooleanVar(value=True)
        tpl_chk = ttk.Checkbutton(top, text="Use my picked peaks as template", variable=tpl_var)
        tpl_chk.grid(row=2, column=1, columnspan=3, sticky="w", padx=6, pady=(4, 0))
        species_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="Measure Homo1 / Homo2 / heteroduplex blocks (plate pattern)",
                        variable=species_var).grid(row=3, column=1, columnspan=4, sticky="w",
                                                   padx=6, pady=(4, 0))
        info = ttk.Label(top, foreground="#555")
        info.grid(row=2, column=4, columnspan=2, sticky="w", padx=(12, 0))

        def refresh_info(*_):
            n = len(self._ctce_picks(plates[names[plate_var.get()]]))
            info.config(text=(f"{n} picked well(s) on this plate" if n else
                              "no picks — Manual genotyping ▸ Manual peak picking to guide it"))
            tpl_chk.state(["!disabled"] if n else ["disabled"])
        plate_var.trace_add("write", refresh_info)
        refresh_info()

        cols = ("well", "temperatures", "method", "regimes", "measured_at", "species",
                "fractions", "fraction_sd", "minor_fraction", "shifts", "flags")
        heads = {"well": "well", "temperatures": "°C", "method": "method", "regimes": "peaks per run",
                 "measured_at": "measured", "species": "species", "fractions": "fractions",
                 "fraction_sd": "± SD", "minor_fraction": "minor", "shifts": "shift (scans)",
                 "flags": "flags"}
        widths = {"well": 50, "temperatures": 80, "method": 70, "regimes": 150, "measured_at": 70,
                  "species": 150, "fractions": 170, "fraction_sd": 120, "minor_fraction": 60,
                  "shifts": 90, "flags": 360}
        mid = ttk.Frame(win)
        mid.pack(fill=tk.BOTH, expand=True, padx=8)
        tree = ttk.Treeview(mid, columns=cols, show="headings", height=18)
        for c in cols:
            tree.heading(c, text=heads[c])
            tree.column(c, width=widths[c], stretch=(c == "flags"), anchor="w")
        _scrolled(mid, tree)
        bot = ttk.Frame(win, padding=8)
        bot.pack(fill=tk.X)
        status = ttk.Label(bot, text="Choose the plate and press Analyse.")
        status.pack(side=tk.LEFT)
        state = {"results": [], "folders": []}

        def analyse():
            plate = names[plate_var.get()]
            folders = plates[plate]
            channel = None if ch_var.get().startswith("Auto") else int(ch_var.get())
            is_ch = (None if is_var.get() == "None" else
                     "auto" if is_var.get().startswith("Auto") else int(is_var.get()))
            template = None
            picks = self._ctce_picks(folders) if tpl_var.get() else {}
            if picks:
                template = ctce.template_from_picks(picks, channel)
            wells = ctce.plate_wells(folders)
            tree.delete(*tree.get_children())
            results = []
            self._busy, self._cancel = True, False
            try:
                for k, w in enumerate(wells, 1):
                    if self._cancel:
                        status.config(text=f"Cancelled after {k - 1} wells.")
                        break
                    status.config(text=f"Analysing {w} ({k}/{len(wells)})…  Esc cancels")
                    win.update()
                    try:
                        results.append(ctce.analyse_well(
                            [Path(f) / f"{w}.rsd" for f in folders], channel, is_ch,
                            merge_var.get(), template))
                    except Exception as e:                 # noqa: BLE001
                        print(f"ctce: {w}: {e}", file=sys.stderr)
            finally:
                self._busy = False
            if species_var.get() and results:
                status.config(text="Learning the plate's species pattern…")
                win.update()
                ctce.quantify_species(results)
            ctce.flag_no_product(results)
            state["results"], state["folders"] = results, folders
            marks = {}
            for r in results:
                for run in r.runs:
                    marks[self._akey(run.path)] = [(p.raw_pos, p.role, p.label) for p in run.peaks]
            self._ctce_marks = marks
            self._ctce_overlay = {self._akey(run.path): run._species_overlay
                                  for r in results for run in r.runs
                                  if getattr(run, "_species_overlay", None)}
            for r in results:
                s = r.summary()
                tree.insert("", tk.END, iid=r.well, values=[s[c] for c in cols])
            how = {"template": "your picked peaks", "shape": "peak shape (one temperature)",
                   "change": "the change between temperatures",
                   "species": "the plate's Homo1/Homo2/het pattern (blocks with stutter)"}
            methods = {r.method for r in results}
            status.config(text=f"{len(results)} wells — peaks of interest from "
                               + ", ".join(how.get(m, m) for m in sorted(methods))
                               + ".  Double-click a well to show it.")
            self.redraw()

        def show_well(_e=None):
            sel = tree.selection()
            if not sel:
                return
            w = sel[0]
            files = [Path(f) / f"{w}.rsd" for f in state["folders"]]
            # show the runs the way the engine lined them up (session only;
            # the alignments saved in the library are not touched)
            res = next((r for r in state["results"] if r.well == w), None)
            if res is not None:
                ref = res.runs[0]
                for run in res.runs:
                    a = run.scale / ref.scale
                    b = (run.offset - ref.offset) / ref.scale
                    key = self._akey(run.path)
                    if abs(a - 1.0) < 1e-9 and abs(b) < 1e-9:
                        self._align.pop(key, None)
                    else:
                        self._align[key] = (a, b)
            self.overlay_runs.set(True)
            self.selected = files
            idx = {str(p.resolve()): i for i, p in enumerate(self.files)}
            self.file_list.selection_clear(0, tk.END)
            for f in files:
                i = idx.get(str(f.resolve()))
                if i is not None:
                    self.file_list.selection_set(i)
                    self.file_list.see(i)
            self.redraw()

        def save():
            if not state["results"]:
                return
            path = self._ask_save("ctce", "Save CTCE table",
                                  [("CSV", "*.csv"), ("All files", "*.*")], parent=win)
            if not path:
                return
            import csv
            rows = [r.summary() for r in state["results"]]
            try:
                with open(path, "w", newline="", encoding="utf-8-sig") as fh:
                    wtr = csv.DictWriter(fh, fieldnames=list(rows[0]))
                    wtr.writeheader()
                    wtr.writerows(rows)
                status.config(text=f"Saved {len(rows)} wells to {Path(path).name}")
            except OSError as e:
                messagebox.showerror("Save CTCE table", str(e), parent=win)

        tree.bind("<Double-1>", show_well)
        tree.bind("<Return>", show_well)
        ttk.Button(bot, text="Close", command=win.destroy).pack(side=tk.RIGHT)
        ttk.Button(bot, text="Save table…", command=save).pack(side=tk.RIGHT, padx=4)
        for k in ("<Control-s>", "<Control-S>"):
            win.bind(k, lambda e: (save(), "break")[1])
        ttk.Button(bot, text="Show well", command=show_well).pack(side=tk.RIGHT, padx=4)
        ttk.Button(bot, text="Analyse", command=analyse).pack(side=tk.RIGHT, padx=4)
        self._ctce_ui = SimpleNamespace(win=win, analyse=analyse, show_well=show_well, tree=tree,
                                        plate_var=plate_var, names=names, state=state,
                                        status=status, tpl_var=tpl_var)

    def show_ctce_review(self):
        """Auto genotyping ▸ CTCE review…: the mutation engine scores each run
        in the file list; the operator checks it well by well, and corrects it
        by clicking the right peaks.  Verdicts go to the mark library."""
        import ctce_review
        runs = sorted({Path(p).parent for p in (self.files or [])})
        if not runs:
            d = filedialog.askdirectory(title="Run folder to review (or a folder of runs)", parent=self)
            if not d:
                return
            runs = ctce_review.run_folders(d)
            if not runs:
                messagebox.showinfo("CTCE review", f"No run folders (with .rsd wells) in {d}.", parent=self)
                return
        # the analyzer's own cached library dicts, so its later saves keep
        # the verdicts the review writes
        self._ctce_review_win = ctce_review.ReviewWindow(self, runs,
                                                         library_wells=self._library_wells)

    def _assay_bases(self):
        """A function row -> its genotype in bases ("G/A"), or "" where the
        run's assay has no bases set (Auto genotyping ▸ Assay alleles…).
        Each run's assay is looked up once per call of this method."""
        import assay_alleles as AA
        cache = {}

        def f(r):
            run = r.get("run") or ""
            if run not in cache:
                cache[run] = AA.alleles_of(run)
            return AA.in_bases(genotype_of(r), table=cache[run])
        return f

    def assay_alleles_dialog(self):
        """Auto genotyping ▸ Assay alleles…: which base Homo1 and Homo2 are for
        the assay of the runs open, typed in or predicted by MeltScope from
        the rs number and primers.  The genotyping table then shows the
        genotype in bases too (bases column)."""
        import assay_alleles as AA
        import threading
        runs = sorted({str(r.get("run")) for r in (getattr(self, "_geno_rows", None) or [])
                       if r.get("run")})
        if not runs:
            runs = sorted({Path(p).parent.name for p in (self.files or [])})
        assay = next((AA.assay_of(r) for r in runs if AA.assay_of(r)), "")
        rec = AA.get(assay)
        win = tk.Toplevel(self)
        win.title("Assay alleles")
        win.transient(self)
        f = ttk.Frame(win, padding=10)
        f.pack(fill=tk.BOTH, expand=True)
        ttk.Label(f, text="Which base each homoduplex band is.  Homo1 is the band that "
                          "elutes first (the more stable homoduplex).",
                  wraplength=460, justify=tk.LEFT).grid(row=0, column=0, columnspan=4, sticky="w")
        ttk.Label(f, text=("Runs: " + ", ".join(runs[:4]) + (" …" if len(runs) > 4 else ""))
                  if runs else "No runs open", foreground="#555",
                  wraplength=460).grid(row=1, column=0, columnspan=4, sticky="w", pady=(4, 8))
        v_assay = tk.StringVar(value=assay)
        v1, v2 = tk.StringVar(value=rec.get("1", "")), tk.StringVar(value=rec.get("2", ""))
        ttk.Label(f, text="Assay").grid(row=2, column=0, sticky="w")
        ttk.Entry(f, textvariable=v_assay, width=16).grid(row=2, column=1, sticky="w")
        ttk.Label(f, text="Homo1 (1) base").grid(row=3, column=0, sticky="w")
        ttk.Entry(f, textvariable=v1, width=6).grid(row=3, column=1, sticky="w")
        ttk.Label(f, text="Homo2 (2) base").grid(row=4, column=0, sticky="w")
        ttk.Entry(f, textvariable=v2, width=6).grid(row=4, column=1, sticky="w")
        src = tk.StringVar(value=rec.get("source", ""))
        ttk.Label(f, textvariable=src, foreground="#555", wraplength=460,
                  justify=tk.LEFT).grid(row=5, column=0, columnspan=4, sticky="w", pady=(2, 8))
        pf = ttk.LabelFrame(f, text="Predict with MeltScope (needs network for the sequence)",
                            padding=6)
        pf.grid(row=6, column=0, columnspan=4, sticky="ew")
        prim = rec.get("primers") or ["", ""]
        v_rs = tk.StringVar(value=assay if AA.RS_RE.fullmatch(assay or "") else "")
        v_f, v_r = tk.StringVar(value=prim[0]), tk.StringVar(value=prim[1])
        v_g, v_side = tk.StringVar(value=rec.get("genome", "hg38")), tk.StringVar(value="5")
        for i, (lab, var, w) in enumerate((("rs number", v_rs, 14),
                                           ("Forward primer, clamp side (without the clamp)", v_f, 34),
                                           ("Reverse primer", v_r, 34))):
            ttk.Label(pf, text=lab).grid(row=i, column=0, sticky="w")
            ttk.Entry(pf, textvariable=var, width=w).grid(row=i, column=1, columnspan=3, sticky="w")
        ttk.Label(pf, text="Genome").grid(row=3, column=0, sticky="w")
        ttk.Combobox(pf, textvariable=v_g, values=("hg38", "hg19"), width=6,
                     state="readonly").grid(row=3, column=1, sticky="w")
        ttk.Label(pf, text="Clamp on the").grid(row=3, column=2, sticky="e")
        ttk.Combobox(pf, textvariable=v_side, values=("5", "3"), width=3,
                     state="readonly").grid(row=3, column=3, sticky="w")
        out = tk.StringVar(value="")
        ttk.Label(pf, textvariable=out, wraplength=440, justify=tk.LEFT).grid(
            row=5, column=0, columnspan=4, sticky="w", pady=(4, 0))
        pred = {}

        def run_predict():
            if not (v_rs.get().strip() and v_f.get().strip() and v_r.get().strip()):
                out.set("Give the rs number and both primers.")
                return
            out.set("MeltScope is calculating …")
            btn.state(["disabled"])
            box = {}

            def work():
                try:
                    box["res"] = AA.from_prediction(AA.predict(
                        v_rs.get().strip(), v_f.get().strip(), v_r.get().strip(),
                        v_g.get(), v_side.get()))
                except Exception as e:                      # noqa: BLE001
                    box["err"] = str(e)

            th = threading.Thread(target=work, daemon=True)
            th.start()

            def poll():
                if th.is_alive():
                    win.after(200, poll)
                    return
                btn.state(["!disabled"])
                if "err" in box:
                    out.set(f"No prediction: {box['err']}")
                    return
                r = box["res"]
                pred.clear()
                pred.update(r)
                v1.set(r["1"])
                v2.set(r["2"])
                text = "Predicted order: " + " · ".join(
                    f"{i + 1} {x}" for i, x in enumerate(r["order"]))
                if r["warnings"]:
                    text += "\n" + "\n".join("⚠ " + w for w in r["warnings"])
                out.set(text + "\nCheck it against a well of known genotype before relying on it.")
            win.after(200, poll)

        btn = ttk.Button(pf, text="Predict", command=run_predict)
        btn.grid(row=4, column=0, sticky="w", pady=(6, 0))

        def save():
            name = v_assay.get().strip()
            if not name:
                messagebox.showerror("Assay alleles", "Give the assay a name (e.g. rs1695).",
                                     parent=win)
                return
            a1, a2 = v1.get().strip().upper(), v2.get().strip().upper()
            same = pred and pred.get("1") == a1 and pred.get("2") == a2
            try:
                AA.set_alleles(
                    name, a1, a2,
                    source=("MeltScope prediction (melting order), "
                            + datetime.now().date().isoformat()) if same else "operator",
                    het=pred.get("het") if same else None,
                    primers=[v_f.get().strip(), v_r.get().strip()]
                    if v_f.get().strip() else None,
                    genome=v_g.get() if v_f.get().strip() else None)
            except ValueError as e:
                messagebox.showerror("Assay alleles", str(e), parent=win)
                return
            if runs and any(AA.assay_of(r) != name for r in runs):
                AA.set_run_assay(runs, name)
            win.destroy()
            if getattr(self, "_auto_tree", None) is not None:
                self._sync_geno_table()
            self.status_var.set(f"Assay {name}: Homo1 = {a1}/{a1}, Homo2 = {a2}/{a2}"
                                if a1 else f"Assay {name}: bases cleared")

        bf = ttk.Frame(f)
        bf.grid(row=7, column=0, columnspan=4, sticky="e", pady=(10, 0))
        ttk.Button(bf, text="Cancel", command=win.destroy).pack(side=tk.RIGHT)
        ttk.Button(bf, text="Save", command=save).pack(side=tk.RIGHT, padx=6)
        win.bind("<Escape>", lambda e: win.destroy())
        return win

    def open_meltscope(self):
        """Auto genotyping ▸ Open MeltScope…: Per's melting-profile program
        (fragment design, melting maps), started as its own window."""
        import meltscope_link
        if meltscope_link.open_from_gui(self) is not None:
            self.status_var.set("MeltScope is starting in its own window")

    def show_pool_review(self):
        """Auto genotyping ▸ CTCE pool review…: pool plates run at two
        temperatures, judged well by well by eye.  Verdicts go to the mark
        library."""
        import pool_review
        start = sorted({Path(p).parent.parent for p in (self.files or [])})
        d = filedialog.askdirectory(title="Folder with the pool runs (p<n>_<date>_run1 / _run2)",
                                    initialdir=str(start[0]) if start else None, parent=self)
        if not d:
            return
        self._pool_review_win = pool_review.PoolReviewWindow(self, d, library_wells=self._library_wells)

    def _docs_for_export(self):
        out = []
        for p in self.selected:
            doc = self.docs.get(str(p.resolve()))
            if doc:
                out.append(doc)
        return out

    def export_fasta(self):
        docs = self._docs_for_export()
        if not docs:
            messagebox.showinfo("Export", "Select loaded wells first.")
            return
        path = self._ask_save("sequence", "Export sequence (FASTA)",
                              [("FASTA", "*.fasta")], ext=".fasta")
        if not path:
            return
        lines = []
        for doc in docs:
            if doc.sequence:
                lines.append(f">{doc.well} len={len(doc.sequence)} [{doc.source}]\n{doc.sequence}")
        try:
            Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
        except OSError as e:
            messagebox.showerror("Export sequence", f"Could not write file:\n{e}", parent=self)
            return
        self.status_var.set(f"Wrote {len(lines)} sequence(s) to {path}")

    def export_peaks(self):
        """Export basecalled peaks to CSV: well, base, scan position, quality."""
        import csv
        docs = self._docs_for_export()
        if not docs:
            messagebox.showinfo("Export", "Select loaded wells first.")
            return
        path = self._ask_save("basecall_peaks", "Export base-call peaks",
                              [("CSV", "*.csv")])
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as fh:
                w = csv.writer(fh)
                w.writerow(["well", "index", "base", "scan", "quality", "source"])
                for doc in docs:
                    if not doc.sequence:
                        continue
                    for i, (b, pos, q) in enumerate(zip(
                            doc.sequence, doc.peak_positions, doc.qualities or [])):
                        w.writerow([doc.well, i, b, int(pos), float(q), doc.source])
        except OSError as e:
            messagebox.showerror("Export base-call peaks", f"Could not write file:\n{e}",
                                 parent=self)
            return
        self.status_var.set(f"Wrote {path}")

    def export_text(self):
        """Export trace text (manual 5.2): channels (V), current (µA), params."""
        import csv
        docs = self._docs_for_export()
        if not docs:
            messagebox.showinfo("Export", "Select loaded wells first.")
            return
        path = self._ask_save("trace_text", "Export trace text",
                              [("Text", "*.txt")], ext=".txt")
        if not path:
            return
        try:
            self._write_trace_text(path, docs)
        except OSError as e:
            messagebox.showerror("Export trace text", f"Could not write file:\n{e}", parent=self)
            return
        self.status_var.set(f"Wrote {path} ({len(docs)} well(s))")

    @staticmethod
    def _write_trace_text(path, docs):
        """Every channel the file has (a fifth dye such as LIZ included)."""
        import csv
        with open(path, "w", newline="", encoding="utf-8") as fh:
            for doc in docs:
                fh.write(f"# WELL {doc.well}  SOURCE {doc.source}  {doc.meta}\n")
                fh.write("# Instrument parameters: source file "
                         f"{doc.path.name} ({doc.n_scans} scans)\n")
                if doc.sequence:
                    fh.write(f"# Bases called: {len(doc.sequence)}  start scan "
                             f"{doc.peak_positions[0] if doc.peak_positions else '-'} "
                             f"end scan "
                             f"{doc.peak_positions[-1] if doc.peak_positions else '-'}\n")
                w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                n_ch = int(doc.acgt.shape[1]) if getattr(doc.acgt, "ndim", 1) == 2 else 4
                names = [f"{b}(V)" for b in CHANNEL_ORDER][:n_ch] + [
                    f"Ch{ci + 1}(V)" for ci in range(len(CHANNEL_ORDER), n_ch)]
                hdr = ["scan"] + names
                if doc.current_ua is not None:
                    hdr.append("current(uA)")
                w.writerow(hdr)
                c = doc.current_ua
                for s in range(doc.n_scans):
                    row = [s] + [f"{doc.acgt[s, ci]:.4g}" for ci in range(n_ch)]
                    if c is not None:
                        row.append(f"{c[s]:.4g}")
                    w.writerow(row)
                fh.write("\n")

    def save_figure(self):
        """Save the current plot area as an image (replaces the old toolbar)."""
        path = self._ask_save("graph", "Save graph image",
                              [("PNG image", "*.png"), ("PDF", "*.pdf"),
                               ("SVG", "*.svg"), ("All files", "*.*")], ext=".png")
        if not path:
            return
        try:
            self.fig.savefig(path, dpi=150, facecolor=self.fig.get_facecolor())
        except Exception as e:
            messagebox.showerror("Save graph image", str(e), parent=self)
            return
        self.status_var.set(f"Saved graph image: {path}")

    def save_settings(self):
        path = self._ask_save("settings", "Save base calling settings",
                              [("JSON", "*.json")], ext=".json",
                              name=f"limoncello_settings_{datetime.now():%Y%m%d}")
        if not path:
            return
        s = self._settings_from_ui()
        try:
            Path(path).write_text(json.dumps(s.__dict__, indent=2), encoding="utf-8")
        except OSError as e:
            messagebox.showerror("Save settings", f"Could not write file:\n{e}", parent=self)

    def load_settings(self):
        path = filedialog.askopenfilename(parent=self, title="Load base calling settings",
                                          filetypes=[("JSON", "*.json")])
        if not path:
            return
        data = json.loads(Path(path).read_text())
        for k, v in data.items():
            if hasattr(self.settings, k):
                setattr(self.settings, k, v)
        b = data.get("basecaller", "mb1000_accuracy")
        self.basecaller.set(CALLER_ALIASES.get(b, b))
        self.base_order_var.set(data.get("base_order", "ACTG"))
        self.bonus.set(data.get("channel_peak_bonus", 0.7))
        self.pullback.set(data.get("pullback_weight", 0.008))
        self._refresh_channel_buttons()
        self.status_var.set(f"Loaded settings from {path}")

    def show_help(self):
        """The user manual: contents on the left, the text on the right, and a
        search box (Ctrl+F, Enter = next match).  Text lives in user_manual.py."""
        import re as _re
        import user_manual as um
        old = getattr(self, "_help_win", None)
        try:
            if old is not None and old.winfo_exists():
                old.deiconify()
                old.lift()
                return
        except tk.TclError:
            pass
        win = tk.Toplevel(self)
        self._help_win = win
        win.title(um.TITLE)
        win.geometry("980x700")
        win.minsize(640, 420)
        win.transient(self)

        top = ttk.Frame(win)
        top.pack(fill=tk.X, padx=8, pady=(8, 4))
        ttk.Label(top, text="Search").pack(side=tk.LEFT)
        query = tk.StringVar()
        entry = ttk.Entry(top, textvariable=query, width=30)
        entry.pack(side=tk.LEFT, padx=(4, 4))
        found = ttk.Label(top, text="", foreground="#666")
        found.pack(side=tk.LEFT, padx=6)
        ttk.Button(top, text="Close", command=win.destroy).pack(side=tk.RIGHT)

        body = ttk.Panedwindow(win, orient=tk.HORIZONTAL)
        body.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        tocf = ttk.Frame(body)
        toc = tk.Listbox(tocf, width=30, activestyle="none", exportselection=False,
                         font="TkDefaultFont", bg="#F4F6F9",
                         highlightthickness=0, borderwidth=0)
        _scrolled(tocf, toc, x=False)
        body.add(tocf, weight=0)
        box = scrolledtext.ScrolledText(body, wrap=tk.WORD, padx=16, pady=10,
                                        font="TkDefaultFont", bg="#FBFBF4",
                                        spacing1=1, spacing3=2)
        body.add(box, weight=1)
        box.tag_configure("h1", font="LimH1", foreground="#1E4E8C",
                          spacing1=14, spacing3=6)
        box.tag_configure("title", font="LimTitle", spacing3=8)
        box.tag_configure("b", font="LimBold")
        box.tag_configure("pre", font="TkFixedFont", wrap=tk.NONE,
                          background="#F1F1E6", lmargin1=12, lmargin2=12)
        box.tag_configure("bullet", lmargin1=8, lmargin2=24)
        box.tag_configure("hit", background="#FFE36E")
        box.tag_configure("cur", background="#FFB347")

        def add_inline(line, tags=()):
            parts = _re.split(r"(\*\*[^*]+\*\*)", line)
            for part in parts:
                if part.startswith("**") and part.endswith("**") and len(part) > 4:
                    box.insert(tk.END, part[2:-2], tags + ("b",))
                elif part:
                    box.insert(tk.END, part, tags)

        box.insert(tk.END, um.TITLE + "\n", ("title",))
        starts = []
        for i, (title, text) in enumerate(um.SECTIONS):
            toc.insert(tk.END, f"  {title}")
            starts.append(box.index("end-1c"))
            box.insert(tk.END, title + "\n", ("h1",))
            pre = False
            for line in text.split("\n"):
                if line.strip() == "```":
                    pre = not pre
                    continue
                if pre:
                    box.insert(tk.END, line + "\n", ("pre",))
                elif line.startswith("• "):
                    add_inline(line, ("bullet",))
                    box.insert(tk.END, "\n", ("bullet",))
                else:
                    add_inline(line)
                    box.insert(tk.END, "\n")
        box.insert(tk.END, "\n" * 40)        # so the last sections can scroll to the top
        box.configure(state=tk.DISABLED)

        def go(_e=None):
            sel = toc.curselection()
            if sel:
                box.yview(starts[sel[0]])
        toc.bind("<<ListboxSelect>>", go)

        state = {"hits": [], "i": -1, "q": ""}

        def search(_e=None):
            q = query.get().strip()
            if q != state["q"]:
                box.tag_remove("hit", "1.0", tk.END)
                state.update(hits=[], i=-1, q=q)
                if q:
                    idx = "1.0"
                    while True:
                        idx = box.search(q, idx, nocase=True, stopindex=tk.END)
                        if not idx:
                            break
                        end = f"{idx}+{len(q)}c"
                        box.tag_add("hit", idx, end)
                        state["hits"].append((idx, end))
                        idx = end
            box.tag_remove("cur", "1.0", tk.END)
            hits = state["hits"]
            if not q:
                found.config(text="")
                return "break"
            if not hits:
                found.config(text="not found")
                return "break"
            state["i"] = (state["i"] + 1) % len(hits)
            a_, b_ = hits[state["i"]]
            box.tag_add("cur", a_, b_)
            box.see(a_)
            found.config(text=f"{state['i'] + 1} of {len(hits)}")
            return "break"
        entry.bind("<Return>", search)
        entry.bind("<KP_Enter>", search)
        entry.bind("<KeyRelease>", lambda e: None if e.keysym in ("Return", "KP_Enter")
                   else (state.update(q=None), search()))
        for w in (win, box, toc):
            w.bind("<Control-f>", lambda e: (entry.focus_set(), "break")[1])
            w.bind("<Control-F>", lambda e: (entry.focus_set(), "break")[1])
        win.bind("<Escape>", lambda e: win.destroy())
        toc.selection_set(0)
        box.focus_set()
        self._help_parts = SimpleNamespace(box=box, toc=toc, entry=entry, query=query,
                                           found=found, search=search, go=go,
                                           starts=starts)

    def qc_report(self):
        """Base calling ▸ QC report of selected wells…: read length, mean
        quality and pass/fail per well (``scorer.well_qc``, as
        ``scorer.py qc --report``), saved as an HTML report (opened in the
        browser) or a CSV / JSON table.  Wells not yet called are called
        with the current settings first."""
        import scorer
        paths = list(self.selected or [])
        if not paths:
            messagebox.showinfo("QC report", "Select the wells first.", parent=self)
            return
        settings = self._settings_from_ui()
        rows, failed = [], []
        for i, p in enumerate(paths, start=1):
            self.status_var.set(f"QC report: {i}/{len(paths)} {Path(p).stem}…")
            self.update_idletasks()
            try:
                rows.append(scorer.well_qc(self._ensure_doc(Path(p)), settings))
            except Exception as e:                         # noqa: BLE001
                failed.append(f"{Path(p).name}: {e}")
        self.status_var.set("")
        if not rows:
            messagebox.showerror("QC report", "No well could be read.\n" + "\n".join(failed[:12]),
                                 parent=self)
            return
        path = self._ask_save("qc_report", "Save QC report",
                              [("HTML report", "*.html"), ("CSV", "*.csv"), ("JSON", "*.json")],
                              ext=".html")
        if not path:
            return
        try:
            if path.lower().endswith((".html", ".htm")):
                Path(path).write_text(scorer.html_report(qc_rows=rows), encoding="utf-8")
                import webbrowser
                webbrowser.open(Path(path).resolve().as_uri())
            else:
                scorer.write_rows(path, rows)
        except Exception as e:                             # noqa: BLE001
            messagebox.showerror("QC report", f"Could not write file:\n{e}", parent=self)
            return
        passed = sum(1 for r in rows if r.get("pass"))
        self.status_var.set(f"QC report: {passed} of {len(rows)} well(s) pass → {path}"
                            + (f"; {len(failed)} could not be read" if failed else ""))

    @staticmethod
    def _environment_text():
        """What ``scorer.py check`` prints: which parts are installed."""
        import contextlib
        import io
        buf = io.StringIO()
        try:
            from analyzer_core import environment_report
            with contextlib.redirect_stdout(buf):
                environment_report()
        except Exception as e:                             # noqa: BLE001
            return f"(could not check: {e})"
        return buf.getvalue().strip()

    def show_about(self):
        messagebox.showinfo(
            "About",
            "Limoncello CE Analyzer  —  CE trace viewer & base caller\n\n"
            "Serves all instruments that produce CE traces:\n"
            "Formats: .rsd, .scf, ABI .ab1, text/CSV traces\n"
            "Current trace: µA (RSD raw ÷10); fluorescence in Volts.\n"
            "Base callers: Accuracy, Length, Length (gentler sharpening) and\n"
            "            Quick look -- see Base calling > Base-call settings.\n"
            "Multi-folder load, multi-graph, auto-tour, well sort/filter.\n"
            "ESD-style processed view under Base calling; manual peak picking\n"
            "(click peaks, +A tagging, sizes via internal standard) under\n"
            "Manual genotyping; whole-plate calls (Genotype plate, Ctrl+G)\n"
            "under Auto genotyping; fragment sizing under Fragment analysis.\n"
            "Uses our own tuned spacing tracker.\n\n" + self._environment_text(),
        )


def main():
    ap = argparse.ArgumentParser(description="Limoncello CE Analyzer")
    ap.add_argument("--folder", action="append", type=Path, help="Data folder (repeatable)")
    ap.add_argument("--check", action="store_true",
                    help="report which dependencies are available and exit")
    args = ap.parse_args()
    if args.check:
        from analyzer_core import environment_report
        raise SystemExit(environment_report())
    app = LimoncelloAnalyzerApp(initial_folders=args.folder)
    # after the window is up, so a large session does not keep it blank
    app.after(100, app.restore_session)
    app.mainloop()


if __name__ == "__main__":
    main()