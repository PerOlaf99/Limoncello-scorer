"""CTCE pool review: judge each pool well by eye at two temperatures.

For pool studies run twice at different CTCE temperatures (the Rev3L 2011
pools: p<n>_<date>_run1 and _run2, two primer sets per plate (rows A-D and
E-H), one pool of
individuals per well, a wild-type internal standard).  No engine scores
these; the operator looks for variants -- heteroduplexes that show in a
well, and move with the temperature as a duplex of the fragment must --
and marks the wells.

Each well is shown at both temperatures, one above the other, with its
neighbouring wells and the median trace of its half of the plate for
comparison, all heights relative to the well's wild-type peak.  The halves
are kept apart (a line on the map): neighbours, median and the sample's
offset from the standard come from the well's own half only.  The x axis:

    from wild type   scans from the sample's wild-type peak (default): the
                     two runs can be compared even when they ran at
                     different voltages or speeds
    standard scale   scan / the internal standard's scan
    raw scans        as recorded

The standard is found as the tallest peak in the standard channel.  When
the operator has marked it in some wells (Manual genotyping ▸ Mark peaks as
standard…, named WT or STD, or the well's only mark; see std_marks), the
marks lead: marked wells keep their band, the channel is the one the marks
sit on, the other wells look for their band only near the marked places, and
each half's dye offset is read from its marked wells first.

Capillaries with bad current (current_qc) carry a dark bar on the map and
a warning.  Verdicts:

    V  variant        C  candidate        N  not a variant
    U  can't tell     Delete  clear       ← → ↑ ↓  move

Each verdict is saved at once in the mark library of both runs
(``library/<run>.json``, key ``pool_review`` of the well).

Run it on its own with ``python3 pool_review.py POOLS_FOLDER`` or from the
analyzer: Auto genotyping ▸ CTCE pool review (two temperatures)….
"""
from __future__ import annotations

import csv
import datetime as _dt
import re
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np

import mark_library
import textsize
from textsize import pt

KEY = "pool_review"
WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
RUN_RE = re.compile(r"^(p\d+)_(\d+)_run([12])Run(\d+)$", re.I)
VERDICTS = {"variant": ("Variant", "#c1121f", "v"), "candidate": ("Candidate", "#ef8a17", "c"),
            "not": ("Not a variant", "#8a8f98", "n"), "unsure": ("Can't tell", "#f2d24b", "u")}
MODES = ("from wild type", "standard scale", "raw scans")
VIEW = {"from wild type": (-320, 260), "standard scale": (0.84, 1.16), "raw scans": None}
STD_MIN = 1000        # counts: a standard peak to align on
SEARCH = 1400         # scans: the standard is looked for after this
WT_REACH = (-60, 10)  # scans around the standard where the sample's wild type is
MARK_REACH = 400      # scans: an unmarked well's standard is looked for this near the marked places
SAMPLE_COL, STD_COLS = 1, (2, 3)


def half(well: str) -> str:
    """Paulo's pool plates hold two primer sets, rows A-D and rows E-H: each half
    is its own plate (median, neighbours, dye offset)."""
    return "top" if well[0].upper() in "ABCD" else "bottom"


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
def find_pairs(folder) -> Dict[str, Dict[str, List[Path]]]:
    """{plate: {"1": [run folders], "2": [...]}} for the p<n>_<date>_run<1|2>RunNN
    folders in *folder* (or beside it, when *folder* is itself a run)."""
    folder = Path(folder)
    if RUN_RE.match(folder.name):
        folder = folder.parent
    out: Dict[str, Dict[str, List[Path]]] = {}
    for d in sorted(folder.iterdir()) if folder.is_dir() else []:
        m = RUN_RE.match(d.name)
        if m and d.is_dir():
            out.setdefault(m[1].lower(), {"1": [], "2": []})[m[3]].append(d)
    return dict(sorted(out.items(), key=lambda kv: int(kv[0][1:])))


def load_plate_run(folder, marks: Optional[Dict[str, int]] = None) -> Dict[str, Any]:
    """The run's wells: sample (Ch2) and standard traces, baseline-corrected, the
    standard's and the sample's wild-type scans; and the run's settings.
    *marks* ({well: standard scan}; None: the operator's marks for this run
    from the mark library, std_marks.anchors) guide where the standard is."""
    import analyzer_core as ac
    import ctce_engine as E
    folder = Path(folder)
    raw = {}
    for w in WELLS:
        p = folder / f"{w}.rsd"
        if p.exists():
            t = E.load_trace_arrays(p)
            if t is not None and len(t["A"]) > SEARCH + 500:
                raw[w] = t["A"]
    params, comment = {}, ""
    try:
        doc = ac.load_trace(folder / "A01.rsd")
        params, comment = dict(doc.run_params), doc.footer_fields.get("COMMENT", "")
    except Exception:                                           # noqa: BLE001
        pass
    run = dict(name=folder.name, path=str(folder), params=params, comment=comment, wells={})
    if not raw:
        return run
    import std_marks
    if marks is None:
        marks = std_marks.anchors(folder.name)
    marks = {w: int(x) for w, x in (marks or {}).items() if w in raw}
    ch = std_marks.channel_of(raw, marks, STD_COLS) if marks else None
    if ch is None:
        ch = max(STD_COLS, key=lambda c: np.median([A[SEARCH:, c].max() for A in raw.values()]))
    std = {}
    for w, A in raw.items():
        if w in marks:
            std[w] = marks[w]
            continue
        own = [x for v, x in marks.items() if half(v) == half(w)] or list(marks.values())
        if own:                       # near where the operator marked it
            lo = max(SEARCH // 2, min(own) - MARK_REACH)
            hi = min(len(A), max(own) + MARK_REACH)
        else:
            lo, hi = SEARCH, len(A)
        if hi - lo > 10 and A[lo:hi, ch].max() >= STD_MIN:
            std[w] = lo + int(np.argmax(A[lo:hi, ch]))
    offs = {}
    for h in ("top", "bottom"):
        mine = {w: x for w, x in std.items() if half(w) == h}
        marked = {w: x for w, x in mine.items() if w in marks}
        d = [int(np.argmax(raw[w][x + WT_REACH[0]:x + WT_REACH[1] + 1, SAMPLE_COL])) + WT_REACH[0]
             for w, x in (marked or mine).items()]
        offs[h] = int(np.median(d)) if d else 0
    for w, A in raw.items():
        s = A[:, SAMPLE_COL].astype(np.float32)
        x0, off = std.get(w), offs[half(w)]
        if x0 is not None:
            a = max(0, x0 + off - 8)
            m = a + int(np.argmax(s[a:x0 + off + 9]))
        else:
            m = SEARCH + int(np.argmax(s[SEARCH:]))
        run["wells"][w] = dict(y=s, std=A[:, ch].astype(np.float32), std_scan=x0, wt=m,
                               h=max(float(s[m]), 1.0))
    run["std_channel"] = ch + 1
    run["dye_offset"] = offs
    run["std_marked"] = sorted(marks)
    try:
        import current_qc as CQ
        run["current"] = CQ.measure(folder)
    except Exception:                                           # noqa: BLE001
        run["current"] = {}
    return run


def aligned(run: Dict[str, Any], mode: str) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """(x, {well: height / wild type}) on the mode's common axis."""
    W = run["wells"]
    if mode == "from wild type":
        x = np.arange(-450, 451, dtype=float)
        return x, {w: np.interp(v["wt"] + x, np.arange(len(v["y"])), v["y"]) / v["h"] for w, v in W.items()}
    if mode == "standard scale":
        x = np.linspace(0.80, 1.25, 1800)
        return x, {w: np.interp(x * v["std_scan"], np.arange(len(v["y"])), v["y"]) / v["h"]
                   for w, v in W.items() if v["std_scan"]}
    n = min(len(v["y"]) for v in W.values())
    x = np.arange(n, dtype=float)
    return x, {w: v["y"][:n] / v["h"] for w, v in W.items()}


def neighbours(well: str) -> List[str]:
    """The adjacent wells in the same half of the plate (same primer set)."""
    r, c = "ABCDEFGH".index(well[0]), int(well[1:])
    out = []
    for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
        if 0 <= r + dr < 8 and 1 <= c + dc <= 12:
            n = f"{'ABCDEFGH'[r + dr]}{c + dc:02d}"
            if half(n) == half(well):
                out.append(n)
    return out


def half_medians(Y: Dict[str, np.ndarray]) -> Dict[str, Optional[np.ndarray]]:
    """{half: the median trace of that half's wells}."""
    out = {}
    for h in ("top", "bottom"):
        v = [y for w, y in Y.items() if half(w) == h]
        out[h] = np.median(np.array(v), 0) if v else None
    return out


def bad_current(run: Dict[str, Any], well: str) -> Optional[Dict[str, Any]]:
    cur = run.get("current") or {}
    return cur["wells"][well] if well in (cur.get("bad") or []) else None


def store(library_wells: Callable[[str], Dict[str, Any]], runs: List[str], well: str,
          record: Optional[Dict[str, Any]]) -> None:
    """Write (or with None clear) the verdict in each run's library."""
    for run in runs:
        wells = library_wells(run)
        entry = dict(wells.get(well) or {})
        if record is None:
            entry.pop(KEY, None)
        else:
            entry[KEY] = record
        wells[well] = entry
        mark_library.save_run(run, wells)


# --------------------------------------------------------------------------- #
# window
# --------------------------------------------------------------------------- #
class PoolReviewWindow(tk.Toplevel):
    def __init__(self, master, folder, library_wells: Optional[Callable[[str], Dict[str, Any]]] = None):
        super().__init__(master)
        self.title("CTCE pool review (two temperatures)")
        self.geometry("1400x860")
        self.pairs = find_pairs(folder)
        self.folder = Path(folder)
        self._lib_cache: Dict[str, Dict[str, Any]] = {}
        self._library_wells = library_wells or self._own_library
        self.loaded: Dict[str, Dict[str, Any]] = {}            # run path -> load_plate_run
        self._al: Dict[Tuple[str, str], Any] = {}               # (run path, mode) -> aligned
        self.plate: Optional[str] = None
        self.runs: Dict[str, Optional[Path]] = {"1": None, "2": None}
        self.well = "A01"
        self.view: Dict[str, Any] = dict(VIEW)
        self._build()
        self.bind("<Key>", self._key)
        if self.pairs:
            self.after(50, lambda: self.load_plate(next(iter(self.pairs))))
        else:
            self.after(50, lambda: messagebox.showinfo(
                "CTCE pool review", f"No p<n>_<date>_run1 / _run2 run folders in\n{folder}", parent=self))

    # ------------------------------------------------------------- storage
    def _own_library(self, run):
        if run not in self._lib_cache:
            self._lib_cache[run] = mark_library.load_run(run)
        return self._lib_cache[run]

    def _run_names(self) -> List[str]:
        return [p.name for p in self.runs.values() if p is not None]

    def review_of(self, well) -> Optional[Dict[str, Any]]:
        for run in self._run_names():
            rec = (self._library_wells(run).get(well) or {}).get(KEY)
            if rec:
                return rec
        return None

    def verdict(self, v: Optional[str]):
        if not self.plate:
            return
        rec = None if v is None else dict(verdict=v, note=self.note_var.get().strip(),
                                          at=_dt.datetime.now().isoformat(timespec="seconds"),
                                          plate=self.plate, low_run=self._run_name("1"), high_run=self._run_name("2"))
        try:
            store(self._library_wells, self._run_names(), self.well, rec)
        except Exception as exc:                                # noqa: BLE001
            messagebox.showerror("CTCE pool review", f"Could not save the verdict:\n{exc}", parent=self)
            return
        self._draw_map()
        self._write_info()
        if v is not None:
            self.step(1)

    def _run_name(self, t):
        return self.runs[t].name if self.runs[t] is not None else ""

    # ------------------------------------------------------------- layout
    def _build(self):
        import matplotlib
        matplotlib.use("TkAgg")
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure

        top = ttk.Frame(self, padding=(10, 8))
        top.pack(fill=tk.X)
        ttk.Label(top, text="Plate").pack(side=tk.LEFT)
        self.plate_var = tk.StringVar()
        pb = ttk.Combobox(top, textvariable=self.plate_var, state="readonly", width=6, values=list(self.pairs))
        pb.pack(side=tk.LEFT, padx=6)
        pb.bind("<<ComboboxSelected>>", lambda e: self.load_plate(self.plate_var.get()))
        self.run_vars, self.run_boxes = {}, {}
        for t, label in (("1", "Run 1"), ("2", "Run 2")):
            ttk.Label(top, text=label).pack(side=tk.LEFT, padx=(10, 0))
            v = tk.StringVar()
            b = ttk.Combobox(top, textvariable=v, state="readonly", width=30)
            b.pack(side=tk.LEFT, padx=4)
            b.bind("<<ComboboxSelected>>", lambda e, t=t: self.choose_run(t, self.run_vars[t].get()))
            self.run_vars[t], self.run_boxes[t] = v, b
        ttk.Label(top, text="x axis").pack(side=tk.LEFT, padx=(12, 0))
        self.mode_var = tk.StringVar(value=MODES[0])
        mb = ttk.Combobox(top, textvariable=self.mode_var, state="readonly", width=15, values=MODES)
        mb.pack(side=tk.LEFT, padx=4)
        mb.bind("<<ComboboxSelected>>", lambda e: self.reset_view())
        self.log_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="log height", variable=self.log_var, command=self._draw).pack(side=tk.LEFT, padx=6)
        self.nb_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="neighbours", variable=self.nb_var, command=self._draw).pack(side=tk.LEFT)
        self.std_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="standard", variable=self.std_var, command=self._draw).pack(side=tk.LEFT, padx=6)
        ttk.Button(top, text="Save table…", command=self.save_table).pack(side=tk.RIGHT)
        self.progress = ttk.Label(top, text="")
        self.progress.pack(side=tk.RIGHT, padx=12)

        bar = ttk.Frame(self, padding=(10, 8))
        bar.pack(side=tk.BOTTOM, fill=tk.X)
        for v, (text, _, key) in VERDICTS.items():
            ttk.Button(bar, text=f"{text}   {key.upper()}", command=lambda v=v: self.verdict(v)).pack(
                side=tk.LEFT, padx=4, ipady=6, ipadx=6)
        ttk.Button(bar, text="Clear   Del", command=lambda: self.verdict(None)).pack(side=tk.LEFT, padx=4, ipady=6)
        ttk.Button(bar, text="◀  Previous", command=lambda: self.step(-1)).pack(side=tk.LEFT, padx=(16, 4), ipady=6)
        ttk.Button(bar, text="Next  ▶", command=lambda: self.step(1)).pack(side=tk.LEFT, padx=4, ipady=6)
        self.note_var = tk.StringVar()
        self.note = ttk.Entry(bar, textvariable=self.note_var, width=40)
        self.note.pack(side=tk.RIGHT)
        ttk.Label(bar, text="Note (optional)").pack(side=tk.RIGHT, padx=(12, 4))

        body = ttk.Frame(self, padding=(10, 0))
        body.pack(fill=tk.BOTH, expand=True)
        left = ttk.Frame(body)
        left.pack(side=tk.LEFT, fill=tk.Y)
        self.map = tk.Canvas(left, width=textsize.grow(330), height=textsize.grow(240), highlightthickness=0, bg="white")
        self.map.pack(pady=(4, 4))
        self.map.bind("<Button-1>", self._map_click)
        leg = ttk.Frame(left)
        leg.pack(anchor="w")
        for v, (text, col, _) in VERDICTS.items():
            c = tk.Canvas(leg, width=14, height=14, highlightthickness=0, bg="white")
            c.create_oval(2, 2, 12, 12, fill=col, outline="#8a8f98")
            c.pack(side=tk.LEFT)
            ttk.Label(leg, text=text).pack(side=tk.LEFT, padx=(2, 8))
        ttk.Label(left, text="Dark bar: bad current in that capillary (left half: run 1, "
                             "right half: run 2).", wraplength=330, foreground="#5b616b").pack(anchor="w", pady=(2, 8))
        self.info = tk.Text(left, width=44, height=22, wrap="word", relief="flat",
                            bg=ttk.Style(self).lookup("TFrame", "background") or self.cget("bg"),
                            font="TkDefaultFont")
        self.info.pack(fill=tk.Y, expand=True)
        for tag, kw in {"h": dict(font="LimH2"), "warn": dict(foreground="#c1121f"),
                        "note": dict(foreground="#5b616b"),
                        "you": dict(foreground="#1b7f3b", font="LimBold")}.items():
            self.info.tag_configure(tag, **kw)
        self.info.configure(state="disabled")

        right = ttk.Frame(body)
        right.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(10, 0))
        self.fig = Figure(figsize=(9, 6.4), dpi=100)
        self.ax = {"1": self.fig.add_subplot(2, 1, 1)}
        self.ax["2"] = self.fig.add_subplot(2, 1, 2, sharex=self.ax["1"], sharey=self.ax["1"])
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect("scroll_event", self._scroll)
        view = ttk.Frame(right)
        view.pack(fill=tk.X)
        tb = NavigationToolbar2Tk(self.canvas, view, pack_toolbar=False)
        tb.update()
        tb.pack(side=tk.LEFT)
        ttk.Button(view, text="Reset view", command=self.reset_view).pack(side=tk.LEFT, padx=6)
        ttk.Label(view, foreground="#5b616b", text="wheel: zoom in time · 0: reset").pack(side=tk.LEFT, padx=8)

    # ------------------------------------------------------------- data
    def _load(self, path: Path) -> Dict[str, Any]:
        key = str(path)
        if key not in self.loaded:
            self.progress.config(text=f"loading {path.name}…")
            self.update_idletasks()
            self.loaded[key] = load_plate_run(path)
        return self.loaded[key]

    def load_plate(self, plate: str):
        self.plate = plate
        self.plate_var.set(plate)
        for t in "12":
            runs = self.pairs[plate][t]
            self.run_boxes[t]["values"] = [p.name for p in runs]
            # several runs at one temperature (a repeat): the one with the most wells
            best = max(runs, key=lambda p: len(list(p.glob("*.rsd")))) if runs else None
            self.runs[t] = best
            self.run_vars[t].set(best.name if best else "(none)")
        self._after_load()

    def choose_run(self, t: str, name: str):
        self.runs[t] = next((p for p in self.pairs[self.plate][t] if p.name == name), None)
        self._after_load()

    def _after_load(self):
        for t in "12":
            if self.runs[t] is not None:
                self._load(self.runs[t])
        self.progress.config(text="")
        self.reset_view(draw=False)
        self.show(self.well)

    def run(self, t) -> Optional[Dict[str, Any]]:
        return self.loaded.get(str(self.runs[t])) if self.runs[t] is not None else None

    def _aligned(self, t):
        r = self.run(t)
        if r is None or not r["wells"]:
            return None
        k = (str(self.runs[t]), self.mode_var.get())
        if k not in self._al:
            x, Y = aligned(r, k[1])
            med = half_medians(Y)
            self._al[k] = (x, Y, med)
        return self._al[k]

    # ------------------------------------------------------------- showing
    def show(self, well: str):
        self.well = well
        rec = self.review_of(well) or {}
        self.note_var.set(rec.get("note", ""))
        self._draw_map()
        self._draw()
        self._write_info()

    def _draw_map(self):
        c = self.map
        c.delete("all")
        dx, dy, x0, y0, r = textsize.well_grid()
        for j in range(12):
            c.create_text(x0 + j * dx, y0 // 2 - 3, text=str(j + 1), fill="#5b616b", font="LimSmall")
        done = 0
        for i, row in enumerate("ABCDEFGH"):
            c.create_text(x0 // 2 - 5, y0 + i * dy, text=row, fill="#5b616b", font="LimSmall")
            for j in range(12):
                w = f"{row}{j + 1:02d}"
                x, y = x0 + j * dx, y0 + i * dy
                rec = self.review_of(w) if self.plate else None
                done += bool(rec)
                fill = VERDICTS[rec["verdict"]][1] if rec else "#ffffff"
                c.create_oval(x - r, y - r, x + r, y + r, fill=fill,
                              outline="#10131a" if w == self.well else "#8a8f98",
                              width=3 if w == self.well else 1)
                for t, (a, b) in (("1", (x - r, x - 1)), ("2", (x + 1, x + r))):
                    run = self.run(t)
                    if run is not None and bad_current(run, w):
                        c.create_rectangle(a, y + r - 2, b, y + r + 2, fill="#10131a", outline="")
        yb = y0 + 3.5 * dy   # the two primer sets: rows A-D and E-H
        c.create_line(x0 - dx // 2, yb, x0 + 11 * dx + dx // 2, yb, fill="#10131a", width=2)
        self.progress.config(text=f"{done} wells marked on plate {self.plate}" if self.plate else "")

    def _draw(self):
        mode = self.mode_var.get()
        for t in "12":
            ax = self.ax[t]
            ax.clear()
            al, run = self._aligned(t), self.run(t)
            if al is None or self.well not in al[1]:
                ax.text(0.5, 0.5, "no trace", transform=ax.transAxes, ha="center", color="#8a8f98")
                continue
            x, Y, meds = al
            med = meds[half(self.well)]
            if med is not None:
                ax.plot(x, med, color="#c4c7cc", lw=2.2, label=f"median, rows {'A-D' if half(self.well) == 'top' else 'E-H'}",
                        zorder=1)
            if self.nb_var.get():
                for k, nb in enumerate(n for n in neighbours(self.well) if n in Y):
                    ax.plot(x, Y[nb], color="#7d8590", lw=0.6, alpha=0.7, zorder=2,
                            label="neighbours" if k == 0 else None)
            if self.std_var.get():
                v = run["wells"][self.well]
                s = v["std"]
                if mode == "from wild type":
                    sy = np.interp(v["wt"] + x, np.arange(len(s)), s)
                elif mode == "standard scale" and v["std_scan"]:
                    sy = np.interp(x * v["std_scan"], np.arange(len(s)), s)
                else:
                    sy = s[:len(x)]
                ax.plot(x, sy / max(float(sy.max()), 1.0), color="#e07b00", lw=0.7, zorder=3, label="standard")
            ax.plot(x, Y[self.well], color="#0b4f8a", lw=1.0, zorder=4, label=self.well)
            ref = 0.0 if mode == "from wild type" else 1.0 if mode == "standard scale" else None
            if ref is not None:
                ax.axvline(ref, color="#0b4f8a", lw=0.5, ls=":")
            if self.log_var.get():
                ax.set_yscale("symlog", linthresh=0.01)
                ax.set_ylim(0, 2.5)
            else:
                ax.set_ylim(-0.02, 0.3)
            p = run.get("params") or {}
            ax.set_title(f"{run['name']}   {p.get('Temperature', '?')} °C · {p.get('Run Voltage', '?')} kV · "
                         f"{(run.get('comment') or '')[:60]}", fontsize=pt(9), loc="left")
            ax.set_ylabel("height / wild type")
            ax.legend(loc="upper right", fontsize=pt(7), frameon=False)
        lim = self.view.get(mode)
        if lim is None:
            al = self._aligned("1") or self._aligned("2")
            if al is not None and self.well in al[1]:
                wt = self.run("1" if self._aligned("1") else "2")["wells"][self.well]["wt"]
                lim = (wt - 320, wt + 260)
        if lim:
            self.ax["1"].set_xlim(*lim)
        self.ax["2"].set_xlabel({"from wild type": "scans from the wild-type peak",
                                 "standard scale": "scan / standard's scan"}.get(mode, "scan"))
        self.fig.tight_layout()
        self.canvas.draw_idle()

    def _write_info(self):
        T = self.info
        T.configure(state="normal")
        T.delete("1.0", tk.END)
        T.insert(tk.END, f"{self.plate or ''}  {self.well}\n", "h")
        for t, label in (("1", "Run 1"), ("2", "Run 2")):
            run = self.run(t)
            if run is None:
                T.insert(tk.END, f"{label}: none\n", "note")
                continue
            p, v = run.get("params") or {}, run["wells"].get(self.well)
            T.insert(tk.END, f"{label}: {run['name']}\n")
            T.insert(tk.END, f"   {p.get('Temperature', '?')} °C, {p.get('Run Voltage', '?')} kV, "
                             f"inject {p.get('Injection time', '?')} s at {p.get('Injection voltage', '?')} kV\n", "note")
            if run.get("comment"):
                T.insert(tk.END, f"   {run['comment']}\n", "note")
            if v:
                T.insert(tk.END, f"   wild type at scan {v['wt']}, standard at {v['std_scan'] or '—'} "
                                 f"(Ch{run.get('std_channel', '?')}), wild-type height {v['h']:.0f}\n", "note")
            mk = run.get("std_marked") or []
            if mk:
                how = "as you marked it" if self.well in mk else "found near your marks"
                T.insert(tk.END, f"   standard {how} (marked in {len(mk)} wells)\n", "note")
            bc = bad_current(run, self.well)
            if bc:
                import current_qc as CQ
                T.insert(tk.END, f"   ⚠ {CQ.well_warning(bc)}\n", "warn")
        a, b = self.run("1"), self.run("2")
        if a and b and self.well in a["wells"] and self.well in b["wells"]:
            pa, pb = a.get("params") or {}, b.get("params") or {}
            if pa.get("Run Voltage") != pb.get("Run Voltage") or pa.get("Run time") != pb.get("Run time"):
                T.insert(tk.END, "\n⚠ The two runs used different programs (voltage or run time): compare "
                                 "them on the 'from wild type' or 'standard scale' axis, not in raw scans.\n", "warn")
        rec = self.review_of(self.well)
        if rec:
            T.insert(tk.END, f"\nMarked: {VERDICTS[rec['verdict']][0]}   ({rec.get('at', '')[:16].replace('T', ' ')})\n", "you")
            if rec.get("note"):
                T.insert(tk.END, f"   {rec['note']}\n", "you")
        T.configure(state="disabled")

    # ------------------------------------------------------------- moving
    def step(self, d: int):
        i = WELLS.index(self.well)
        self.show(WELLS[(i + d) % len(WELLS)])

    def _map_click(self, ev):
        dx, dy, x0, y0, _r = textsize.well_grid()
        j, i = round((ev.x - x0) / dx), round((ev.y - y0) / dy)
        if 0 <= i < 8 and 0 <= j < 12:
            self.show(f"{'ABCDEFGH'[i]}{j + 1:02d}")

    def reset_view(self, draw=True):
        self.view = dict(VIEW)
        if draw:
            self._draw()

    def _scroll(self, ev):
        if ev.xdata is None:
            return
        lo, hi = self.ax["1"].get_xlim()
        f = 1 / 1.3 if ev.button == "up" else 1.3
        lo, hi = ev.xdata - (ev.xdata - lo) * f, ev.xdata + (hi - ev.xdata) * f
        self.view[self.mode_var.get()] = (lo, hi)
        self.ax["1"].set_xlim(lo, hi)
        self.canvas.draw_idle()

    def _key(self, ev):
        if self.focus_get() is self.note:
            if ev.keysym == "Return":
                self.focus_set()
            return
        k = ev.keysym
        for v, (_, _, key) in VERDICTS.items():
            if k.lower() == key:
                return self.verdict(v)
        if k in ("Delete", "BackSpace"):
            self.verdict(None)
        elif k == "Right":
            self.step(1)
        elif k == "Left":
            self.step(-1)
        elif k == "Down":
            self.step(12)
        elif k == "Up":
            self.step(-12)
        elif k == "0":
            self.reset_view()

    # ------------------------------------------------------------- export
    def table_rows(self) -> List[Dict[str, Any]]:
        rows = []
        for plate, runs in self.pairs.items():
            names = [p.name for t in "12" for p in runs[t]]
            for w in WELLS:
                rec = next(((self._library_wells(n).get(w) or {}).get(KEY) for n in names
                            if (self._library_wells(n).get(w) or {}).get(KEY)), None)
                if rec:
                    rows.append(dict(plate=plate, well=w, verdict=rec["verdict"], note=rec.get("note", ""),
                                     low_run=rec.get("low_run", ""), high_run=rec.get("high_run", ""),
                                     at=rec.get("at", "")))
        return rows

    def save_table(self):
        rows = self.table_rows()
        if not rows:
            messagebox.showinfo("CTCE pool review", "No wells marked yet.", parent=self)
            return
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".csv",
                                         initialfile="pool_review.csv", filetypes=[("CSV", "*.csv")])
        if not p:
            return
        with open(p, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    root = tk.Tk()
    root.withdraw()
    textsize.apply(root, textsize.saved_size())
    folder = argv[0] if argv else filedialog.askdirectory(title="Folder with the pool runs")
    if not folder:
        return
    win = PoolReviewWindow(root, folder)
    win.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()


if __name__ == "__main__":
    main()
