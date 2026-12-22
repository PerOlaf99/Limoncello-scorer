"""CTCE review: check the engine's call well by well, correct it by clicking.

One screen, one well.  An engine scores the run -- gen-2 (:mod:`ctce_gen2`,
the internal standard as a ruler) when the run's optics card shows a
standard, else gen-1 (:mod:`ctce_engine`); the Engine box overrides.  The
trace is shown with the engine's peaks named (wild type, mutant homoduplex,
heteroduplexes) and their areas.  For each well:

    Enter   Correct    -- the engine's peaks and call are right
    W       Wrong      -- the engine's peaks are cleared; click the right
                          peaks on the trace (each click snaps to the apex),
                          then Enter.  Backspace removes the last click, a
                          right-click the nearest one, Esc cancels.
    B       No product / bad PCR
    U       Can't tell
    ← →     previous / next well
    D       next well where a scorer's call (Scorer's calls…) differs

View: mouse wheel zooms in time around the cursor, Shift+wheel (or + / −)
changes the lower panel's height, 0 resets; the toolbar gives box zoom and
pan.  The view is kept from well to well.

Peaks that are not sample are marked × and left out by the engine: "ladder"
(under an ET-ROX ladder peak), "spike" (a few scans wide, wrong colour) and
"dye ChK" (another dye's bleed explains it).  A clicked peak like that is
labelled with a question mark.

Every verdict is saved at once in the mark library (``library/<run>.json``,
key ``ctce_review`` of the well): the engine's own answer (version, peaks,
areas, probability) beside the operator's verdict and corrected peaks, so a
new engine can be trained on what was confirmed and on how the old one erred.

Run it on its own with ``python3 ctce_review.py RUN_FOLDER [RUN_FOLDER ...]``
or from the analyzer: Auto genotyping ▸ CTCE review….
"""
from __future__ import annotations

import csv
import datetime as _dt
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, simpledialog, ttk
from typing import Any, Callable, Dict, List, Optional

import numpy as np

import ctce_duplex as D
import reference_calls as RC
import ctce_engine as E
import ctce_gen2 as G
import mark_library
import textsize
from textsize import pt

KEY = "ctce_review"
# one colour per duplex: wild type blue, mutant A reds, mutant B purples
DUPLEX_COLOR = {"wt/wt": "#0b4f8a", "A/A": "#7a0d1a", "wt/A": "#c1121f",
                "B/B": "#4a1a7a", "wt/B": "#7b2cbf", "A/B": "#b5651d"}
USER_COLOR = "#1b7f3b"
ARTEFACT_COLOR = "#7d6b00"         # ladder / spike / other dye: marked, not sample
X_VIEW = (-120, 420)               # default scans shown around the main peak
ZOOM_PCT = 15.0                    # default height of the lower panel, % of the main peak
CALL_COLOR = {"mutant": "#c1121f", "homozygous mutant": "#7a0d1a", "novel variant": "#7b2cbf",
              "uncertain": "#ef8a17", "wild type": "#d9dce1",
              "no product": "#3a3f47", "low product": "#8a8f98", "no call": "#ffffff", "?": "#d9dce1"}
ENGINES = ("auto", "gen-2", "gen-1")   # auto: gen-2 when the run has an internal standard
STD_COLOR = "#e07b00"                  # the internal standard's trace and band ticks
VERDICT_TEXT = {"correct": "Correct", "wrong": "Wrong — corrected", "bad_pcr": "No product / bad PCR",
                "unsure": "Can't tell"}


def run_folders(path) -> List[Path]:
    """The run folders to review for a chosen folder: the folder itself when
    it holds wells (.rsd), else the run folders directly inside it."""
    path = Path(path)
    if any(path.glob("*.rsd")):
        return [path]
    return sorted(d for d in path.iterdir() if d.is_dir() and any(d.glob("*.rsd"))) if path.is_dir() else []


def _now():
    return _dt.datetime.now().isoformat(timespec="seconds")


def _fmt_area(a):
    return f"{a:,.0f}".replace(",", " ")


class ReviewWindow(tk.Toplevel):
    """The review screen.  *library_wells(run)* returns the run's library
    dict to update in place (the analyzer passes its cached copy, so its own
    later saves keep the verdicts); by default it is read from disk."""

    def __init__(self, master, runs: List[Path],
                 library_wells: Optional[Callable[[str], Dict[str, Any]]] = None,
                 model="default", engine="auto"):
        super().__init__(master)
        self.title("CTCE review")
        self.geometry("1360x820")
        self.runs = [Path(r) for r in runs]
        # the view: scans shown around the main peak, and the lower panel's
        # height as % of the main peak -- kept when moving between wells
        self.x_off = list(X_VIEW)
        self.zoom_pct = ZOOM_PCT
        self.optics = {}                 # run name -> optics card (optics_card)
        self._lib_cache: Dict[str, Dict[str, Any]] = {}
        self._library_wells = library_wells or self._own_library
        self.model = model
        self.engine_pref = engine
        self.engine_used: Dict[str, str] = {}      # run name -> "gen-1" / "gen-2"
        self.fallback: Dict[str, str] = {}         # run name -> why gen-2 was not used
        self.plate: Dict[str, Any] = {}            # run name -> gen-2 plate model
        self.scored: Dict[str, Dict[str, Dict[str, Any]]] = {}
        self.band: Dict[str, Any] = {}
        self.run: Optional[str] = None
        self.well: Optional[str] = None
        self.correcting = False
        self.clicks: List[int] = []
        self.fixed: Dict[int, str] = {}       # scan -> role the operator chose
        self._last_fixed: Dict[int, str] = {}
        self._named = None
        self.key = None                       # a scorer's calls (reference_calls), if chosen
        kp = (mark_library.load_prefs() or {}).get("reference_key")
        if kp and Path(kp).is_file():
            try:
                self.key = RC.load(kp)
            except Exception:                             # noqa: BLE001
                self.key = None
        self._build()
        self.bind("<Key>", self._key)
        self.after(50, lambda: self.load_run(self.runs[0]) if self.runs else None)

    # ------------------------------------------------------------- storage
    def _own_library(self, run):
        if run not in self._lib_cache:
            self._lib_cache[run] = mark_library.load_run(run)
        return self._lib_cache[run]

    def review_of(self, well, run=None):
        entry = self._library_wells(run or self.run).get(well) or {}
        return entry.get(KEY)

    def _store(self, well, record):
        wells = self._library_wells(self.run)
        entry = dict(wells.get(well) or {})
        entry[KEY] = record
        wells[well] = entry
        try:
            mark_library.save_run(self.run, wells)
            return True
        except Exception as exc:                          # noqa: BLE001
            messagebox.showerror("CTCE review", f"Could not save the verdict:\n{exc}", parent=self)
            return False

    # ------------------------------------------------------------- layout
    def _build(self):
        import matplotlib
        matplotlib.use("TkAgg")
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        top = ttk.Frame(self, padding=(10, 8))
        top.pack(fill=tk.X)
        ttk.Label(top, text="Run").pack(side=tk.LEFT)
        self.run_var = tk.StringVar()
        self.run_box = ttk.Combobox(top, textvariable=self.run_var, state="readonly", width=60,
                                    values=[r.name for r in self.runs])
        self.run_box.pack(side=tk.LEFT, padx=6)
        self.run_box.bind("<<ComboboxSelected>>",
                          lambda e: self.load_run(self.runs[self.run_box.current()]))
        ttk.Label(top, text="Engine").pack(side=tk.LEFT, padx=(12, 0))
        self.engine_var = tk.StringVar(value=self.engine_pref)
        eb = ttk.Combobox(top, textvariable=self.engine_var, state="readonly", width=7, values=ENGINES)
        eb.pack(side=tk.LEFT, padx=6)
        eb.bind("<<ComboboxSelected>>", lambda e: self.set_engine(self.engine_var.get()))
        self.btn_swap = ttk.Button(top, text="Swap wild type", command=self.swap_wt, state="disabled")
        self.btn_swap.pack(side=tk.LEFT, padx=6)
        ttk.Button(top, text="Fragment…", command=self.set_fragment).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(top, text="Melting…", command=self.open_melting).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(top, text="Save table…", command=self.save_table).pack(side=tk.RIGHT)
        ttk.Button(top, text="Scorer's calls…", command=self.choose_key).pack(side=tk.RIGHT, padx=(0, 6))
        ttk.Button(top, text="Optics card…", command=self.show_optics).pack(side=tk.RIGHT, padx=(0, 6))
        self.progress = ttk.Label(top, text="")
        self.progress.pack(side=tk.RIGHT, padx=12)

        bar = ttk.Frame(self, padding=(10, 8))
        bar.pack(side=tk.BOTTOM, fill=tk.X)
        self.btn_review = ttk.Frame(bar)
        self.btn_correct = ttk.Frame(bar)
        for frame, spec in ((self.btn_review, [("✓  Correct   ⏎", lambda: self.verdict("correct")),
                                               ("✗  Wrong   W", self.start_correcting),
                                               ("＋  Add / edit peaks   A", lambda: self.start_correcting(keep=True)),
                                               ("－  Remove peaks   R", lambda: self.start_correcting(keep=True, remove=True)),
                                               ("No product / bad PCR   B", lambda: self.verdict("bad_pcr")),
                                               ("?  Can't tell   U", lambda: self.verdict("unsure")),
                                               ("◀  Previous", lambda: self.step(-1)),
                                               ("Next  ▶", lambda: self.step(1))]),
                            (self.btn_correct, [("Done   ⏎", self.finish_correcting),
                                                ("Add peaks   A", lambda: self.set_removing(False)),
                                                ("Remove peaks   R", lambda: self.set_removing(True)),
                                                ("Undo last click   ⌫", self.undo_click),
                                                ("Cancel   Esc", self.cancel_correcting)])):
            for text, cmd in spec:
                ttk.Button(frame, text=text, command=cmd).pack(side=tk.LEFT, padx=4, ipady=6, ipadx=6)
        self.note_var = tk.StringVar()
        self.note = ttk.Entry(bar, textvariable=self.note_var, width=40)
        self.note.pack(side=tk.RIGHT)
        ttk.Label(bar, text="Note (optional)").pack(side=tk.RIGHT, padx=(12, 4))
        self.btn_review.pack(side=tk.LEFT)

        body = ttk.Frame(self, padding=(10, 0))
        body.pack(fill=tk.BOTH, expand=True)
        left = ttk.Frame(body)
        left.pack(side=tk.LEFT, fill=tk.Y)
        self.map = tk.Canvas(left, width=textsize.grow(330), height=textsize.grow(240), highlightthickness=0, bg="white")
        self.map.pack(pady=(4, 4))
        self.map.bind("<Button-1>", self._map_click)
        leg = ttk.Frame(left)
        leg.pack(anchor="w")
        for k, call in enumerate(("mutant", "homozygous mutant", "novel variant", "uncertain",
                                  "wild type", "low product", "no product")):
            if k % 3 == 0:
                row_ = ttk.Frame(leg)
                row_.pack(anchor="w")
            c = tk.Canvas(row_, width=14, height=14, highlightthickness=0, bg=self.map["bg"])
            c.create_oval(2, 2, 12, 12, fill=CALL_COLOR[call], outline="#8a8f98")
            c.pack(side=tk.LEFT)
            ttk.Label(row_, text=call).pack(side=tk.LEFT, padx=(2, 8))
        ttk.Label(left, text="Engine call = fill.  Reviewed = green ring.  "
                             "Purple dot: a peak no standard band explains.  "
                             "Dark bar: bad current in that capillary.  "
                             "Black corner: the scorer's call differs (D: next one).", wraplength=330,
                  foreground="#5b616b").pack(anchor="w", pady=(2, 4))
        self.tally = ttk.Label(left, text="", wraplength=330, foreground="#10131a")
        self.tally.pack(anchor="w", pady=(0, 6))
        self.info = tk.Text(left, width=44, height=22, wrap="word", relief="flat",
                            bg=ttk.Style(self).lookup("TFrame", "background") or self.cget("bg"),
                            font="TkDefaultFont")
        self.info.pack(fill=tk.Y, expand=True)
        for tag, kw in {"h": dict(font="LimH2"),
                        "call": dict(font="LimLargeBold"),
                        "warn": dict(foreground="#c1121f"), "note": dict(foreground="#5b616b"),
                        "you": dict(foreground=USER_COLOR, font="LimBold"),
                        "mono": dict(font="TkFixedFont")}.items():
            self.info.tag_configure(tag, **kw)
        self.info.configure(state="disabled")

        right = ttk.Frame(body)
        right.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(10, 0))
        self.fig = Figure(figsize=(9, 6), dpi=100)
        self.ax_full = self.fig.add_subplot(3, 1, 1)
        self.ax_zoom = self.fig.add_subplot(3, 1, (2, 3), sharex=self.ax_full)
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect("button_press_event", self._plot_click)
        self.canvas.mpl_connect("button_release_event", self._plot_release)
        self.canvas.mpl_connect("scroll_event", self._scroll)
        view = ttk.Frame(right)
        view.pack(fill=tk.X)
        from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk
        tb = NavigationToolbar2Tk(self.canvas, view, pack_toolbar=False)
        tb.update()
        tb.pack(side=tk.LEFT)
        view2 = ttk.Frame(right)             # zoom buttons on their own row
        view2.pack(fill=tk.X)
        for text, cmd in (("Height +", lambda: self.zoom_height(1 / 1.5)),
                          ("Height −", lambda: self.zoom_height(1.5)),
                          ("Narrower", lambda: self.zoom_time(1 / 1.4)),
                          ("Wider", lambda: self.zoom_time(1.4)),
                          ("Reset view", self.reset_view)):
            ttk.Button(view2, text=text, command=cmd).pack(side=tk.LEFT, padx=2)
        ttk.Label(view2, foreground="#5b616b", text=(
            "wheel: zoom in time · Shift+wheel: height · + / − / 0 keys")).pack(side=tk.LEFT, padx=8)
        self.mode_lbl = tk.Label(right, text="", anchor="w", font="LimLargeBold",
                                 fg=USER_COLOR)
        self.mode_lbl.pack(fill=tk.X)


    # ------------------------------------------------------------- data
    def load_run(self, run: Path):
        self._leave_correcting()
        name = run.name
        self.run_var.set(name)
        if name not in self.scored:
            self.progress.config(text=f"Scoring {name}…")
            self.update_idletasks()
            try:
                res, used, why, T = self._score(run)
            except Exception as exc:                      # noqa: BLE001
                messagebox.showerror("CTCE review", f"Could not score {name}:\n{exc}", parent=self)
                return
            if not res:
                if used == "gen-1" and len(list(run.glob("*.rsd"))) < 12:
                    why = "fewer than 12 wells (.rsd files) in this folder: choose a run folder"
                elif used == "gen-1":
                    why = f"gen-1 could not score it ({why})" if why else "gen-1 could not score it"
                messagebox.showinfo("CTCE review", f"{name}: {why or 'too few wells to score.'}",
                                    parent=self)
                return
            self.scored[name] = res
            self.engine_used[name] = used
            if why:
                self.fallback[name] = why
            else:
                self.fallback.pop(name, None)
            try:
                import optics_card as OC
                self.optics[name] = OC.load(run)
            except Exception:                             # noqa: BLE001
                self.optics[name] = None
            profs = [t["prof"] for t in (T or {}).values() if "prof" in t]
            self.band[name] = np.percentile(profs, [10, 50, 90], axis=0) if len(profs) >= 12 else None
        self.run = name
        pm = self.plate.get(name) if self.engine_used.get(name) == "gen-2" else None
        self.btn_swap.config(state="normal" if getattr(pm, "mode", "") == "pattern" else "disabled")
        wells = [w for w in E.WELLS if w in self.scored[name]]
        todo = [w for w in wells if not self.review_of(w)]
        self.show(todo[0] if todo else wells[0])

    def _score(self, run):
        """(results, engine used, why gen-2 was not used, gen-1's traces)."""
        if G.is_preamp_check(run):
            return {}, "", ("a preamp check (CE at 27 °C, no cycling) to see whether there is "
                            "template; not a CTCE run, so no mutations to call"), None
        why = ""
        if self.engine_pref in ("auto", "gen-2"):
            pm, res, why = G.review_run(run)
            if pm is not None:
                self.plate[run.name] = pm
                return res, "gen-2", "", None
            if self.engine_pref == "gen-2":
                return {}, "gen-2", f"gen-2 cannot score this run: {why}", None
        T = E.load_run(run)
        return E.score_run(run, model=self.model, T=T), "gen-1", why, T

    def swap_wt(self):
        """Pattern mode: the other homoduplex is the wild type.  CTCE cannot
        tell which one is (that depends on the base change), and a clonal
        tumour has both in every well; the choice is kept for the run."""
        import ctce_pattern as P
        pm = self.plate.get(self.run)
        if self.correcting or getattr(pm, "mode", "") != "pattern":
            return
        homs = getattr(pm, "homs", [0, 1])
        new = homs[(homs.index(pm.wt) + 1) % len(homs)] if pm.wt in homs else homs[0]
        text = (f"Make S{new + 1} the wild type and S{pm.wt + 1} the mutant homoduplex for "
                f"{self.run}?  Every fraction becomes 1 − its present value.") if len(homs) == 2 else (
                f"Make {P._band_name(pm, new)} the reference homoduplex instead of "
                f"{P._band_name(pm, pm.wt)} for {self.run}?  (The standard has {len(homs)} "
                f"homoduplexes: each press moves to the next.)")
        if not messagebox.askyesno("CTCE review", text, parent=self):
            return
        P.save_wt_choice(self.run, new, len(pm.bands))
        self.scored[self.run] = P.set_wt(pm._T, pm, new)
        self.show(self.well)

    def set_fragment(self):
        """Name the fragment this run is of: the variant list (ctce_variants)
        is kept per fragment and shared by its plates.  Suggested from the
        run name's P#F#; any name (BRCA1-ex11) for other labs' run names."""
        import ctce_variants as V
        if self.run is None or self.correcting:
            return
        cur = V.fragment_of(self.run)
        name = simpledialog.askstring(
            "Fragment", f"Fragment of {self.run}\n(its variant list is shared by every run of the "
            f"fragment; empty: from the run name)", initialvalue=cur, parent=self)
        if name is None:
            return
        runs = [self.run]
        others = [r.name for r in self.runs if r.name != self.run and V.fragment_of(r.name) != name.strip()]
        if others and name.strip() and messagebox.askyesno(
                "Fragment", f"Also for the other {len(others)} run(s) open here?\n" +
                ", ".join(others[:6]) + (" …" if len(others) > 6 else ""), parent=self):
            runs += others
        V.set_fragment(runs, name)
        pm = self.plate.get(self.run)
        if getattr(pm, "mode", "") == "pattern" and getattr(pm, "run", None):
            self._rescore_pattern()
        self.show(self.well)

    def open_melting(self):
        """Open MeltScope on this run's fragment: its project
        library/melt/<fragment>.varmelt.json when there is one, else an empty
        MeltScope (save the fragment's work there to find it next time)."""
        import ctce_variants as V
        import meltscope_link
        frag = V.fragment_of(self.run) if self.run else ""
        path = meltscope_link.project_path(frag) if frag else None
        have = path is not None and path.is_file()
        if meltscope_link.open_from_gui(self, path if have else None) is None:
            return
        if not have and path is not None:
            messagebox.showinfo(
                "Melting", f"MeltScope is starting.\n\nNo melting project for fragment {frag} yet: "
                f"add its sequence there and save the project as\n{path}\n"
                "to open it from here next time.", parent=self)

    def set_engine(self, engine):
        """Rescore the run with another engine (auto, gen-2, gen-1)."""
        if engine == self.engine_pref or self.correcting:
            self.engine_var.set(self.engine_pref)
            return
        self.engine_pref = engine
        self.scored.clear()
        run = next((r for r in self.runs if r.name == self.run), None)
        if run is not None:
            self.load_run(run)

    @property
    def gen2(self) -> bool:
        return self.engine_used.get(self.run) == "gen-2"

    def _anchor(self, r=None):
        """The scan the view is placed around: gen-2, the first band of the
        ruler (all species follow it); gen-1, the main peak."""
        r = r or self.result()
        ticks = r["_trace"].get("ticks") or []
        return int(round(ticks[0]["scan"])) if ticks else int(r["main_scan"])

    def _clicked_peaks(self):
        r = self.result()
        if self.gen2:
            return G.peaks_from_scans(self.plate[self.run], r["_trace"], self.clicks, fixed=self.fixed)
        return E.peaks_from_scans(r["_trace"], self.clicks, fixed=self.fixed)

    def _fractions(self, peaks):
        """(fractions by mutant, total) of named peaks."""
        if self.gen2:
            fr = G.mutant_fraction(peaks)
            return None, fr
        fr = {k: x for k, x in D.fit(peaks)["fractions"].items() if k != "wt"}
        return fr, sum(fr.values())

    def show_optics(self):
        """The run's optics card: measured laser use, filter group, standard
        and ladder, with the operator's confirmations."""
        import optics_card_dialog
        run = next((r for r in self.runs if r.name == self.run), None)
        if run is None:
            return

        def changed(card, name=self.run):
            self.optics[name] = card
            if self.run == name:
                self._write_info()
        optics_card_dialog.show(self, run, on_change=changed)

    def result(self, well=None):
        return self.scored[self.run][well or self.well]

    # ------------------------------------------------------------- display
    def show(self, well):
        self._leave_correcting()
        self.well = well
        rec = self.review_of(well) or {}
        self.note_var.set(rec.get("note", ""))
        self._draw_map()
        self._draw_trace()
        self._write_info()

    def _draw_map(self):
        c = self.map
        c.delete("all")
        dx, dy, x0, y0, r = textsize.well_grid()
        for j in range(12):
            c.create_text(x0 + j * dx, y0 // 2 - 3, text=str(j + 1), fill="#5b616b", font="LimSmall")
        res = self.scored.get(self.run, {})
        refs = self.refs()
        done = 0
        for i, row in enumerate("ABCDEFGH"):
            c.create_text(x0 // 2 - 5, y0 + i * dy, text=row, fill="#5b616b", font="LimSmall")
            for j in range(12):
                w = f"{row}{j + 1:02d}"
                x, y = x0 + j * dx, y0 + i * dy
                r_ = res.get(w)
                fill = CALL_COLOR.get(r_["call"], "#ffffff") if r_ else "#ffffff"
                rev = self.review_of(w)
                done += bool(rev)
                if rev:
                    c.create_oval(x - r - 3, y - r - 3, x + r + 3, y + r + 3, outline=USER_COLOR, width=2.5)
                outline = "#10131a" if w == self.well else "#8a8f98"
                c.create_oval(x - r, y - r, x + r, y + r, fill=fill, outline=outline,
                              width=3 if w == self.well else 1)
                if r_ and r_.get("novel") and r_["call"] != "novel variant":   # other variant too
                    c.create_oval(x + 3, y - r - 1, x + r + 1, y - 3, fill=CALL_COLOR["novel variant"],
                                  outline="white")
                if self._current_warning(w):                    # bad current: a dark bar
                    c.create_rectangle(x - r, y + r - 2, x + r, y + r + 2, fill="#10131a", outline="")
                ref = refs.get(w)
                if ref and r_ and RC.agrees(r_["call"], ref.get("code", "")) is False:
                    c.create_polygon(x - r - 2, y - r - 2, x - 2, y - r - 2, x - r - 2, y - 2,
                                     fill="#10131a", outline="white")
                if rev and rev.get("verdict") == "wrong":
                    c.create_text(x, y, text="✗", fill="white" if fill not in ("#d9dce1", "#ffffff") else "#10131a",
                                  font="LimSmallBold")
        self.progress.config(text=f"{done} of {len(res)} wells reviewed")
        if refs:
            t = RC.tally(res, refs)
            self.tally.config(text=f"Scorer ({Path(self.key['path']).name}): agrees {t['agree']}, "
                                   f"differs {t['disagree']}, engine uncertain or low product {t['open']}")
        else:
            self.tally.config(text="")

    def _peaks_shown(self):
        """(peaks, whose): the operator's corrected peaks while correcting or
        when the well was corrected, else the engine's."""
        if self.correcting:
            if self._named is None:
                self._named = self._clicked_peaks()
            return self._named, "you"
        rec = self.review_of(self.well) or {}
        if rec.get("verdict") == "wrong" and rec.get("peaks") is not None:
            return rec["peaks"], "you"
        return self.result()["peaks"], "engine"

    def _draw_trace(self):
        r = self.result()
        t = r["_trace"]
        ys = t["ys"]
        m = self._anchor(r)
        lo, hi = max(0, m + int(self.x_off[0])), min(len(ys), m + int(self.x_off[1]))
        if hi - lo < 10:
            lo, hi = max(0, m - 120), min(len(ys), m + 420)
        x = np.arange(lo, hi)
        H = float(t.get("H") or ys[r["main_scan"]])
        top_z = max(self.zoom_pct / 100.0 * H, 1.0)
        for ax in (self.ax_full, self.ax_zoom):
            ax.clear()
            ax.grid(alpha=0.25)
        band = self.band.get(self.run)
        if self.gen2:
            self._draw_ruler(t, lo, hi, H, top_z)
        elif band is not None and not r["no_product"]:
            bx = m + E.OFF
            for ax in (self.ax_full, self.ax_zoom):
                ax.fill_between(bx, band[0] * H, band[2] * H, color="#8a8f98", alpha=0.25, lw=0,
                                label="other wells, 10–90 %")
                ax.plot(bx, band[1] * H, color="#8a8f98", lw=0.8)
        for ax in (self.ax_full, self.ax_zoom):
            ax.plot(x, ys[lo:hi], color="#10131a", lw=1.1)
        self.ax_full.set_ylim(min(0, ys[lo:hi].min()), max(ys[lo:hi].max(), 1) * 1.15)
        self.ax_zoom.set_ylim(-0.07 * top_z, top_z)
        self.ax_zoom.set_xlim(lo, hi)
        self.ax_full.set_title(f"{self.run}   {self.well}", loc="left", fontsize=pt(11))
        self.ax_zoom.set_xlabel("scan")
        self.ax_zoom.set_ylabel(f"zoom: 0–{self.zoom_pct:g} % of main")
        # not sample: ladder peaks, spikes, another dye's bleed -- marked, not counted
        for a in r.get("artefacts") or []:
            s_ = int(a["scan"])
            if lo <= s_ < hi:
                for ax, cap in ((self.ax_full, None), (self.ax_zoom, top_z)):
                    yv = float(ys[s_]) if cap is None else min(float(ys[s_]), 0.95 * cap)
                    ax.plot([s_], [yv], marker="x", ms=8, mew=2, color=ARTEFACT_COLOR, zorder=5)
                    ax.annotate(a["kind"], (s_, yv), xytext=(0, -13), textcoords="offset points",
                                ha="center", fontsize=pt(7), color=ARTEFACT_COLOR, zorder=6)
        peaks, whose = self._peaks_shown()
        if not self.correcting and whose == "engine":
            for s in r.get("unusual", []):
                if lo <= s < hi:
                    self.ax_zoom.plot([s], [min(ys[s], 0.97 * top_z)], marker="|", ms=10, color="#8a8f98")
        multi = len(D.variants_of(peaks)) > 1
        for p in peaks:
            col = p.get("color") or DUPLEX_COLOR.get(p.get("duplex"), "#5b616b")
            name = D.label(p, multi)
            if whose == "you" and int(p["scan"]) in self.fixed:
                name += " ✎"
            s = int(p["scan"])
            if not lo <= s < hi:
                continue
            if p.get("artefact"):
                name += f" ({p['artefact']}?)"
            for ax, top in ((self.ax_full, None), (self.ax_zoom, top_z)):
                y = float(ys[s]) if top is None else min(float(ys[s]), 0.97 * top)
                ax.plot([s], [y], marker="v", ms=9, color=col, zorder=5)
                if whose == "you":            # the operator's peaks: a green ring under the mark
                    ax.plot([s], [y], marker="o", ms=15, mfc="none", mec=USER_COLOR, mew=2, zorder=4)
                ax.annotate(name, (s, y), xytext=(0, 9), textcoords="offset points", ha="center",
                            fontsize=pt(8), color=col, zorder=6)
        self.fig.tight_layout()
        self.canvas.draw_idle()

    def _draw_ruler(self, t, lo, hi, H, top_z):
        """Gen-2: the other wells' band and the internal standard mapped onto
        this well, and a tick where each standard band (S1..) and each novel
        species should appear in the FAM trace."""
        bd, mp = t.get("band"), t.get("map")
        if bd is not None and mp is not None:
            u, pct = bd
            bx = mp.inverse(u + t.get("dye_shift", 0.0))
            for ax in (self.ax_full, self.ax_zoom):
                ax.fill_between(bx, pct[0] * H, pct[2] * H, color="#8a8f98", alpha=0.25, lw=0,
                                label="other wells, 10–90 %")
                ax.plot(bx, pct[1] * H, color="#8a8f98", lw=0.8)
        std = t.get("std")
        if std is not None:
            sx = np.arange(len(std)) + t.get("std_shift", 0.0)
            keep = (sx >= lo) & (sx < hi)
            if keep.any():
                top = float(np.max(std[keep])) or 1.0
                self.ax_full.plot(sx[keep], std[keep] / top * 0.5 * H, color=STD_COLOR, lw=0.9,
                                  alpha=0.8, label="standard (moved to FAM)")
        for tk_ in t.get("ticks") or []:
            s = tk_["scan"]
            if not lo <= s < hi:
                continue
            col = "#7b2cbf" if tk_["novel"] else STD_COLOR
            for ax in (self.ax_full, self.ax_zoom):
                ax.axvline(s, color=col, lw=1.3, ls=(0, (2, 3)), alpha=0.9, zorder=1)
            self.ax_zoom.annotate(tk_["name"], (s, 0.0), xycoords=("data", "axes fraction"),
                                  xytext=(3, 3), textcoords="offset points", ha="left",
                                  va="bottom", fontsize=pt(8), fontweight="bold", color=col)

    def _write_info(self):
        r = self.result()
        rec = self.review_of(self.well) or {}
        T = self.info
        T.configure(state="normal")
        T.delete("1.0", tk.END)
        T.insert(tk.END, f"{self.well}\n", "h")
        p = r["p_mutant"]
        call = r["call"].upper() + (f"   {100 * p:.0f} %" if p is not None else "")
        T.insert(tk.END, f"Engine: {call}\n", "call")
        T.insert(tk.END, f"{self.engine_used.get(self.run, '')}"
                         f"{' (internal standard as ruler)' if self.gen2 else ''}\n", "note")
        if self.fallback.get(self.run):
            T.insert(tk.END, f"Gen-2 not used: {self.fallback[self.run]}\n", "warn")
        self._write_reference(T, r)
        if r.get("channel"):
            T.insert(tk.END, f"Sample: {r['channel']}\n")
        card = self.optics.get(self.run)
        if card:
            import optics_card as OC
            T.insert(tk.END, f"Optics: {OC.summary(card)}\n")
            for w in card.get("warnings") or []:
                T.insert(tk.END, f"⚠ {w}\n", "warn")
        if r.get("fraction"):
            T.insert(tk.END, f"Mutant fraction (estimate): {self._fr_text(r.get('fractions'), r['fraction'])}\n")
        T.insert(tk.END, "\n")
        peaks, whose = self._peaks_shown()
        T.insert(tk.END, "Your peaks\n" if whose == "you" else "Engine peaks\n",
                 "you" if whose == "you" else None)
        multi = len(D.variants_of(peaks)) > 1
        T.insert(tk.END, f"{'':14s}{'scan':>6s}{'height':>9s}{'area':>12s}\n", "mono")
        for q in peaks:
            name = D.label(q, multi)
            T.insert(tk.END, f"{name:14s}{q['scan']:>6d}{q['height']:>9.0f}{_fmt_area(q['area']):>12s}\n", "mono")
        odd = [q for q in peaks if q.get("artefact")]
        for q in odd:
            T.insert(tk.END, f"⚠ peak at {q['scan']} looks like {q['artefact']}, not sample\n", "warn")
        arts = r.get("artefacts") or []
        if arts and whose == "engine":
            kinds = {}
            for a in arts:
                kinds[a["kind"]] = kinds.get(a["kind"], 0) + 1
            T.insert(tk.END, "Marked × (not sample): " + ", ".join(
                f"{n} {k}" for k, n in sorted(kinds.items())) + "\n", "note")
        if whose == "you" and peaks:
            fr, tot = self._fractions(peaks)
            T.insert(tk.END, f"Mutant fraction from your peaks: {self._fr_text(fr, tot)}\n", "you")
            oth = [q for q in peaks if q.get("variant")]
            if self.gen2 and oth:
                T.insert(tk.END, "  counted as another variant's " + ", ".join(
                    f"{'homoduplex' if q['variant'] == 'homo' else 'heteroduplex'} (scan {q['scan']}"
                    f"{', as you named it' if q.get('variant_said') else ', by mass action' if q.get('variant_how') else ''})"
                    for q in oth)
                    + "; right-click a peak to change\n", "note")
                ma = G.mass_action_fraction(peaks)
                if ma is not None:
                    T.insert(tk.END, f"Mutant fraction by mass action: {100 * ma:.1f} % (from the "
                                     "reference homoduplex and the heteroduplexes only: for a variant "
                                     "whose own homoduplex is not seen)\n", "you")
            if not self.gen2:
                for w in D.checks(peaks, D.fit(peaks)):
                    T.insert(tk.END, f"⚠ {w}\n", "warn")
        T.insert(tk.END, "\n")
        cw = self._current_warning(self.well)
        if cw:
            T.insert(tk.END, f"⚠ {cw}\n", "warn")
        if whose == "engine":
            for w in r["warnings"]:
                T.insert(tk.END, f"⚠ {w}\n", "warn")
        for n in r.get("notes", []):
            if not n.startswith("not sample"):      # already listed as "Marked ×"
                T.insert(tk.END, f"{n}\n", "note")
        if rec:
            T.insert(tk.END, f"\nReviewed: {VERDICT_TEXT.get(rec.get('verdict'), rec.get('verdict'))}"
                             f"   ({rec.get('at', '')[:16].replace('T', ' ')})\n", "you")
        T.configure(state="disabled")

    @staticmethod
    def _fr_text(fr, total):
        fr = {k: v for k, v in (fr or {}).items() if k != "wt"}
        if len(fr) > 1:
            return "   ".join(f"{k} {100 * v:.1f} %" for k, v in sorted(fr.items())) + \
                f"   (total {100 * total:.1f} %)"
        return f"{100 * (total or 0):.1f} %"

    # ------------------------------------------------------------- actions
    def verdict(self, v, peaks=None):
        if self.correcting or self.run is None:
            return
        r = self.result()
        rec = dict(verdict=v, at=_now(), note=self.note_var.get().strip(),
                   engine=E.storable(r), peaks=peaks, fraction=None, fractions=None,
                   fixed_roles=sorted(self._last_fixed.items()) if peaks else None)
        if peaks:
            rec["fractions"], rec["fraction"] = self._fractions(peaks)
        if self._store(self.well, rec):
            self.step(1, after_verdict=True)

    def step(self, d, after_verdict=False):
        if self.correcting or self.run is None:
            return
        wells = [w for w in E.WELLS if w in self.scored[self.run]]
        i = wells.index(self.well)
        if after_verdict:                 # go on to the next well not yet reviewed
            for k in range(1, len(wells) + 1):
                w = wells[(i + k) % len(wells)]
                if not self.review_of(w):
                    self.show(w)
                    return
            self.show(wells[min(i + 1, len(wells) - 1)])
            self.progress.config(text=f"All {len(wells)} wells reviewed")
            return
        self.show(wells[max(0, min(len(wells) - 1, i + d))])

    def _current_peaks(self):
        """(scans, fixed roles) of the well's peaks as they stand: the
        operator's corrected peaks if the well was corrected, else the
        engine's -- for Add / edit peaks, which starts from them."""
        rec = self.review_of(self.well) or {}
        if rec.get("verdict") == "wrong" and rec.get("peaks"):
            peaks = rec["peaks"]
            fixed = {int(k): v for k, v in (rec.get("fixed_roles") or [])}
        else:
            peaks = [p for p in self.result().get("peaks", []) if not p.get("artefact")]
            fixed = {}
        scans = []
        for p in peaks:
            x = int(p["scan"])
            if x in scans:
                continue
            scans.append(x)
            if not self.gen2 or x in fixed:
                continue
            if p.get("vid") is not None:                       # a listed variant
                fixed[x] = f"V{p['vid']}:{p.get('variant', 'homo')}"
            elif p.get("variant_said") and p.get("variant"):
                fixed[x] = -2 if p["variant"] == "homo" else -3
            elif isinstance(p.get("species"), int) and p["species"] >= 0:
                fixed[x] = p["species"]
        return scans, {k: v for k, v in fixed.items() if k in scans}

    def start_correcting(self, keep=False, remove=False):
        """Correct the well's peaks: from none (Wrong), or, with *keep*,
        from its peaks as they stand (Add / edit peaks): add the ones
        missing, right-click to rename or remove, and Done saves them."""
        if self.correcting or self.run is None:
            return
        self.correcting = True
        self.removing = bool(remove)
        self._removed = []
        self.clicks, self.fixed, self._named = [], {}, None
        if keep:
            self.clicks, self.fixed = self._current_peaks()
        self.btn_review.pack_forget()
        self.btn_correct.pack(side=tk.LEFT)
        if remove:
            self.set_removing(True)
            self._draw_trace()
            self._write_info()
            return
        self.mode_lbl.config(text=(
            "The well's peaks are in: click to add one (or drag across it), right-click a peak to "
            "rename or remove it — Enter when done, ⌫ undo, Esc cancels.") if keep else (
            "Click the correct peaks (wild type and any others) on either "
            "panel — Enter when done, ⌫ undo, right-click a peak to name or remove it, Esc cancels."))
        self._draw_trace()
        self._write_info()

    REMOVE_REACH = 15        # scans: a removing click takes the nearest peak this close

    def set_removing(self, on):
        """In correction mode: left clicks remove the nearest peak (True)
        or add one (False)."""
        if not self.correcting:
            return
        self.removing = bool(on)
        self.mode_lbl.config(text=(
            "Removing: click a peak to take it out (A: add peaks instead) — Enter when done, "
            "⌫ undo, Esc cancels.") if on else (
            "Adding: click (or drag across) a peak to add it, right-click to rename or remove "
            "(R: remove peaks instead) — Enter when done, ⌫ undo, Esc cancels."))

    def _leave_correcting(self):
        if self.correcting:
            self.correcting = False
            self.btn_correct.pack_forget()
            self.btn_review.pack(side=tk.LEFT)
            self.mode_lbl.config(text="")

    def cancel_correcting(self):
        self._leave_correcting()
        self._draw_trace()
        self._write_info()

    def undo_click(self):
        if self.correcting and getattr(self, "removing", False) and getattr(self, "_removed", None):
            x, role = self._removed.pop()          # put the last removed peak back
            self.clicks.append(x)
            if role is not None:
                self.fixed[x] = role
            self._refresh_correction()
            return
        if self.correcting and self.clicks:
            self.fixed.pop(self.clicks.pop(), None)
            self._named = None
            self._draw_trace()
            self._write_info()

    def finish_correcting(self):
        if not self.correcting:
            return
        if not self.clicks:
            if not messagebox.askyesno("CTCE review", "No peaks clicked. Save this well as having "
                                       "no peaks (no product)?", parent=self):
                return
            self._leave_correcting()
            self.verdict("bad_pcr")
            return
        peaks = self._clicked_peaks()
        self._last_fixed = dict(self.fixed)
        self._leave_correcting()
        self.verdict("wrong", peaks=peaks)

    def _plot_click(self, ev):
        if not self.correcting or ev.inaxes not in (self.ax_full, self.ax_zoom) or ev.xdata is None:
            return
        tb = getattr(self.canvas, "toolbar", None)
        if tb is not None and getattr(tb, "mode", ""):
            return
        t = self.result()["_trace"]
        if ev.button == 3:
            if self.clicks:
                k = int(np.argmin([abs(s - ev.xdata) for s in self.clicks]))
                g = getattr(ev, "guiEvent", None)
                self._role_menu(self.clicks[k], g)
            return
        if ev.button == 1:                # a click, or the start of a drag: see _plot_release
            self._press = (ev.inaxes, float(ev.xdata))

    DRAG_MIN = 4                          # scans: a press moved this far is a drag

    def _plot_release(self, ev):
        """Left button up: a click marks the peak at the pointer (its apex
        nearby); a drag across a span marks the tallest point in the span --
        for a peak that a click would snap away from."""
        press, self._press = getattr(self, "_press", None), None
        if press is None or not self.correcting or ev.button != 1:
            return
        ax, x0 = press
        x1 = float(ev.xdata) if ev.inaxes is ax and ev.xdata is not None else x0
        if getattr(self, "removing", False):
            if self.clicks:
                k = int(np.argmin([abs(c - x0) for c in self.clicks]))
                if abs(self.clicks[k] - x0) <= self.REMOVE_REACH:
                    self._removed = getattr(self, "_removed", []) + [(self.clicks[k], self.fixed.get(self.clicks[k]))]
                    self.remove_click(self.clicks[k])
            return
        t = self.result()["_trace"]
        ys = t["ys"]
        if abs(x1 - x0) >= self.DRAG_MIN:
            lo, hi = sorted((int(round(x0)), int(round(x1))))
            lo, hi = max(lo, 0), min(hi, len(ys) - 1)
            s = lo + int(np.argmax(ys[lo:hi + 1]))
        else:
            s = G.snap(ys, int(round(x0))) if self.gen2 else E.snap(t, int(round(x0)))
        if s not in self.clicks:
            self.clicks.append(s)
        self._refresh_correction()

    def _refresh_correction(self):
        self._named = None
        self._draw_trace()
        self._write_info()

    def set_role(self, scan, role):
        """The operator names a clicked peak (None: let the fit decide)."""
        if role is None:
            self.fixed.pop(scan, None)
        else:
            for k in [k for k, v in self.fixed.items() if v == role and k != scan
                      and not (self.gen2 and (role in (-1, -2, -3) or isinstance(role, str)))]:
                del self.fixed[k]                 # one peak per role
            self.fixed[scan] = role
        self._refresh_correction()

    def remove_click(self, scan):
        if scan in self.clicks:
            self.clicks.remove(scan)
            self.fixed.pop(scan, None)
            self._refresh_correction()

    def _role_menu(self, scan, gui_event=None):
        menu = tk.Menu(self, tearoff=0)
        cur = self.fixed.get(scan)
        menu.add_command(label=f"Peak at scan {scan}", state="disabled")
        menu.add_separator()
        if self.gen2:
            menu.add_command(label=("✓ " if cur is None else "   ") + "Nearest band decides",
                             command=lambda: self.set_role(scan, None))
            for k, sp in enumerate(self.plate[self.run].species):
                menu.add_command(label=("✓ " if cur == k else "   ") + G.species_label(sp),
                                 command=lambda r=k: self.set_role(scan, r))
            menu.add_command(label=("✓ " if cur == -1 else "   ") + "novel (not in the standard)",
                             command=lambda: self.set_role(scan, -1))
            menu.add_command(label=("✓ " if cur == -2 else "   ") + "other variant: homoduplex",
                             command=lambda: self.set_role(scan, -2))
            menu.add_command(label=("✓ " if cur == -3 else "   ") + "other variant: heteroduplex",
                             command=lambda: self.set_role(scan, -3))
            self._variant_menu(menu, scan, cur)
        else:
            menu.add_command(label=("✓ " if cur is None else "   ") + "Let mass action decide",
                             command=lambda: self.set_role(scan, None))
            for role in D.all_roles(2):
                d, st = D.parse_role(role)
                name = D.label(dict(duplex=d, strand=st), multi=True)
                menu.add_command(label=("✓ " if cur == role else "   ") + name,
                                 command=lambda r=role: self.set_role(scan, r))
        menu.add_separator()
        menu.add_command(label="Remove this peak", command=lambda: self.remove_click(scan))
        x = getattr(gui_event, "x_root", None) or self.winfo_pointerx()
        y = getattr(gui_event, "y_root", None) or self.winfo_pointery()
        try:
            menu.tk_popup(x, y)
        finally:
            menu.grab_release()

    def _variant_menu(self, menu, scan, cur):
        """The fragment's variant list (ctce_variants): name a peak as a
        numbered variant's homoduplex or heteroduplex, start a new one, or
        keep the variants the engine found on this plate."""
        import ctce_pattern as P
        import ctce_variants as V
        pm = self.plate.get(self.run)
        if getattr(pm, "mode", "") != "pattern" or not getattr(pm, "run", None):
            return
        ruler = V.ruler_of(pm)
        n_std = len(getattr(pm, "homs", [0, 1]))
        menu.add_separator()
        frag = V.fragment_of(pm.run)
        menu.add_command(label=f"Variants of {frag}:", state="disabled")
        for v in V.variants(pm.run, ruler):
            for role, word in (("homo", "homoduplex"), ("hetero", "heteroduplex")):
                key = f"V{v['id']}:{role}"
                menu.add_command(label=("✓ " if cur == key else "   ") + f"V{v['id']}: {word}",
                                 command=lambda k=key: self._name_variant(scan, k))
        nid = V.next_id(pm.run, n_std)
        menu.add_command(label=f"   new variant V{nid}: homoduplex",
                         command=lambda: self._name_variant(scan, None))
        found = getattr(pm, "found_variants", None) or []
        if found:
            menu.add_command(label="   keep the variants found on this plate: " +
                             ", ".join(f"V{v['id']}?" for v in found), command=self._keep_found)

    def _peak_r(self, scan):
        """A peak's place on the standard's ruler (0 first band, 1 last)."""
        pm = self.plate[self.run]
        q = G.peaks_from_scans(pm, self.result()["_trace"], [scan])
        return q[0].get("r") if q else None

    def _name_variant(self, scan, key):
        """Name a peak as a variant of the fragment (key "V4:homo"), or start
        a new variant with it as the homoduplex (key None); the list is
        saved for the fragment and the run's wells are read again."""
        import ctce_pattern as P
        import ctce_variants as V
        pm = self.plate[self.run]
        r = self._peak_r(scan)
        if r is None:
            return
        ruler, n_std = V.ruler_of(pm), len(getattr(pm, "homs", [0, 1]))
        if key is None:
            vid = V.add(pm.run, ruler, n_std, hom_r=r, wells=[self.well])
            key = f"V{vid}:homo"
        else:
            vid, role = int(key.split(":")[0][1:]), key.split(":")[1]
            V.add(pm.run, ruler, n_std, hom_r=r if role == "homo" else None,
                  het_r=[r] if role == "hetero" else [], wells=[self.well], vid=vid)
        self._rescore_pattern()
        self.set_role(scan, key)

    def _keep_found(self):
        import ctce_variants as V
        pm = self.plate[self.run]
        ruler, n_std = V.ruler_of(pm), len(getattr(pm, "homs", [0, 1]))
        for v in getattr(pm, "found_variants", None) or []:
            V.add(pm.run, ruler, n_std, hom_r=v["hom_r"], het_r=v["het_r"], source="engine",
                  wells=v["wells"])
        self._rescore_pattern()
        self._refresh_correction()

    def _rescore_pattern(self):
        import ctce_pattern as P
        pm = self.plate[self.run]
        self.scored[self.run] = P.well_results(pm._T, pm, pm._pattern)

    def _map_click(self, ev):
        if self.correcting or self.run is None:
            return
        dx, dy, x0, y0, _r = textsize.well_grid()
        j = round((ev.x - x0) / dx)
        i = round((ev.y - y0) / dy)
        if 0 <= i < 8 and 0 <= j < 12:
            w = f"{'ABCDEFGH'[i]}{j + 1:02d}"
            if w in self.scored[self.run]:
                self.show(w)

    # ------------------------------------------------------------- view
    def zoom_height(self, factor):
        """Lower panel: show 0..(pct x factor) % of the main peak."""
        self.zoom_pct = float(np.clip(self.zoom_pct * factor, 0.5, 120.0))
        self.zoom_pct = float(f"{self.zoom_pct:.2g}")
        self._draw_trace()

    def zoom_time(self, factor, center=None):
        """Both panels: show *factor* times as many scans, around *center*
        (a scan; the middle of the view by default)."""
        m = self._anchor()
        a, b = self.x_off
        c = (center - m) if center is not None else (a + b) / 2
        half = max(15.0, (b - a) / 2 * factor)
        half = min(half, 2500.0)
        self.x_off = [c - half, c + half]
        self._draw_trace()

    def reset_view(self):
        self.x_off = list(X_VIEW)
        self.zoom_pct = ZOOM_PCT
        self._draw_trace()

    def _scroll(self, ev):
        if ev.inaxes not in (self.ax_full, self.ax_zoom):
            return
        up = ev.button == "up" or getattr(ev, "step", 0) > 0
        if "shift" in (ev.key or "") or "control" in (ev.key or ""):
            self.zoom_height(1 / 1.3 if up else 1.3)
        elif ev.xdata is not None:
            self.zoom_time(1 / 1.25 if up else 1.25, center=ev.xdata)

    def _key(self, ev):
        if self.focus_get() is self.note:
            if ev.keysym in ("Return", "KP_Enter", "Escape"):
                self.focus_set()
            return
        k = ev.keysym
        if k in ("plus", "KP_Add", "equal"):
            self.zoom_height(1 / 1.5)
            return
        if k in ("minus", "KP_Subtract"):
            self.zoom_height(1.5)
            return
        if k in ("0", "KP_0"):
            self.reset_view()
            return
        if self.correcting:
            if k in ("Return", "KP_Enter"):
                self.finish_correcting()
            elif k == "BackSpace":
                self.undo_click()
            elif k == "Escape":
                self.cancel_correcting()
            elif k in ("a", "A"):
                self.set_removing(False)
            elif k in ("r", "R"):
                self.set_removing(True)
            return
        if k in ("Return", "KP_Enter"):
            self.verdict("correct")
        elif k in ("w", "W"):
            self.start_correcting()
        elif k in ("a", "A"):
            self.start_correcting(keep=True)
        elif k in ("r", "R"):
            self.start_correcting(keep=True, remove=True)
        elif k in ("b", "B"):
            self.verdict("bad_pcr")
        elif k in ("u", "U"):
            self.verdict("unsure")
        elif k in ("d", "D"):
            self.next_disagreement()
        elif k in ("Right", "Down", "Next"):
            self.step(1)
        elif k in ("Left", "Up", "Prior"):
            self.step(-1)

    # ------------------------------------------------------------- scorer's calls
    def refs(self, run=None) -> Dict[str, Dict[str, str]]:
        """{well: key row} of the chosen scorer's calls for this run."""
        return RC.for_run(self.key, run or self.run or "")

    def choose_key(self):
        """Scorer's calls…: a key CSV (see reference_calls) shown beside the engine."""
        path = filedialog.askopenfilename(parent=self, title="A scorer's calls (answer key CSV)",
                                          filetypes=[("CSV", "*.csv"), ("All files", "*")],
                                          initialdir=str(Path(self.key["path"]).parent) if self.key else None)
        if not path:
            return
        try:
            key = RC.load(path)
        except Exception as exc:                          # noqa: BLE001
            messagebox.showerror("CTCE review", f"Could not read the key:\n{exc}", parent=self)
            return
        self.key = key
        prefs = mark_library.load_prefs()
        prefs["reference_key"] = str(path)
        mark_library.save_prefs(prefs)
        if self.run and not self.refs():
            frag, plate = RC.run_ident(self.run)
            messagebox.showinfo("CTCE review", f"The key has no calls for {self.run}"
                                f" (fragment {frag or '?'}{', plate ' + plate if plate else ''}).", parent=self)
        if self.well:
            self.show(self.well)

    def _write_reference(self, T, r):
        refs = self.refs()
        ref = refs.get(self.well)
        if not refs:
            return
        if not ref:
            T.insert(tk.END, "Scorer: no call for this well\n", "note")
            return
        a = RC.agrees(r["call"], ref.get("code", ""))
        sid = (ref.get("sample_id") or "").strip()
        T.insert(tk.END, f"Scorer: {RC.text(ref.get('code', '')).upper()}"
                         f"{'   sample ' + sid if sid else ''}"
                         f"{'   — differs' if a is False else '   — agrees' if a else ''}\n",
                 "warn" if a is False else "you" if a else None)
        extra = "; ".join(v for v in (ref.get("raw_mark", ""), ref.get("note", "")) if v)
        if extra:
            T.insert(tk.END, f"   {extra[:160]}\n", "note")
        dup = RC.duplicate_of(refs, self.well)
        if dup:
            rd = self.scored.get(self.run, {}).get(dup) or {}
            T.insert(tk.END, f"Duplicate {refs[dup].get('sample_id', '').strip()} in {dup}: "
                             f"engine {rd.get('call', '?')}, scorer {RC.text(refs[dup].get('code', ''))}\n",
                     "note")

    def next_disagreement(self):
        """Move to the next well where the engine and the scorer differ."""
        res, refs = self.scored.get(self.run, {}), self.refs()
        wells = [w for w in E.WELLS if w in res]
        if not wells or not refs:
            return
        i = wells.index(self.well) if self.well in wells else -1
        for w in wells[i + 1:] + wells[:i + 1]:
            if w in refs and RC.agrees(res[w]["call"], refs[w].get("code", "")) is False:
                self.show(w)
                return
        self.progress.config(text="No well where the scorer differs.")

    # ------------------------------------------------------------- table
    def _current_warning(self, well) -> str:
        """The optics card's bad-current flag for this well, if any."""
        cur = (self.optics.get(self.run) or {}).get("current") or {}
        if well in (cur.get("bad") or []):
            import current_qc as CQ
            return CQ.well_warning(cur["wells"][well])
        return ""

    def table_rows(self):
        rows = []
        refs = self.refs()
        for w, r in self.scored.get(self.run, {}).items():
            rec = self.review_of(w) or {}
            final = rec.get("peaks") if rec.get("verdict") == "wrong" else r["peaks"]
            row = dict(run=self.run, well=w, engine=r["engine"], engine_call=r["call"],
                       p_mutant=None if r["p_mutant"] is None else round(r["p_mutant"], 3),
                       engine_fraction=None if r["fraction"] is None else round(r["fraction"], 4),
                       verdict=rec.get("verdict", ""), note=rec.get("note", ""))
            wrong = rec.get("verdict") == "wrong"
            fr = (rec.get("fractions") if wrong else
                  {} if rec.get("verdict") == "bad_pcr" else r.get("fractions")) or {}
            row["fraction"] = round(sum(fr.values()), 4) if fr or rec.get("verdict") == "bad_pcr" else ""
            row["fraction_A"] = round(fr["A"], 4) if "A" in fr else ""
            row["fraction_B"] = round(fr["B"], 4) if "B" in fr else ""
            if self.gen2:                   # one mutant fraction, no A/B split
                tot = (rec.get("fraction") if wrong else
                       0.0 if rec.get("verdict") == "bad_pcr" else r.get("fraction"))
                row["fraction"] = "" if tot is None else round(tot, 4)
                del row["fraction_A"], row["fraction_B"]
                names = [G.species_label(sp) for sp in self.plate[self.run].species]
                for nm in names:
                    q = next((p for p in (final or []) if p.get("role") == nm), None)
                    key = nm.replace(" ", "_").replace("+", "p").replace("-", "m")
                    row[f"{key}_scan"] = q["scan"] if q else ""
                    row[f"{key}_area"] = round(q["area"]) if q else ""
                extra = [p["role"] for p in (final or []) if p.get("role") not in names]
                row["other_peaks"] = "; ".join(f"{n}@{p['scan']}" for n, p in zip(
                    extra, [p for p in (final or []) if p.get("role") not in names]))
            else:
                for role in D.all_roles(2):
                    q = next((p for p in (final or []) if p.get("role") == role), None)
                    key = role.replace("/", "_").replace(":", "_")
                    row[f"{key}_scan"] = q["scan"] if q else ""
                    row[f"{key}_area"] = round(q["area"]) if q else ""
            ref = refs.get(w)
            if refs:
                a = RC.agrees(r["call"], ref.get("code", "")) if ref else None
                row.update(scorer_code=ref.get("code", "") if ref else "",
                           scorer_sample=ref.get("sample_id", "") if ref else "",
                           scorer_agrees="" if a is None else "yes" if a else "no")
            cw = self._current_warning(w)
            row["bad_current"] = "yes" if cw else ""
            row["warnings"] = "; ".join(([cw] if cw else []) + list(r["warnings"]))
            rows.append(row)
        return rows

    def save_table(self):
        if not self.run:
            return
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".csv",
                                            initialfile=f"{self.run}_ctce_review.csv",
                                            filetypes=[("CSV", "*.csv")])
        if not path:
            return
        rows = self.table_rows()
        with open(path, "w", newline="", encoding="utf-8-sig") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        self.progress.config(text=f"Saved {len(rows)} wells to {Path(path).name}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    root = tk.Tk()
    root.withdraw()
    textsize.apply(root, textsize.saved_size())
    runs = [Path(a) for a in argv]
    if not runs:
        d = filedialog.askdirectory(title="Run folder to review")
        if not d:
            return
        runs = run_folders(d)
    else:
        runs = [r for a in runs for r in run_folders(a)]
    if not runs:
        print("No run folders (with .rsd wells) there.")
        return
    win = ReviewWindow(root, runs)
    win.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()


if __name__ == "__main__":
    main()
