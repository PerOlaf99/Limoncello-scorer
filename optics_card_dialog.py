"""The optics card window: what the data says about a run's optics, and the
operator's confirmations (see :mod:`optics_card`)."""

from __future__ import annotations

import tkinter as tk
from pathlib import Path
from tkinter import messagebox, scrolledtext, ttk
from typing import Callable, Optional

import optics_card as OC

_KEEP = "(as measured)"


def show(parent, folder, on_change: Optional[Callable[[dict], None]] = None):
    """Open the card of run *folder*.  *on_change(card)* runs after a save or a
    re-measure."""
    folder = Path(folder)
    try:
        card = OC.load(folder)
    except Exception as exc:                               # noqa: BLE001
        messagebox.showerror("Optics card", f"{folder.name}:\n{exc}", parent=parent)
        return None
    win = tk.Toplevel(parent)
    win.title(f"Optics card — {folder.name}")
    win.geometry("760x620")
    win.transient(parent)

    txt = scrolledtext.ScrolledText(win, wrap=tk.WORD, height=24, font="TkFixedFont")
    txt.pack(fill=tk.BOTH, expand=True, padx=8, pady=(8, 4))

    form = ttk.LabelFrame(win, text="Confirm what you know (overrides the measurement)", padding=8)
    form.pack(fill=tk.X, padx=8)
    conf = card.get("confirmed") or {}
    vars_ = {}

    def combo(row, label, field, values):
        ttk.Label(form, text=label).grid(row=row, column=0, sticky="w", padx=(0, 8), pady=2)
        v = tk.StringVar(value=str(conf.get(field, _KEEP)))
        ttk.Combobox(form, textvariable=v, values=(_KEEP,) + tuple(values), width=34).grid(
            row=row, column=1, sticky="w", pady=2)
        vars_[field] = v

    combo(0, "Laser use", "laser", OC.LASER_CHOICES)
    combo(1, "Filter group name", "filter_group", ())
    combo(2, "Internal standard channel", "standard_channel", ("3", "4", "none"))
    combo(3, "Internal standard dye", "standard_dye", OC.DYE_CHOICES)
    combo(4, "Ladder", "ladder", ("ET-ROX in Ch1", "none", "a dye in Ch1"))
    ttk.Label(form, foreground="#5b616b", wraplength=700, justify=tk.LEFT, text=(
        "A filter group name is given to the whole group of runs that measure alike, "
        "so name it only when you know which filters and beamsplitters were in. "
        "Leave a field at “(as measured)” to keep the data's answer.")).grid(
        row=5, column=0, columnspan=2, sticky="w", pady=(6, 0))

    def fill():
        txt.configure(state="normal")
        txt.delete("1.0", tk.END)
        txt.insert("1.0", "\n".join(OC.lines(card)))
        txt.configure(state="disabled")

    def save():
        nonlocal card
        fields = {}
        for k, v in vars_.items():
            val = v.get().strip()
            if val == _KEEP:
                val = None
            elif k == "standard_channel" and val.isdigit():
                val = int(val)
            fields[k] = val
        card = OC.confirm(card, **fields)
        fill()
        if on_change:
            on_change(card)

    def remeasure():
        nonlocal card
        win.config(cursor="watch")
        win.update_idletasks()
        try:
            card = OC.load(folder, recompute=True)
        finally:
            win.config(cursor="")
        fill()
        if on_change:
            on_change(card)

    bar = ttk.Frame(win, padding=8)
    bar.pack(fill=tk.X)
    ttk.Button(bar, text="Save confirmations", command=save).pack(side=tk.LEFT)
    ttk.Button(bar, text="Measure again", command=remeasure).pack(side=tk.LEFT, padx=6)
    ttk.Button(bar, text="Close", command=win.destroy).pack(side=tk.RIGHT)
    fill()
    return win
