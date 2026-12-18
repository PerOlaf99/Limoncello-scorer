"""One text size for every window (View > Text size, Ctrl+= / Ctrl+- / Ctrl+0).

``apply(root, size)`` sets Tk's own named fonts and ours to one size:

=============  =================  =========================================
LimBold        size, bold         pane titles, headings in text
LimSmall       size - 1           legends, plate-map labels
LimSmallBold   size - 1, bold     plate-map row letters and calls
LimLargeBold   size + 1, bold     mode lines
LimH2          size + 3, bold     section headings in review windows
LimH1          size + 5, bold     manual headings
LimTitle       size + 7, bold     manual title
=============  =================  =========================================

No window text goes below ``MIN``.  Plot text goes through ``pt()``, which
scales it by size / DEFAULT, so at the default size plots look as before and
12 stacked graphs still fit.
"""
from __future__ import annotations

import tkinter as tk
import tkinter.font as tkfont
from tkinter import ttk

DEFAULT = 10
MIN = 9
MAX = 18
SIZES = (9, 10, 11, 12, 13, 14, 16, 18)

_scale = 1.0


def pt(size: float) -> float:
    """A plot (matplotlib) font size at the current text size."""
    return round(size * _scale, 1)


def clamp(size) -> int:
    try:
        size = int(size)
    except (TypeError, ValueError):
        size = DEFAULT
    return max(MIN, min(MAX, size))


def saved_size() -> int:
    """The size remembered in the prefs (View > Text size)."""
    try:
        import mark_library
        return clamp(mark_library.load_prefs().get("view", {}).get("text_size", DEFAULT))
    except Exception:                                      # noqa: BLE001
        return DEFAULT


def step(current: int, direction: int) -> int:
    """The next size up (+1) or down (-1) in SIZES; 0 is the default."""
    if direction == 0:
        return DEFAULT
    if direction > 0:
        return next((z for z in SIZES if z > current), MAX)
    return next((z for z in reversed(SIZES) if z < current), MIN)


def apply(root: tk.Misc, size) -> int:
    """Set every named font of ``root``'s Tk to ``size`` (clamped); returns it."""
    global _scale
    size = clamp(size)
    small = max(MIN, size - 1)
    for name in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont",
                 "TkCaptionFont", "TkIconFont", "TkFixedFont"):
        try:
            tkfont.nametofont(name, root=root).configure(size=size)
        except tk.TclError:
            pass
    for name in ("TkTooltipFont", "TkSmallCaptionFont"):
        try:
            tkfont.nametofont(name, root=root).configure(size=small)
        except tk.TclError:
            pass
    family = tkfont.nametofont("TkDefaultFont", root=root).actual("family")
    have = set(root.tk.splitlist(root.tk.call("font", "names")))
    for name, sz, weight in (("LimBold", size, "bold"),
                             ("LimSmall", small, "normal"),
                             ("LimSmallBold", small, "bold"),
                             ("LimLargeBold", size + 1, "bold"),
                             ("LimH2", size + 3, "bold"),
                             ("LimH1", size + 5, "bold"),
                             ("LimTitle", size + 7, "bold")):
        # straight to Tk's font table: lives as long as this Tk, no Python
        # object that could delete it or outlive it
        root.tk.call("font", "configure" if name in have else "create", name,
                     "-family", family, "-size", sz, "-weight", weight)
    line = tkfont.nametofont("TkDefaultFont", root=root).metrics("linespace")
    style = ttk.Style(root)
    style.configure("Treeview", rowheight=max(20, line + 4))
    style.configure("TLabelframe.Label", font="LimBold")
    _scale = size / DEFAULT
    return size


def grow(value: float) -> int:
    """A pixel size that grows with the text above the default size (never
    shrinks), for drawings that hold text, such as the review plate maps."""
    return int(round(value * max(1.0, _scale)))


def well_grid():
    """(dx, dy, x0, y0, r) of the 8 x 12 well map in the review windows."""
    return grow(25), grow(26), grow(26), grow(22), grow(9)
