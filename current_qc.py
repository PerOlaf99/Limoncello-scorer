"""Capillaries with bad current.

Each RSD carries the run current of its capillary, scan by scan.  A
capillary whose current falls well below the plate's (a bubble, a blocked
or drying capillary) runs slower or unevenly: its peaks sit off the
others', and its trace cannot be compared with its neighbours'.  On the
Rev3L 2011 pools some runs had 12-24 such capillaries, and the same ones
(D04, A05, C03, C04, E03, ...) failed run after run.

measure() compares each well's current with the plate's median current
over the separation, scan by scan, and flags a capillary that is dead,
drops below its own level or spikes.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict

import numpy as np

START = 300           # scans: past the injection and start-up
END = 4000            # ... to past the product
SMOOTH = 25           # scans: the running mean a spike is measured against
DEAD = 0.5            # typical current under this x the plate's: a dead capillary
DROP = 0.8            # smoothed current falling under this x its own start (vs the plate)
SPIKE = 0.10          # a jump of this x the plate's current off its own smoothed curve ...
SPIKES = 5            # ... this many times: spiking / unstable current
REF = 300             # scans at the start of the window that set a capillary's own level
# Everything is measured relative to the plate's median current scan by scan, so the
# current pattern every capillary shares -- the CTCE temperature cycling, the gradient --
# cancels; a capillary that is steadily a little low (a higher-resistance capillary)
# is not flagged, only one that dies, drops or spikes.


def _currents(folder) -> Dict[str, np.ndarray]:
    import analyzer_core as ac
    import ctce_engine as E
    out = {}
    for w in E.WELLS:
        p = Path(folder) / f"{w}.rsd"
        if not p.exists():
            continue
        try:
            c = np.asarray(ac.load_trace(p).current, float)
        except Exception:                                       # noqa: BLE001
            continue
        if c.size > START + 50:
            out[w] = c[:-1]           # the last value is not a current
    return out


def assess(C: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """{plate, wells: {well: {worst, level, kinds}}, bad: [wells]} from currents per well."""
    if len(C) < 8:
        return dict(plate=None, wells={}, bad=[])
    n = min(len(c) for c in C.values())
    lo, hi = START, min(n, END)
    if hi - lo < REF + SMOOTH:
        return dict(plate=None, wells={}, bad=[])
    med = np.maximum(np.median(np.array([c[lo:hi] for c in C.values()]), 0), 1.0)
    k = np.ones(SMOOTH) / SMOOTH
    wells = {}
    for w, c in C.items():
        r = c[lo:hi] / med
        sm = np.convolve(r, k, "same")
        core = slice(SMOOTH, len(r) - SMOOTH)                 # where the running mean is whole
        level = float(np.median(r))
        own = float(np.median(r[:REF]))
        worst = float(sm[core].min())
        jumps = np.abs(r[core] - sm[core]) > SPIKE
        n_spikes = int(np.sum(jumps[1:] & ~jumps[:-1]))      # separate excursions
        kinds = []
        if level < DEAD:
            kinds.append("dead")
        elif worst < DROP * own:
            kinds.append("drop")
        if n_spikes >= SPIKES and "dead" not in kinds:
            kinds.append("spikes")
        wells[w] = dict(worst=round(worst, 3), level=round(level, 3), own=round(own, 3),
                        spikes=n_spikes, kinds=kinds)
    bad = sorted(w for w, q in wells.items() if q["kinds"])
    return dict(plate=round(float(np.median(med)), 1), wells=wells, bad=bad)


def measure(folder) -> Dict[str, Any]:
    return assess(_currents(folder))


KIND_TEXT = {"dead": "almost no current", "drop": "current drops", "spikes": "current spikes"}


def well_warning(q: Dict[str, Any]) -> str:
    what = " and ".join(KIND_TEXT[k] for k in q["kinds"])
    return (f"bad current in this capillary: {what} (down to {100 * q['worst']:.0f} % of the "
            f"plate's; {q['spikes']} spikes) -- its peaks may sit off the others'")


def run_warning(cur: Dict[str, Any]) -> str:
    bad = cur.get("bad") or []
    if not bad:
        return ""
    return (f"{len(bad)} capillar{'y' if len(bad) == 1 else 'ies'} with bad current "
            f"(dead, dropping or spiking against the plate's): {' '.join(bad)}")
