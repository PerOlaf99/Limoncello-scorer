"""Was this run continued after a stop?

When the SCSI link between the PC and the MegaBACE 1000 drops, the run
stops; started again, it is not re-injected, so DNA already part-way down
the capillary reaches the detector early.  A fresh run begins with a quiet
stretch while the shortest fragments (primer) travel the capillary; in a
continued run that stretch is short or missing.

first_signal() measures when DNA first shows on the plate; check() compares
it with what fresh runs at the same run voltage show (travel time scales as
1 / voltage).
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np

SKIP = 100            # scans at the start: the start-up spike
NOISE_K = 20          # signal: over NOISE_K x the trace's scan-to-scan noise ...
MIN_RISE = 300        # ... and over this many counts
HOLD = 5              # ... for this many scans in a row
# fresh runs: first DNA x run voltage (scans x kV).  117 fresh runs (Rev3L 2011, OY,
# testis, N170, T231, Liver13) at 9-10 kV: first DNA at 1560-2520 scans, 1650-1950 typical
FRESH_SCAN_KV = 9 * 1700
EARLY = 0.6           # under 60 % of that (lowest fresh run: 96 %): a continued run.  A stop
                      # in the first ~40 % of the quiet stretch cannot be told apart
N_WELLS = 24


def _first(y: np.ndarray) -> Optional[int]:
    z = y[SKIP:] - np.median(y[SKIP:])
    noise = float(np.median(np.abs(np.diff(z)))) + 1.0
    over = z > max(NOISE_K * noise, MIN_RISE)
    run = np.convolve(over.astype(int), np.ones(HOLD, int), "valid") == HOLD
    i = np.nonzero(run)[0]
    return int(i[0]) + SKIP if len(i) else None


def first_signal(folder, n_wells: int = N_WELLS) -> Dict[str, Any]:
    """{scan, wells, voltage}: the median first-DNA scan over the plate's
    wells (all channels summed, baseline-corrected) and the run voltage, kV."""
    import ctce_engine as E
    import analyzer_core as ac
    folder = Path(folder)
    paths = [folder / f"{w}.rsd" for w in E.WELLS if (folder / f"{w}.rsd").exists()]
    step = max(1, len(paths) // n_wells)
    firsts, volt = [], None
    for p in paths[::step][:n_wells]:
        t = E.load_trace_arrays(p)
        if t is None:
            continue
        f = _first(t["A"].sum(axis=1))
        if f is not None:
            firsts.append(f)
        if volt is None:
            try:
                volt = float(ac.load_trace(p).run_params.get("Run Voltage") or 0) or None
            except Exception:                                   # noqa: BLE001
                volt = None
    return dict(scan=int(np.median(firsts)) if firsts else None, wells=len(firsts), voltage=volt)


def check(folder=None, measured: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """{restart, scan, expected, voltage, note}."""
    m = measured or first_signal(folder)
    v = m.get("voltage") or 9.0
    expected = FRESH_SCAN_KV / v
    scan = m.get("scan")
    restart = scan is not None and scan < EARLY * expected
    note = ""
    if restart:
        note = (f"peaks elute unusually early (first DNA at scan ~{scan}; fresh runs at {v:g} kV "
                f"start near {expected:.0f}): probably a run continued after a stop, e.g. the "
                f"SCSI link to the MegaBACE dropped. Elution times are not comparable with "
                f"other runs")
    return dict(restart=bool(restart), scan=scan, expected=round(expected), voltage=v, note=note)
