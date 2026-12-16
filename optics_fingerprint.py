"""Measure a run's real optics from its data: the spectral bleed matrix.

The filter and beamsplitter names in a run file are what the run settings
assumed; the physical filters are changed by hand (or not), and Per has also
tested his own combinations, tuned for FAM in Ch2 and an internal standard in
Ch3 or Ch4.  So the optics are measured here, not read.

For every physical channel j, the scans where j is the strongest channel and
carries at least 30 % of its own (unsaturated) maximum are taken from a
sample of wells.  At each scan the other channels' heights are divided by
channel j's.  A pure dye's bleed is the *lower envelope* of those ratios:
another dye at the same scan (an internal standard, a ladder) only ever adds
to a channel, so the 10th percentile per well is used, and the median over
wells; the spread over wells (IQR) says how firm the number is.  A tested
alternative -- ratios at peak apexes -- was pulled up by internal-standard
peaks sitting next to sample peaks.

``matrix[j][k]`` (1-based channels, as a dict "j>k") is channel k's height
per unit of channel j at a peak of the dye read in channel j.  Row 2 is FAM,
our sample: its bleed into Ch1, Ch3 and Ch4 is the fingerprint of the
filters and beamsplitters that were really installed.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

SAT = 60000
LOW_Q = 10            # percentile of a well's ratios taken as the pure dye's bleed
MIN_WELLS = 5         # fewer wells with signal in a channel: its row is not measured
WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]


def _channels(doc) -> Optional[np.ndarray]:
    ch = getattr(doc, "channels", None)
    if ch is None or np.ndim(ch) != 2 or np.shape(ch)[1] < 4:
        return None
    return np.asarray(ch, float)[:, :4]


def well_envelope(C: np.ndarray, j: int, frac: float = 0.3,
                  min_height: float = 1000.0, q: float = LOW_Q) -> Optional[List[float]]:
    """Lower-envelope bleed of channel *j* (0-based) into each channel in one
    well's raw channels *C* (scans x 4); None when *j* has too little signal."""
    import analyzer_core as ac
    B = np.column_stack([C[:, c] - ac.background_baseline(C[:, c], 101) for c in range(4)])
    ok = C.max(axis=1) < SAT
    y = B[:, j]
    if not ok.any():
        return None
    sel = ok & (y >= frac * y[ok].max()) & (y >= min_height) & (np.argmax(B, axis=1) == j)
    if sel.sum() < 5:
        return None
    return [float(np.percentile(B[sel, k] / y[sel], q)) if k != j else 1.0 for k in range(4)]


def fingerprint_run(folder, n_wells: int = 32, start: int = 0) -> Dict[str, Any]:
    """The run's measured bleed matrix.  Keys: "j>k" -> median ratio over
    wells (None if fewer than MIN_WELLS wells had signal in j), "j>k_iqr"
    -> its spread over wells, "n_j" -> wells measured for row j."""
    import analyzer_core as ac
    folder = Path(folder)
    files = [folder / f"{w}.rsd" for w in WELLS if (folder / f"{w}.rsd").exists()]
    if len(files) > n_wells:
        files = files[::max(1, len(files) // n_wells)][:n_wells]
    rows: Dict[int, List[List[float]]] = {j: [] for j in range(4)}
    for f in files:
        try:
            C = _channels(ac.load_trace(f))
        except Exception:                                  # noqa: BLE001
            C = None
        if C is None:
            continue
        C = C[int(start):]               # e.g. only after a green laser was switched on
        for j in range(4):
            v = well_envelope(C, j)
            if v is not None:
                rows[j].append(v)
    res: Dict[str, Any] = {}
    for j in range(4):
        R = np.array(rows[j]) if rows[j] else np.zeros((0, 4))
        res[f"n_{j + 1}"] = int(len(R))
        for k in range(4):
            if k == j:
                continue
            if len(R) >= MIN_WELLS:
                res[f"{j + 1}>{k + 1}"] = round(float(np.median(R[:, k])), 4)
                res[f"{j + 1}>{k + 1}_iqr"] = round(float(np.subtract(*np.percentile(R[:, k], [75, 25]))), 4)
            else:
                res[f"{j + 1}>{k + 1}"] = res[f"{j + 1}>{k + 1}_iqr"] = None
    return res


# Reference FAM fingerprints (row 2) of the optics found on the NVMe disk;
# filled in from docs/optics_fingerprint_survey.py.
REFERENCE: Dict[str, Dict[str, float]] = {}


def nearest_reference(fp: Dict[str, Any]) -> Optional[tuple]:
    """(name, distance in log10 units) of the stock filter set whose FAM
    fingerprint is closest; None when row 2 was not measured."""
    keys = ("2>1", "2>3", "2>4")
    if any(fp.get(k) is None for k in keys):
        return None
    v = np.log10(np.maximum([fp[k] for k in keys], 1e-3))
    best = None
    for name, ref in REFERENCE.items():
        d = float(np.sqrt(np.mean((v - np.log10([ref[k] for k in keys])) ** 2)))
        if best is None or d < best[1]:
            best = (name, round(d, 3))
    return best
