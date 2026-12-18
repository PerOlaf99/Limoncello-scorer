"""The operator's standard marks, as a guide for every engine.

Marking the internal standard in a few wells (Genotyping ▸ Mark peaks as
standard, names HOM1, HOM2, HET1, HET2) tells an engine where the standard's
bands are on this plate.  The engines read them here:

* a marked well keeps its bands as marked (marks are the truth);
* the marked wells' gaps give the plate's spacing, and how much each gap
  varies between capillaries (the tolerance), so no plate vote is needed --
  and a standard whose bands are not of equal height (one made from a pool,
  from a mutant sample, or from three or more variants mixed) is found as
  easily as a clean heterozygote;
* the sample's offset to its standard is read against the marked bands only,
  not against stray peaks in the standard channel (the sample's own bleed).

Used by the SNP engine (snp_genotyping) and the CTCE review's pattern mode
(ctce_pattern); meant for the pool review, the mutation engines and ladders
as they come to use a standard.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

BAND_LABELS = ("HOM1", "HOM2", "HET1", "HET2")
MERGED_LABELS = ("HOM1", "HOM2", "HET")      # heteroduplexes seen as one band
TOL_MARGIN = 1.25        # tolerance = the marks' own spread x this


def _norm(name: str) -> str:
    n = str(name or "").strip().upper().replace(" ", "").replace("-", "")
    return {"HOMO1": "HOM1", "HOMO2": "HOM2", "HETERO1": "HET1", "HETERO2": "HET2",
            "HETERO": "HET"}.get(n, n)


def bands_of(entry) -> Optional[Tuple[int, ...]]:
    """One well's marked bands, in migration order: four (HOM1, HOM2, HET1,
    HET2), or three when the heteroduplexes were marked as one (HET).  None
    when the well's standard marks do not name them all."""
    import mark_library
    if not isinstance(entry, dict):
        return None
    by = {_norm(name): x for x, name in mark_library._as_pairs(entry.get("std"))}
    for labels in (BAND_LABELS, MERGED_LABELS):
        if all(k in by for k in labels):
            q = tuple(int(by[k]) for k in labels)
            if all(b > a for a, b in zip(q, q[1:])):
                return q
    if all(k in by for k in ("HOM1", "HOM2", "HET1")) and "HET2" not in by:
        q = tuple(int(by[k]) for k in ("HOM1", "HOM2", "HET1"))
        if all(b > a for a, b in zip(q, q[1:])):
            return q
    return None


def bands(run, n: Optional[int] = None) -> Dict[str, Tuple[int, ...]]:
    """{well: bands} the operator marked on *run* (a run name or folder).
    *n* = 4 keeps only wells with all four bands; None keeps three or four,
    as long as the run is consistent (the most common count wins)."""
    import mark_library
    try:
        wells = mark_library.load_run(Path(str(run)).name)
    except Exception:                                           # noqa: BLE001
        return {}
    out = {w: q for w, q in ((w, bands_of(e)) for w, e in wells.items()) if q}
    if not out:
        return {}
    if n is None:
        counts = [len(q) for q in out.values()]
        n = max(set(counts), key=counts.count)
    return {w: q for w, q in out.items() if len(q) == n}


def gaps(marks: Dict[str, Sequence[int]]) -> np.ndarray:
    """The plate's gaps from the marked wells (median)."""
    return np.median([np.diff(q) for q in marks.values()], 0).astype(float)


def tolerance(marks: Dict[str, Sequence[int]], plate_gaps, floor: float) -> np.ndarray:
    """Per gap, the factor a well's gap may stray from the plate's after one
    common stretch: the marks' own worst spread x TOL_MARGIN, never under
    *floor*.  Some fragments' homoduplex gap varies far more between
    capillaries than the others (MIT149 P1F14: 36-71 scans)."""
    plate_gaps = np.asarray(plate_gaps, float)
    r = []
    for q in marks.values():
        g = np.diff(q).astype(float)
        r.append(np.abs(np.log(g / (g.sum() / plate_gaps.sum() * plate_gaps))))
    return np.maximum(floor, np.exp(TOL_MARGIN * np.max(r, 0)))


def log_spread(marks: Dict[str, Sequence[int]], plate_gaps) -> np.ndarray:
    """Per gap, the marks' log-ratio spread around the plate's gaps (sd),
    for engines that score gaps with a soft penalty."""
    plate_gaps = np.asarray(plate_gaps, float)
    r = [np.log(np.diff(q).astype(float) / plate_gaps) for q in marks.values()]
    return np.std(r, 0) if len(r) > 1 else np.zeros(len(plate_gaps))


def sample_offset(samples: Dict[str, np.ndarray], marks: Dict[str, Sequence[int]],
                  max_shift: float, top: int = 4) -> Optional[float]:
    """Sample minus standard, scans: each marked well's strongest sample
    peaks against its nearest marked band, the mode of those.  None when no
    marked well has a sample peak within *max_shift* of a band."""
    from scipy.signal import find_peaks
    d = []
    for w, q in marks.items():
        f = samples.get(w)
        if f is None:
            continue
        f = np.asarray(f, float)
        lo, hi = max(0, int(q[0] - max_shift - 5)), min(len(f), int(q[-1] + max_shift + 5))
        if hi - lo < 5:
            continue
        p, _ = find_peaks(f[lo:hi], distance=4)
        p = lo + p
        p = sorted(p, key=lambda x: -f[x])[:top]
        qa = np.asarray(q, float)
        for x in p:
            v = float(x - qa[np.argmin(np.abs(qa - x))])
            if abs(v) <= max_shift:
                d.append(v)
    if not d:
        return None
    h, e = np.histogram(d, bins=np.arange(-max_shift, max_shift + 1.01, 1.0))
    k = int(np.argmax(h))
    c0 = (e[k] + e[k + 1]) / 2
    return float(np.median([v for v in d if abs(v - c0) <= 2]))
