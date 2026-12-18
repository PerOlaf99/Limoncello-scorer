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

Used by the SNP engine (snp_genotyping), the CTCE review's pattern mode
(ctce_pattern) and the pool review (pool_review: a wild-type-only standard,
one band, marked under any name); meant for the mutation engines and ladders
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
    if any(_role(k)[1] > 2 for k in by if _role(k)):
        return None                          # a standard of more alleles: pattern_bands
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


ANCHOR_PREFER = ("WT", "STD", "IS", "HOM1")


def all_marks(run) -> Dict[str, list]:
    """{well: [(scan, NAME), ...]} every standard mark on *run*, names
    normalised, in scan order."""
    import mark_library
    try:
        wells = mark_library.load_run(Path(str(run)).name)
    except Exception:                                           # noqa: BLE001
        return {}
    out = {}
    for w, e in wells.items():
        if isinstance(e, dict) and e.get("std"):
            pairs = sorted((x, _norm(n)) for x, n in mark_library._as_pairs(e.get("std")))
            if pairs:
                out[w] = pairs
    return out


def anchors(run, prefer=ANCHOR_PREFER) -> Dict[str, int]:
    """{well: scan} one standard band per marked well, for a standard read as
    a single band (a wild-type-only standard): the mark named WT, STD, IS or
    HOM1, in that order; else the well's only mark.  Wells with several
    unnamed marks are left out (which one is meant is not known)."""
    out = {}
    for w, pairs in all_marks(run).items():
        by = {n: x for x, n in pairs}
        pick = next((by[k] for k in prefer if k in by), None)
        if pick is None and len(pairs) == 1:
            pick = pairs[0][0]
        if pick is not None:
            out[w] = int(pick)
    return out


def channel_of(arrays: Dict[str, np.ndarray], marks: Dict[str, Sequence[int]], cols) -> Optional[int]:
    """Of the columns *cols*, the one the marked scans stand out on (summed
    height at the marks over each trace's median)."""
    best = None
    for c in cols:
        sc, n = 0.0, 0
        for w, q in marks.items():
            a = arrays.get(w)
            if a is None:
                continue
            y = np.asarray(a)[:, c].astype(float)
            base = float(np.median(y))
            for x in ([q] if np.isscalar(q) else q):
                x = int(x)
                if 0 <= x < len(y):
                    sc += float(y[max(0, x - 2):x + 3].max()) - base
                    n += 1
        if n and (best is None or sc > best[0]):
            best = (sc, c)
    return None if best is None else best[1]


_BP = __import__("re").compile(r"^\s*(\d+(?:\.\d+)?)\s*(?:BP)?\s*$", __import__("re").I)


def bp_of(name) -> Optional[float]:
    """A mark's name read as a ladder band length ("100", "150 bp"), or None."""
    m = _BP.match(str(name or ""))
    return float(m.group(1)) if m else None


def ladder_bands(run) -> Tuple[Dict[str, list], Optional[int]]:
    """The operator's ladder marks on *run*: ({well: [(scan, bp), ...]}, col)
    -- marks named by a length in bp (Manual genotyping ▸ Mark peaks as
    ladder bands…), at least two per well, and the trace column (acgt index)
    they were marked on, the most common one; col None if not recorded."""
    import mark_library
    try:
        wells = mark_library.load_run(Path(str(run)).name)
    except Exception:                                           # noqa: BLE001
        return {}, None
    out, cols = {}, []
    for w, e in wells.items():
        if not isinstance(e, dict):
            continue
        pairs = sorted((x, bp_of(n)) for x, n in mark_library._as_pairs(e.get("std")))
        pairs = [(int(x), b) for x, b in pairs if b is not None]
        if len(pairs) >= 2 and all(b2 > b1 for (_, b1), (_, b2) in zip(pairs, pairs[1:])):
            out[w] = pairs
            if e.get("std_col") is not None:
                try:
                    cols.append(int(e["std_col"]))
                except (TypeError, ValueError):
                    pass
    col = max(set(cols), key=cols.count) if cols else None
    return out, col



def ruler_bands(run) -> Dict[str, Tuple[int, ...]]:
    """{well: scans} the operator's standard marks on *run* as a ruler: every
    mark not named by a length (those are ladder bands), in scan order, the
    wells with the most common number of marks (at least two)."""
    out = {w: tuple(int(x) for x, n in pairs if bp_of(n) is None)
           for w, pairs in all_marks(run).items()}
    out = {w: q for w, q in out.items() if len(q) >= 2}
    if not out:
        return {}
    counts = [len(q) for q in out.values()]
    k = max(set(counts), key=counts.count)
    return {w: q for w, q in out.items() if len(q) == k}



def _role(name) -> Optional[Tuple[str, int]]:
    """("HOM", 3) for HOM3 / HOMO3, ("HET", 1) for HET1 / HETERO1; else None."""
    import re
    m = re.fullmatch(r"(HOM|HET)(?:O|ERO)?(\d+)", _norm(name))
    return (m.group(1), int(m.group(2))) if m else None


def pattern_bands(run) -> Tuple[Tuple[str, ...], Dict[str, Tuple[int, ...]]]:
    """A standard of more than two alleles, as marked (HOM1..HOMn, HET1..HETm,
    some of them three or more): (roles in scan order, {well: scans}), the
    wells whose roles are the run's most common set.  ((), {}) when no well
    is marked so."""
    out = {}
    for w, pairs in all_marks(run).items():
        rs = [(x, _role(n)) for x, n in pairs]
        rs = [(x, r) for x, r in rs if r]
        if len(rs) < 4 or not any(r[1] > 2 for _, r in rs):
            continue
        xs = [x for x, _ in rs]
        if len(set(xs)) != len(xs):
            continue
        out[w] = (tuple(r[0] for _, r in rs), tuple(int(x) for x in xs))
    if not out:
        return (), {}
    sigs = [r for r, _ in out.values()]
    roles = max(set(sigs), key=sigs.count)
    return roles, {w: q for w, (r, q) in out.items() if r == roles}


OUTLIER = 2.0            # a marked well's gap this factor off the others' (after one stretch)


def outliers(marks: Dict[str, Sequence[int]], factor: float = OUTLIER) -> Dict[str, str]:
    """{well: why} marked wells whose spacing does not match the other
    marked wells' (a gap *factor* times off theirs, after one common
    stretch): marks of another band set, or a peak named wrongly.  Left out
    by the engines, so one well cannot widen the whole plate's tolerance.
    Needs three marked wells."""
    if len(marks) < 3:
        return {}
    out = {}
    for w, q in marks.items():
        rest = [np.diff(v).astype(float) for k, v in marks.items() if k != w]
        ref = np.median(rest, 0)
        g = np.diff(q).astype(float)
        if np.any(g <= 0):
            out[w] = "bands out of order"
            continue
        r = np.abs(np.log(g / (g.sum() / ref.sum() * ref)))
        if r.max() > np.log(factor):
            i = int(np.argmax(r))
            out[w] = (f"gap {i + 1} is {g[i]:.0f} scans where the other marked wells have "
                      f"{g.sum() / ref.sum() * ref[i]:.0f}")
    return out
