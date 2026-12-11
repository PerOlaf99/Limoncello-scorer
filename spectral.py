"""Dye overlap (spectral) correction for multi-dye fragment runs.

Every dye shows up a little -- or a lot -- in its neighbours' channels: on the
MegaBACE genotyping plates HEX reads at 56-109 % in the NED channel and the
ET-ROX ladder at 8-14 % in FAM and NED.  Uncorrected, each strong peak leaves
"pull-up" copies in the other channels, and those copies get sized as
fragments.  Genetic Profiler removes them with a spectral overlap matrix; so
does this module.

The matrix ``M`` is ``channels x dyes``: ``M[c, d]`` is how much of dye ``d``
the detector sees in channel ``c`` (the dye's own channel is 1).  A measured
scan is ``observed = M @ true``, so the correction is
``true = inverse(M) @ observed``.

Where a matrix comes from:

* a Genetic Profiler ``xtalk.tdb`` (named 4x4 matrices -- "auto" is the
  identity, a run's own calibration sits in ``<run>/xtm/xtalk.tdb``), or
* single-dye matrix-standard wells of the plate (each well holds one dye):
  :func:`matrix_from_wells` measures how each dye's peaks read in every
  channel, as GP's "Create New" does.

Headless (numpy only); the CLI, the GUI and the sizing table share it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np


@dataclass
class SpectralMatrix:
    name: str
    m: np.ndarray                     # channels x dyes, own-channel 1
    source: str = ""
    dyes: List[str] = field(default_factory=list)

    @property
    def n(self) -> int:
        return int(self.m.shape[0])

    def correct(self, channels: np.ndarray) -> np.ndarray:
        """Per-dye signal from (scans, n) measured channels."""
        x = np.asarray(channels, float)
        k = self.n
        if x.ndim != 2 or x.shape[1] < k:
            raise ValueError(f"need {k} channels, got {x.shape}")
        out = x.copy()
        out[:, :k] = x[:, :k] @ np.linalg.inv(self.m).T
        return out

    def is_identity(self) -> bool:
        return bool(np.allclose(self.m, np.eye(self.n)))


# --------------------------------------------------------------------------- #
# Genetic Profiler xtalk.tdb
# --------------------------------------------------------------------------- #
def read_xtalk_tdb(path) -> Dict[str, SpectralMatrix]:
    """The named matrices of a Genetic Profiler ``xtalk.tdb``: a name line,
    then one line per channel of whitespace-separated values."""
    path = Path(path)
    lines = [ln.strip() for ln in path.read_text(encoding="latin-1").splitlines()]
    out: Dict[str, SpectralMatrix] = {}
    i = 0
    while i < len(lines):
        name = lines[i]
        i += 1
        if not name:
            continue
        rows = []
        while i < len(lines):
            try:
                vals = [float(t) for t in lines[i].split()]
            except ValueError:
                break
            if not vals:
                break
            rows.append(vals)
            i += 1
        if rows and all(len(r) == len(rows) for r in rows):
            out[name] = SpectralMatrix(name, np.asarray(rows, float),
                                       source=f"{path.name}: {name}")
    return out


def run_matrices(run_folder) -> Dict[str, SpectralMatrix]:
    """Matrices stored with a run (``<run>/xtm/xtalk.tdb``), if any."""
    p = Path(run_folder) / "xtm" / "xtalk.tdb"
    return read_xtalk_tdb(p) if p.is_file() else {}


# --------------------------------------------------------------------------- #
# a matrix from matrix-standard wells
# --------------------------------------------------------------------------- #
def _dye_ratios(x: np.ndarray, own: int, top: int = 40) -> Optional[np.ndarray]:
    """How a single-dye trace reads in every channel, relative to its own:
    the median ratio over its tallest peaks (baseline removed), so one
    saturated or odd peak does not decide it."""
    from scipy.signal import find_peaks
    x = np.asarray(x, float)
    x = x - np.median(x, axis=0)
    y = x[:, own]
    idx, props = find_peaks(y, prominence=0.1 * max(y.max(), 1e-9), distance=5)
    if len(idx) == 0:
        return None
    idx = idx[np.argsort(props["prominences"])[::-1][:top]]
    sat = y.max() * 0.98                     # skip clipped tops
    idx = [i for i in idx if y[i] < sat] or list(idx)
    ratios = x[idx, :] / y[idx, None]
    col = np.median(ratios, axis=0)
    col[own] = 1.0
    return np.clip(col, 0.0, None)


def matrix_from_wells(traces_by_dye: Dict[int, Sequence[np.ndarray]],
                      name: str = "from plate", dyes: Sequence[str] = ()) -> SpectralMatrix:
    """Build ``M`` from single-dye wells.

    *traces_by_dye* maps a dye's own channel index (0-based) to the measured
    (scans, n) traces of the wells that hold only that dye; each dye column
    is the median over its wells."""
    n = max(traces_by_dye) + 1
    for tr in (t for ts in traces_by_dye.values() for t in ts):
        n = max(n, np.shape(tr)[1])
    m = np.eye(n)
    missing = []
    for d in range(n):
        cols = [c for c in (_dye_ratios(t, d) for t in traces_by_dye.get(d, []))
                if c is not None]
        if cols:
            m[:, d] = np.median(np.asarray(cols)[:, :n], axis=0)
        else:
            missing.append(d + 1)
    src = "matrix-standard wells" + (f" (no wells for channel(s) {missing})"
                                     if missing else "")
    return SpectralMatrix(name, m, source=src, dyes=list(dyes))


# --------------------------------------------------------------------------- #
# a matrix from the run's own sample peaks (no calibration, no standard wells)
# --------------------------------------------------------------------------- #
PEAK_WINDOW = 4              # scans either side of a peak
PEAK_RANK1 = 0.985           # share of the window's energy in one dye signature
PEAK_MIN_SIGMA = 30.0        # peak height in noise units to be used
PEAK_CLIP = 60000.0          # raw counts; a clipped peak distorts the ratios
PROFILE_GROUP = 0.20         # L1 distance between signatures of one dye
MIN_PEAKS_PER_DYE = 15
PEAKS_CUT = 1000             # scans; skip the injection front
MIXTURE_PENALTY = 0.5        # off-channel signal: mixtures of two dyes carry more
OWN_MIN = 0.85               # a dye reads near its strongest in its own channel (HEX: 0.92)
SIZE_BONUS = 0.1             # per factor ten in peaks: a dye is seen many times


def _flat(x: np.ndarray, win: int = 151) -> np.ndarray:
    from scipy.ndimage import minimum_filter1d, uniform_filter1d
    return x - uniform_filter1d(minimum_filter1d(x, win, axis=0), win, axis=0)


def peak_signatures(channels: np.ndarray, cut: int = 0):
    """Single-dye signatures of one well's peaks: ``[(profile, weight)]``.

    Around a peak, one dye shows in every channel with the same shape, so
    the (window x channels) block is rank one and its leading vector is the
    dye's signature (how strongly each channel sees it).  Where two dyes
    overlap the block is not rank one and the peak is skipped -- so the
    sample and the standard, which run a few scans apart, are never mixed."""
    from scipy.signal import find_peaks
    raw = np.asarray(channels, float)
    x = _flat(raw)
    n = x.shape[1]
    d = np.diff(x, axis=0)
    sig = 1.4826 * np.median(np.abs(d - np.median(d, axis=0)), axis=0) / np.sqrt(2) + 1e-9
    out, seen = [], set()
    for c in range(n):
        p, _ = find_peaks(x[:, c], prominence=PEAK_MIN_SIGMA * sig[c], distance=PEAK_WINDOW)
        for i in p:
            if i < max(cut, PEAK_WINDOW) or i + PEAK_WINDOW >= len(x) or i in seen:
                continue
            if raw[i - 2:i + 3].max() >= PEAK_CLIP:
                continue
            blk = x[i - PEAK_WINDOW:i + PEAK_WINDOW + 1]
            u, s, vt = np.linalg.svd(blk, full_matrices=False)
            if s[0] ** 2 < PEAK_RANK1 * float((s ** 2).sum()):
                continue
            v = vt[0] * np.sign(vt[0][np.argmax(np.abs(vt[0]))])
            if v.min() < -0.05:
                continue
            seen.update(range(i - PEAK_WINDOW, i + PEAK_WINDOW + 1))
            out.append((np.clip(v, 0, None) / v.max(), float(s[0])))
    return out


def matrix_from_peaks(channels_by_well: Dict[str, np.ndarray], name: str = "from peaks",
                      cut: int = 0) -> Optional[SpectralMatrix]:
    """The run's matrix measured from its ordinary wells.

    Every clean single-dye peak on the plate gives a signature; signatures
    are grouped (one group per dye) and the groups assigned to channels one
    to one, as for matrix-standard wells (a dye can read stronger in a
    neighbour's channel than in its own -- HEX in the NED channel).  Each
    column is the weighted median signature of its group, scaled so its own
    channel reads 1.  Dyes the run never shows cleanly keep the identity
    column.  Returns None when no dye has enough clean peaks."""
    from scipy.optimize import linear_sum_assignment
    sigs = []
    for ch in channels_by_well.values():
        sigs += peak_signatures(ch, cut)
    if not sigs:
        return None
    n = len(sigs[0][0])
    sigs.sort(key=lambda t: -t[1])
    groups: List[List[int]] = []
    centres: List[np.ndarray] = []
    for k, (v, _w) in enumerate(sigs):
        for g, cen in zip(groups, centres):
            if np.abs(cen - v).sum() < PROFILE_GROUP:
                g.append(k)
                break
        else:
            groups.append([k]); centres.append(v)
    groups = [g for g in groups if len(g) >= MIN_PEAKS_PER_DYE]
    if not groups:
        return None
    prof = []
    for g in groups:
        V = np.array([sigs[k][0] for k in g])
        prof.append(np.median(V, axis=0))
    # A group may be two dyes that co-migrate (the same fragment in two
    # dyes): its signature is the sum of theirs, so it always carries more
    # off-channel signal than the pure dye.  Score a group for a channel by
    # its reading there minus half its off-channel total: the purest wins.
    P = np.array(prof)
    size = np.log10([len(g) for g in groups])[:, None]
    score = (P - MIXTURE_PENALTY * (P.sum(axis=1, keepdims=True) - P)
             + SIZE_BONUS * size)
    score[P < OWN_MIN] = -9.0
    rows, cols = linear_sum_assignment(-score)
    m = np.eye(n)
    used = []
    for r, c in zip(rows, cols):
        if P[r, c] < OWN_MIN:
            continue
        col = prof[r] / max(prof[r][c], 1e-9)
        m[:, c] = col
        m[c, c] = 1.0
        used.append(f"Ch{c + 1}: {len(groups[r])} peaks")
    if not used:
        return None
    return SpectralMatrix(name, m, source="measured from the run's own peaks ("
                          + "; ".join(used) + ")")


def identity(n: int = 4) -> SpectralMatrix:
    return SpectralMatrix("none", np.eye(n), source="no correction")


# --------------------------------------------------------------------------- #
# finding the matrix-standard wells on a plate
# --------------------------------------------------------------------------- #
def dye_profile(channels: np.ndarray, max_leftover: float = 0.1):
    """(profile, leftover) of a well: how every channel reads relative to its
    strongest one, and how much signal a scaled copy of that one leaves
    unexplained in any channel (relative to the strongest's amplitude).  A
    single-dye well leaves almost nothing; a sample well with independent
    peaks in several dyes leaves a lot."""
    x = np.asarray(channels, float)
    x = x - np.median(x, axis=0)
    amp = np.percentile(x, 99.9, axis=0)
    d = int(np.argmax(amp))
    y = x[:, d]
    yy = float(np.dot(y, y))
    if yy <= 0 or amp[d] <= 0:
        return None, 1.0
    a = x.T @ y / yy
    res = x - np.outer(y, a)
    leftover = float(np.max(np.percentile(np.abs(res), 99.9, axis=0)) / amp[d])
    return np.clip(a, 0, None) / max(a.max(), 1e-12), leftover


def find_matrix_wells(channels_by_well: Dict[str, np.ndarray],
                      max_leftover: float = 0.1) -> Dict[int, List[str]]:
    """The plate's single-dye wells, grouped by dye: {channel index: wells}.

    Wells are grouped by their channel profile, then every group gets its
    own channel by an optimal one-to-one assignment -- a dye can read
    stronger in a neighbour's channel than in its own (HEX in the NED channel
    on MegaBACE plates), so the strongest channel alone cannot name it."""
    from scipy.optimize import linear_sum_assignment
    prof = {}
    for well, ch in channels_by_well.items():
        p, left = dye_profile(ch)
        if p is not None and left <= max_leftover:
            prof[well] = p
    groups: List[List[str]] = []
    for well in sorted(prof):
        for g in groups:
            if np.abs(prof[g[0]] - prof[well]).sum() < 0.25:
                g.append(well)
                break
        else:
            groups.append([well])
    if not groups:
        return {}
    n = len(next(iter(prof.values())))
    score = np.array([[np.mean([prof[w][c] for w in g]) for c in range(n)]
                      for g in groups])
    rows, cols = linear_sum_assignment(-score)
    out: Dict[int, List[str]] = {}
    for r, c in zip(rows, cols):
        if score[r, c] >= 0.5:            # the group really reads in that channel
            out[int(c)] = sorted(groups[r])
    return out


def plate_matrix(run_folder, channels_by_well: Optional[Dict[str, np.ndarray]] = None,
                 prefer: str = "auto") -> SpectralMatrix:
    """The matrix to use for a run.

    *prefer*: "run" -- the run's own Genetic Profiler calibration
    (``xtm/xtalk.tdb``, any matrix but the identity); "plate" -- measured
    from the plate's single-dye wells; "peaks" -- measured from the run's own
    sample peaks (:func:`matrix_from_peaks`); "none"; "auto" (default) -- the
    run's calibration if it has one, else the plate's single-dye wells, else
    the run's own peaks, else none."""
    if prefer in ("auto", "run"):
        for name, m in run_matrices(run_folder).items():
            if not m.is_identity():
                return m
        if prefer == "run":
            return identity()
    if prefer in ("auto", "plate") and channels_by_well:
        wells = find_matrix_wells(channels_by_well)
        if len(wells) >= 2:
            m = matrix_from_wells({d: [channels_by_well[w] for w in ws]
                                   for d, ws in wells.items()},
                                  name=f"{Path(run_folder).name} (plate wells)")
            m.source = "matrix-standard wells " + "; ".join(
                f"Ch{d + 1}: {', '.join(ws)}" for d, ws in sorted(wells.items()))
            return m
    if prefer in ("auto", "peaks") and channels_by_well:
        m = matrix_from_peaks(channels_by_well, name=f"{Path(run_folder).name} (own peaks)",
                              cut=PEAKS_CUT)
        if m is not None:
            return m
    return identity()


def leftover_crosstalk(channels_by_well: Dict[str, np.ndarray], m=None, cut: int = 1000):
    """How well a dye-overlap correction works: for every clean single-dye
    peak of a run, the strongest *other* channel relative to the dye's own
    after correcting with *m* (``None``: uncorrected).  Returns
    ``(median, 90th percentile, n peaks)``; lower is better, a perfect matrix
    leaves about 0.  (The measure of tools/fragment_sizing_qc/matrix_check.py.)"""
    vals = []
    for x in channels_by_well.values():
        y = m.correct(x) if m is not None else x
        for v, _w in peak_signatures(y, cut):
            vals.append(float(np.sort(v)[-2]))
    if not vals:
        return None
    return float(np.median(vals)), float(np.percentile(vals, 90)), len(vals)
