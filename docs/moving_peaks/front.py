"""Time axes for CTCE traces: raw scan, scan - front, charge Q (cumulative
current), Q - Q(front), Q/Q(front).  The front = first sustained rise of the
summed signal (leftover primer comes first and has no melting domain)."""
import sys
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np, analyzer_core as ac
from pathlib import Path
from scipy.ndimage import median_filter

def front_of(A, k=3.0, hold=30, start=800):
    """First sustained rise after *start* scans (the first scans can be noisy)."""
    s = median_filter(np.asarray(A, float).sum(1), 15)
    base = np.median(s[200:start]); mad = 1.4826 * np.median(np.abs(s[200:start] - base)) + 1e-9
    thr = base + max(k * (np.percentile(s, 99) - base) * 0.02, 8 * mad)
    above = s > thr; above[:start] = False
    run = np.convolve(above.astype(int), np.ones(hold, int), "valid") == hold
    i = int(np.argmax(run)) if run.any() else len(s) // 2
    return i

def axes(path):
    d = ac.load_trace(Path(path)); A = np.asarray(d.acgt, float)
    cu = d.current_ua
    has_current = cu is not None
    cu = np.ones(len(A)) if cu is None else np.asarray(cu, float)[:len(A)]
    if len(cu) < len(A): cu = np.concatenate([cu, np.full(len(A) - len(cu), np.nan)])
    ok = np.isfinite(cu) & (cu > 0.5)
    # the last scans hold a spike (stop of the run); cut off anything above 1.5x the run median
    ok &= cu < 1.5 * np.median(cu[ok]) if ok.any() else ok
    if ok.sum() < 0.5 * len(cu):
        cu = np.ones(len(A)); has_current = False
    else:
        x = np.arange(len(cu)); cu = np.interp(x, x[ok], cu[ok])
    Q = np.concatenate([[0.0], np.cumsum(cu)[:-1]])
    return A, Q, front_of(A), has_current
