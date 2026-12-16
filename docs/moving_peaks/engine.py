"""Prototype: find the CTCE mutation pattern in every well of a run, letting
the pattern move (shift) and stretch from well to well and run to run.

Pattern (P2F6-type, learned from Per's marks): a wild-type homoduplex (the
main peak), two heteroduplexes after it at offsets o2 < o3 with o3/o2 about
1.55-1.9, and, at high mutant fractions, the mutant homoduplex 15-40 scans
before the main.  Areas: baseline-corrected trace, apex +- 1 FWHM, plain sum.
"""
import sys
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
from pathlib import Path
from scipy.signal import find_peaks, savgol_filter
import analyzer_core as ac

def trace(path, col=2):
    d = ac.load_trace(Path(path))
    y = np.asarray(d.acgt[:, col], float)
    yc = y - ac.background_baseline(y, 101)
    return yc, savgol_filter(yc, 7, 2)

def noise_of(ys):
    d = np.diff(ys)
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2) + 1e-9

def fwhm(yc, p):
    h = yc[p] / 2; l = r = p
    while l > 0 and yc[l] > h: l -= 1
    while r < len(yc) - 1 and yc[r] > h: r += 1
    return max(r - l, 3)

def area(yc, p):
    w = fwhm(yc, p)
    return float(yc[max(0, p - w):p + w + 1].sum()), w

def find_main(ys, lo, hi):
    return lo + int(np.argmax(ys[lo:hi]))

def detect(yc, ys, main, o2=(60, 170), ratio=(1.45, 2.0), snr=6.0, min_frac=0.008,
           max_fwhm=10, bg_win=31):
    """Heteroduplex pair after *main*; optional mutant homoduplex before it.

    The wild-type trace has a broad, wavy tail of humps (not Taq-A: this plate is PFU-amplified) out to ~+100
    scans; heteroduplexes are narrow.  So peaks are taken from the trace
    minus a running median (bg_win scans), and must be narrow."""
    from scipy.ndimage import median_filter
    nz = noise_of(ys)
    H = ys[main]
    lo, hi = main + o2[0] - bg_win, min(len(ys) - 1, main + int(o2[1] * ratio[1]) + 40)
    seg = ys[lo:hi]
    res = seg - median_filter(seg, size=bg_win, mode="nearest")
    pk, pr = find_peaks(res, prominence=snr * nz, distance=4)
    cand = []
    for p in pk:
        q = lo + p
        if res[p] < min_frac * H: continue
        h = res[p] / 2; l = r = p
        while l > 0 and res[l] > h: l -= 1
        while r < len(res) - 1 and res[r] > h: r += 1
        if r - l > max_fwhm: continue
        cand.append((q, res[p]))
    best = None
    for p2, h2 in cand:
        a = p2 - main
        if not (o2[0] <= a <= o2[1]): continue
        for p3, h3 in cand:
            b = p3 - main
            if p3 <= p2 or not (ratio[0] <= b / a <= ratio[1]): continue
            sc = min(h2, h3) * min(h2, h3) / max(h2, h3)
            if best is None or sc > best[0]: best = (sc, p2, p3)
    out = dict(main=main, noise=nz, H=H, call="wt", hets=None, homo_mut=None)
    if best is None:
        return out
    _, p2, p3 = best
    out["hets"] = (int(p2), int(p3)); out["call"] = "mut"
    # mutant homoduplex: either side of the wild type (D04 runs after it),
    # but before the first heteroduplex
    best_q = None
    for lo2, hi2 in ((max(0, main - 50), main - 12), (main + 12, min(main + 100, best[1] - 10))):
        if hi2 <= lo2: continue
        pk2, _ = find_peaks(ys[lo2:hi2], prominence=snr * nz)
        for q in lo2 + pk2:
            if ys[q] >= 0.02 * H and (best_q is None or ys[q] > ys[best_q]): best_q = q
    if best_q is not None: out["homo_mut"] = int(best_q)
    return out

def quantify(yc, res):
    a_main, _ = area(yc, res["main"])
    if res["hets"] is None:
        return dict(het_frac=0.0, p=0.0)
    a2, _ = area(yc, res["hets"][0]); a3, _ = area(yc, res["hets"][1])
    am = area(yc, res["homo_mut"])[0] if res["homo_mut"] else 0.0
    tot = a_main + a2 + a3 + am
    h = (a2 + a3) / tot
    # mass action: hets = 2p(1-p)  ->  p
    p = (1 - np.sqrt(max(0.0, 1 - 2 * h))) / 2
    return dict(het_frac=h, p=p, areas=(a_main, a2, a3, am))


# ---- learned wild-type envelope ---------------------------------------------
OFF = np.arange(-60, 320)

def profile(ys, main):
    """The trace around *main*, as a fraction of the main peak's height."""
    idx = np.clip(main + OFF, 0, len(ys) - 1)
    return ys[idx] / max(ys[main], 1e-9)

def envelope(profiles, q=90):
    """Per-offset upper envelope of wild-type wells (fraction of main)."""
    from scipy.ndimage import maximum_filter1d
    env = np.percentile(np.vstack(profiles), q, axis=0)
    return maximum_filter1d(env, 5)          # a little positional slack

def detect_env(yc, ys, main, env, o2=(60, 170), ratio=(1.45, 2.0), snr=6.0,
               min_excess=0.008, max_fwhm=10):
    """Heteroduplex pair standing above the run's wild-type envelope."""
    nz = noise_of(ys); H = ys[main]
    ex = profile(ys, main) - env                   # excess over wild type
    pk, _ = find_peaks(ex, prominence=snr * nz / H, distance=4)
    cand = []
    for p in pk:
        if ex[p] < min_excess: continue
        q = main + OFF[p]
        if fwhm(ys - np.minimum(ys, 0), q) > max_fwhm: continue
        cand.append((q, ex[p]))
    best = None
    for p2, h2 in cand:
        a = p2 - main
        if not (o2[0] <= a <= o2[1]): continue
        for p3, h3 in cand:
            b = p3 - main
            if p3 <= p2 or not (ratio[0] <= b / a <= ratio[1]): continue
            sc = min(h2, h3) ** 2 / max(h2, h3)
            if best is None or sc > best[0]: best = (sc, p2, p3)
    out = dict(main=main, noise=nz, H=H, call="wt", hets=None, homo_mut=None)
    if best is None: return out
    out["hets"] = (int(best[1]), int(best[2])); out["call"] = "mut"
    # mutant homoduplex: either side of the wild type (D04 runs after it),
    # but before the first heteroduplex
    best_q = None
    for lo2, hi2 in ((max(0, main - 50), main - 12), (main + 12, min(main + 100, best[1] - 10))):
        if hi2 <= lo2: continue
        pk2, _ = find_peaks(ys[lo2:hi2], prominence=snr * nz)
        for q in lo2 + pk2:
            if ys[q] >= 0.02 * H and (best_q is None or ys[q] > ys[best_q]): best_q = q
    if best_q is not None: out["homo_mut"] = int(best_q)
    return out
