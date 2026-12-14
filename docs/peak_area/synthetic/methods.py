"""Peak-area methods for the MegaBACE CE area benchmark.

Everything a method needs is a 1-D trace and the approximate apex scans of the
peaks to measure ("clicks").  Methods return one area per click (NaN = failed).

Layers (names follow the shared method matrix):
  P  preprocessing  : raw / baseline-corrected / corrected + smoothed
  B  baselines      : B0 repo opening, B0c (B0 + noise-offset fix), ALS, arPLS,
                      SNIP, RB (rolling ball), B4 = local line between bounds
  W  boundaries     : W0 repo 2nd-derivative, W1 repo valley, W2 k% threshold,
                      W3 apex +- m*half-width, W4 first-derivative
  A  area           : A0 clipped sum, A1 trapezoid, A2 perpendicular drop,
                      A3 tangent skim, A4 Gaussian fit, A5 EMG fit,
                      A6 joint multi-peak fit, A7 joint EMG with shared shape
                      + robust loss + residual-driven extra components
Repo code (genotyping.PeakPicker, analyzer_core) is imported read-only.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.ndimage import (gaussian_filter1d, uniform_filter1d, minimum_filter1d,
                           maximum_filter1d, grey_opening, median_filter)
from scipy.signal import savgol_filter
from scipy.special import erfcx, erfc
from scipy.optimize import least_squares

import analyzer_core as ac
import genotyping as gt

NAN = float("nan")
_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")


# ----------------------------------------------------------------- utilities
def noise_sigma(y):
    """Robust white-noise sigma from first differences (MAD / sqrt 2)."""
    d = np.diff(np.asarray(y, float))
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2.0)) + 1e-12


# ----------------------------------------------------------------- baselines
def bl_B0(y):
    return ac.background_baseline(y, ac.BASELINE_CORRECT_WINDOW)


def bl_B0c(y):
    """B0, then lifted by the median offset of the residual on peak-free scans:
    an opening rides the noise minima (~ -2 sigma), this puts it back on the
    noise centre."""
    b = bl_B0(y)
    r = y - b
    s = noise_sigma(y)
    m = r < 4 * s
    return b + (float(np.median(r[m])) if m.sum() > 10 else 0.0)


def _D2(n):
    return sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))


def bl_ALS(y, lam=1e6, p=0.01, niter=10):
    """Eilers & Boelens (2005) asymmetric least squares."""
    n = len(y)
    D = _D2(n)
    H = lam * D.dot(D.T)
    w = np.ones(n)
    for _ in range(niter):
        W = sparse.spdiags(w, 0, n, n)
        z = spsolve((W + H).tocsc(), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def bl_arPLS(y, lam=1e6, ratio=1e-3, niter=50):
    """Baek et al. (2015) asymmetrically reweighted penalized least squares."""
    n = len(y)
    D = _D2(n)
    H = lam * D.dot(D.T)
    w = np.ones(n)
    z = y
    for _ in range(niter):
        W = sparse.spdiags(w, 0, n, n)
        z = spsolve((W + H).tocsc(), w * y)
        d = y - z
        dn = d[d < 0]
        if dn.size < 2:
            break
        m, s = dn.mean(), dn.std() + 1e-12
        wt = 1.0 / (1.0 + np.exp(np.clip(2.0 * (d - (2 * s - m)) / s, -50, 50)))
        if np.linalg.norm(w - wt) / (np.linalg.norm(w) + 1e-12) < ratio:
            w = wt
            break
        w = wt
    return z


def bl_SNIP(y, m=20, presmooth=7):
    """Ryan et al. (1988) SNIP with LLS transform, decreasing clipping window,
    on a lightly SG-smoothed copy (as usually recommended, reduces the
    noise-minimum bias)."""
    y0 = np.asarray(y, float)
    y = savgol_filter(y0, presmooth, 2) if presmooth else y0
    off = float(np.min(y))
    v = np.log(np.log(np.sqrt(y - off + 1.0) + 1.0) + 1.0)
    n = len(v)
    for p in range(m, 0, -1):
        a = v.copy()
        avg = 0.5 * (v[:-2 * p] + v[2 * p:])
        a[p:n - p] = np.minimum(v[p:n - p], avg)
        v = a
    b = (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 - 1.0 + off
    return np.minimum(b, y0)


def bl_RB(y, radius=50):
    """Rolling ball (Sternberg 1983): grey opening with a ball-shaped
    structuring element.  Ball vertical semi-axis = 6 noise sigma, so it
    rolls under noise but is close to flat on the peak scale; then a small
    smoothing of the ball's track."""
    s = noise_sigma(y)
    x = np.arange(-radius, radius + 1)
    st = 6 * s * (np.sqrt(1.0 - (x / (radius + 1.0)) ** 2) - 1.0)
    b = grey_opening(y, structure=st, size=len(x), mode="nearest")
    b = uniform_filter1d(b, 15, mode="nearest")
    return np.minimum(b, y)


BASELINES = {"B0": bl_B0, "B0c": bl_B0c, "ALS": bl_ALS, "arPLS": bl_arPLS,
             "SNIP": bl_SNIP, "RB": bl_RB}


def smooth(z, kind, w):
    if kind in ("SG", "Savitzky-Golay"):
        return ac.smooth_display(z, "Savitzky-Golay", w)
    if kind in ("G", "Gaussian"):
        return ac.smooth_display(z, "Gaussian", w)
    if kind in ("MA", "Moving average"):
        return ac.smooth_display(z, "Moving average", w)
    if kind in ("Med", "Median"):
        return ac.smooth_display(z, "Median", w)
    raise ValueError(kind)


# ------------------------------------------------------- repo shim (W0, W1, A4)
class _Doc:
    def __init__(self, y, n_scans=3581):
        self.acgt = np.asarray(y, float).reshape(-1, 1)
        self.peak_positions = []
        self.n_scans = n_scans          # spacing() = n_scans*0.004 = 14.3 scans,
                                        # what a real 3581-scan MegaBACE run gives


class RepoPicker:
    """A genotyping.PeakPicker bound to one synthetic trace (read-only use)."""

    def __init__(self, y):
        pp = gt.PeakPicker.__new__(gt.PeakPicker)
        pp.doc = _Doc(y)
        pp._d2_cache = {}
        self.pp = pp
        self.y = np.asarray(y, float)

    def numeric_peak(self, click):
        n = self.y.size
        radius = max(gt.CLICK_RADIUS, int(self.pp._spacing() * 2.0))
        c = int(np.clip(click, 0, n - 1))
        w = np.arange(max(0, c - radius), min(n, c + radius + 1))
        try:
            return self.pp._numeric_peak(self.y, w, 0)
        except Exception:
            return None

    def gauss(self, v):
        try:
            return self.pp._gauss_fit(self.y, v["left"], v["right"], v["apex"], v["height"])
        except Exception:
            return None


# ------------------------------------------------------- boundary primitives
def refine_apex(z, c, r=4):
    """Hill-climb from the click to the nearest local top, at most r scans; a
    click on a shoulder (still rising after r scans: no top of its own) stays
    where it is instead of being dragged up the parent peak."""
    n = len(z)
    c = int(np.clip(c, 0, n - 1))
    step = 1 if (c + 1 < n and z[c + 1] > z[c]) else (-1 if (c > 0 and z[c - 1] > z[c]) else 0)
    if step == 0:
        return c
    k = c
    for _ in range(r):
        j = k + step
        if j < 0 or j >= n or z[j] <= z[k]:
            return k
        k = j
    j = k + step
    if 0 <= j < n and z[j] > z[k]:
        return c
    return k


def despike(y, k=6.0):
    """Replace isolated 1-2 scan spikes (> k noise sigma above a 7-scan
    median) by that median.  Real peaks are wider than 2 scans."""
    y = np.asarray(y, float)
    med = median_filter(y, 7, mode="nearest")
    s = noise_sigma(y)
    bad = (y - med) > k * s
    out = y.copy()
    i, n = 0, len(y)
    while i < n:
        if bad[i]:
            j = i
            while j < n and bad[j]:
                j += 1
            if j - i <= 2:
                out[i:j] = med[i:j]
            i = j
        else:
            i += 1
    return out


def valley(z, apex, step, s, cap=80, hyst=None):
    """Walk outward from apex; the valley is the running minimum, confirmed
    once the trace climbs back hyst above it (hysteresis, so noise ripples on
    the flank do not count).  Returns (index, found_real_valley)."""
    n = len(z)
    h = z[apex]
    hyst = max(3.0 * s, 0.02 * h) if hyst is None else hyst
    i = apex
    imin, vmin = apex, z[apex]
    for _ in range(cap):
        j = i + step
        if j < 0 or j >= n:
            break
        i = j
        if z[i] < vmin:
            vmin, imin = z[i], i
        elif z[i] > vmin + hyst:
            return imin, True
    return imin, False


def halfwidths(z, apex, lv, rv):
    h = z[apex]
    lvl = 0.5 * h
    out = []
    for step, lim in ((-1, lv), (1, rv)):
        i = apex
        while (i - lim) * step < 0 and z[i + step] > lvl:
            i += step
        j = i + step
        if (j - lim) * step > 0 or z[j] > lvl:
            out.append(max(1.0, abs(i - apex)))
            continue
        # linear interpolation between i (above) and j (below)
        f = (z[i] - lvl) / max(z[i] - z[j], 1e-12)
        out.append(max(0.5, abs(i - apex) + f))
    return out[0], out[1]


def bounds_threshold(z, apex, s, k):
    """W2: first scan below k% of the apex height on each side; if a valley
    comes first, stop at the valley (perpendicular drop)."""
    h = z[apex]
    res = []
    for step in (-1, 1):
        v, _ = valley(z, apex, step, s)
        i = apex
        while i != v and z[i] > k / 100.0 * h:
            i += step
        res.append(i)
    return res[0], res[1]


def bounds_fwhm(z, apex, s, m=2.5):
    """W3: apex - m*hwL .. apex + m*hwR (asymmetric half-widths), clipped at valleys."""
    lv, _ = valley(z, apex, -1, s)
    rv, _ = valley(z, apex, 1, s)
    hl, hr = halfwidths(z, apex, lv, rv)
    lo = max(lv, int(np.floor(apex - m * hl)))
    hi = min(rv, int(np.ceil(apex + m * hr)))
    return lo, hi


def bounds_d1(z, apex, s, kd=2.0):
    """W4: walk out past the steepest slope until |dz/dt| (SG 7/2 derivative)
    stays below kd * its noise for 3 scans; clipped at valleys."""
    d1 = savgol_filter(z, 7, 2, deriv=1, mode="interp")
    sd = 1.4826 * np.median(np.abs(d1 - np.median(d1))) + 1e-12
    out = []
    for step in (-1, 1):
        v, _ = valley(z, apex, step, s)
        # steepest point on this flank
        idx = np.arange(apex, v + step, step) if v != apex else np.array([apex])
        sl = -step * d1[idx]  # positive on the flank going down outward
        k0 = int(np.argmax(sl)) if idx.size else 0
        i = int(idx[k0])
        cnt = 0
        while i != v:
            if abs(d1[i]) < kd * sd:
                cnt += 1
                if cnt >= 3:
                    i -= 2 * step
                    break
            else:
                cnt = 0
            i += step
        out.append(i)
    return out[0], out[1]


def bounds_d2_repo(z, apex, lv, rv):
    """W0 exactly as genotyping.PeakPicker._onset_end (onset/end from the
    SG 7/2 second derivative > 3*MAD), given valley bounds."""
    yy = savgol_filter(z, 7, 2, mode="interp")
    d2 = np.gradient(np.gradient(yy))
    s2 = 1.4826 * np.median(np.abs(d2 - np.median(d2)))
    th = 3.0 * s2
    onset = end = None
    for i in range(lv, max(lv, apex - 1)):
        if d2[i] > th and d2[i + 1] > th:
            onset = i
            break
    for i in range(rv, apex + 1, -1):
        if d2[i] > th and d2[i - 1] > th:
            end = i
            break
    return (lv if onset is None else onset), (rv if end is None else end)


# ------------------------------------------------------------- integration
def integrate(z, lo, hi, base="zero", clip=False):
    """Area of z over [lo, hi].  base='zero' (trace already baseline-corrected)
    or 'line' (straight line between the two end samples, B4 / manual drag).
    clip=True: sum of positive parts only (repo A0); else trapezoid (A1)."""
    lo, hi = int(lo), int(hi)
    if hi - lo < 2:
        return NAN
    seg = np.asarray(z[lo:hi + 1], float)
    if base == "line":
        seg = seg - np.linspace(seg[0], seg[-1], seg.size)
    if clip:
        return float(np.clip(seg, 0, None).sum())
    return float(_trapz(seg))


def tangent_skim(z, clicks, s, k=2.0, rider_frac=0.3):
    """A3: perpendicular drop, except that a small peak (< rider_frac of the
    neighbour it shares a valley with) is skimmed off the neighbour's tail by
    a straight tangent line from the valley; the neighbour keeps the area under
    the skim line."""
    ap = [refine_apex(z, c) for c in clicks]
    bnds = resolve_overlaps(z, clicks, [tuple(bounds_threshold(z, a, s, k)) for a in ap])
    bnds = [list(b) for b in bnds]
    areas = [integrate(z, lo, hi) for lo, hi in bnds]
    for i, a in enumerate(ap):
        for j in (i - 1, i + 1):
            if j < 0 or j >= len(ap):
                continue
            if z[a] >= rider_frac * z[ap[j]]:
                continue
            step = 1 if j < i else -1           # rider after (step +1) or before parent
            v = bnds[i][0] if step == 1 else bnds[i][1]
            far = bnds[i][1] if step == 1 else bnds[i][0]
            # rider must share a raised valley with the parent
            if z[v] < max(3 * s, 0.02 * z[a]):
                continue
            idx = np.arange(a + step, far + step, step)
            if idx.size == 0:
                continue
            slope = (z[idx] - z[v]) / (idx - v)
            t = int(idx[np.argmin(slope)]) if step == 1 else int(idx[np.argmax(slope)])
            lo, hi = (v, t) if step == 1 else (t, v)
            seg = z[lo:hi + 1]
            line = np.linspace(z[lo], z[hi], seg.size)
            rider = float(_trapz(seg - line))
            under = float(_trapz(line))
            areas[i] = rider
            areas[j] = areas[j] + under
            break
    return areas


# ------------------------------------------------------------------ peak fits
def emg(x, A, mu, sig, tau):
    """Area-A exponentially modified Gaussian (numerically stable)."""
    sig = max(sig, 1e-3)
    tau = max(tau, 1e-3)
    u = (x - mu) / sig
    zz = (sig / tau - u) / np.sqrt(2.0)
    out = np.empty_like(x, dtype=float)
    pos = zz >= 0
    out[pos] = np.exp(-0.5 * u[pos] ** 2) * erfcx(zz[pos])
    neg = ~pos
    a = 0.5 * (sig / tau) ** 2 - u[neg] * sig / tau
    out[neg] = np.exp(a) * erfc(zz[neg])
    return A * out / (2.0 * tau)


def gauss(x, A, mu, sig):
    sig = max(sig, 1e-3)
    return A * np.exp(-0.5 * ((x - mu) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))


def _init_shape(z, apex, s):
    lv, _ = valley(z, apex, -1, s)
    rv, _ = valley(z, apex, 1, s)
    hl, hr = halfwidths(z, apex, lv, rv)
    sig = max(0.8, hl / 1.1774)
    tau = max(0.3 * sig, (hr - hl) / 1.1774)
    return sig, tau


def fit_cluster(z, clicks, s, model="emg", shared=False, extras=2, robust=True,
                window=None, assign_extras=True, return_model=False):
    """A5/A6/A7.  Joint least-squares fit of all clicked peaks (plus up to
    `extras` residual-driven extra components: +A shoulders, unclicked
    neighbours) and a linear background in a window around the cluster.
    Returns areas per click (extras assigned to the nearest click to their
    left, i.e. the main they trail; spike-narrow extras are dropped)."""
    n = len(z)
    ap = [refine_apex(z, c) for c in clicks]
    if window is None:
        lo0, _ = bounds_threshold(z, ap[0], s, 1)
        _, hi0 = bounds_threshold(z, ap[-1], s, 1)
        sig0, tau0 = _init_shape(z, ap[0], s)
        lo = max(0, lo0 - int(3 * sig0) - 2)
        hi = min(n - 1, hi0 + int(3 * (sig0 + tau0)) + 4)
    else:
        lo, hi = window
    x = np.arange(lo, hi + 1, dtype=float)
    yw = np.asarray(z[lo:hi + 1], float)
    if x.size < 8:
        return [NAN] * len(clicks)
    xc = 0.5 * (lo + hi)

    mus = [float(a) for a in ap]
    shapes = [_init_shape(z, a, s) for a in ap]
    heights = [max(z[a], 3 * s) for a in ap]

    def build(mus, shapes, heights):
        p, lb, ub = [], [], []
        if shared:
            sg = float(np.median([sh[0] for sh in shapes]))
            ta = float(np.median([sh[1] for sh in shapes]))
            p += [sg] + ([ta] if model == "emg" else [])
            lb += [0.5] + ([0.05] if model == "emg" else [])
            ub += [max(3.0, 3 * sg)] + ([max(3.0, 5 * sg + 3 * ta)] if model == "emg" else [])
        for m, sh, h in zip(mus, shapes, heights):
            sg, ta = sh
            A = h * sg * np.sqrt(2 * np.pi) * (1 + 0.5 * ta / sg if model == "emg" else 1)
            p += [A, m]
            lb += [0.0, m - 6]
            ub += [np.inf, m + 6]
            if not shared:
                p += [sg] + ([ta] if model == "emg" else [])
                lb += [0.5] + ([0.05] if model == "emg" else [])
                ub += [max(3.0, 3 * sg)] + ([max(3.0, 5 * sg + 3 * ta)] if model == "emg" else [])
        b0 = float(np.median(np.r_[yw[:3], yw[-3:]]))
        p += [b0, 0.0]
        lb += [-np.inf, -np.inf]
        ub += [np.inf, np.inf]
        p = np.clip(np.array(p, float), np.array(lb) + 1e-9, np.array(ub) - 1e-9)
        return p, np.array(lb, float), np.array(ub, float)

    def unpack(p, k):
        comps = []
        i = 0
        if shared:
            sg = p[0]
            ta = p[1] if model == "emg" else None
            i = 2 if model == "emg" else 1
        for _ in range(k):
            A, m = p[i], p[i + 1]
            i += 2
            if not shared:
                sg = p[i]
                ta = p[i + 1] if model == "emg" else None
                i += 2 if model == "emg" else 1
            comps.append((A, m, sg, ta))
        return comps, p[i], p[i + 1]

    def model_f(p, k):
        comps, b0, b1 = unpack(p, k)
        f = b0 + b1 * (x - xc)
        for A, m, sg, ta in comps:
            f = f + (emg(x, A, m, sg, ta) if model == "emg" else gauss(x, A, m, sg))
        return f, comps

    def solve(mus, shapes, heights):
        p0, lb, ub = build(mus, shapes, heights)
        k = len(mus)
        try:
            r = least_squares(lambda p: (model_f(p, k)[0] - yw) / s, p0, bounds=(lb, ub),
                              loss="soft_l1" if robust else "linear", f_scale=3.0,
                              x_scale="jac", max_nfev=400 * len(p0))
        except Exception:
            return None
        return r

    r = solve(mus, shapes, heights)
    if r is None:
        return [NAN] * len(clicks)
    k = len(mus)
    for _ in range(extras):
        f, comps = model_f(r.x, k)
        res = gaussian_filter1d(yw - f, 1.0)
        j = int(np.argmax(res))
        hmax = max(c[0] for c in comps) / (np.sqrt(2 * np.pi) * max(1.0, comps[0][2]))
        if res[j] < max(5 * s, 0.01 * hmax):
            break
        mus2 = [c[1] for c in comps] + [x[j]]
        shapes2 = [(c[2], c[3] if c[3] is not None else 0.5) for c in comps] + [shapes[0]]
        heights2 = [c[0] / (np.sqrt(2 * np.pi) * c[2]) for c in comps] + [res[j]]
        r2 = solve(mus2, shapes2, heights2)
        if r2 is None or r2.cost >= r.cost * 0.97:
            break
        r, k = r2, k + 1
    _, comps = model_f(r.x, k)
    areas = [comps[i][0] for i in range(len(clicks))]
    if assign_extras:
        cm = [c[1] for c in comps[:len(clicks)]]
        for A, m, sg, ta in comps[len(clicks):]:
            if sg < 1.0 and (ta is None or ta < 1.0):
                continue                     # spike, not a peak
            left = [i for i in range(len(clicks)) if cm[i] <= m]
            if not left:
                if m < cm[0] - 4 * comps[0][2]:
                    continue                 # unrelated, before the cluster
                i = 0
            else:
                i = left[-1]
            # an extra far beyond the last main is not its shoulder
            if i == len(clicks) - 1 and m - cm[i] > 40:
                continue
            areas[i] += A
    if not np.all(np.isfinite(areas)):
        return [NAN] * len(clicks)
    if return_model:
        f, _ = model_f(r.x, k)
        return [float(a) for a in areas], comps, x, f
    return [float(a) for a in areas]


# ----------------------------------------------------- per-click method wrappers
def per_click(z, clicks, fn):
    out = []
    for c in clicks:
        try:
            out.append(fn(c))
        except Exception:
            out.append(NAN)
    return out


def m_repo_valley(y, clicks, tol=3):
    """Current default: genotyping.PeakPicker._numeric_peak (W1 + B4 + A0)."""
    rp = RepoPicker(y)

    def f(c):
        v = rp.numeric_peak(c)
        if v is None or abs(v["apex"] - c) > tol:
            return NAN
        return v["area"]
    return per_click(y, clicks, f)


def m_repo_d2(y, clicks, tol=3):
    """Repo 2nd-derivative onset/end as boundaries, line baseline, clipped sum."""
    rp = RepoPicker(y)

    def f(c):
        v = rp.numeric_peak(c)
        if v is None or abs(v["apex"] - c) > tol:
            return NAN
        return integrate(y, v["onset"], v["end"], base="line", clip=True)
    return per_click(y, clicks, f)


def m_repo_valley_zero(y, clicks, tol=3):
    """Repo valleys as bounds, but area above the global (corrected) zero."""
    rp = RepoPicker(y)

    def f(c):
        v = rp.numeric_peak(c)
        if v is None or abs(v["apex"] - c) > tol:
            return NAN
        return integrate(y, v["left"], v["right"], base="zero", clip=False)
    return per_click(y, clicks, f)


def m_repo_gauss(y, clicks, tol=3):
    """Current 'gauss' finder: _gauss_fit on the valley window (constant bg)."""
    rp = RepoPicker(y)

    def f(c):
        v = rp.numeric_peak(c)
        if v is None or abs(v["apex"] - c) > tol:
            return NAN
        g = rp.gauss(v)
        return NAN if g is None else g["area"]
    return per_click(y, clicks, f)


def bounds_for(z, c, s, W, **kw):
    a = refine_apex(z, c)
    if W == "W2":
        return bounds_threshold(z, a, s, kw.get("k", 2))
    if W == "W3":
        return bounds_fwhm(z, a, s, kw.get("m", 2.5))
    if W == "W4":
        return bounds_d1(z, a, s)
    if W == "W0":
        lv, _ = valley(z, a, -1, s)
        rv, _ = valley(z, a, 1, s)
        return bounds_d2_repo(z, a, lv, rv)
    raise ValueError(W)


def hidden_valley(z, a, b):
    """Split point between two neighbouring apexes a < b: the lowest point if
    the trace dips between them, else (a shoulder with no dip) the scan of
    greatest upward curvature (SG 7/2 second derivative), the hidden valley."""
    seg = z[a:b + 1]
    i = int(np.argmin(seg))
    if 0 < i < len(seg) - 1:
        return a + i
    d2 = savgol_filter(z, 7, 2, deriv=2, mode="interp")[a + 1:b]
    return a + 1 + int(np.argmax(d2)) if d2.size else (a + b) // 2


def resolve_overlaps(z, clicks, bnds):
    """Neighbouring peaks whose bounds overlap are split at their hidden
    valley (perpendicular drop)."""
    order = sorted(range(len(clicks)), key=lambda i: clicks[i])
    for p, q in zip(order[:-1], order[1:]):
        if bnds[p] is None or bnds[q] is None:
            continue
        if bnds[p][1] > bnds[q][0]:
            a, b = sorted((refine_apex(z, clicks[p]), refine_apex(z, clicks[q])))
            v = hidden_valley(z, a, b) if b - a > 2 else (a + b) // 2
            bnds[p] = (bnds[p][0], v)
            bnds[q] = (v, bnds[q][1])
    return bnds


def m_bounds(z, clicks, W, base="zero", clip=False, s=None, shift=0, **kw):
    s = noise_sigma(z) if s is None else s
    bnds = []
    for c in clicks:
        try:
            bnds.append(tuple(bounds_for(z, c, s, W, **kw)))
        except Exception:
            bnds.append(None)
    bnds = resolve_overlaps(z, clicks, bnds)
    out = []
    for b in bnds:
        out.append(NAN if b is None else integrate(z, b[0] - shift, b[1] + shift, base=base, clip=clip))
    return out


def m_single_emg(z, clicks, s=None):
    """A5: each click fitted on its own (EMG + linear bg) in its valley window."""
    s = noise_sigma(z) if s is None else s
    out = []
    for c in clicks:
        a = refine_apex(z, c)
        lv, _ = valley(z, a, -1, s)
        rv, _ = valley(z, a, 1, s)
        lo, hi = max(0, lv - 1), min(len(z) - 1, rv + 1)
        try:
            out.append(fit_cluster(z, [a], s, "emg", extras=0, window=(lo, hi))[0])
        except Exception:
            out.append(NAN)
    return out


def m_single_gauss(z, clicks, s=None):
    s = noise_sigma(z) if s is None else s
    out = []
    for c in clicks:
        a = refine_apex(z, c)
        lv, _ = valley(z, a, -1, s)
        rv, _ = valley(z, a, 1, s)
        try:
            out.append(fit_cluster(z, [a], s, "gauss", extras=0, robust=False,
                                   window=(max(0, lv - 1), min(len(z) - 1, rv + 1)))[0])
        except Exception:
            out.append(NAN)
    return out


def group_clicks(clicks, gap=60):
    groups, cur = [], [0]
    order = sorted(range(len(clicks)), key=lambda i: clicks[i])
    cur = [order[0]]
    for i in order[1:]:
        if clicks[i] - clicks[cur[-1]] <= gap:
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    return groups


def m_joint(z, clicks, model="emg", shared=False, extras=2, robust=True, s=None,
            wshift=0):
    """A6/A7: joint fit per cluster of neighbouring clicks."""
    s = noise_sigma(z) if s is None else s
    out = [NAN] * len(clicks)
    for g in group_clicks(clicks):
        cl = [clicks[i] for i in g]
        try:
            win = None
            if wshift:
                ap = [refine_apex(z, c) for c in cl]
                lo0, _ = bounds_threshold(z, ap[0], s, 1)
                _, hi0 = bounds_threshold(z, ap[-1], s, 1)
                sig0, tau0 = _init_shape(z, ap[0], s)
                lo = max(0, lo0 - int(3 * sig0) - 2 - wshift)
                hi = min(len(z) - 1, hi0 + int(3 * (sig0 + tau0)) + 4 + wshift)
                win = (lo, hi)
            a = fit_cluster(z, cl, s, model, shared=shared, extras=extras,
                            robust=robust, window=win)
        except Exception:
            a = [NAN] * len(cl)
        for i, v in zip(g, a):
            out[i] = v
    return out


def m_skim(z, clicks, s=None):
    s = noise_sigma(z) if s is None else s
    out = [NAN] * len(clicks)
    for g in group_clicks(clicks):
        try:
            a = tangent_skim(z, [clicks[i] for i in g], s)
        except Exception:
            a = [NAN] * len(g)
        for i, v in zip(g, a):
            out[i] = v
    return out


def m_bounds_raw(y, clicks, W, s=None, shift=0, **kw):
    """P0 + B4: bounds found on the raw trace less a constant local floor
    (10th percentile of +-100 scans round the clicks; without it k% of
    "height" would include the baseline offset), area above the straight
    line between the two bound samples of the RAW trace, clipped sum (A0)
    -- the automatic version of a manual drag."""
    y = np.asarray(y, float)
    lo = max(0, min(clicks) - 100)
    hi = min(len(y), max(clicks) + 100)
    zl = y - np.percentile(y[lo:hi], 10)
    s = noise_sigma(y) if s is None else s
    bnds = []
    for c in clicks:
        try:
            bnds.append(tuple(bounds_for(zl, c, s, W, **kw)))
        except Exception:
            bnds.append(None)
    bnds = resolve_overlaps(zl, clicks, bnds)
    return [NAN if b is None else integrate(y, b[0] - shift, b[1] + shift, base="line", clip=True)
            for b in bnds]
