"""Synthetic MegaBACE-like CE traces with known per-peak areas.

Calibrated loosely on a real CTCE run (010823 ... Run01 A01): peaks FWHM
4-20 scans, homoduplex pairs ~18 scans apart, heights 100-55,000 V, noise
3-10 V after the instrument filter, baselines 2-900 V with broad humps.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import gaussian_filter1d

from methods import emg, gauss

N = 700
X = np.arange(N, dtype=float)


def comp(A, mu, sig, tau):
    return emg(X, A, mu, sig, tau) if tau > 0.05 * sig else gauss(X, A, mu, sig)


def mode_of(A, mu, sig, tau):
    f = comp(A, mu, sig, tau)
    return int(np.argmax(f))


def area_for_height(h, sig, tau):
    f = comp(1.0, 350.0, sig, tau)
    return h / f.max()


def logu(rng, a, b):
    return float(np.exp(rng.uniform(np.log(a), np.log(b))))


def nuisance(rng, cond, H, centre):
    """Baseline, noise and spikes.  Returns (baseline, noise, spikes, info)."""
    off = rng.uniform(20, 200)
    base = np.full(N, off)
    info = {"drift": "flat"}
    if cond == "clean":
        sn = logu(rng, 2, 8)
    else:
        sn = logu(rng, 8, 40)
        kind = rng.choice(["linear", "curved", "step"])
        info["drift"] = str(kind)
        if kind == "linear":
            base += rng.uniform(-0.5, 0.5) * (X - centre)
        elif kind == "curved":
            amp = rng.uniform(0.01, 0.08) * H + rng.uniform(10, 60)
            w = rng.uniform(60, 150)
            base += amp * np.exp(-0.5 * ((X - centre - rng.uniform(-50, 50)) / w) ** 2)
            base += rng.uniform(-1, 1) * 2e-4 * (X - centre) ** 2
        else:
            amp = (rng.uniform(0.005, 0.03) * H + rng.uniform(10, 50)) * rng.choice([-1, 1])
            pos = centre + rng.choice([-1, 1]) * rng.uniform(70, 110)
            base += amp * 0.5 * (1 + np.tanh((X - pos) / 2.0))
    white = rng.normal(0, 1, N)
    col = gaussian_filter1d(white, 0.6)
    noise = sn * col / col.std()
    spikes = np.zeros(N)
    if cond == "dirty" and rng.random() < 0.3:
        for _ in range(rng.integers(1, 4)):
            j = int(np.clip(centre + rng.uniform(-100, 100), 1, N - 2))
            spikes[j] += rng.uniform(0.05, 0.5) * H
    info["noise"] = sn
    return base, noise, spikes, info


def shape(rng, tail=(0.2, 1.0)):
    sig = rng.uniform(2.0, 4.5)
    tau = rng.uniform(*tail) * sig
    return sig, tau


def scenario(name, rng, cond):
    """Returns dict(y, clicks, true (area per click), kind, signal, baseline, ...)."""
    peaks = []          # (A, mu, sig, tau, owner) owner = click index or -1
    nclick = 0
    kind = "pair"
    centre = 350.0
    if name in ("single_sym", "single_tail"):
        H = logu(rng, 100, 40000)
        sig, tau = shape(rng, (0.0, 0.0) if name == "single_sym" else (0.5, 2.0))
        A = area_for_height(H, sig, tau)
        peaks.append((A, centre, sig, tau, 0))
        nclick, kind = 1, "none"
    elif name.startswith("doublet"):
        Rs = float(name.split("_Rs")[1])
        H = logu(rng, 300, 40000)
        sig, tau = shape(rng)
        s1 = (sig, tau)
        s2 = (sig * rng.uniform(0.9, 1.1), tau * rng.uniform(0.9, 1.1))
        st = np.sqrt(sig ** 2 + tau ** 2)
        d = Rs * 4 * st
        ratio = logu(rng, 1, 50)
        A1 = area_for_height(H, *s1)
        A2 = A1 / ratio
        if rng.random() < 0.5:
            A1, A2 = A2, A1
        peaks += [(A1, centre - d / 2, *s1, 0), (A2, centre + d / 2, *s2, 1)]
        nclick = 2
    elif name == "rider":
        H = logu(rng, 3000, 40000)
        sig, tau = shape(rng, (1.0, 2.5))
        A1 = area_for_height(H, sig, tau)
        st = np.sqrt(sig ** 2 + tau ** 2)
        d = rng.uniform(2.5, 5.0) * st
        A2 = A1 * rng.uniform(0.01, 0.05)
        s2 = (sig * rng.uniform(0.9, 1.1), tau * rng.uniform(0.5, 1.0))
        peaks += [(A1, centre - d / 2, sig, tau, 0), (A2, centre + d / 2, *s2, 1)]
        nclick = 2
    elif name == "shoulder":
        H = logu(rng, 300, 40000)
        sig, tau = shape(rng, (0.2, 0.8))
        gap = rng.uniform(20, 35)
        ratio = logu(rng, 1, 10)
        A1 = area_for_height(H, sig, tau)
        A2 = A1 / ratio
        if rng.random() < 0.5:
            A1, A2 = A2, A1
        for i, (A, mu) in enumerate(((A1, centre - gap / 2), (A2, centre + gap / 2))):
            fr = rng.uniform(0.1, 0.4)
            off = rng.uniform(6, 12)
            peaks.append((A * (1 - fr), mu, sig, tau, i))
            peaks.append((A * fr, mu + off, sig, tau, i))
        nclick = 2
    elif name == "ctce4":
        kind = "ctce"
        H = logu(rng, 300, 40000)
        sig, tau = shape(rng, (0.2, 1.0))
        p = logu(rng, 0.02, 0.5)
        h1 = 250.0
        h2 = h1 + rng.uniform(14, 22)
        e1 = h2 + rng.uniform(80, 130)
        e2 = e1 + rng.uniform(8, 16)
        w = [(1 - p) ** 2, p ** 2, p * (1 - p), p * (1 - p)]
        A0 = area_for_height(H, sig, tau) / max(w)
        for i, (mu, wi) in enumerate(zip((h1, h2, e1, e2), w)):
            sg = sig * rng.uniform(0.92, 1.08)
            if i >= 2:
                sg *= 1.3                    # heteroduplexes run broader
            ta = tau * rng.uniform(0.9, 1.1)
            peaks.append((A0 * wi * rng.uniform(0.9, 1.1), mu, sg, ta, i))
        nclick = 4
        centre = 0.5 * (h1 + e2)
    else:
        raise ValueError(name)
    sig_tr = np.zeros(N)
    true = np.zeros(nclick)
    heights = np.zeros(nclick)
    clicks = [0] * nclick
    mainA = np.zeros(nclick)
    for A, mu, sg, ta, o in peaks:
        f = comp(A, mu, sg, ta)
        sig_tr += f
        true[o] += A
        if A > mainA[o]:
            mainA[o] = A
            clicks[o] = int(np.argmax(f))
            heights[o] = f.max()
    Hmax = sig_tr.max()
    base, noise, spikes, info = nuisance(rng, cond, Hmax, centre)
    clicks = [int(c + rng.integers(-1, 2)) for c in clicks]
    y = sig_tr + base + noise + spikes
    return dict(y=y, clicks=clicks, true=true, kind=kind, signal=sig_tr,
                baseline=base, heights=heights, noise=info["noise"],
                drift=info["drift"], spiked=bool(spikes.any()))


SCENARIOS = ["single_sym", "single_tail", "doublet_Rs0.5", "doublet_Rs0.75",
             "doublet_Rs1.0", "doublet_Rs1.5", "rider", "shoulder", "ctce4"]


def ratio_of(areas, kind, true):
    """The fraction genotyping uses: minor/(sum) for a pair (minor = the
    truly smaller one), mass-action p for a CTCE 4-species cluster."""
    a = np.asarray(areas, float)
    if kind == "pair":
        if not np.all(np.isfinite(a)) or a.sum() <= 0:
            return np.nan
        i = int(np.argmin(true))
        return float(a[i] / a.sum())
    if kind == "ctce":
        a = np.where(np.isfinite(a) & (a > 0), a, 0.0)   # absent species drop out
        tot = a.sum()
        if tot <= 0:
            return np.nan
        p = (a[1] + (a[2] + a[3]) / 2.0) / tot
        return float(min(p, 1 - p))
    return np.nan
