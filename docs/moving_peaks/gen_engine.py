"""General CTCE mutation engine (prototype) -- features per well.

Nothing here is specific to one fragment or to temperature.  Per plate:

1. signal = channel 2; main peak = tallest peak near the plate's typical
   position (middle of the plateau when saturated);
2. no product: main peak < 10 % of the plate median;
3. saturation repair: the main peak's height and area are rebuilt from the
   unsaturated crosstalk channel (0, 1 or 3, whichever tracks channel 2
   best), times the plate's channel-2/crosstalk ratio;
4. every well's profile around its main peak (fraction of the repaired main
   height) is compared with the plate's other wells at the same offset:
   residual over a 31-scan running median -> robust z per offset;
5. features: strongest unusual peak before / after the main peak, number
   of significant narrow peaks, extra area fraction, main-shape deviation
   from the plate's typical main peak, best two-peak (heteroduplex-like)
   pattern.

Usage: python gen_engine.py  -> writes t96_features.csv
"""
import sys, json, csv, math, os
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
from pathlib import Path
from scipy.signal import find_peaks, savgol_filter
from scipy.ndimage import median_filter, maximum_filter1d
import analyzer_core as ac

WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
OFF = np.arange(-80, 360)
SIG = 2
NO_PRODUCT_FRAC = 0.10
SAT = 60000


def bc(y):
    return y - ac.background_baseline(y, 101)


def noise_of(ys):
    d = np.diff(ys)
    return 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2) + 1e-9


def fwhm(y, p):
    h = y[p] / 2; l = r = p
    while l > 0 and y[l] > h: l -= 1
    while r < len(y) - 1 and y[r] > h: r += 1
    return max(r - l, 3)


def main_apex(ys, lo, hi, sat_frac=0.97):
    lo = max(0, lo); hi = min(len(ys), hi)
    p = lo + int(np.argmax(ys[lo:hi])); top = ys[p]; l = r = p
    while l > lo and ys[l - 1] >= sat_frac * top: l -= 1
    while r < hi - 1 and ys[r + 1] >= sat_frac * top: r += 1
    return (l + r) // 2


def load_plate(folder):
    T = {}
    for w in WELLS:
        p = Path(folder) / f"{w}.rsd"
        if p.exists():
            try:
                A = np.asarray(ac.load_trace(p).acgt, float)
            except Exception:
                continue
            raw = A[:, SIG].copy()
            Ab = np.column_stack([bc(A[:, c]) for c in range(4)])
            T[w] = dict(raw=raw, A=Ab, ys=savgol_filter(Ab[:, SIG], 7, 2))
    return T


def plate_features(folder):
    T = load_plate(folder)
    if len(T) < 24:
        return []
    am = np.median([int(np.argmax(t["ys"])) for t in T.values()])
    for t in T.values():
        t["m"] = main_apex(t["ys"], int(am - 400), int(am + 400))
        t["h"] = t["ys"][t["m"]]
    hmed = float(np.median([t["h"] for t in T.values()]))
    for t in T.values():            # late-running main peak: look further, late side only
        if t["h"] < NO_PRODUCT_FRAC * hmed:
            q = main_apex(t["ys"], int(am), int(am + 900))
            if t["ys"][q] >= 0.5 * hmed:
                t["m"] = q; t["h"] = t["ys"][q]
    # crosstalk channel and ratio, from unsaturated main peaks of this plate
    best = None
    for c in (0, 1, 3):
        r = []
        for t in T.values():
            m = t["m"]
            if t["raw"][m] < 0.9 * SAT and t["h"] > 0.2 * hmed and t["A"][m, c] > 200:
                r.append(t["ys"][m] / t["A"][m, c])
        if len(r) >= 5:
            cv = np.std(r) / np.mean(r)
            if best is None or cv < best[2]:
                best = (c, float(np.median(r)), cv)
    xc, xk = (best[0], best[1]) if best and best[2] < 0.25 else (None, None)
    for t in T.values():
        m = t["m"]
        sat = t["raw"][max(0, m - 3):m + 4].max() >= SAT
        t["sat"] = bool(sat)
        if sat and xc is not None:
            x = t["A"][:, xc]
            t["H"] = float(x[m] * xk)
            w = fwhm(x, m); t["Amain"] = float(x[max(0, m - w):m + w + 1].sum() * xk)
        else:
            t["H"] = float(max(t["h"], 1e-9))
            w = fwhm(t["ys"], m); t["Amain"] = float(t["A"][max(0, m - w):m + w + 1, SIG].sum())
    Hmed = float(np.median([t["H"] for t in T.values()]))
    nop = {w for w, t in T.items() if t["h"] < NO_PRODUCT_FRAC * hmed}
    W = [w for w in T if w not in nop]
    # profiles as a fraction of the (repaired) main height
    for w in W:
        t = T[w]; idx = np.clip(t["m"] + OFF, 0, len(t["ys"]) - 1)
        p = t["ys"][idx] / t["H"]
        p = np.minimum(p, 1.5)            # clipped main region is not information
        t["prof"] = p
        t["res"] = p - median_filter(p, size=31, mode="nearest")
    if len(W) < 12:
        R = None
    else:
        R = np.array([T[w]["res"] for w in W]); P = np.array([T[w]["prof"] for w in W])
        med = maximum_filter1d(np.median(R, 0), 7)
        sc = maximum_filter1d(1.4826 * np.median(np.abs(R - np.median(R, 0)), 0), 7) + 1e-4
        pmed = np.median(P, 0)
    rows = []
    core = (OFF >= -30) & (OFF <= 30)
    for w in WELLS:
        if w not in T: continue
        t = T[w]
        f = dict(plate=Path(folder).name, well=w, main_rel=t["h"] / max(hmed, 1e-9),
                 H_rel=t["H"] / max(Hmed, 1e-9), sat=int(t["sat"]), xtalk=-1 if xc is None else xc)
        if w in nop or R is None:
            f.update(no_product=int(w in nop)); rows.append(f); continue
        f["no_product"] = 0
        z = (t["res"] - med) / sc
        res = t["res"]
        pk, _ = find_peaks(res, distance=4)
        sig = []
        for i in pk:
            o = OFF[i]
            if abs(o) < 8 or z[i] < 5 or res[i] < 0.005: continue
            if fwhm(res - np.minimum(res, 0), int(i)) > 14: continue
            q = t["m"] + o
            if not (0 <= q < len(t["ys"])): continue
            wd = fwhm(t["ys"] - np.minimum(t["ys"], 0), q)
            a = float(t["A"][max(0, q - wd):q + wd + 1, SIG].sum())
            # height / area above the local background (residual over the
            # running median): a peak sitting on a hump is not inflated
            rw = fwhm(res - np.minimum(res, 0), int(i))
            ra = float(np.clip(res[max(0, i - rw):i + rw + 1], 0, None).sum())
            sig.append((int(o), float(z[i]), float(res[i]), a, ra, rw))
        before = [s for s in sig if s[0] < 0]; after = [s for s in sig if s[0] > 0]
        f["n_sig"] = len(sig)
        f["zmax_before"] = max([s[1] for s in before], default=0.0)
        f["zmax_after"] = max([s[1] for s in after], default=0.0)
        f["hmax_before"] = max([s[2] for s in before], default=0.0)
        f["hmax_after"] = max([s[2] for s in after], default=0.0)
        extra = sum(s[3] for s in sig)
        f["extra_frac"] = extra / (extra + max(t["Amain"], 1.0))
        # two strongest peaks after the main: heteroduplex-like pair?
        two = sorted(after, key=lambda s: -s[2])[:2]
        if len(two) == 2:
            a, b = sorted(two)
            f["pair_ratio_off"] = b[0] / a[0]
            f["pair_ratio_h"] = min(a[2], b[2]) / max(a[2], b[2])
            f["pair_min_h"] = min(a[2], b[2])
        else:
            f["pair_ratio_off"] = 0.0; f["pair_ratio_h"] = 0.0; f["pair_min_h"] = 0.0
        # most symmetric pair after the main: heteroduplexes form in equal
        # amounts (mass action), so equal area -- and equal height unless one
        # sits on something or the two are squeezed together (then the areas
        # overlap and only heights are compared)
        best = None
        for i1 in range(len(after)):
            for i2 in range(i1 + 1, len(after)):
                a, b = sorted((after[i1], after[i2]))
                hr = min(a[2], b[2]) / max(a[2], b[2]); ar = min(a[4], b[4]) / max(a[4], b[4], 1e-9)
                gap = b[0] - a[0]; pw = (a[5] + b[5]) / 2
                squeezed = gap < 2.5 * pw
                sym = hr if squeezed else math.sqrt(hr * ar)
                pscore = min(a[2], b[2]) * sym
                if best is None or pscore > best[0]:
                    best = (pscore, hr, ar, min(a[2], b[2]), min(a[1], b[1]), int(squeezed), gap / max(pw, 1), b[0] / max(a[0], 1))
        if best:
            (f["sym_score"], f["sym_hr"], f["sym_ar"], f["sym_min_h"], f["sym_min_z"], f["sym_squeezed"],
             f["sym_gap_w"], f["sym_off_ratio"]) = best
        else:
            for k in ("sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed", "sym_gap_w", "sym_off_ratio"):
                f[k] = 0.0
        # main-shape deviation (shoulder / unresolved homoduplex)
        f["shape_dev"] = float(np.abs(t["prof"][core] - pmed[core]).sum())
        f["offsets"] = " ".join(str(s[0]) for s in sig)
        rows.append(f)
    return rows


def unique_runs(index):
    """fragment -> list of distinct run folders (same run name copied in several places: keep one)."""
    out = {}
    for frag, dirs in index.items():
        seen = {}
        for d in dirs:
            name = Path(d).name
            if name not in seen or "Chris_96" in d:
                seen[name] = d
        out[frag] = sorted(seen.values())
    return out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    idx = unique_runs(json.load(open("t96_index.json")))
    jobs = [(f, d) for f, ds in idx.items() for d in ds]
    print(len(jobs), "plates", flush=True)
    rows = []
    with ProcessPoolExecutor(5) as ex:
        for (f, d), res in zip(jobs, ex.map(plate_features, [d for _, d in jobs], chunksize=2)):
            for r in res: r["fragment"] = f
            rows += res
    keys = ["fragment", "plate", "well", "no_product", "main_rel", "H_rel", "sat", "xtalk", "n_sig",
            "zmax_before", "zmax_after", "hmax_before", "hmax_after", "extra_frac",
            "pair_ratio_off", "pair_ratio_h", "pair_min_h", "shape_dev",
            "sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed", "sym_gap_w", "sym_off_ratio", "offsets"]
    with open("t96_features.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore"); wr.writeheader()
        for r in rows: wr.writerow(r)
    print(len(rows), "wells written")
