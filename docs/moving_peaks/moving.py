"""Moving-peak engine (prototype).

For one plate run twice (Run01 / Run02, same or different cycling
temperature) it

1. finds the main (wild-type homoduplex) peak in every well;
2. learns the run's wild-type background around the main peak from the
   wells themselves (no marks needed): a per-offset upper percentile of all
   wells' profiles, recomputed without the wells that carry extra peaks;
3. picks the peaks that stand above that background, as offsets from the
   main peak;
4. estimates the plate's common stretch s between the runs (the mode of
   Run02/Run01 offset ratios over all wells);
5. matches each well's peaks between the runs: a peak that sits at s times
   its Run01 offset is "consistent"; leftover peaks are paired by order and
   relative height, and a pair whose ratio is far from s is a MOVING peak:
   a species whose stability differs from the plate's normal duplexes;
6. checks mass action where two homoduplexes and two heteroduplexes are
   present: each heteroduplex area ~ sqrt(homo1 * homo2).

Usage:  python moving.py RUN01_DIR RUN02_DIR [OUT_PREFIX]
"""
import sys, csv, math
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
from pathlib import Path
from scipy.signal import find_peaks, savgol_filter
from scipy.ndimage import maximum_filter1d, median_filter
import analyzer_core as ac

WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
OFF = np.arange(-80, 360)          # offsets from the main peak, scans
NO_PRODUCT_FRAC = 0.10             # main peak below this x plate median = no product


def trace(path, col=2):
    d = ac.load_trace(Path(path))
    y = np.asarray(d.acgt[:, col], float)
    yc = y - ac.background_baseline(y, 101)
    return yc, savgol_filter(yc, 7, 2)


def noise_of(ys):
    d = np.diff(ys)
    return 1.4826 * np.median(np.abs(d - np.median(d))) / math.sqrt(2) + 1e-9


def fwhm(y, p):
    h = y[p] / 2; l = r = p
    while l > 0 and y[l] > h: l -= 1
    while r < len(y) - 1 and y[r] > h: r += 1
    return max(r - l, 3)


def area(yc, p):
    w = fwhm(yc, p)
    return float(yc[max(0, p - w):p + w + 1].sum())


def main_apex(ys, lo, hi, sat_frac=0.97):
    """Apex of the main peak; for a flat (saturated) top, the plateau's middle."""
    p = lo + int(np.argmax(ys[lo:hi])); top = ys[p]
    l = r = p
    while l > lo and ys[l - 1] >= sat_frac * top: l -= 1
    while r < hi - 1 and ys[r + 1] >= sat_frac * top: r += 1
    return (l + r) // 2


def profile(ys, main):
    idx = np.clip(main + OFF, 0, len(ys) - 1)
    return ys[idx] / max(ys[main], 1e-9)


class Run:
    def __init__(self, folder, col=2, q=90, snr=6.0, min_excess=0.008, max_fwhm=14):
        self.folder = Path(folder); self.name = self.folder.name
        self.tr = {}
        for w in WELLS:
            p = self.folder / f"{w}.rsd"
            if p.exists():
                self.tr[w] = trace(p, col)
        # main peak: the tallest peak near the plate's typical apex
        am = np.median([int(np.argmax(ys)) for _, ys in self.tr.values()])
        lo, hi = max(0, int(am - 400)), int(am + 400)
        self.main = {w: main_apex(ys, lo, hi) for w, (_, ys) in self.tr.items()}
        # a well whose main peak ran late (D09, 220822 Run02, +790 scans):
        # look further on the LATE side only -- the early side holds primer /
        # primer-dimer peaks, which are big exactly in no-product wells
        # (F01/G01 110214 Run02: ~53000 at scan ~2040) -- and accept only a
        # full-size peak there
        hmed = float(np.median([ys[self.main[w]] for w, (_, ys) in self.tr.items()]))
        self.moved_main = []
        for w, (_, ys) in self.tr.items():
            if ys[self.main[w]] < NO_PRODUCT_FRAC * hmed:
                lo2, hi2 = int(am), min(len(ys), int(am + 900))
                q = main_apex(ys, lo2, hi2)
                if ys[q] >= 0.5 * hmed:
                    self.main[w] = q; self.moved_main.append(w)
        # no product: the main peak is a tiny fraction of the plate's typical
        # main peak (F01/G01 on 110214_P2F6: 0.4-1 %, next lowest well 41 %).
        # Such wells get no call; everything relative to their "main" is noise.
        H = {w: ys[self.main[w]] for w, (_, ys) in self.tr.items()}
        med = float(np.median(list(H.values())))
        self.no_product = sorted(w for w, h in H.items() if h < NO_PRODUCT_FRAC * med)
        for w in self.no_product:
            del self.tr[w], self.main[w]
        self.prof = {w: profile(ys, self.main[w]) for w, (_, ys) in self.tr.items()}
        self.q, self.snr, self.min_excess, self.max_fwhm = q, snr, min_excess, max_fwhm
        # residual over a 31-scan running median: removes the broad wild-type
        # tail, keeps narrow duplex peaks.  Per offset, the spread of the
        # residual across the plate's wells is the wild-type ripple there.
        self.res = {w: p - median_filter(p, size=31, mode="nearest") for w, p in self.prof.items()}
        R = np.array(list(self.res.values()))
        med = np.median(R, axis=0)
        mad = 1.4826 * np.median(np.abs(R - med), axis=0)
        self.med = maximum_filter1d(med, 7)
        self.scale = maximum_filter1d(mad, 7) + 1e-4
        self.peaks = {w: self._peaks(w) for w in self.tr}
        self.n_clean = sum(1 for w in self.tr if not self.peaks[w])

    def _peaks(self, w, z_min=5.0, frac_min=0.008):
        """Narrow peaks that stand out from the other wells at the same offset."""
        yc, ys = self.tr[w]; m = self.main[w]; H = max(ys[m], 1e-9)
        z = (self.res[w] - self.med) / self.scale
        pk, _ = find_peaks(self.res[w], distance=4)
        out = []
        for i in pk:
            o = int(OFF[i]); q = m + o
            if abs(o) < 10 or z[i] < z_min or self.res[w][i] < frac_min: continue
            if not (0 <= q < len(ys)): continue
            if fwhm(self.res[w] - np.minimum(self.res[w], 0), int(i)) > self.max_fwhm: continue
            out.append(dict(off=o, scan=int(q), frac=float(ys[q] / H), excess=float(self.res[w][i]),
                            z=float(z[i]), area=area(yc, q)))
        return out


def warp_stretch(r1, r2, wells, lo=40, hi=330, min_corr=0.5):
    """Primary plate stretch: per well, the factor that best maps Run01's
    narrow-feature profile (residual, +lo..+hi scans) onto Run02's; the
    median over wells that fit well.  Returns (s, IQR, n wells)."""
    grid = np.exp(np.linspace(math.log(0.4), math.log(2.5), 300))
    x2 = np.arange(lo, hi); best = []
    for w in wells:
        y2 = np.interp(x2, OFF, r2.res[w]); y2 = y2 - y2.mean()
        cc = []
        for s in grid:
            y1 = np.interp(x2 / s, OFF, r1.res[w]); y1 = y1 - y1.mean()
            cc.append(float((y1 * y2).sum() / (np.linalg.norm(y1) * np.linalg.norm(y2) + 1e-12)))
        k = int(np.argmax(cc))
        if cc[k] >= min_corr: best.append(grid[k])
    if not best:
        return 1.0, (1.0, 1.0), 0
    return float(np.median(best)), tuple(np.percentile(best, [25, 75])), len(best)


def plate_stretch(r1, r2, wells, tol_abs=8, tol_rel=0.07):
    """The common Run02/Run01 stretch of offsets: the factor s that lets the
    most wells match at least one strong peak (|off| >= 40) between runs.
    Counting wells, not peak pairs, keeps noisy wells from steering it."""
    grid = np.exp(np.linspace(math.log(0.4), math.log(3.0), 800))
    score = np.zeros(len(grid))
    for w in wells:
        A = [a["off"] for a in r1.peaks[w] if abs(a["off"]) >= 40]
        B = np.array([b["off"] for b in r2.peaks[w]])
        if not A or not len(B): continue
        hit = np.zeros(len(grid), bool)
        for a in A:
            pred = grid * a
            err = np.abs(B[None, :] - pred[:, None]).min(1)
            hit |= err <= np.maximum(tol_abs, tol_rel * np.abs(pred))
        score += hit
    from scipy.ndimage import uniform_filter1d
    sm = uniform_filter1d(score, 9)
    k = int(np.argmax(sm))
    return float(grid[k]), int(score[k])


def match_well(p1, p2, s, tol_abs=8, tol_rel=0.07, move_rel=0.25):
    """Pair peaks between runs.  Returns list of (a, b, kind)."""
    pairs = []; used1 = set(); used2 = set()
    cand = []
    for i, a in enumerate(p1):
        for j, b in enumerate(p2):
            if a["off"] * b["off"] <= 0: continue
            err = abs(b["off"] - s * a["off"])
            if err <= max(tol_abs, tol_rel * abs(s * a["off"])):
                cand.append((err, i, j))
    for err, i, j in sorted(cand):
        if i in used1 or j in used2: continue
        used1.add(i); used2.add(j); pairs.append((p1[i], p2[j], "consistent"))
    # leftovers: pair by sign and order, prefer similar relative height
    l1 = [a for i, a in enumerate(p1) if i not in used1]
    l2 = [b for j, b in enumerate(p2) if j not in used2]
    cand = []
    for i, a in enumerate(l1):
        for j, b in enumerate(l2):
            if a["off"] * b["off"] <= 0: continue
            r = b["off"] / a["off"]
            if not (0.4 < r < 3.5): continue
            # order must agree with the consistent peaks (no crossing)
            cross = any((a["off"] - c1["off"]) * (b["off"] - c2["off"]) < 0 for c1, c2, _ in pairs)
            if cross: continue
            hsim = abs(math.log(max(a["frac"], 1e-4) / max(b["frac"], 1e-4)))
            if hsim > math.log(2.5): continue      # same species keeps a similar share
            cand.append((hsim + abs(math.log(r / s)), i, j))
    u1 = set(); u2 = set()
    for sc, i, j in sorted(cand):
        if i in u1 or j in u2: continue
        a, b = l1[i], l2[j]
        dev = (b["off"] / a["off"]) / s - 1
        kind = "MOVING" if abs(dev) > move_rel else "consistent"
        u1.add(i); u2.add(j); pairs.append((a, b, kind))
    for i, a in enumerate(l1):
        if i not in u1: pairs.append((a, None, "only Run01"))
    for j, b in enumerate(l2):
        if j not in u2: pairs.append((None, b, "only Run02"))
    pairs.sort(key=lambda t: (t[0] or t[1])["off"])
    return pairs


def mass_action(peaks, main_area):
    """For 2 homoduplexes + 2 heteroduplexes: ratio het / sqrt(homo1*homo2)."""
    homos = [p for p in peaks if -60 <= p["off"] < 0]
    hets = sorted([p for p in peaks if p["off"] > 0], key=lambda p: -p["area"])[:2]
    if not homos or len(hets) < 2:
        return None
    h = max(homos, key=lambda p: p["area"])
    g = math.sqrt(max(h["area"], 1) * max(main_area, 1))
    return [round(x["area"] / g, 2) for x in sorted(hets, key=lambda p: p["off"])]


def analyse(d1, d2, col=2):
    r1, r2 = Run(d1, col), Run(d2, col)
    wells = [w for w in WELLS if w in r1.tr and w in r2.tr]
    s, iqr, nw = warp_stretch(r1, r2, wells)
    s_pk, n = plate_stretch(r1, r2, wells)
    print(f"  plate stretch: profile fit {s:.3f} (IQR {iqr[0]:.2f}-{iqr[1]:.2f}, {nw} wells); "
          f"peak matching {s_pk:.3f} ({n} wells)")
    res = {}
    for w in wells:
        pr = match_well(r1.peaks[w], r2.peaks[w], s)
        res[w] = dict(pairs=pr,
                      ma1=mass_action(r1.peaks[w], area(r1.tr[w][0], r1.main[w])),
                      ma2=mass_action(r2.peaks[w], area(r2.tr[w][0], r2.main[w])))
    return r1, r2, s, n, res


def report(r1, r2, s, n, res, out=None):
    print(f"{r1.name}  vs  {r2.name}")
    print(f"  clean (no extra peak) wells used for the background: {r1.n_clean} / {r2.n_clean}")
    print(f"  no product (no call): Run01 {r1.no_product}, Run02 {r2.no_product}")
    print(f"  main peak far from the plate's (found in the wider search): Run01 {r1.moved_main}, Run02 {r2.moved_main}")
    print(f"  main peak median scan: {np.median(list(r1.main.values())):.0f} -> {np.median(list(r2.main.values())):.0f}")
    rows = []
    for w, r in res.items():
        for a, b, kind in r["pairs"]:
            rows.append(dict(well=w, kind=kind,
                             off1=a["off"] if a else "", off2=b["off"] if b else "",
                             ratio=round(b["off"] / a["off"], 3) if a and b else "",
                             dev_pct=round(100 * ((b["off"] / a["off"]) / s - 1), 1) if a and b else "",
                             frac1=round(a["frac"], 4) if a else "", frac2=round(b["frac"], 4) if b else "",
                             scan1=a["scan"] if a else "", scan2=b["scan"] if b else ""))
    if out:
        with open(out, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    mv = [x for x in rows if x["kind"] == "MOVING"]
    print(f"  wells with extra peaks: {len({x['well'] for x in rows})};  peak pairs consistent: "
          f"{sum(x['kind']=='consistent' for x in rows)}, MOVING: {len(mv)}, "
          f"only Run01: {sum(x['kind']=='only Run01' for x in rows)}, only Run02: {sum(x['kind']=='only Run02' for x in rows)}")
    for x in sorted(mv, key=lambda x: -abs(x["dev_pct"])):
        print(f"    MOVING {x['well']}: offset {x['off1']:>4} -> {x['off2']:>4} (x{x['ratio']}, "
              f"{x['dev_pct']:+.0f}% vs plate), height {100*x['frac1']:.1f}% -> {100*x['frac2']:.1f}% of main")
    return rows


if __name__ == "__main__":
    r1, r2, s, n, res = analyse(sys.argv[1], sys.argv[2])
    report(r1, r2, s, n, res, sys.argv[3] + "_pairs.csv" if len(sys.argv) > 3 else None)
    import pickle
    if len(sys.argv) > 3:
        pickle.dump(dict(s=s, res=res, main1=r1.main, main2=r2.main), open(sys.argv[3] + ".pkl", "wb"))
