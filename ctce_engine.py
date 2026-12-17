"""General CTCE mutation engine: score every well of a run for a mutant.

Nothing here is specific to one fragment or to a temperature.  Per run:

1. signal: physical Ch2, the FAM-labelled sample (read straight from the
   instrument's channels, never via base letters -- see
   :mod:`megabace_channels`); main peak = tallest peak near
   the run's typical position (middle of the plateau when saturated);
2. no product: main peak below 300 counts, or below 10 % of the run's
   median main peak (taken over the wells above 300 counts, so a
   mostly empty plate does not lower it); low product: a main peak under
   5,000 counts is never called mutant -- poor PCR gives artefacts that look
   like duplexes; a mutant needs a heteroduplex pair: without one the well
   is wild type, whatever the model says;
3. saturation repair: a saturated main peak's height and area are rebuilt
   from the unsaturated channel FAM bleeds into best (whichever of Ch1,
   Ch3, Ch4 tracks the signal best; the internal standard's and the
   ET-ROX ladder's channels only when no other will do) times the run's
   signal/bleed ratio;
4. every well's profile around its main peak (a fraction of the repaired
   main height) is compared with the other wells at the same offset:
   residual over a 31-scan running median -> robust z per offset; peaks
   with z >= 5 are "unusual for this run";
5. features (unusual peaks before / after the main, the most symmetric
   heteroduplex-like pair, how common the pattern is on the run, ...) go to
   a gradient-boosted model trained on Christian Arstad's 96-tumour scoring
   and the SIDS scoring, which gives the probability of a mutant.

The model is stored as plain arrays (``models/ctce_gen1.npz``) and evaluated
with NumPy, so scoring needs no scikit-learn.

Peaks are named as duplexes (:mod:`ctce_duplex`): wild type = main peak;
heteroduplexes = a symmetric pair after it (they form in equal amounts, so
equal area -- and equal height unless one sits on something or the two are
squeezed together); mutant homoduplex = an unusual peak whose area fits mass
action with them.  The engine looks for one mutant; the operator's clicked
peaks are named for one or two (up to 9 peaks).

Areas: the main peak over its full width at half maximum (rebuilt when
saturated); every other peak above its local background (the 31-scan
running median), so a peak on the main peak's tail is not inflated.  The
same :func:`measure_peak` measures the engine's peaks and the operator's
clicked peaks, so the two are comparable.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

import ctce_duplex as D
import megabace_channels as MC
from scipy.ndimage import maximum_filter1d, median_filter
from scipy.signal import find_peaks, savgol_filter

ENGINE_VERSION = "gen-1"
MODEL_PATH = Path(__file__).resolve().parent / "models" / "ctce_gen1.npz"

WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
OFF = np.arange(-80, 360)          # scans around the main peak that are compared
SAMPLE_CHANNEL = MC.SAMPLE_CHANNEL  # physical channel of the sample (FAM), 1-based
SIG = SAMPLE_CHANNEL - 1           # its column in the engine's channel array (Ch1..Ch4)
NO_PRODUCT_FRAC = 0.10             # main peak below this x run median = no product
NO_PRODUCT_MIN = 300.0             # counts: a main peak below this is no product on any run
LOW_PRODUCT = 5000.0               # counts: a main peak below this is "low product", never mutant
SAT = 60000                        # raw counts: saturated
Z_SIG = 5.0                        # robust z for "unusual for this run"
BG_WIN = 31                        # running-median background window (scans)
SPIKE_FWHM = 3                     # a peak this narrow (scans) with the wrong colour: a spike
LADDER_REACH = 3                   # a sample-channel peak this close to a ladder peak is ladder

FEATURES = ["main_rel", "H_rel", "sat", "n_sig", "zmax_before", "zmax_after", "hmax_before",
            "hmax_after", "extra_frac", "pair_ratio_off", "pair_ratio_h", "pair_min_h", "shape_dev",
            "share_min", "share_mean", "plate_sig_rate",
            "sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed",
            "sym_gap_w", "sym_off_ratio"]

# call thresholds on the model's probability
P_MUTANT = 0.7
P_WILD = 0.3


# --------------------------------------------------------------------------- #
# signal helpers
# --------------------------------------------------------------------------- #
def _bc(y):
    import analyzer_core as ac
    return y - ac.background_baseline(y, 101)


def fwhm(y, p):
    """Full width at half maximum of the peak at index *p* (at least 3)."""
    h = y[p] / 2
    lo = hi = p
    while lo > 0 and y[lo] > h:
        lo -= 1
    while hi < len(y) - 1 and y[hi] > h:
        hi += 1
    return max(hi - lo, 3)


def main_apex(ys, lo, hi, sat_frac=0.97):
    """Tallest point in [lo, hi); for a flat (saturated) top, its middle."""
    lo = max(0, lo)
    hi = min(len(ys), hi)
    p = lo + int(np.argmax(ys[lo:hi]))
    top = ys[p]
    a = b = p
    while a > lo and ys[a - 1] >= sat_frac * top:
        a -= 1
    while b < hi - 1 and ys[b + 1] >= sat_frac * top:
        b += 1
    return (a + b) // 2


def physical_channels(doc) -> np.ndarray:
    """The four instrument channels, columns Ch1..Ch4, whatever the run's
    chemistry or base order."""
    import analyzer_core as ac
    ch = getattr(doc, "channels", None)
    if ch is not None and np.ndim(ch) == 2 and np.shape(ch)[1] >= 4:
        return np.asarray(ch, float)[:, :4]
    return np.column_stack([ac.physical_channel(doc, c) for c in range(1, 5)]).astype(float)


def load_trace_arrays(path, col=SIG) -> Optional[Dict[str, Any]]:
    """Raw signal, baseline-corrected channels (columns Ch1..Ch4) and the
    smoothed signal.  *col* is a column of that array: Ch2 = 1."""
    import analyzer_core as ac
    try:
        doc = ac.load_trace(Path(path))
        A = physical_channels(doc)
    except Exception:                                      # noqa: BLE001
        return None
    raw = A[:, col].copy()
    Ab = np.column_stack([_bc(A[:, c]) for c in range(A.shape[1])])
    return dict(path=str(path), raw=raw, A=Ab, ys=savgol_filter(Ab[:, col], 7, 2), col=col,
                optics=MC.run_optics(doc))


def load_run(folder, col=SIG) -> Dict[str, Dict[str, Any]]:
    T = {}
    for w in WELLS:
        p = Path(folder) / f"{w}.rsd"
        if p.exists():
            t = load_trace_arrays(p, col)
            if t is not None:
                T[w] = t
    return T


# --------------------------------------------------------------------------- #
# run-level preparation
# --------------------------------------------------------------------------- #
def _product_median(heights) -> float:
    """The run's median main peak over the wells with product (at least
    NO_PRODUCT_MIN), so a plate that is mostly empty does not pull it down;
    over all wells when none has."""
    h = [float(x) for x in heights]
    good = [x for x in h if x >= NO_PRODUCT_MIN]
    return float(np.median(good if good else h)) if h else 0.0


def is_no_product(h: float, hmed: float) -> bool:
    """No product: below NO_PRODUCT_MIN, or below NO_PRODUCT_FRAC of the run's median."""
    return h < NO_PRODUCT_MIN or h < NO_PRODUCT_FRAC * hmed


def prepare_run(T: Dict[str, Dict[str, Any]], col=SIG, avoid=None) -> Dict[str, Any]:
    """Main peak, saturation repair and plate statistics, in place on *T*.
    *avoid*: physical channels (1-based) to use for the repair only when no
    other tracks the signal -- the internal standard's and the ladder's; by
    default taken from the run's optics."""
    am = np.median([int(np.argmax(t["ys"])) for t in T.values()])
    for t in T.values():
        t["m"] = main_apex(t["ys"], int(am - 400), int(am + 400))
        t["h"] = t["ys"][t["m"]]
    hmed = _product_median([t["h"] for t in T.values()])
    for t in T.values():            # late-running main peak: look further, late side only
        if is_no_product(t["h"], hmed):
            q = main_apex(t["ys"], int(am), int(am + 900))
            if t["ys"][q] >= 0.5 * hmed:
                t["m"] = q
                t["h"] = t["ys"][q]
    if avoid is None:
        opt = next(iter(T.values())).get("optics")
        avoid = set(MC.standard_channels(opt)) | set(MC.ladder_channels(opt))
    fits = []                       # (channel column, signal/bleed ratio, cv)
    for c in [c for c in range(4) if c != col]:
        r = []
        for t in T.values():
            m = t["m"]
            if t["raw"][m] < 0.9 * SAT and t["h"] > 0.2 * hmed and t["A"][m, c] > 200:
                r.append(t["ys"][m] / t["A"][m, c])
        if len(r) >= 5:
            fits.append((c, float(np.median(r)), float(np.std(r) / np.mean(r))))
    ok = [f for f in fits if f[2] < 0.25]
    best = min([f for f in ok if f[0] + 1 not in avoid] or ok, key=lambda f: f[2], default=None)
    xc, xk = (best[0], best[1]) if best else (None, None)
    for t in T.values():
        m = t["m"]
        t["sat"] = bool(t["raw"][max(0, m - 3):m + 4].max() >= SAT)
        t["xc"], t["xk"] = xc, xk
        rebuilt = t["sat"] and xc is not None and float(t["A"][m, xc]) * xk > t["h"]
        t["rebuilt"] = bool(rebuilt)
        if rebuilt:
            # a clipped peak is at least as tall as what is left of it; a
            # bleed channel that is itself clipped or empty cannot rebuild it
            x = t["A"][:, xc]
            t["H"] = float(x[m] * xk)
            w = fwhm(x, m)
            t["Amain"] = float(x[max(0, m - w):m + w + 1].sum() * xk)
        else:
            t["H"] = float(max(t["h"], 1e-9))
            w = fwhm(t["ys"], m)
            t["Amain"] = float(t["A"][max(0, m - w):m + w + 1, col].sum())
    Hmed = float(np.median([t["H"] for t in T.values()]))
    hmed = _product_median([t["h"] for t in T.values()])
    nop = {w for w, t in T.items() if is_no_product(t["h"], hmed)}
    W = [w for w in T if w not in nop]
    for w in W:
        t = T[w]
        idx = np.clip(t["m"] + OFF, 0, len(t["ys"]) - 1)
        p = np.minimum(t["ys"][idx] / t["H"], 1.5)     # clipped main region is not information
        t["prof"] = p
        t["res"] = p - median_filter(p, size=BG_WIN, mode="nearest")
    st = dict(hmed=hmed, Hmed=Hmed, xc=xc, xk=xk, nop=nop, R=None)
    st["fam"] = fam_colour(T, col)
    st["bleed_in"] = dye_bleed(T, col)
    st["ladder"] = find_ladder(T, st["fam"], col)
    for t in T.values():            # operator clicks are classified with the run's colours too
        t["_st"] = st
    if len(W) >= 12:
        R = np.array([T[w]["res"] for w in W])
        P = np.array([T[w]["prof"] for w in W])
        st["R"] = R
        st["med"] = maximum_filter1d(np.median(R, 0), 7)
        st["sc"] = maximum_filter1d(1.4826 * np.median(np.abs(R - np.median(R, 0)), 0), 7) + 1e-4
        st["pmed"] = np.median(P, 0)
    return st


# --------------------------------------------------------------------------- #
# colour: telling sample (FAM) peaks from ladder, spikes and other dyes
# --------------------------------------------------------------------------- #
def fam_colour(T, col=SIG) -> List[float]:
    """The sample's own colour on this run: each channel's height per unit of
    the sample channel, as the lower envelope over the scans where the sample
    channel dominates (see :mod:`optics_fingerprint`) -- an internal standard
    or a ladder next to a sample peak only ever adds to another channel, so
    the low end is the sample's own bleed.  Median over wells."""
    r = []
    for t in T.values():
        A, raw = t["A"], t["raw"]
        y = A[:, col]
        ok = raw < 0.9 * SAT
        if not ok.any() or y[ok].max() <= 0:
            continue
        sel = ok & (y >= 0.3 * y[ok].max()) & (y >= 1000) & (np.argmax(A, axis=1) == col)
        if sel.sum() < 5:
            continue
        r.append([float(np.percentile(A[sel, k] / y[sel], 10)) if k != col else 1.0
                  for k in range(A.shape[1])])
    if len(r) < 5:
        return [float("nan")] * 4
    return [float(v) for v in np.median(np.clip(r, 0, None), 0)]


def dye_bleed(T, col=SIG) -> List[float]:
    """For every other channel K: how much a dye read in K shows in the sample
    channel (lower envelope of Ch2/ChK over the scans where K dominates;
    median over wells).  nan where no dye dominates K on this run."""
    out = []
    for k in range(4):
        if k == col:
            out.append(1.0)
            continue
        r = []
        for t in T.values():
            A, raw = t["A"], t["raw"]
            yk = A[:, k]
            ok = raw < 0.9 * SAT
            if not ok.any() or yk[ok].max() <= 0:
                continue
            sel = ok & (yk >= 0.3 * yk[ok].max()) & (yk >= 500) & (np.argmax(A, axis=1) == k)
            if sel.sum() >= 5:
                r.append(float(np.percentile(np.clip(A[sel, col], 0, None) / yk[sel], 10)))
        out.append(float(np.median(r)) if len(r) >= 5 else float("nan"))
    return out


def _noise(y):
    return 1.4826 * float(np.median(np.abs(np.diff(y)))) + 1e-9


def find_ladder(T, fam, col=SIG) -> bool:
    """Mark each well's ladder peaks (``t["ladder"]``: scans) and say whether
    the run carries an ET-ROX ladder in Ch1.  A ladder peak is a Ch1 peak far
    taller, relative to Ch2, than the sample's own bleed into Ch1 (an ET-ROX
    peak puts only 20-35 % of its height into Ch2; FAM puts 2-60 % into Ch1
    depending on the optics).  The run has a ladder when at least half its
    wells show three or more."""
    if col == 0:
        return False
    f1 = fam[0] if np.isfinite(fam[0]) else 0.2
    thr = max(1.0, 3.0 * f1)
    n_with = 0
    for t in T.values():
        y1, y2 = t["A"][:, 0], t["A"][:, col]
        nz = _noise(y1)
        pk, _ = find_peaks(y1, height=max(300.0, 8 * nz), prominence=max(150.0, 5 * nz), distance=6)
        lad = [int(p) for p in pk if y1[p] >= thr * max(y2[max(0, p - 2):p + 3].max(), 1.0)]
        t["ladder"] = lad
        n_with += len(lad) >= 3
    has = n_with >= 0.5 * max(len(T), 1)
    if not has:
        for t in T.values():
            t["ladder"] = []
    return bool(has)


def classify_peak(t, st, q, col=SIG) -> Optional[str]:
    """None for a peak with the sample's colour; else what it is: "ladder"
    (under an ET-ROX ladder peak), "spike" (a few scans wide and the wrong
    colour -- a particle, dust, a bubble) or "dye ChK" (another dye shows in
    channel K: an internal standard's bleed, say)."""
    A = t["A"]
    q = int(q)
    if not 0 <= q < len(A):
        return None
    if any(abs(q - s) <= LADDER_REACH for s in t.get("ladder") or []):
        return "ladder"
    fam = st.get("fam") or [float("nan")] * 4
    h = float(A[q, col])
    if h <= 0:
        return None
    lo, hi = max(0, q - 2), min(len(A), q + 3)
    wrong = None
    for k in range(A.shape[1]):
        if k == col:
            continue
        f = fam[k] if k < len(fam) and np.isfinite(fam[k]) else None
        if f is None:
            continue
        other = float(A[lo:hi, k].max())
        excess = other - f * h
        if (other > max(3.0 * f * h, (f + 0.05) * h)
                and excess > max(50.0, 5 * _noise(A[:, k]))):
            if wrong is None or excess > wrong[1]:
                wrong = (k, excess)
    if wrong is None:
        return None
    # width on the unsmoothed signal: smoothing blurs a 2-scan spike to 5
    yr = A[:, col]
    if fwhm(yr - np.minimum(yr, 0), q) <= SPIKE_FWHM:
        return "spike"
    # another dye is there; it is that dye only if its own bleed into the
    # sample channel explains the whole peak -- a sample peak sitting on an
    # internal standard's region is still a sample peak
    k = wrong[0]
    b = (st.get("bleed_in") or [float("nan")] * 4)[k]
    if np.isfinite(b) and h <= 3.0 * b * float(A[lo:hi, k].max()):
        return f"dye Ch{k + 1}"
    return None


def well_features(w, t, st, col=SIG):
    """(features, unusual peaks) of one well.  A peak is
    (offset, z, net height / H, area, net area / H, width)."""
    f = dict(well=w, main_rel=t["h"] / max(st["hmed"], 1e-9),
             H_rel=t["H"] / max(st["Hmed"], 1e-9), sat=int(t["sat"]))
    if w in st["nop"] or st["R"] is None:
        f["no_product"] = int(w in st["nop"])
        return f, []
    f["no_product"] = 0
    z = (t["res"] - st["med"]) / st["sc"]
    res = t["res"]
    pk, _ = find_peaks(res, distance=4)
    sig, art = [], []
    for i in pk:
        o = OFF[i]
        if abs(o) < 8 or z[i] < Z_SIG or res[i] < 0.005:
            continue
        if fwhm(res - np.minimum(res, 0), int(i)) > 14:
            continue
        q = t["m"] + o
        if not 0 <= q < len(t["ys"]):
            continue
        wd = fwhm(t["ys"] - np.minimum(t["ys"], 0), q)
        a = float(t["A"][max(0, q - wd):q + wd + 1, col].sum())
        rw = fwhm(res - np.minimum(res, 0), int(i))
        ra = float(np.clip(res[max(0, i - rw):i + rw + 1], 0, None).sum())
        kind = classify_peak(t, st, q, col)
        if kind:                    # not sample: kept as a mark, not as a peak
            art.append(dict(scan=int(q), offset=int(o), kind=kind, z=round(float(z[i]), 1)))
            continue
        sig.append((int(o), float(z[i]), float(res[i]), a, ra, rw))
    before = [s for s in sig if s[0] < 0]
    after = [s for s in sig if s[0] > 0]
    f["n_sig"] = len(sig)
    f["zmax_before"] = max([s[1] for s in before], default=0.0)
    f["zmax_after"] = max([s[1] for s in after], default=0.0)
    f["hmax_before"] = max([s[2] for s in before], default=0.0)
    f["hmax_after"] = max([s[2] for s in after], default=0.0)
    extra = sum(s[3] for s in sig)
    f["extra_frac"] = extra / (extra + max(t["Amain"], 1.0))
    two = sorted(after, key=lambda s: -s[2])[:2]
    if len(two) == 2:
        a, b = sorted(two)
        f["pair_ratio_off"] = b[0] / a[0]
        f["pair_ratio_h"] = min(a[2], b[2]) / max(a[2], b[2])
        f["pair_min_h"] = min(a[2], b[2])
    else:
        f["pair_ratio_off"] = f["pair_ratio_h"] = f["pair_min_h"] = 0.0
    best = None
    for i1 in range(len(after)):
        for i2 in range(i1 + 1, len(after)):
            a, b = sorted((after[i1], after[i2]))
            hr = min(a[2], b[2]) / max(a[2], b[2])
            ar = min(a[4], b[4]) / max(a[4], b[4], 1e-9)
            gap = b[0] - a[0]
            pw = (a[5] + b[5]) / 2
            squeezed = gap < 2.5 * pw
            sym = hr if squeezed else math.sqrt(hr * ar)
            pscore = min(a[2], b[2]) * sym
            if best is None or pscore > best[0]:
                best = (pscore, hr, ar, min(a[2], b[2]), min(a[1], b[1]), int(squeezed),
                        gap / max(pw, 1), b[0] / max(a[0], 1), (a[0], b[0]))
    keys = ("sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed",
            "sym_gap_w", "sym_off_ratio")
    for k, v in zip(keys, best[:8] if best else [0.0] * 8):
        f[k] = v
    f["_pair"] = best[8] if best else None
    core = (OFF >= -30) & (OFF <= 30)
    f["shape_dev"] = float(np.abs(t["prof"][core] - st["pmed"][core]).sum())
    f["offsets"] = " ".join(str(s[0]) for s in sig)
    f["_artefacts"] = art
    return f, sig


def add_share(rows):
    """How common each well's unusual peaks are on its run."""
    offs = [[int(o) for o in (r.get("offsets") or "").split()] for r in rows]
    n = max(len(rows), 1)
    rate = sum(1 for x in offs if x) / n
    for r, os_ in zip(rows, offs):
        sh = [sum(1 for o2 in offs if any(abs(o - x) <= max(4, 0.04 * abs(o)) for x in o2)) / n
              for o in os_]
        r["share_min"] = min(sh) if sh else 0.0
        r["share_mean"] = float(np.mean(sh)) if sh else 0.0
        r["plate_sig_rate"] = rate


# --------------------------------------------------------------------------- #
# measuring and naming peaks (engine and operator alike)
# --------------------------------------------------------------------------- #
def nearest_apex(ys, scan, reach) -> int:
    """The top of the peak nearest *scan* within *reach* scans -- not the
    highest point there, so a small peak beside a tall one can be picked."""
    scan = int(scan)
    lo, hi = max(0, scan - reach - 1), min(len(ys), scan + reach + 2)
    if hi - lo < 3:
        return scan
    seg = np.asarray(ys[lo:hi], float)
    top = float(seg.max())
    idx, _ = find_peaks(seg, prominence=max(0.002 * abs(top), 1e-9))
    idx = [i for i in idx if abs(lo + i - scan) <= reach]
    if not idx:
        inner = seg[1:-1]
        return lo + 1 + int(np.argmax(inner))
    return lo + int(min(idx, key=lambda i: (abs(lo + i - scan), -seg[i])))


def snap(t, scan, reach=8):
    """The apex of the peak nearest *scan* (within *reach* scans)."""
    ys = t["ys"]
    lo, hi = max(0, int(scan) - reach), min(len(ys), int(scan) + reach + 1)
    if hi <= lo:
        return int(scan)
    if abs(int(scan) - t.get("m", -10 ** 9)) <= reach and t.get("sat"):
        return int(t["m"])
    return nearest_apex(ys, scan, reach)


def measure_peak(t, scan, col=SIG) -> Dict[str, Any]:
    """Height and area of the peak at *scan*.  The main peak: over its
    width at half maximum, rebuilt from crosstalk when saturated.  Any other
    peak: above the local background (running median)."""
    ys = t["ys"]
    scan = int(np.clip(scan, 0, len(ys) - 1))
    m = t.get("m")
    if m is not None and abs(scan - m) <= 3:
        return dict(scan=int(m), height=float(t["H"]), net_height=float(t["H"]),
                    area=float(t["Amain"]), main=True, saturated=bool(t.get("sat")))
    H = float(t.get("H") or max(ys.max(), 1.0))
    lo, hi = max(0, scan - 150), min(len(ys), scan + 151)
    seg = np.minimum(ys[lo:hi], 1.5 * H)
    res = seg - median_filter(seg, size=BG_WIN, mode="nearest")
    i = scan - lo
    rp = np.clip(res, 0, None)
    w = fwhm(rp, i) if rp[i] > 0 else 3
    area = float(rp[max(0, i - w):i + w + 1].sum())
    return dict(scan=scan, height=float(ys[scan]), net_height=float(max(res[i], 0.0)),
                area=area, main=False, saturated=bool(t["raw"][scan] >= SAT))


def assign_roles(peaks: List[Dict[str, Any]], fixed=None) -> List[Dict[str, Any]]:
    """Name peaks as duplexes (see :mod:`ctce_duplex`): the tallest is the
    wild type; the rest by the explanation (1 or 2 mutants) that fits mass
    action best."""
    return D.name_peaks(peaks, fixed)[0]


mutant_fraction = D.mutant_fraction
checks = D.checks
fit_fractions = D.fit


# --------------------------------------------------------------------------- #
# the model (gradient-boosted trees, evaluated with NumPy)
# --------------------------------------------------------------------------- #
class TreeModel:
    """A scikit-learn HistGradientBoostingClassifier exported to arrays."""

    def __init__(self, path=MODEL_PATH):
        d = np.load(path, allow_pickle=False)
        self.features = [str(x) for x in d["features"]]
        self.version = str(d["version"])
        self.baseline = float(d["baseline"])
        self.start = d["start"]
        self.feat = d["feature_idx"]
        self.thr = d["threshold"]
        self.miss_left = d["missing_left"].astype(bool)
        self.left = d["left"]
        self.right = d["right"]
        self.leaf = d["is_leaf"].astype(bool)
        self.value = d["value"]

    def predict(self, X) -> np.ndarray:
        X = np.atleast_2d(np.asarray(X, float))
        raw = np.full(len(X), self.baseline)
        rows = np.arange(len(X))
        for s in self.start[:-1]:
            node = np.full(len(X), s)
            for _ in range(64):
                live = ~self.leaf[node]
                if not live.any():
                    break
                n = node[live]
                x = X[rows[live], self.feat[n]]
                go_left = np.where(np.isnan(x), self.miss_left[n], x <= self.thr[n])
                node[live] = s + np.where(go_left, self.left[n], self.right[n])
            raw += self.value[node]
        return 1.0 / (1.0 + np.exp(-raw))


def export_model(clf, features, path, version=ENGINE_VERSION):
    """Write a fitted HistGradientBoostingClassifier (binary) as arrays."""
    trees = [it[0].nodes for it in clf._predictors]
    start = np.cumsum([0] + [len(n) for n in trees])
    cat = np.concatenate
    np.savez_compressed(
        path, features=np.array(features), version=np.array(version),
        baseline=np.array(float(np.ravel(clf._baseline_prediction)[0])),
        start=start, feature_idx=cat([n["feature_idx"] for n in trees]).astype(np.int32),
        threshold=cat([n["num_threshold"] for n in trees]).astype(float),
        missing_left=cat([n["missing_go_to_left"] for n in trees]).astype(np.int8),
        left=cat([n["left"] for n in trees]).astype(np.int32),
        right=cat([n["right"] for n in trees]).astype(np.int32),
        is_leaf=cat([n["is_leaf"] for n in trees]).astype(np.int8),
        value=cat([n["value"] for n in trees]).astype(float))


_MODEL = None


def default_model():
    global _MODEL
    if _MODEL is None and MODEL_PATH.exists():
        _MODEL = TreeModel(MODEL_PATH)
    return _MODEL


# --------------------------------------------------------------------------- #
# scoring a run
# --------------------------------------------------------------------------- #
def _call(p, no_product, h=None):
    if no_product:
        return "no product"
    if h is not None and h < LOW_PRODUCT:
        return "low product"
    if p is None:
        return "?"
    if p >= P_MUTANT:
        return "mutant"
    if p <= P_WILD:
        return "wild type"
    return "uncertain"


def score_run(folder, model="default", col=SIG, T=None) -> Dict[str, Dict[str, Any]]:
    """{well: result} for one run folder.  A result carries ``peaks`` (each
    with scan, role, height, net_height, area), ``p_mutant``, ``call``,
    ``fraction`` (estimated mutant fraction), ``warnings`` and ``features``.
    The traces stay in ``_trace`` (not for storage)."""
    if model == "default":
        model = default_model()
    T = load_run(folder, col) if T is None else T
    if len(T) < 12:
        return {}
    st = prepare_run(T, col)
    rows, sigs = [], {}
    for w in WELLS:
        if w in T:
            f, sig = well_features(w, T[w], st, col)
            rows.append(f)
            sigs[w] = sig
    add_share([r for r in rows if not r.get("no_product")])
    live = [r for r in rows if not r.get("no_product") and "n_sig" in r]
    P = {}
    if model is not None and live:
        X = [[float(r.get(k) or 0) for k in model.features] for r in live]
        P = dict(zip([r["well"] for r in live], model.predict(X)))
    out = {}
    for f in rows:
        w = f["well"]
        t = T[w]
        nop = bool(f.get("no_product"))
        p = None if nop else (float(P[w]) if w in P else None)
        res = dict(well=w, run=Path(folder).name, path=t["path"], engine=ENGINE_VERSION,
                   model=getattr(model, "version", None), no_product=nop, p_mutant=p,
                   call=_call(p, nop, t["h"]), main_scan=int(t["m"]), saturated=bool(t["sat"]),
                   features={k: f.get(k) for k in FEATURES + ["no_product", "offsets"]},
                   peaks=[], unusual=[], warnings=[], notes=[], fraction=None, fractions={},
                   artefacts=list(f.get("_artefacts") or []),
                   channel=MC.channel_label(t["optics"], col + 1) if t.get("optics") else f"Ch{col + 1}",
                   _trace=t)
        if nop:
            res["warnings"].append(f"no product (main peak {t['h']:.0f} counts: below {NO_PRODUCT_MIN:.0f}"
                                   " or 10 % of the run median)")
            out[w] = res
            continue
        if res["call"] == "low product":
            res["warnings"].append(f"low product (main peak {t['h']:.0f} counts, under {LOW_PRODUCT:.0f}):"
                                   " poor PCR gives artefacts, so no mutant is called")
        main = D.set_role(measure_peak(t, t["m"], col), "wt/wt", 0)
        peaks = [main]
        pair = f.get("_pair")
        if res["call"] in ("mutant", "uncertain") and pair:
            for o, strand in zip(pair, (1, 2)):
                q = measure_peak(t, snap(t, t["m"] + o, 3), col)
                peaks.append(D.set_role(q, "wt/A", strand))
            # a mutant homoduplex: the strongest other unusual peak near the
            # main one (before it, or between it and the first heteroduplex)
            # -- accepted only if its area fits mass action with the
            # heteroduplexes (homo ~ het^2 / wt): at a few percent mutant the
            # homoduplex is ~p^2 and hidden, and an unusual peak there is
            # something else
            cand = [s for s in sigs[w] if s[0] not in pair and -50 <= s[0] <= pair[0] - 10]
            if cand:
                s = max(cand, key=lambda s: s[2])
                q = measure_peak(t, snap(t, t["m"] + s[0], 3), col)
                het = (peaks[1]["area"] + peaks[2]["area"]) / 2
                expect = het ** 2 / max(main["area"], 1e-9)
                if expect > 0 and 1 / 3 <= q["area"] / expect <= 3:
                    peaks.append(D.set_role(q, "A/A", 0))
        if res["call"] == "mutant" and not any(q.get("strand") in (1, 2, 3) for q in peaks):
            # a mutant always forms heteroduplexes with the wild type: a second
            # peak without them (common with weak PCR) is not a variant
            res["call"] = "wild type"
            res["warnings"].append(f"the model said mutant ({100 * p:.0f} %), but no heteroduplex pair "
                                   "was found: not a variant")
        used = {p["scan"] for p in peaks}
        res["unusual"] = [int(t["m"] + s[0]) for s in sigs[w] if int(t["m"] + s[0]) not in used]
        peaks.sort(key=lambda p: p["scan"])
        res["peaks"] = peaks
        ft = D.fit(peaks)
        res["fraction"] = 1.0 - ft["fractions"]["wt"]
        res["fractions"] = {k: v for k, v in ft["fractions"].items() if k != "wt"}
        res["notes"] = []
        if t["sat"]:
            res["notes"].append(f"main peak saturated: height and area rebuilt from Ch{t['xc'] + 1}"
                                if t.get("rebuilt") else "main peak saturated (not repaired)")
        res["warnings"] += D.checks(peaks, ft)
        if len(peaks) > 1 and float(f.get("share_min") or 0) >= 0.25:
            res["warnings"].append("pattern common on this run (shared, not somatic?)")
        if res["artefacts"]:
            kinds = {}
            for a in res["artefacts"]:
                kinds[a["kind"]] = kinds.get(a["kind"], 0) + 1
            res["notes"].append("not sample, left out: " + ", ".join(
                f"{n} {k}" for k, n in sorted(kinds.items())))
        out[w] = res
    return out


def peaks_from_scans(t, scans, col=SIG, fixed=None):
    """Measure and name the peaks an operator clicked.  *fixed*: {scan:
    role} the operator chose for some of them (scans as clicked)."""
    peaks = [measure_peak(t, snap(t, s), col) for s in scans]
    st = t.get("_st")
    if st is not None:
        for p in peaks:
            kind = classify_peak(t, st, p["scan"], col)
            if kind:
                p["artefact"] = kind
    seen, uniq = set(), []
    for p in peaks:
        if p["scan"] not in seen:
            seen.add(p["scan"])
            uniq.append(p)
    fx = {snap(t, k): v for k, v in (fixed or {}).items()}
    return assign_roles(uniq, fx)


def storable(result) -> Dict[str, Any]:
    """The engine's answer for one well, without the trace."""
    keep = ("engine", "model", "channel", "p_mutant", "call", "fraction", "main_scan", "saturated",
            "no_product", "peaks", "unusual", "artefacts", "warnings", "notes", "fractions",
            "features")
    return {k: result.get(k) for k in keep}
