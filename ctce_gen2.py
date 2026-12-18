"""CTCE mutation engine, generation 2: the internal standard as a ruler.

Gen-1 (:mod:`ctce_engine`) reads the sample channel alone and assumes the
tallest peak is the wild type with small mutant peaks beside it, which holds
for somatic plates and fails for a high mutant fraction.  Gen-2 follows the
CTCE papers (Bjørheim et al., Electrophoresis 2003; Ekstrøm et al., BMC
Genetics 2007 and Electrophoresis 2012):

1. **The standard is a ruler.**  Each well carries the internal standard on
   its own channels (green laser: Ch3/Ch4).  A plate template of its bands is
   learnt from all wells, and every well is mapped onto it: a stretch and
   shift found by cross-correlation, then snapped band by band and joined
   piecewise-linearly.  Capillary-to-capillary speed differences drop out.
2. **The dye offset.**  The sample dye (FAM) and the standard's run at
   slightly different speeds; the plate's offset is the mode of the
   distance from the sample's main peaks to the nearest band.
3. **Species.**  Sample peaks of all wells, in standard coordinates, are
   pooled into the plate's species.  A species within a few scans of a band
   *co-elutes* with it (S1, S2, ...); any other is *novel* -- a variant the
   standard does not carry -- reported with its position between the
   flanking bands, which is what a classification tree (as for KRAS exon 1)
   names a base change from.
4. **Roles.**  Homoduplexes run ahead of heteroduplexes.  A species that
   holds nearly all of a well's product in some wells is a homoduplex; the
   homoduplex that dominates most wells is the wild type.  Nothing assumes
   the tallest peak of a well is the wild type.
5. **Fractions.**  Each species is measured as a block (apex, shoulder and
   Taq stutter behind it); the mutant fraction is
   (mutant homoduplexes + half the heteroduplexes) / total.

``score_run(folder)`` -> {well: result}; ``plate_model(T)`` exposes the
plate-level fit for the review window and the tests.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_prominences

import ctce_engine as E
import megabace_channels as MC
import snp_genotyping as sg

ENGINE_VERSION = "gen-2"

SCALES = np.arange(0.80, 1.25, 0.005)   # stretch of a well relative to the template
STUTTER = (8, 30)        # scans: a satellite this far behind a taller band ...
STUTTER_REL = 0.6        # ... and below this share of it is the band's stutter
SNAP = 12                # scans: a template band is looked for this far around its guess
                         # (at most 40 % of the closest band spacing)
MIN_BAND_REL = 0.12      # a template band stands at least this share of the tallest
IS_PEAK_SIGMA = 6.0      # a standard band stands this many noise units clear
MAX_FAM_LEFT = 0.05      # most FAM bleed left in the standard channels per well
COELUTE = 4.0            # template scans: a species this close to a band co-elutes
COELUTE_HERE = 3         # scans: a sample peak co-elutes in its own capillary when the
                         # standard has a band this close (after the dye offset)
COELUTE_DRIFT = 8        # scans: most the plate's dye offset is off in one well
DYE_SHIFT_MAX = 25       # template scans: largest believable sample/standard offset
SPECIES_BW = 2.0         # template scans: smoothing of pooled peak positions
SPECIES_MIN_WELLS = 3
PEAK_SIGMA = 8.0         # a sample peak stands this many noise units clear ...
PEAK_REL = 0.03          # ... and this share of the well's tallest product peak
MEASURE_R = 4            # scans: a species is measured this close to where the ruler puts it
BLOCK_BEFORE = 10        # scans of a species block ahead of its apex
BLOCK_AFTER = 30         # ... and behind it (shoulder and stutter)
WIDE = 2.0               # a peak this many times the plate's usual width is not a duplex
BROAD = 1.5              # a capillary whose standard bands are this much wider is broad:
                         # its own band width is the measure
RULER_FIT = 0.5          # share of strong sample peaks on species for an uncertain ruler
ALONE = 0.85             # a species holding this share of a well is "seen alone"
NO_PRODUCT_FRAC = 0.10   # well total below this share of the plate median: no product
MIN_SHARE = 0.03         # a species below this share of a well is not called present
BROAD_SHARE = 0.3        # a broad peak this tall against the well's tallest species: uncertain
HOM_MUT = 0.90           # mutant fraction above this: homozygous mutant


@dataclass
class Mapping:
    """Well scan -> template scan, piecewise linear through matched bands."""
    x: np.ndarray            # well scans of the matched bands (ascending)
    u: np.ndarray            # their template scans

    def __call__(self, xs):
        xs = np.asarray(xs, float)
        if len(self.x) == 1:
            return xs - self.x[0] + self.u[0]
        out = np.interp(xs, self.x, self.u)
        lo = xs < self.x[0]
        hi = xs > self.x[-1]
        k0 = (self.u[1] - self.u[0]) / (self.x[1] - self.x[0])
        k1 = (self.u[-1] - self.u[-2]) / (self.x[-1] - self.x[-2])
        out[lo] = self.u[0] + (xs[lo] - self.x[0]) * k0
        out[hi] = self.u[-1] + (xs[hi] - self.x[-1]) * k1
        return out

    def inverse(self, us):
        return Mapping(self.u, self.x)(us)


@dataclass
class PlateModel:
    is_channels: List[int]                 # physical channels summed as the standard
    region: Tuple[int, int]                # template scans compared
    bands: List[float]                     # template band positions, S1..Sk
    dye_shift: float                       # sample - standard, template scans
    species: List[Dict[str, Any]] = field(default_factory=list)
    wt: Optional[int] = None               # index into species
    maps: Dict[str, Mapping] = field(default_factory=dict)
    peak_width: float = 6.0
    notes: List[str] = field(default_factory=list)


# --------------------------------------------------------------------------- #
# traces
# --------------------------------------------------------------------------- #
def is_channels(T) -> List[int]:
    """Physical channels of the standard: from the run's optics, else Ch3+Ch4."""
    t = next(iter(T.values()))
    opt = t.get("optics")
    try:
        chs = MC.standard_channels(opt) if opt else []
    except Exception:                                      # noqa: BLE001
        chs = []
    chs = [c for c in chs if c != MC.SAMPLE_CHANNEL]
    return chs or [3, 4]


def fam_shape_channel(st, chs) -> int:
    """A column holding the sample's (FAM) shape without clipping: Ch1 takes
    a fifth of FAM and rarely clips -- unless it carries an ET-ROX ladder or
    is a standard channel; else the sample channel itself."""
    if not st.get("ladder") and 1 not in chs and st["fam"][0] > 0.02:
        return 0
    return E.SIG


def fam_leak(T, chs, fam, shape_col=E.SIG, coeluting=False) -> np.ndarray:
    """FAM's colour in the standard channels, measured where no standard can
    be: the low end (10th percentile) of the standard channels' share at the
    sample's tallest peaks over the plate.  The run's FAM colour (gen-1's) is
    measured at the sample's peaks, which on a plate whose sample co-elutes
    with its standard (mtDNA, ATTO532) carry standard too, and would take
    the standard away under every sample peak.  The run's colour is kept
    unless the plate shows clearly (under half) less -- or, with
    *coeluting*, whenever it shows less."""
    out = np.array(fam, float).copy()
    ratios = {c: [] for c in chs}
    for t in T.values():
        A = t["A"]
        f = sg.flatten(np.clip(A[:, shape_col], 0, None).astype(float)) / (fam[shape_col] or 1.0)
        p, pr = find_peaks(f[sg.CUT:], prominence=0.2 * float(f[sg.CUT:].max() or 1), distance=8)
        p = sg.CUT + p[np.argsort(-pr["prominences"])[:4]]
        for c in chs:
            sc = sg.flatten(A[:, c - 1].astype(float))
            ratios[c] += [sc[x] / f[x] for x in p if f[x] > 0 and A[x, shape_col] < E.SAT]
    for c in chs:
        if len(ratios[c]) >= 12:
            low = float(np.percentile(ratios[c], 10))
            if low < (1.0 if coeluting else 0.5) * fam[c - 1]:   # the run's colour holds standard
                out[c - 1] = max(low, 0.0)
    return out


def standard_trace(t, chs, fam, shape_col=E.SIG, leftover=True) -> np.ndarray:
    """The standard's channels summed, the sample's (FAM) bleed taken off:
    first the run's FAM colour, then what is left at the sample's own tallest
    peaks -- the standard runs a few scans to the side of the sample, so
    there the standard channels hold bleed only (the smallest ratio counts).
    The bleed is scaled from *shape_col*, an unclipped copy of FAM's shape,
    so a clipped sample leaves no ghost band.  *leftover* False skips the
    second step, for a standard that co-elutes with the sample (it would
    take the standard away where the sample is strong)."""
    A = t["A"]
    f = np.clip(A[:, shape_col], 0, None) / (fam[shape_col] or 1.0)
    s = np.zeros(len(A))
    for c in chs:
        s += A[:, c - 1] - fam[c - 1] * f
    s = sg.flatten(s)
    if not leftover:
        return s
    fs = sg.flatten(f)
    p, pr = find_peaks(fs[sg.CUT:], prominence=0.2 * float(fs[sg.CUT:].max() or 1), distance=8)
    p = sg.CUT + p[np.argsort(-pr["prominences"])[:4]]
    r = [s[x] / fs[x] for x in p if fs[x] > 0]
    if r:
        k = float(np.clip(min(r), 0.0, MAX_FAM_LEFT))
        s = s - k * np.clip(fs, 0, None)
    return s


def sample_trace(t, chs, bleed_in) -> np.ndarray:
    """The sample channel with the standard's measured bleed taken off."""
    A = t["A"]
    f = A[:, E.SIG].astype(float).copy()
    for c in chs:
        k = bleed_in[c - 1]
        if np.isfinite(k) and 0 < k < 0.5:
            f -= k * np.clip(A[:, c - 1], 0, None)
    return sg.flatten(f)


def _z(s, sig):
    """Log-compressed trace: every band counts, not just the tallest."""
    return np.log1p(np.clip(s, 0, None) / (3 * sig))


# --------------------------------------------------------------------------- #
# the standard as a ruler
# --------------------------------------------------------------------------- #
def product_peaks(f, sig, n=4) -> List[int]:
    """The sample's strongest sharp peaks: where its product runs."""
    p, pr = find_peaks(f, prominence=max(PEAK_SIGMA * sig, 0.2 * float(f[sg.CUT:].max() or 1)),
                       distance=4)
    keep = p >= sg.CUT
    p, pr = p[keep], pr["prominences"][keep]
    if not len(p):
        return []
    wd = np.array([E.fwhm(f, int(x)) for x in p])
    sharp = wd <= WIDE * float(np.median(wd))
    p, pr = p[sharp], pr[sharp]
    return sorted(int(x) for x in p[np.argsort(-pr)[:n]])


def _band_region(s, sig, prod=None) -> Optional[Tuple[int, int]]:
    """The standard's band cluster: of the strongest peaks, the window (about
    a fifth of the run time to there) holding the most of them -- not the
    primer front ahead of it or late debris behind it.  With *prod* (the
    sample's product peaks) the window that brackets the product wins: a
    standard is made to run where its product runs, and an mtDNA standard
    has clusters of other bands (primer, ssDNA) ahead of it."""
    p, pr = find_peaks(s, prominence=IS_PEAK_SIGMA * sig, distance=4)
    keep = p >= sg.CUT
    p, pr = p[keep], pr["prominences"][keep]
    if len(p) < 2:
        return None
    o = np.argsort(-pr)[:10]
    p, w = p[o], np.log1p(pr[o] / sig)
    width = 0.2 * float(p[0])
    best = None
    for x0 in p:
        inw = (p >= x0) & (p <= x0 + width)
        n_prod = sum(x0 - DYE_SHIFT_MAX <= q <= x0 + width + DYE_SHIFT_MAX for q in (prod or []))
        sc = (n_prod, float(w[inw].sum()))
        if inw.sum() >= 2 and (best is None or sc > best[0]):
            best = (sc, int(p[inw].min()), int(p[inw].max()))
    return None if best is None else (best[1], best[2], best[0][0])


def _coarse(zw, ref, R0):
    """Best stretch b and lag L: well scan x = b * (L + u - R0)."""
    best = (-np.inf, 1.0, 0)
    n = len(zw)
    rn = ref - ref.mean()
    for b in SCALES:
        t = np.arange(0, n / b)
        zr = np.interp(b * t, np.arange(n), zw)
        c = np.correlate(zr - zr.mean(), rn, mode="valid")
        if not len(c):
            continue
        L = int(np.argmax(c))
        if c[L] > best[0]:
            best = (float(c[L]), float(b), L)
    return best


def main_bands(s, sig, lo, hi) -> List[int]:
    """A well's standard bands between *lo* and *hi*: peaks clear of the noise
    and at least MIN_BAND_REL of the tallest, a stutter satellite (STUTTER
    behind a taller band, below STUTTER_REL of it) left out."""
    if hi - lo < 10:
        return []
    seg = s[lo:hi]
    top = float(seg.max())
    p, _ = find_peaks(seg, prominence=max(IS_PEAK_SIGMA * sig, MIN_BAND_REL * top), distance=5)
    p = [int(lo + q) for q in p]
    return [q for q in p if not any(STUTTER[0] <= q - r <= STUTTER[1] and s[q] < STUTTER_REL * s[r]
                                    for r in p)]


def _spacing_candidates(s, sig, bands, n_cand=14, max_err=0.15, top=400, window=None):
    """Ordered sets of the well's strongest standard peaks whose gaps are the
    template's, up to one stretch (each gap within *max_err*); one band may
    be missing (a weak standard).  Best first, as [(x, u), ...] lists."""
    import itertools
    k = len(bands)
    lo, hi = (sg.CUT, len(s) - 1) if window is None else (max(sg.CUT, int(window[0])),
                                                          min(len(s) - 1, int(window[1])))
    cand = main_bands(s, sig, lo, hi)
    cand = sorted(sorted(cand, key=lambda x: -s[x])[:n_cand])
    found = []
    subsets = [list(range(k))] + ([[i for i in range(k) if i != j] for j in range(k)] if k >= 4 else [])
    for keep in subsets:
        us = [bands[i] for i in keep]
        G = np.diff(us)
        if len(cand) < len(us):
            continue
        for comb in itertools.combinations(cand, len(us)):
            g = np.diff(comb)
            c = float(np.median(g / G))
            if not 0.7 <= c <= 1.4:
                continue
            err = float(np.max(np.abs(g / (c * G) - 1)))
            if err > max_err:
                continue
            sc = err - 0.01 * float(np.mean(np.log1p(s[list(comb)] / sig))) + 0.05 * (k - len(us))
            found.append((sc, [(int(x), float(u)) for x, u in zip(comb, us)]))
    found.sort(key=lambda v: v[0])
    return [p for _, p in found[:top]]


def _spacing_match(s, sig, bands):
    c = _spacing_candidates(s, sig, bands, top=1)
    return c[0] if c else None


def _template(Z: Dict[str, np.ndarray], maps, R0, R1):
    """Mean of the wells' standard traces in template coordinates."""
    u = np.arange(R0, R1)
    acc = np.zeros(len(u))
    for w, z in Z.items():
        if w in maps:
            acc += np.interp(maps[w].inverse(u), np.arange(len(z)), z)
    return acc / max(1, len(maps))


def fit_ruler(S: Dict[str, Tuple[np.ndarray, float]], F=None, marks=None):
    """Template bands and each well's mapping, from the standard traces (and
    the sample traces *F*, which say where the product runs).  *marks*
    ({well: band scans}, std_marks.ruler_bands): the operator's standard
    marks lead -- the reference well is a marked one and the region is around
    its marks, the number of bands is the number marked, and marked wells map
    on their marks exactly."""
    marks = {w: tuple(int(x) for x in q) for w, q in (marks or {}).items() if w in S and len(q) >= 2}
    prod = {w: product_peaks(*F[w]) for w in S} if F else {}

    def pick(regions):
        good = {w: r for w, r in regions.items() if r}
        if len(good) < 3:
            return None, good
        strength = {w: float(np.median(np.sort(S[w][0][r[0]:r[1] + 1])[-40:]) / S[w][1])
                    for w, r in good.items()}
        spans = {w: r[1] - r[0] for w, r in good.items()}
        med = np.median(list(spans.values()))
        full = max(r[2] for r in good.values())  # wells bracketing their whole product
        return max(good, key=lambda w: (good[w][2] >= full,
                                        strength[w] - 5 * abs(spans[w] - med) / med * strength[w])), good

    # the densest band cluster, unless the reference well's product runs
    # outside it (an mtDNA standard has primer and ssDNA clusters ahead of
    # its bands): then the cluster that brackets the product
    ref, good = pick({w: _band_region(s, sig) for w, (s, sig) in S.items()})
    if ref is not None and prod.get(ref):
        r = good[ref]
        inside = sum(r[0] - DYE_SHIFT_MAX <= q <= r[1] + DYE_SHIFT_MAX for q in prod[ref])
        if 2 * inside < len(prod[ref]):
            ref, good = pick({w: _band_region(s, sig, prod.get(w)) for w, (s, sig) in S.items()})
    if marks:
        ref = max(marks, key=lambda w: float(np.median([S[w][0][x] for x in marks[w]])) / S[w][1])
        R0, R1 = marks[ref][0] - 60, marks[ref][-1] + 60
    elif ref is None:
        return None
    else:
        R0, R1 = good[ref][0] - 60, good[ref][1] + 60
    Z = {w: _z(s, sig) for w, (s, sig) in S.items()}
    tmpl = Z[ref][R0:R1]
    maps = {}
    for it in range(2):
        maps = {}
        for w, z in Z.items():
            sc, b, L = _coarse(z, tmpl, R0)
            if not np.isfinite(sc) or sc <= 0:
                continue
            x0 = b * L                                   # well scan of template R0
            maps[w] = Mapping(np.array([x0, x0 + b * (R1 - R0)]), np.array([R0, R1], float))
        tmpl = _template(Z, maps, R0, R1)
    # each well's own bands: the main standard peaks in the region, their
    # stutter left out.  Band spacings move with each capillary's temperature
    # (a melting-dependent gap more than the others), so bands are matched by
    # order, not by a fixed template position.
    own = {}
    for w, m in maps.items():
        s, sig = S[w]
        lo, hi = (int(v) for v in m.inverse([R0, R1]))
        own[w] = main_bands(s, sig, max(lo, 0), min(hi, len(s) - 1))
    for w, q in marks.items():
        own[w] = list(q)
        if w not in maps:                   # the coarse fit missed it: its marks place it
            maps[w] = Mapping(np.array([q[0], q[-1]], float),
                              np.array([marks[ref][0], marks[ref][-1]], float))
    counts = [len(v) for v in own.values() if len(v) >= 2]
    if not counts:
        return None
    k = len(next(iter(marks.values()))) if marks else int(np.bincount(counts).argmax())
    full = [w for w in marks] if marks else [w for w, v in own.items() if len(v) == k]
    bands = [float(np.median([maps[w]([own[w][i]])[0] for w in full])) for i in range(k)]
    fine = {}
    for w, m in maps.items():
        xs = own[w]
        if w in marks:
            fine[w] = Mapping(np.array(marks[w], float), np.array(bands))
            continue
        if len(xs) == k:
            pairs = list(zip(xs, bands))
        else:                       # a band missing or one extra: nearest by order
            gap = 0.5 * min(np.diff(bands)) if k > 1 else 30.0
            us = m(xs) if xs else []
            pairs, used = [], set()
            for j, b in enumerate(bands):
                c = [(abs(u - b), i) for i, u in enumerate(us) if i not in used and abs(u - b) <= gap]
                if c:
                    i = min(c)[1]
                    used.add(i)
                    pairs.append((xs[i], b))
            pairs.sort()
        if len(pairs) < k:                # the coarse stretch may have failed:
            alt = _spacing_match(S[w][0], S[w][1], bands)
            if alt is not None and len(alt) > len(pairs):
                pairs = alt
        if len(pairs) >= 2 and np.all(np.diff([x for x, _ in pairs]) > 0):
            fine[w] = Mapping(np.array([x for x, _ in pairs], float), np.array([u for _, u in pairs]))
        else:
            fine[w] = m
    maps = fine
    tmpl = _template(Z, maps, R0, R1)
    return dict(bands=bands, region=(R0, R1), maps=maps, ref=ref, template=tmpl)


# --------------------------------------------------------------------------- #
# sample peaks, species and blocks
# --------------------------------------------------------------------------- #
def sample_peaks(f, sig, lo, hi) -> List[int]:
    lo, hi = max(lo, sg.CUT), min(hi, len(f) - 1)
    if hi <= lo:
        return []
    top = float(f[lo:hi].max())
    p, _ = find_peaks(f[lo:hi], prominence=max(PEAK_SIGMA * sig, PEAK_REL * top), distance=4)
    return [int(lo + q) for q in p]


def _species_positions(pos_w: Dict[str, List[Tuple[float, float]]], R0, R1) -> List[float]:
    """Pooled peak positions (template scans) -> the plate's species."""
    u = np.arange(R0 - 80, R1 + 80, 0.5)
    dens = np.zeros(len(u))
    count = np.zeros(len(u))
    for w, pk in pos_w.items():
        mine = np.zeros(len(u))
        for x, rel in pk:
            mine = np.maximum(mine, rel * np.exp(-0.5 * ((u - x) / SPECIES_BW) ** 2))
        dens += mine
        count += mine > 0.05
    p, _ = find_peaks(dens, distance=int(6 / 0.5))
    return [float(u[q]) for q in p if count[q] >= SPECIES_MIN_WELLS and dens[q] >= 0.5]


def block_areas(f, xs: List[Optional[int]]) -> List[float]:
    """Area of each species' block: BLOCK_BEFORE ahead of the apex to
    BLOCK_AFTER behind it, a touching neighbour split at the valley."""
    order = sorted((x, i) for i, x in enumerate(xs) if x is not None)
    out = [0.0] * len(xs)
    for k, (x, i) in enumerate(order):
        lo, hi = x - BLOCK_BEFORE, x + BLOCK_AFTER
        if k > 0:
            xp = order[k - 1][0]
            if xp + BLOCK_AFTER > lo:
                v = xp + int(np.argmin(f[xp:x + 1]))
                lo = max(lo, v)
        if k + 1 < len(order):
            xn = order[k + 1][0]
            if xn - BLOCK_BEFORE < hi:
                v = x + int(np.argmin(f[x:xn + 1]))
                hi = min(hi, v)
        lo, hi = max(0, lo), min(len(f) - 1, hi)
        # above a straight baseline between the block's ends, so a broad
        # lump (ssDNA, dye) underneath does not count as the species
        y0 = float(f[max(0, lo - 2):lo + 3].min())
        y1 = float(f[max(0, hi - 2):hi + 3].min())
        base = np.linspace(y0, y1, hi - lo + 1)
        out[i] = float(np.clip(f[lo:hi + 1] - np.clip(base, 0, None), 0, None).sum())
    return out


# --------------------------------------------------------------------------- #
# the plate
# --------------------------------------------------------------------------- #
def plate_model(T, channels=None, marks=None) -> Optional[PlateModel]:
    """*marks*: the operator's standard marks ({well: band scans}), see
    fit_ruler."""
    E.prepare_run(T)
    st = next(iter(T.values()))["_st"]
    chs0 = list(channels) if channels else is_channels(T)
    fam = fam_leak(T, chs0, st["fam"], fam_shape_channel(st, chs0))
    chs = list(channels) if channels else is_channels(T)
    S, F = {}, {}
    shape_col = fam_shape_channel(st, chs)
    for w, t in T.items():
        s = standard_trace(t, chs, fam, shape_col)
        S[w] = (s, sg.noise_sigma(s))
        f = sample_trace(t, chs, st["bleed_in"])
        F[w] = (f, sg.noise_sigma(f))
        t["_f"], t["_s"] = f, s
    ruler = fit_ruler(S, F, marks)
    if ruler is None:
        return None
    R0, R1 = ruler["region"]
    maps = ruler["maps"]
    pm = PlateModel(is_channels=chs, region=(R0, R1), bands=ruler["bands"], dye_shift=0.0, maps=maps)
    used = sorted(w for w in (marks or {}) if w in T)
    if used:
        pm.notes.append(f"ruler from your standard marks in {len(used)} wells ({', '.join(used)})")
    # sample peaks in template coordinates
    raw = {}
    for w, m in maps.items():
        f, sig = F[w]
        lo, hi = (int(v) for v in m.inverse([R0 - 80, R1 + 80]))
        pk = sample_peaks(f, sig, lo, hi)
        if not pk:
            continue
        top = max(f[x] for x in pk)
        raw[w] = [(float(m([x])[0]), float(f[x] / top), x, E.fwhm(f, x)) for x in pk]
    # duplexes are about as wide as each other (cycling does not broaden
    # them); a much wider peak is primer, ssDNA or dye front, which does not
    # melt and so wanders against the ruler
    widths = [wd for pk in raw.values() for u, rel, x, wd in pk if rel >= 0.3]
    wmed = float(np.median(widths)) if widths else 6.0
    pm.peak_width = wmed
    for w in raw:                 # a broad capillary broadens its standard too
        s = S[w][0]
        bw = [E.fwhm(s, int(round(x))) for x in maps[w].x] if w in maps else []
        bwm = float(np.median(bw)) if bw else 0.0
        lim = WIDE * (bwm if bwm > BROAD * wmed else wmed)
        raw[w] = [(u, rel, x) for u, rel, x, wd in raw[w] if wd <= lim or _clipped(T[w], x)]
    # dye shift: the sample's strong peaks against the nearest band
    d = []
    for pk in raw.values():
        for u, rel, _ in pk:
            if rel >= 0.5:
                j = int(np.argmin([abs(u - b) for b in pm.bands]))
                if abs(u - pm.bands[j]) <= DYE_SHIFT_MAX:
                    d.append(u - pm.bands[j])
    if d:
        h, e = np.histogram(d, bins=np.arange(-DYE_SHIFT_MAX, DYE_SHIFT_MAX + 1.01, 1.0))
        k = int(np.argmax(gaussian_filter1d(h.astype(float), 1.0)))
        c = (e[k] + e[k + 1]) / 2
        pm.dye_shift = float(np.median([v for v in d if abs(v - c) <= 3]))
    pos = {w: [(u - pm.dye_shift, rel) for u, rel, _ in pk] for w, pk in raw.items()}
    sp = _fold_stutter(_species_positions(pos, R0, R1), pos)
    for k, u in enumerate(sp):
        j = int(np.argmin([abs(u - b) for b in pm.bands]))
        co = abs(u - pm.bands[j]) <= COELUTE
        pm.species.append(dict(u=u, band=(j + 1) if co else None,
                               name=f"S{j + 1}" if co else f"novel {_between(u, pm.bands)}"))
    _recheck_rulers(T, pm, S, F)
    # per-well blocks and shares
    for w, t in T.items():
        t["_g2"] = _well_blocks(t, F[w], maps.get(w), pm, raw.get(w, []))
        if t["_g2"].get("ok"):
            t["_g2"]["coelute"] = coelutes_here(S[w], maps[w], pm, t["_g2"]["x"])
    _roles(T, pm)
    return pm


def _ruler_fit(m, f, sig, pm) -> float:
    """Share of the well's strong sample peaks that land on a plate species
    under mapping *m* (with the dye shift)."""
    lo, hi = (int(v) for v in m.inverse([pm.region[0] - 80, pm.region[1] + 80]))
    pk = sample_peaks(f, sig, max(lo, 0), min(hi, len(f) - 1))
    if not pk:
        return None
    top = max(f[x] for x in pk)
    strong = [x for x in pk if f[x] >= 0.3 * top]
    if top < PEAK_SIGMA * 5 * sig:
        return None
    sp = [q["u"] for q in pm.species]
    hit = sum(1 for x in strong if min(abs(m([x])[0] - pm.dye_shift - u) for u in sp) <= COELUTE + 2)
    return hit / len(strong)


def _recheck_rulers(T, pm, S, F):
    """Wells whose standard matched fewer than all bands: of the candidate
    band sets, take the one under which the sample's strong peaks fall on the
    plate's species; with none convincing, the well has no ruler."""
    k = len(pm.bands)
    mid = 0.5 * (pm.bands[0] + pm.bands[-1])
    xc = [float(m.inverse([mid])[0]) for m in pm.maps.values() if len(m.x) >= k]
    xm = float(np.median(xc)) if xc else None
    xs = 1.4826 * float(np.median(np.abs(np.array(xc) - xm))) + 10 if xc else None

    def implausible(o):           # far outside where the plate's capillaries put it
        if xm is None:
            return 0.0
        z = abs(float(o.inverse([mid])[0]) - xm) / xs
        return max(0.0, z - 3.0)

    for w in T:
        m = pm.maps.get(w)
        if m is not None and len(m.x) >= k:
            continue
        f, sig = F[w]
        half = 0.75 * (pm.bands[-1] - pm.bands[0])
        win = None if xm is None else (xm - half - 6 * xs, xm + half + 6 * xs)
        opts = ([m] if m is not None else []) + [
            Mapping(np.array([x for x, _ in c], float), np.array([u for _, u in c]))
            for c in _spacing_candidates(S[w][0], S[w][1], pm.bands, window=win)]
        fits = [_ruler_fit(o, f, sig, pm) for o in opts]
        if opts and all(v is None for v in fits):     # no product to check against
            pm.maps[w] = opts[0]
            continue
        scored = [(v - 0.1 * implausible(o), len(o.x), -i) for i, (v, o) in enumerate(zip(fits, opts))
                  if v is not None]
        best = max(scored, default=None)
        if best is None or best[0] < RULER_FIT:
            pm.maps.pop(w, None)
            pm.notes.append(f"{w}: internal standard not found")
        else:
            pm.maps[w] = opts[-best[2]]


def _fold_stutter(sp: List[float], pos) -> List[float]:
    """Drop species that are Taq stutter of another: STUTTER behind it and,
    in the wells showing both, below STUTTER_REL of its height.  The parent's
    block reaches over its stutter, so the area stays counted."""
    out = []
    for k, u in enumerate(sp):
        parents = [v for v in sp if STUTTER[0] <= u - v <= STUTTER[1]]
        stutter = False
        for v in parents:
            r = []
            for pk in pos.values():
                hu = [rel for x, rel in pk if abs(x - u) <= COELUTE]
                hv = [rel for x, rel in pk if abs(x - v) <= COELUTE]
                if hu and hv:
                    r.append(max(hu) / max(hv))
            if r and np.median(r) < STUTTER_REL:
                stutter = True
        if not stutter:
            out.append(u)
    return out


def _between(u, bands) -> str:
    """Position of a novel species between the flanking bands, as the papers
    measure it: 'S2+0.37' = 37 % of the way from S2 to S3."""
    b = list(bands)
    if u <= b[0]:
        return f"S1{u - b[0]:+.0f}"
    if u >= b[-1]:
        return f"S{len(b)}{u - b[-1]:+.0f}"
    k = int(np.searchsorted(b, u)) - 1
    return f"S{k + 1}+{(u - b[k]) / (b[k + 1] - b[k]):.2f}"


def _clipped(t, x) -> bool:
    raw = t["raw"]
    return float(raw[max(0, x - 3):x + 4].max()) >= E.SAT


def _well_blocks(t, fs, m, pm, pk):
    """Each species measured where this well's ruler puts it: a detected peak
    there, else the local maximum (a weak or broad well still counts).  A
    species is present when it stands PEAK_SIGMA clear at a true local
    maximum."""
    f, sig = fs
    if m is None:
        return dict(ok=False, reason="standard not found")
    xs, broad = [], []
    tol = COELUTE + 2
    for sp in pm.species:
        cand = [(abs(u - pm.dye_shift - sp["u"]), x) for u, rel, x in pk
                if abs(u - pm.dye_shift - sp["u"]) <= tol]
        if cand:
            xs.append(min(cand)[1])
            continue
        xe = int(round(float(m.inverse([sp["u"] + pm.dye_shift])[0])))
        lo, hi = max(1, xe - MEASURE_R), min(len(f) - 1, xe + MEASURE_R + 1)
        if hi - lo < 3:
            xs.append(None)
            continue
        x = lo + int(np.argmax(f[lo:hi]))
        local = f[x] >= f[x - 1] and f[x] >= f[x + 1] and lo < x < hi - 1
        prom = float(peak_prominences(f, [x], wlen=4 * BLOCK_AFTER)[0][0]) if local else 0.0
        if prom >= PEAK_SIGMA * sig:
            if E.fwhm(f, x) > WIDE * pm.peak_width and not _clipped(t, x):
                broad.append((sp["name"], float(f[x])))   # a lump, not a duplex: not counted
                xs.append(None)
            else:
                xs.append(x)
        else:
            xs.append(None)
    areas = block_areas(f, xs)
    tot = sum(areas)
    return dict(ok=True, x=xs, area=areas, total=tot, broad=broad, sig=sig,
                share=[a / tot if tot > 0 else 0.0 for a in areas],
                height=[float(f[x]) / sig if x is not None else 0.0 for x in xs])


def dye_offset_scans(m, pm) -> float:
    """The plate's dye offset in this well's scans (sample - standard)."""
    return float(np.median([m.inverse([b + pm.dye_shift])[0] - m.inverse([b])[0] for b in pm.bands]))


def coelutes_here(ss, m, pm, xs) -> List[Optional[bool]]:
    """For each sample peak at scan x (None: absent): does the standard have
    a band under it in this same capillary?  This is the test of a known
    variant, independent of how well the plate's ruler fits this well:
    capillaries differ in temperature, and with it the gaps of a many-band
    standard (mtDNA), but a sample duplex and the standard duplex it matches
    still meet."""
    s, sig = ss
    p, _ = find_peaks(s, prominence=IS_PEAK_SIGMA * sig, distance=3)
    if not len(p):
        return [None if x is None else False for x in xs]
    off = dye_offset_scans(m, pm)
    d = [None if x is None else float(p[np.argmin(np.abs(p - (x - off)))] - (x - off)) for x in xs]
    # the dye offset drifts a few scans along the run: each well's own,
    # from its peaks that meet a band
    near = [v for v in d if v is not None and abs(v) <= COELUTE_DRIFT]
    ref = float(np.median(near)) if near else 0.0
    return [None if v is None else abs(v - ref) <= COELUTE_HERE for v in d]


def _roles(T, pm):
    """Homoduplexes: species seen alone in some wells, else those ahead of the
    largest gap; the wild type: the homoduplex that dominates most wells."""
    n = len(pm.species)
    if not n:
        return
    alone = np.zeros(n)
    dom = np.zeros(n)
    for t in T.values():
        g = t.get("_g2") or {}
        if not g.get("ok") or g["total"] <= 0:
            continue
        sh = np.array(g["share"])
        k = int(np.argmax(sh))
        dom[k] += 1
        if sh[k] >= ALONE:
            alone[k] += 1
    homo = [k for k in range(n) if alone[k] >= 2]
    if len(homo) < 2:
        us = [sp["u"] for sp in pm.species]
        if n >= 2:
            gap = int(np.argmax(np.diff(us)))
            homo = sorted(set(homo) | set(range(gap + 1)))
        else:
            homo = [0]
    for k, sp in enumerate(pm.species):
        sp["kind"] = "homo" if k in homo else "hetero"
        sp["alone"] = int(alone[k])
        sp["dominant"] = int(dom[k])
    pm.wt = max(homo, key=lambda k: (dom[k], alone[k]))
    pm.species[pm.wt]["kind"] = "wt"


# --------------------------------------------------------------------------- #
# calls
# --------------------------------------------------------------------------- #
def share_floor(g, pm) -> float:
    """The share under which a species is not shown or counted in this
    well: MIN_SHARE, but none at all once a heteroduplex stands clear (it
    was detected PEAK_SIGMA above the noise, not broad).  A heteroduplex
    forms only from two different strands, so its minor species belong in
    the well's peaks and its fraction however small their share -- a severe
    allelic imbalance (OY rs1695 B01: HOM2 1.7 %, HET1 0.5 % of the well,
    at 84 and 27 noise units) showed only its main peak.  The call still
    goes by the fraction (MIN_SHARE, HOM_MUT): on the same plate 15 hom2
    wells carry such a small heteroduplex too, and Per scores them hom2."""
    xs = g.get("x") or []
    for k, sp in enumerate(pm.species):
        if k < len(xs) and xs[k] is not None and sp.get("kind") == "hetero":
            return 0.0
    return MIN_SHARE


def well_call(g, pm, plate_total) -> Dict[str, Any]:
    if not g.get("ok"):
        return dict(call="no call", reason=g.get("reason", ""))
    if g["total"] < NO_PRODUCT_FRAC * plate_total:
        return dict(call="no product", reason="product below 10 % of the plate median")
    sh = g["share"]
    top = max([g["height"][k] for k in range(len(sh))] + [0.0]) * g.get("sig", 1.0)
    big_broad = [n for n, h in g.get("broad", []) if h >= BROAD_SHARE * top]
    if big_broad:
        return dict(call="uncertain", fraction=None, present=[], novel=[],
                    reason=f"broad peak where {', '.join(big_broad)} should be: not a clean duplex")
    mut = 0.0
    present, novel = [], []
    co = g.get("coelute") or [None] * len(sh)
    seen = [sh[k] >= MIN_SHARE for k in range(len(sh))]
    for k, sp in enumerate(pm.species):
        if not seen[k]:
            continue
        present.append(sp["name"] + ("" if sp["kind"] != "wt" else " (wt)"))
        if co[k] is False or (co[k] is None and sp["band"] is None):
            novel.append(sp["name"] if sp["band"] is None else f"{sp['name']} (no standard band here)")
        if sp["kind"] == "homo":
            mut += sh[k]
        elif sp["kind"] == "hetero":
            mut += 0.5 * sh[k]
    called = sum(sh[k] for k in range(len(sh)) if seen[k]) or 1.0
    frac = mut / called
    if novel:
        call = "novel variant"
    elif frac >= HOM_MUT:
        call = "homozygous mutant"
    elif frac >= MIN_SHARE:
        call = "mutant"
    else:
        call = "wild type"
    # below MIN_SHARE but proven by a clear heteroduplex: shown, not called
    minor, mut_all = [], 0.0
    if share_floor(g, pm) == 0.0:
        for k, sp in enumerate(pm.species):
            if g["x"][k] is None or sh[k] <= 0:
                continue
            if not seen[k]:
                minor.append(f"{sp['name']} {100 * sh[k]:.1f} %")
            mut_all += {"homo": 1.0, "hetero": 0.5}.get(sp["kind"], 0.0) * sh[k]
    out = dict(call=call, fraction=round(float(frac), 4), present=present, novel=novel)
    if minor:
        tot_all = sum(sh[k] for k in range(len(sh)) if g["x"][k] is not None and sh[k] > 0) or 1.0
        out["minor"] = minor
        out["fraction_all"] = round(float(mut_all / tot_all), 4)
    return out


def _roles_from_marks(pm, folder) -> bool:
    """The kind of each standard band from the names the operator gave the
    marks (HOM1, HOM2, HET1, HET2), when the marked wells agree on them.
    The plate statistics in _roles guess from which species is "seen alone";
    on OY rs1695 T9 that called HET2 (S4) a homoduplex.  The wild type stays
    the homoduplex that dominates most wells.  True if the names were used."""
    import std_marks
    names = []
    for pairs in std_marks.all_marks(folder).values():
        r = [std_marks._role(n) for _x, n in pairs]
        if len(r) == len(pm.bands) and all(r):
            names.append(tuple(k for k, _i in r))
    if not names:
        return False
    roles = max(set(names), key=names.count)
    if names.count(roles) < 0.5 * len(names) or "HOM" not in roles or "HET" not in roles:
        return False
    old = {k: sp.get("kind") for k, sp in enumerate(pm.species)}
    homs = []
    for k, sp in enumerate(pm.species):
        if sp.get("band") is None:
            continue
        kind = "homo" if roles[sp["band"] - 1] == "HOM" else "hetero"
        sp["kind"] = kind
        if kind == "homo":
            homs.append(k)
    if not homs:
        for k, kind in old.items():
            pm.species[k]["kind"] = kind
        return False
    pm.wt = max(homs, key=lambda k: (pm.species[k].get("dominant", 0), pm.species[k].get("alone", 0)))
    pm.species[pm.wt]["kind"] = "wt"
    return True


def standard_from_card(folder) -> Tuple[Optional[List[int]], str]:
    """The standard's channels from the run's optics card (measured or as the
    operator confirmed it): ([3, 4], "") with a standard on the green laser,
    (None, why) without one."""
    import optics_card as OC
    card = OC.load(folder)
    laser = OC.value(card, "laser") or ""
    ch = OC.value(card, "standard_channel")
    if laser in ("blue only", "green laser off"):
        return None, f"no internal standard: {laser}"
    if not ch:
        # a standard co-eluting with the sample (made from a mutant sample)
        # shows few clean Ch3/Ch4-only peaks, so the card can miss it; the
        # run's name saying STD, with the green laser on, is reason to look
        if re.search(r"(?:^|_)STD(?:_|$|Run)", Path(str(folder)).name, re.I):
            return [3, 4], ""
        return None, "no internal standard on this run (optics card)"
    return [3, 4], ""


def score_run(folder, channels="card") -> Tuple[Optional[PlateModel], Dict[str, Dict[str, Any]]]:
    """Score one run.  *channels*: "card" (the optics card decides whether the
    run has a standard), a list of physical channels, or None (Ch3+Ch4)."""
    why = ""
    if channels == "card":
        channels, why = standard_from_card(folder)
        if channels is None:
            T = E.load_run(folder)
            return None, {w: dict(call="no call", reason=why, engine=ENGINE_VERSION) for w in T}
    T = E.load_run(folder)
    import std_marks
    marks = std_marks.ruler_bands(folder)
    pm = plate_model(T, channels)
    if marks and pm is not None and not ruler_failed(pm):    # as review_run
        pm_m = plate_model(T, channels, marks=marks)
        if pm_m is not None and not ruler_failed(pm_m):
            pm = pm_m
    if pm is None:
        return None, {w: dict(call="no call", reason="no internal standard found", engine=ENGINE_VERSION)
                      for w in T}
    _roles_from_marks(pm, folder)
    tots = [t["_g2"]["total"] for t in T.values() if t["_g2"].get("ok")]
    plate_total = float(np.median(tots)) if tots else 0.0
    out = {}
    for w, t in T.items():
        r = well_call(t["_g2"], pm, plate_total)
        r.update(engine=ENGINE_VERSION, blocks=t["_g2"])
        out[w] = r
    return pm, out


# --------------------------------------------------------------------------- #
# the review window's view of a gen-2 run
# --------------------------------------------------------------------------- #
KIND_TEXT = {"wt": "wild type", "homo": "homo", "hetero": "het", "novel": "", "other": ""}
KIND_COLOR = {"wt": "#0b4f8a", "homo": "#7a0d1a", "hetero": "#c1121f", "novel": "#7b2cbf",
              "other": "#b5651d"}
KIND_WEIGHT = {"wt": 0.0, "homo": 1.0, "hetero": 0.5}   # the main variant's duplexes
CLICK_REACH = 6          # scans: a click snaps to the apex this close
BAND_GRID = 1.0          # template scans between points of the other-wells band


def species_label(sp) -> str:
    """"S2 wild type", "S1 homo", "S3 het", "novel S2+0.39 het"."""
    if sp.get("name", "").startswith(("HOM", "HET")):    # a standard of more alleles
        return sp["name"] + (" (most common)" if sp.get("kind") == "wt" else "")
    return f"{sp['name']} {KIND_TEXT.get(sp.get('kind'), '')}".strip()


def _color(sp) -> str:
    if sp.get("kind") in ("other", "novel"):
        return KIND_COLOR[sp["kind"]]
    return KIND_COLOR["novel"] if sp["band"] is None else KIND_COLOR.get(sp.get("kind"), "#5b616b")


def _weight(p) -> Optional[float]:
    if p.get("kind") in KIND_WEIGHT:
        return KIND_WEIGHT[p["kind"]]
    if p.get("variant") in ("homo", "hetero"):      # another variant's duplex
        return 1.0 if p["variant"] == "homo" else 0.5
    return None


def mutant_fraction(peaks) -> Optional[float]:
    """The mutant fraction, (mutant homoduplexes + half the heteroduplexes)
    / all duplexes, from named peaks' areas (heights in pattern mode, where
    a peak's "area" holds its height).  Peaks of another variant (novel, or
    other) count as mutant too: as a homoduplex or a heteroduplex by where
    they run (``variant``, see peaks_from_scans), or as the operator named
    them -- a spot dominated by a variant the standard lacks scores high."""
    main = [(p, _weight(p)) for p in peaks]
    main = [(p, w) for p, w in main if w is not None]
    tot = sum(float(p.get("area") or 0) for p, _ in main)
    if tot <= 0:
        return None
    return sum(w * float(p.get("area") or 0) for p, w in main) / tot


def mass_action_fraction(peaks) -> Optional[float]:
    """The mutant fraction from the reference homoduplex and the
    heteroduplexes only: hets ~ 2 p_mut p_ref, reference homo ~ p_ref^2, so
    p_mut / p_ref = hets / (2 x reference homo).  For a spot whose variant's
    own homoduplex is not seen or not known (a variant the standard lacks:
    MIT149 B06).  None without both."""
    ref = sum(float(p.get("area") or 0) for p in peaks if p.get("kind") == "wt")
    het = sum(float(p.get("area") or 0) for p in peaks
              if p.get("kind") == "hetero" or p.get("variant") == "hetero")
    if ref <= 0 or het <= 0:
        return None
    r = het / (2 * ref)
    return r / (1 + r)


def _last_hom(pm) -> Optional[float]:
    """Template position of the standard's last homoduplex: another
    variant's peak behind it is taken for a heteroduplex (homoduplexes run
    first; a new variant's homoduplex may be too small to see)."""
    us = [sp["u"] for sp in pm.species if sp.get("kind") in ("wt", "homo") and sp.get("band")]
    return max(us) if us else None


def _ruler_ticks(pm, m) -> Tuple[List[Dict[str, Any]], float]:
    """Where each band of the standard (S1..) and each novel species should
    appear in this well's FAM trace, and the scan shift from the standard's
    own trace to the FAM trace."""
    ticks = []
    for j, b in enumerate(pm.bands):
        ticks.append(dict(name=f"S{j + 1}", scan=float(m.inverse([b + pm.dye_shift])[0]), novel=False))
    for sp in pm.species:
        if sp["band"] is None and getattr(pm, "mode", "") != "pattern":   # pattern: peaks carry names
            ticks.append(dict(name=sp["name"], scan=float(m.inverse([sp["u"] + pm.dye_shift])[0]),
                              novel=True))
    shift = float(np.median([m.inverse([b + pm.dye_shift])[0] - m.inverse([b])[0] for b in pm.bands]))
    return ticks, shift


def _other_wells(T, pm, ok):
    """The plate's 10/50/90 % traces in template coordinates, each well
    scaled to its tallest species."""
    R0, R1 = pm.region
    u = np.arange(R0 - 80, R1 + 80, BAND_GRID)
    profs = []
    for w in ok:
        t, m = T[w], pm.maps[w]
        f = t["_f"]
        xs = m.inverse(u + pm.dye_shift)
        y = np.interp(xs, np.arange(len(f)), f)
        top = max((f[x] for x in t["_g2"]["x"] if x is not None), default=0.0)
        if top > 0:
            profs.append(y / top)
    if len(profs) < 12:
        return None
    return u, np.percentile(profs, [10, 50, 90], axis=0)


PREAMP_RE = re.compile(r"(?:^|_)(?:NP\d+|New_?Pre_?amp\d*)(?:_|$)", re.I)


def is_preamp_check(name) -> bool:
    """A preamplification check: CE at 27 °C (no cycling) to see whether a
    new preamp holds template (a small bump far out), named NP<n> or
    NewPreamp<n>.  Not CTCE: nothing to call mutations from."""
    return bool(PREAMP_RE.search(Path(str(name)).name))


COELUTING_STD = 3.0      # template scans: a plate dye offset this small means the sample
                         # co-elutes with its standard (a standard made from a mutant sample)


def ruler_failed(pm) -> bool:
    """Pattern mode, not the plate ruler: the sample co-elutes with its
    standard (dye offset about 0: a standard made from a mutant sample, as
    the mtDNA LCM plates, :mod:`ctce_pattern`), or the ruler does not
    explain the plate (more of its species novel than co-eluting with a
    band).  A standard of separate bands (OY) runs some scans to the side."""
    novel = sum(sp["band"] is None for sp in pm.species)
    return abs(pm.dye_shift) <= COELUTING_STD or novel > len(pm.species) - novel


def review_run(folder, channels="card", T=None):
    """_review_run, with a note on the plate model when the optics card says
    the run was continued after a stop (run_restart): the standard on the
    same plate still reads the sample, but elution times are not comparable
    with other runs'."""
    pm, res, why = _review_run(folder, channels, T)
    if pm is not None:
        try:
            import optics_card as OC
            st = OC.load(folder).get("start") or {}
        except Exception:                                       # noqa: BLE001
            st = {}
        if st.get("restart"):
            pm.restart = True
            pm.notes.insert(0, st["note"])    # pattern mode reads its own note last
    return pm, res, why


def _review_run(folder, channels="card", T=None):
    """Score a run for the review window.  Returns (pm, {well: result}, why):
    *pm* None (and *why* the reason) when the run has no usable internal
    standard.  Each result has the keys the review window reads -- call,
    fraction, main_scan, peaks (scan, height, area, role, kind, color),
    warnings, notes, no_product -- and ``_trace`` with the FAM trace, the
    standard's trace and the ruler's ticks."""
    why = ""
    if channels == "card":
        channels, why = standard_from_card(folder)
        if channels is None:
            return None, {}, why
    T = E.load_run(folder) if T is None else T
    if len(T) < 12:
        return None, {}, "too few wells"
    import std_marks
    import ctce_pattern as P
    roles, pmarks = P.marked_pattern(folder)
    if roles:      # the operator marked a standard of more alleles: pattern mode, as marked
        chs = channels or is_channels(T)
        pp, data = P.plate_model(T, chs, wt=P.wt_choice(folder, len(roles)), marks=pmarks, roles=roles,
                                 strong_marks=P.marked_bands(folder))
        if pp is not None:
            pp._T = T
            pp.run = str(folder)
            return pp, P.well_results(T, pp, data), ""
    marks = std_marks.ruler_bands(folder)
    pm = plate_model(T, channels)
    # the plate ruler or pattern mode is chosen as without marks (a marked
    # ruler on a standard made from a mutant sample fits, but its plate-wide
    # dye offset misreads the compressed edge capillaries: MIT149 P1F14
    # columns 11-12); when the ruler is chosen, the marks lead it
    if marks and pm is not None and not ruler_failed(pm):
        pm_m = plate_model(T, channels, marks=marks)
        if pm_m is not None and not ruler_failed(pm_m):
            pm = pm_m
    if pm is None or ruler_failed(pm):
        import ctce_pattern as P
        pp, data = P.plate_model(T, channels, wt=P.wt_choice(folder), marks=P.marked_bands(folder))
        if pp is not None:
            pp._T = T                    # kept for the review's Swap wild type
            pp.run = str(folder)         # the fragment's variant list
            return pp, P.well_results(T, pp, data), ""
        if data.get("why"):
            return None, {}, data["why"]
        if pm is None:
            return None, {}, "the internal standard was not found on this plate"
        return None, {}, ("the standard's bands do not follow one ruler, and its four product "
                          "bands were not found either")
    _roles_from_marks(pm, folder)
    tots = [t["_g2"]["total"] for t in T.values() if t["_g2"].get("ok")]
    plate_total = float(np.median(tots)) if tots else 0.0
    ok = [w for w, t in T.items() if t["_g2"].get("ok") and w in pm.maps]
    band = _other_wells(T, pm, ok)
    chs = "+".join(f"Ch{c}" for c in pm.is_channels)
    out = {}
    for w in E.WELLS:
        if w not in T:
            continue
        t = T[w]
        g = t["_g2"]
        r = well_call(g, pm, plate_total)
        f = t["_f"]
        m = pm.maps.get(w)
        peaks = []
        if g.get("ok"):
            co = g.get("coelute") or [None] * len(pm.species)
            floor = share_floor(g, pm)
            for k, sp in enumerate(pm.species):
                x = g["x"][k]
                if x is None or g["share"][k] <= 0 or g["share"][k] < floor:
                    continue
                nov = co[k] is False or (co[k] is None and sp["band"] is None)
                peaks.append(dict(scan=int(x), height=float(f[x]), net_height=float(f[x]),
                                  area=float(g["area"][k]), role=species_label(sp),
                                  species=k, kind=sp.get("kind"), novel=nov,
                                  color=KIND_COLOR["novel"] if nov else _color(sp),
                                  saturated=_clipped(t, int(x)),
                                  minor=g["share"][k] < MIN_SHARE))
        if peaks:
            main = max(peaks, key=lambda p: p["area"])["scan"]
        elif m is not None:
            lo, hi = (int(v) for v in m.inverse([pm.region[0], pm.region[1]]))
            lo, hi = max(0, lo), min(len(f), max(hi, lo + 1))
            main = lo + int(np.argmax(f[lo:hi]))
        else:
            main = int(np.argmax(f))
        warnings = [r["reason"]] if r.get("reason") else []
        warnings += [f"broad peak at {n} (not counted)" for n, h in g.get("broad", [])
                     if not r.get("reason")]
        notes = [f"Ruler: standard {chs}, {len(pm.bands)} bands; FAM runs "
                 f"{abs(pm.dye_shift):.0f} scans {'ahead of' if pm.dye_shift < 0 else 'behind'} it"]
        if r.get("present"):
            notes.append("Present: " + ", ".join(r["present"]))
        if r.get("minor"):
            notes.append("Small, under the 3 % floor but with a clear heteroduplex: "
                         + ", ".join(r["minor"]) + f" (fraction with them "
                         f"{100 * r['fraction_all']:.1f} %; the call goes by the "
                         "species above the floor)")
        ticks, shift = _ruler_ticks(pm, m) if m is not None else ([], 0.0)
        H = max([p["height"] for p in peaks] + [float(f[main]), 1.0])
        tr = dict(ys=f, H=float(H), std=t.get("_s"), std_shift=shift, ticks=ticks,
                  map=m, band=band, dye_shift=pm.dye_shift)
        out[w] = dict(engine=ENGINE_VERSION, model=ENGINE_VERSION,
                      channel=f"Ch2 FAM, ruler {chs}", p_mutant=None, call=r["call"],
                      fraction=r.get("fraction"), fractions=None, main_scan=int(main),
                      saturated=any(p["saturated"] for p in peaks),
                      no_product=r["call"] in ("no product", "no call"),
                      peaks=peaks, unusual=[], artefacts=[], warnings=warnings, notes=notes,
                      features=None, novel=r.get("novel", []), _trace=tr)
    return pm, out, why


def snap(f, scan, reach=CLICK_REACH) -> int:
    """A click: the top of the nearest peak within *reach* scans."""
    return E.nearest_apex(f, scan, reach)


def peaks_from_scans(pm, tr, scans, fixed=None) -> List[Dict[str, Any]]:
    """Name and measure the peaks an operator clicked.  A click is named by
    the species the well's ruler puts closest (within COELUTE + 2 template
    scans), else as a novel peak by its position between the bands --
    never by height.  *fixed*: {scan: species index, -1 for novel, -2 / -3
    for another variant's homoduplex / heteroduplex}.  A peak of another
    variant (novel or other) gets ``variant``: "homo" when it runs with or
    ahead of the standard's last homoduplex (homoduplexes run first), else
    "hetero" -- unless the operator said which."""
    f, m = tr["ys"], tr.get("map")
    xs = sorted({snap(f, s) for s in scans})
    fx = {snap(f, k): v for k, v in (fixed or {}).items()}
    if getattr(pm, "measure", "area") == "height":
        areas = [float(f[x]) for x in xs]        # pattern mode measures heights
    else:
        areas = block_areas(f, list(xs))
    out = []
    hom1 = _last_hom(pm)
    for x, a in zip(xs, areas):
        u = float(m([x])[0]) - pm.dye_shift if m is not None else None
        k = fx.get(x)
        said = {-2: "homo", -3: "hetero"}.get(k) if not isinstance(k, str) else None
        vid = None
        if isinstance(k, str):               # "V4:homo": a variant of the fragment's list
            v, said = k.split(":")
            vid = int(v.lstrip("V"))
            k = -1
        elif said:
            k = -1
        if k is None and u is not None:
            d = [abs(u - sp["u"]) for sp in pm.species]
            if d and min(d) <= COELUTE + 2:
                k = int(np.argmin(d))
        if k is not None and k >= 0:
            sp = pm.species[k]
            kind, role, col = sp.get("kind"), species_label(sp), _color(sp)
            novel = sp["band"] is None and kind != "other"
        else:
            k, kind, novel, col = -1, "novel", True, KIND_COLOR["novel"]
            role = "novel " + (_between(u, pm.bands) if u is not None else f"@{x}")
        q = dict(scan=int(x), height=float(f[x]), net_height=float(f[x]), area=float(a),
                 role=role, species=k, kind=kind, novel=novel, color=col)
        if vid is not None:
            q["role"] = f"V{vid} {'homo' if said == 'homo' else 'het'}"
            q["vid"] = vid
        if u is not None and pm.bands:
            q["r"] = (u - pm.bands[0]) / (pm.bands[-1] - pm.bands[0])
        if kind in ("novel", "other"):
            q["variant"] = said or ("hetero" if hom1 is not None and u is not None and u > hom1 + COELUTE
                                    else "homo")
            q["variant_said"] = bool(said)
        out.append(q)
    _variant_by_mass_action(out)
    return out


def _variant_by_mass_action(peaks) -> None:
    """Which clicked peak of another variant is its homoduplex: the one (or
    none) under which (heteroduplexes)^2 ~ 4 x reference homoduplex x the
    variant's homoduplex best holds (mass action, Ekstrøm et al. 2007).  A
    new variant's homoduplex may run behind the standard's (MIT149 B06: the
    dominant peak behind HOM3 is HOM4, its heteroduplexes later still).
    Peaks the operator named are kept; the rest are set in place."""
    free = [q for q in peaks if q.get("variant") and not q.get("variant_said")]
    ref = sum(float(q.get("area") or 0) for q in peaks if q.get("kind") == "wt")
    if not free or ref <= 0:
        return
    said_hom = sum(float(q["area"]) for q in peaks if q.get("variant_said") and q["variant"] == "homo")
    fixed_het = sum(float(q.get("area") or 0) for q in peaks if q.get("kind") == "hetero"
                    or (q.get("variant_said") and q["variant"] == "hetero"))
    eps = 0.01 * max(float(q.get("area") or 0) for q in peaks)
    best = None
    for c in [None] + (free if said_hom <= 0 else []):     # one named: the rest are its hets
        hom = said_hom + (float(c["area"]) if c is not None else 0.0)
        het = fixed_het + sum(float(q["area"]) for q in free if q is not c)
        sc = abs(np.log((het + eps) ** 2 / (4 * ref * (hom + eps))))
        if best is None or sc < best[0]:
            best = (sc, c)
    for q in free:
        q["variant"] = "homo" if q is best[1] else "hetero"
        q["variant_how"] = "mass action"
