"""SNP genotyping by CTCE with a four-peak internal standard -- no marks needed.

Each well carries the same internal standard (STD) in its own dye: the SNP
fragment as a heterozygote, so four bands in a fixed order --

    Homo1  ->  Homo2  ->  (long gap)  ->  Hetero1  ->  Hetero2

The heteroduplexes may run so close that they merge into one band.  The
sample is the same fragment in another dye, so its species run where the
standard's do, a few scans ahead (the dyes' mobility differs).  A sample is

    hom1   Homo1 only
    hom2   Homo2 only
    het    both homoduplexes (any ratio: allelic imbalance, AI) and, when the
           heteroduplexes resolve, the heteroduplex band(s)

The engine works per plate, because the plate is what is shared:

1. **Channels.**  The sample is the plate's strongest dye; the standard is the
   other channel whose band pattern most wells agree on.
2. **The standard's spacing** (Homo1->Homo2 = g1, Homo2->Hetero1 = g2,
   Hetero1->Hetero2 = g3) by a plate vote: every well proposes the ordered
   band sets among its strongest standard-channel peaks; the spacing most
   wells reproduce wins.  A proposal only counts when its bands are roughly
   equal in height (one fragment, one amount) and the sample has a big peak
   right by Homo1 or Homo2 (the sample *is* that fragment) -- which rejects
   primer and dye fronts.  g2 is the long gap; g3 is 0 when the pair merges.
3. **Placement per well**, with a soft gap penalty: spacing varies capillary
   to capillary (on the T9 plate Homo1->Homo2 runs 57-100 scans).
4. **Sample offset** per plate: where the sample's main peak sits relative to
   the nearest standard homoduplex.
5. **Measure** the sample at the four positions (peak height above the
   local floor, in noise units), and **call**.

Validated against Per's hand calls on 12 plates (rs1695, ABCC2, CYBA, GSTA1,
IL10; 1,138 wells): 94 % agreement with every threshold chosen with the plate
itself left out.  See docs/GENOTYPING_ENGINE.md.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d
from scipy.signal import find_peaks

from analyzer_core import acgt_index_for_channel

# ---------------------------------------------------------------- settings
CUT = 1500                 # scans; nothing before the injection front counts
BASELINE_WINDOW = 151      # scans; rolling-minimum baseline
VOTE_PEAKS = 14            # strongest standard-channel peaks a well proposes from
PLACE_PEAKS = 14
VOTE_PROMINENCE = 6.0      # x noise, peaks a well may propose
PLACE_PROMINENCE = 4.0
G1_RANGE = (45, 200)       # scans, Homo1 -> Homo2 (marks: 49-140 over six genes)
G2_RANGE = (120, 330)      # scans, Homo2 -> Hetero1, the long gap (marks: 135-291)
G2_MIN_RATIO = 1.3         # the long gap is at least this x g1
EQUIMOLAR_MIN = 0.3        # weakest band / strongest band in a proposal
ANCHOR_FRAC = 0.5          # sample peak by a homoduplex vs the biggest one in the standard's stretch
ANCHOR_WINDOW = (30, 8)    # scans before / after the standard band
VOTE_TOL = (0.12, 0.12, 0.25)   # relative gap tolerance between agreeing wells
VOTE_TOL_MIN = (8, 8, 4)        # scans
FOUR_BAND_SHARE = 0.6      # a 4-band pattern wins with this share of 3-band support
FOUR_BAND_STRENGTH = 0.75  # ...and this share of its vote strength
SHADOW_SCANS = 30          # a band with a peak over twice its height this close before it is a satellite
MIN_OFFSET = 3             # scans; a sample at the standard's own scan is a front or bleed, not a product
ANCHOR_BONUS = 2.0         # placement score for a sample peak beside a homoduplex
PARTNER_BONUS = 1.5        # ...and for the partner heteroduplex where the plate puts it
MAX_BLEED = 0.5            # never take off more than this x the standard
POSITION_WINDOW = 450      # scans; Homo1 further than this from the plate's median is re-placed
STD_ABSENT_REL = 0.05     # standard under this share of the plate's -> no call (Per's "no STD")
STD_WEAK_REL = 0.22       # ...under this share -> the call is flagged weak-std
MIN_WELLS_AGREE = 0.20     # share of wells that must reproduce the standard's spacing
MERGED_BELOW = 8           # scans; a narrower heteroduplex pair is one band
GAP_SD = 0.18              # log-ratio spread of a well's gaps around the plate's
TYPICAL_LAYOUT = (0.0, 0.27, 0.82, 1.0)   # Homo1, Homo2, Hetero1, Hetero2 over the span (2007, 27 fragments)
LAYOUT_HOMO2 = (0.08, 0.50)                # outside these a plate's spacing is noted as unusual
LAYOUT_HETERO1 = (0.55, 0.95)
SA_MARGIN = 60             # scans around the placement where a het's own bands are read
SA_PEAK_FRAC = 0.3         # ...each at least this share of the biggest
SA_MIN_SIGMA = 20          # ...and the biggest this far over noise
SA_SEARCH = 12             # scans; the standard band near each sample band
SA_SPREAD = 6              # scans; the four sample-to-standard offsets agree this well
SA_GAP_LOG = 0.5           # log-ratio limit of each gap against the plate's
PARTNER_TOL = 0.3          # relative, where the second heteroduplex may sit
OFFSET_MAX_FRAC = 0.45     # sample offset must be under this x g1

# calling (chosen with each plate left out; stable across all 12 plates)
MIN_PRODUCT_SIGMA = 40.0   # stronger homoduplex below this -> no call
MINOR_WITH_HET = 0.05      # minor homoduplex share that counts with heteroduplexes
HET_SHARE = 0.20           # heteroduplex band vs the stronger homoduplex
TWO_HOMS = 0.40            # minor/major homoduplex: two alleles on its own
PRODUCT_OVER_STD = 2.0     # template assays: stronger homoduplex under this x the standard's band
PRODUCT_SURE_SIGMA = 150.0  # ...unless it is at least this x noise (110309Run05, STD only: max 106)
                           # -> no call (not on the voted OY plates, whose strong standard would
                           # drop good wells: benchmark 94.8% -> 84.3%)
MISPLACED_SLACK = 3        # scans beyond the measuring window: the sample's main peak further
                           # than this from every band (and every extra allele) -> no call,
                           # "standard misplaced?" (MIT149 P1F14 A11: a 1/2 read off noise)
MISPLACED_REL = 0.25       # ...and only when the strongest band reads under this x that peak
                           # (a het may carry a strong ssDNA peak between its bands: IL10 N2)
AI_BELOW = 0.33            # a het with minor/major below this is flagged AI


# ---------------------------------------------------------------- signal
def flatten(y: np.ndarray) -> np.ndarray:
    """The trace minus a smoothed rolling-minimum baseline."""
    y = np.asarray(y, float)
    return y - uniform_filter1d(minimum_filter1d(y, BASELINE_WINDOW), BASELINE_WINDOW)


def noise_sigma(y: np.ndarray) -> float:
    """Scan-to-scan noise (robust), so heights can be read in noise units."""
    d = np.diff(np.asarray(y, float))
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)) + 1e-9


def _strong_peaks_within(y, sig, lo, hi):
    """The strongest standard-channel peaks between scans *lo* and *hi*."""
    p, pr = find_peaks(y, prominence=PLACE_PROMINENCE * sig, distance=2)
    keep = (p >= max(CUT, lo)) & (p <= hi)
    p, pr = p[keep], pr["prominences"][keep]
    return np.sort(p[np.argsort(-pr)[:PLACE_PEAKS]])


def _strong_peaks(y, sig, prominence, k):
    p, pr = find_peaks(y, prominence=prominence * sig, distance=2)
    keep = p >= CUT
    p, pr = p[keep], pr["prominences"][keep]
    return np.sort(p[np.argsort(-pr)[:k]])


# ---------------------------------------------------------------- results
@dataclass
class PlateStandard:
    """The plate's standard: channels, spacing and how it was found."""
    sample_col: int
    is_col: int
    gaps: np.ndarray                 # g1, g2, g3 (g3 = 0: merged pair)
    wells_agree: int
    wells_total: int
    offset: float = 0.0              # sample scan - standard scan
    note: str = ""
    anchored: bool = True            # False: found without a sample product (failed PCR?)
    gap_sd: Optional[np.ndarray] = None   # per gap, from the operator's marks
    marks: Dict[str, tuple] = field(default_factory=dict)   # {well: marked bands}

    @property
    def merged(self) -> bool:
        return self.gaps[2] < MERGED_BELOW


@dataclass
class WellCall:
    well: str
    call: str = "no-call"            # hom1 / hom2 / het / no-call
    frac2: float = float("nan")      # Homo2 share of the homoduplexes, 0..1
    flags: List[str] = field(default_factory=list)
    reason: str = ""
    std_scans: List[int] = field(default_factory=list)
    homo1: float = 0.0               # sample peak heights, noise units
    homo2: float = 0.0
    hetero: List[float] = field(default_factory=list)
    sample_sigma: float = 0.0
    std_rel: float = float("nan")    # this well's standard vs the plate's typical one

    def as_row(self, run=""):
        return {"run": run, "well": self.well, "call": self.call,
                "frac2": None if np.isnan(self.frac2) else round(self.frac2, 4),
                "flags": ",".join(self.flags), "reason": self.reason,
                "std_scans": "/".join(str(s) for s in self.std_scans),
                "homo1": round(self.homo1, 1), "homo2": round(self.homo2, 1),
                "hetero": "/".join(f"{h:.1f}" for h in self.hetero),
                "std_rel": None if np.isnan(self.std_rel) else round(self.std_rel, 3)}


# ---------------------------------------------------------------- the vote
def _is_satellite(y, comb):
    """True when the 4th band is only the companion every band has (the
    shoulder ~20 scans behind each standard peak), not a second
    heteroduplex: Homo1 and Homo2 show the same companion at the same
    distance and relative height."""
    d = int(comb[3] - comb[2])
    r = y[comb[3]] / max(y[comb[2]], 1e-9)

    def companion(p):
        lo, hi = p + d - 2, p + d + 3
        return y[lo:hi].max() / max(y[p], 1e-9) if hi <= len(y) else 0.0
    return companion(comb[0]) >= 0.6 * r and companion(comb[1]) >= 0.6 * r


def _shadowed(y, p):
    """True when *p* is only a shoulder or satellite: a peak over twice its
    height sits within SHADOW_SCANS before it."""
    lo = max(0, p - SHADOW_SCANS)
    return lo < p - 2 and y[lo:p - 2].max() > 2.0 * y[p]


def _anchored(s, s_sig, bands):
    """The sample is this fragment, so within the stretch the standard spans
    the sample's biggest peak sits just before Homo1 or Homo2 (in a
    heterozygote the heteroduplexes may match it, rarely much more)."""
    a, b = ANCHOR_WINDOW
    near = max(s[max(0, bands[0] - a):bands[0] + b].max(),
               s[max(0, bands[1] - a):bands[1] + b].max())
    lo, hi = max(0, bands[0] - 40), min(len(s), bands[-1] + 40)
    return near >= max(20 * s_sig, ANCHOR_FRAC * s[lo:hi].max())


def _vote(ys, ss, n_bands, anchored=True):
    """Best spacing over all wells' proposals -> (value, gaps, n_wells) or None."""
    V, Wi, Hh = [], [], []
    for i, w in enumerate(ys):
        y, sig = ys[w]
        P = _strong_peaks(y, sig, VOTE_PROMINENCE, VOTE_PEAKS)
        s, s_sig, s_top = ss[w]
        for comb in itertools.combinations(P, n_bands):
            g = np.diff(comb).astype(float)
            if not (G1_RANGE[0] <= g[0] <= G1_RANGE[1]
                    and max(G2_RANGE[0], G2_MIN_RATIO * g[0]) <= g[1] <= G2_RANGE[1]):
                continue
            if n_bands == 4 and not (4 <= g[2] <= 0.8 * g[1]):
                continue
            if n_bands == 4 and _is_satellite(y, comb):
                continue
            if any(_shadowed(y, x) for x in comb[:3]):
                continue
            hs = [y[x] for x in comb]
            if min(hs) < EQUIMOLAR_MIN * max(hs):
                continue
            if anchored and not _anchored(s, s_sig, comb):
                continue
            V.append(g); Wi.append(i)
            Hh.append(np.log1p(max(min(hs), 0.0) / sig))
    if not V:
        return None
    V, Wi, Hh = np.array(V), np.array(Wi), np.array(Hh)
    rel = np.array(VOTE_TOL[:n_bands - 1]); floor = np.array(VOTE_TOL_MIN[:n_bands - 1])
    best = None
    for j in range(len(V)):
        t = np.maximum(floor, rel * V[j])
        m = np.all(np.abs(V - V[j]) <= t, axis=1)
        support = np.zeros(len(ys))
        np.maximum.at(support, Wi[m], Hh[m])
        val = support.sum()
        if best is None or val > best[0]:
            best = (val, np.median(V[m], axis=0), int((support > 0).sum()))
    return best


def _pattern(ys, ss, anchored=True):
    b4, b3 = _vote(ys, ss, 4, anchored), _vote(ys, ss, 3, anchored)
    # A four-band pattern must be nearly as strong as the three-band one: the
    # vote sums each well's weakest band, so a fourth band that is only a
    # satellite (a third of a real band) pulls it well below.
    # When the three-band winner is only the four-band pattern with Hetero1
    # skipped (Hetero2 is often the taller), the four-band pattern explains it.
    skips = (b4 is not None and b3 is not None
             and abs(b3[1][0] - b4[1][0]) <= max(8, 0.12 * b4[1][0])
             and abs(b3[1][1] - (b4[1][1] + b4[1][2])) <= max(8, 0.12 * b3[1][1]))
    if b4 is not None and (b3 is None or (b4[2] >= FOUR_BAND_SHARE * b3[2]
                                          and (skips or b4[0] >= FOUR_BAND_STRENGTH * b3[0]))):
        return b4[0], b4[1], b4[2]
    if b3 is None:
        return None
    return b3[0], np.array([b3[1][0], b3[1][1], 0.0]), b3[2]


def _partner(y, p3, he, g3, ref):
    """The second heteroduplex for a band placed as Hetero1: ``(scan, side)``
    with side +1 when *he* is Hetero1 (partner after it), -1 when *he* is
    really Hetero2 (partner before it), or ``None``."""
    tol = max(4, PARTNER_TOL * g3)
    after = [x for x in p3 if abs((x - he) - g3) <= tol and y[x] >= 0.2 * ref]
    before = [x for x in p3 if abs((he - x) - g3) <= tol and y[x] >= 0.2 * ref]
    a = max(after, key=lambda x: y[x]) if after else None
    b = max(before, key=lambda x: y[x]) if before else None
    if a is not None and (b is None or y[a] >= y[b]):
        return int(a), 1
    if b is not None:
        return int(b), -1
    return None


def place_standard(y, sig, gaps, s=None, s_sig=1.0, window=None,
                   gap_sd=None) -> Optional[List[int]]:
    """The standard's bands in one well: [H1, H2, Het1(, Het2)] or None.

    Every ordered (H1, H2, Het) set among the well's strongest peaks is
    scored by its weakest and mean band height, minus a soft penalty for gaps
    off the plate's, plus a bonus when the sample sits beside a homoduplex
    and -- on a plate whose heteroduplexes separate -- when the partner
    heteroduplex is where the plate puts it.  A primer or dye front can
    mimic three bands; it rarely has the pair.

    *window* ``(lo, hi)`` limits where Homo1 may be (the plate's position
    check); the other bands follow it.  *gap_sd* (per gap, log units) widens
    the gap penalty on a plate whose marks show more spread (std_marks)."""
    P = _strong_peaks(y, sig, PLACE_PROMINENCE, PLACE_PEAKS) if window is None else \
        _strong_peaks_within(y, sig, window[0], window[1] + float(np.sum(gaps)) + 60)
    if len(P) < 3:
        return None
    H = np.log1p(np.maximum(y[P], 0.0) / sig)
    G = np.asarray(gaps[:2], float)
    SD = np.full(2, GAP_SD) if gap_sd is None else np.maximum(GAP_SD, np.asarray(gap_sd, float)[:2])
    g3 = float(gaps[2])
    pair = g3 >= MERGED_BELOW
    p3 = find_peaks(y, prominence=3 * sig, distance=2)[0] if pair else None
    best = None
    shadowed = {int(x): _shadowed(y, x) for x in P}
    partners = {}
    for comb in itertools.combinations(range(len(P)), 3):
        pos = P[list(comb)]
        if any(shadowed[int(x)] for x in pos):
            continue
        pen = np.sum((np.log(np.diff(pos) / G) / SD) ** 2)
        hh = H[list(comb)]
        bonus = 0.0
        if s is not None and _anchored(s, s_sig, pos):
            bonus += ANCHOR_BONUS
        part = None
        if pair:
            # the partner's height floor is set by the weakest band; keyed on
            # Hetero1 and that floor, so it is computed once per pair
            ref = min(y[x] for x in pos)
            k = (int(pos[2]), round(float(ref), 3))
            if k not in partners:
                partners[k] = _partner(y, p3, int(pos[2]), g3, ref)
            part = partners[k]
            if part is not None:
                bonus += PARTNER_BONUS
        sc = hh.min() + 0.5 * hh.mean() - 0.5 * pen + bonus
        if best is None or sc > best[0]:
            best = (sc, [int(x) for x in pos], part)
    if best is None:
        return None
    _, hits, part = best
    if part is not None:
        x, side = part
        hits = hits + [x] if side > 0 else hits[:2] + [x, hits[2]]
    return hits


def _sample_aligned(y, s, s_sig, hits, offset, gaps):
    """A heterozygote's own four bands, read through to the standard: the
    standard's bands where the sample's four peaks say they are, or None.

    The spacing between a well's homoduplexes and its heteroduplexes varies
    more from capillary to capillary than the plate's spacing allows for, so
    in a well whose heteroduplexes run close the placement can take a band's
    satellite or the next band instead.  A clean heterozygote shows the four
    bands itself, each a fixed number of scans before the standard's band:
    when the standard has a peak at each of them, at one shared offset, and
    the spacing is still roughly the plate's, those are the bands."""
    if len(hits) != 4:
        return None
    lo = max(CUT, int(hits[0] + offset) - SA_MARGIN)
    hi = min(len(s), int(hits[-1] + offset) + SA_MARGIN)
    if hi - lo < 20:
        return None
    seg = s[lo:hi]
    top = float(seg.max())
    if top < SA_MIN_SIGMA * s_sig:
        return None
    sp = find_peaks(seg, prominence=SA_PEAK_FRAC * top, distance=4)[0] + lo
    if len(sp) != 4:
        return None
    yp = find_peaks(y, prominence=3 * noise_sigma(y), distance=2)[0]
    bands = []
    for p in sp:
        want = p - offset
        near = yp[np.abs(yp - want) <= SA_SEARCH]
        if not len(near):
            return None
        bands.append(int(near[np.argmin(np.abs(near - want))]))
    d = np.asarray(sp, float) - np.asarray(bands, float)
    if d.max() - d.min() > SA_SPREAD or len(set(bands)) != 4:
        return None
    g = np.diff(bands).astype(float)
    if np.any(g <= 0) or np.any(np.abs(np.log(g / np.asarray(gaps, float))) > SA_GAP_LOG):
        return None
    return bands


def unbleed(s, y, bands):
    """The sample channel with the standard's crosstalk taken off.

    The standard bleeds into the sample channel at its own scans, while a
    product sits several scans to one side.  So at the standard's band scans
    the sample channel holds bleed (plus at most a product's tail), and the
    smallest sample/standard ratio over the bands is the bleed fraction."""
    ratios = [max(s[p], 0.0) / y[p] for p in bands if y[p] > 0]
    if not ratios:
        return s
    k = min(min(ratios), MAX_BLEED)
    return s - k * np.clip(y, 0.0, None)


def std_strength(y, bands):
    """How strong a well's standard is: the median height of its bands (in
    the standard channel, baseline removed), in noise units."""
    sig = noise_sigma(y)
    hs = [max(float(y[max(0, p - 2):p + 3].max()), 0.0) / sig for p in bands]
    return float(np.median(hs)) if hs else 0.0


def _check_offset(ys, ss, gaps, n=32):
    """The sample offset a candidate standard implies, from up to *n* wells."""
    wells = list(ys)[::max(1, len(ys) // n)]
    placed = {w: place_standard(ys[w][0], ys[w][1], gaps, ss[w][0], ss[w][1]) for w in wells}
    return _sample_offset(placed, ss)


def _sample_offset(placed, ss):
    offs = []
    for w, hits in placed.items():
        if not hits:
            continue
        s = ss[w][0]
        lo, hi = max(0, hits[0] - 60), hits[1] + 60
        p = lo + int(np.argmax(s[lo:hi]))
        d = min((p - hits[0], p - hits[1]), key=abs)
        if abs(d) < OFFSET_MAX_FRAC * (hits[1] - hits[0]):
            offs.append(d)
    return float(np.median(offs)) if offs else 0.0


# ---------------------------------------------------------------- calling
def call_well(homo1, homo2, hetero) -> tuple:
    """(call, frac2, flags, reason) from sample heights in noise units."""
    he = max(hetero) if hetero else 0.0
    big = max(homo1, homo2)
    if big < MIN_PRODUCT_SIGMA:
        return ("no-call", float("nan"), [],
                f"no product: strongest homoduplex {big:.0f}x noise "
                f"(needs {MIN_PRODUCT_SIGMA:.0f})")
    frac2 = homo2 / (homo1 + homo2)
    minor = min(homo1, homo2) / big
    het_share = he / big
    if minor >= TWO_HOMS or (minor >= MINOR_WITH_HET and het_share >= HET_SHARE):
        flags = ["ai"] if minor < AI_BELOW else []
        return "het", frac2, flags, ""
    return ("hom1" if homo1 > homo2 else "hom2"), frac2, [], ""


def _channel_cols(arrs, base_order, is_channel, sample_channel):
    if sample_channel:
        sample_col = acgt_index_for_channel(base_order, sample_channel)
    else:
        tops = [int(np.argmax(np.percentile(a[CUT:], 99.9, axis=0))) for a in arrs.values()]
        sample_col = max(set(tops), key=tops.count)
    if is_channel:
        return sample_col, [acgt_index_for_channel(base_order, is_channel)]
    n = next(iter(arrs.values())).shape[1]
    return sample_col, [c for c in range(n) if c != sample_col]


def _channel_of_col(base_order, col):
    for ch in range(1, 5):
        if acgt_index_for_channel(base_order, ch) == col:
            return ch
    return col + 1


def find_plate_standard(arrs: Dict[str, np.ndarray], base_order="ACTG",
                        is_channel=None, sample_channel=None) -> Optional[PlateStandard]:
    """Channels and spacing of the plate's standard, or None."""
    arrs = {w: np.asarray(a, float) for w, a in arrs.items()}
    arrs = {w: a for w, a in arrs.items() if a.ndim == 2 and a.shape[0] > CUT + 500}
    if not arrs:
        return None
    sample_col, is_cols = _channel_cols(arrs, base_order, is_channel, sample_channel)
    ss = {}
    for w, a in arrs.items():
        s = flatten(a[:, sample_col])
        ss[w] = (s, noise_sigma(s), float(s[CUT:].max()))
    ys_by = {col: {w: (lambda y: (y, noise_sigma(y)))(flatten(a[:, col]))
                   for w, a in arrs.items()} for col in is_cols}
    # Every channel but the sample's is a candidate.  A candidate counts only
    # if enough wells agree on its spacing and, with a product to check
    # against, the sample sits *beside* it: the two dyes run at different
    # speeds, so a product leads or trails its standard by several scans,
    # while a bleed copy of the sample, a dye front or leftover crosstalk
    # sits at the same scan (offset ~0).  Of those, the strongest vote wins.
    # A plate whose PCR failed has no product to anchor on, so the standard
    # is then looked for on its own (every well will be a no-call with the
    # standard still placed).
    best, unanchored = None, False
    for anchored in (True, False):
        for col in is_cols:
            got = _pattern(ys_by[col], ss, anchored)
            if not got or got[2] < MIN_WELLS_AGREE * len(arrs):
                continue
            if anchored and abs(_check_offset(ys_by[col], ss, got[1])) < MIN_OFFSET:
                continue
            if best is None or got[0] > best[0]:
                best = (got[0], col, got[1], got[2])
        if best is not None:
            unanchored = not anchored
            break
    if best is None:
        return None
    _, col, gaps, n = best
    ps = PlateStandard(sample_col=sample_col, is_col=col, gaps=gaps,
                       wells_agree=n, wells_total=len(arrs))
    ps.note = (f"standard on Ch{_channel_of_col(base_order, col)}, sample on "
               f"Ch{_channel_of_col(base_order, sample_col)}; spacing "
               f"{gaps[0]:.0f}/{gaps[1]:.0f}/"
               + ("merged" if ps.merged else f"{gaps[2]:.0f}")
               + f" scans, found in {n} of {len(arrs)} wells")
    if unanchored:
        ps.anchored = False
        ps.note += " (no sample product to check it against)"
    odd = layout_note(gaps)
    if odd:
        ps.note += "; " + odd
    return ps


def layout_note(gaps) -> str:
    """A warning when a four-band standard's spacing is unlike a CTCE
    standard's, else "".

    Across 27 fragments (Ekstrøm, Bjørheim & Thilly 2007, BMC Genet 8:54) the
    bands sit at 0 / 0.27 / 0.82 / 1 of the Homo1 -> Hetero2 span, and Per's
    rs1695 plates at 0 / 0.18-0.33 / 0.69-0.83 / 1 with temperature.  Melting
    calculations predict the order of the bands, not their spacing, so this
    typical pattern is the expectation; a plate vote far from it more likely
    took a primer front or a satellite than the standard."""
    g = np.asarray(gaps, float)
    if len(g) < 3 or g[2] < MERGED_BELOW or g.sum() <= 0:
        return ""
    h2, he1 = g[0] / g.sum(), (g[0] + g[1]) / g.sum()
    if LAYOUT_HOMO2[0] <= h2 <= LAYOUT_HOMO2[1] and LAYOUT_HETERO1[0] <= he1 <= LAYOUT_HETERO1[1]:
        return ""
    return (f"spacing unlike a CTCE standard (Homo2 at {h2:.2f}, Hetero1 at {he1:.2f} "
            f"of the span; typically {TYPICAL_LAYOUT[1]:.2f} / {TYPICAL_LAYOUT[2]:.2f}): "
            f"check the standard")


def _marked_standard(arrs, base_order, marks, is_channel=None, sample_channel=None):
    """The plate's standard from the operator's marks (std_marks): the
    channel the marked scans sit on, the marked spacing, and per gap how
    much it varies.  No plate vote, so no rule that the bands be of equal
    height: a standard made from a pool, a mutant sample or several variants
    mixed is found the same way."""
    import std_marks
    arrs = {w: np.asarray(a, float) for w, a in arrs.items()}
    arrs = {w: a for w, a in arrs.items() if a.ndim == 2 and a.shape[0] > CUT + 500}
    marks = {w: tuple(q) for w, q in marks.items() if w in arrs}
    if not marks:
        return None
    sample_col, is_cols = _channel_cols(arrs, base_order, is_channel, sample_channel)
    best = None
    for col in is_cols:
        sc = 0.0
        for w, q in marks.items():
            y = flatten(arrs[w][:, col])
            sig = noise_sigma(y)
            sc += sum(float(y[max(0, x - 2):x + 3].max()) / sig for x in q) / len(q)
        if best is None or sc > best[0]:
            best = (sc, col)
    col = best[1]
    g = std_marks.gaps(marks)
    if len(g) == 2:                       # heteroduplexes marked as one band
        g = np.array([g[0], g[1], 0.0])
    ps = PlateStandard(sample_col=sample_col, is_col=col, gaps=g, wells_agree=len(marks),
                       wells_total=len(arrs))
    ps.gap_sd = std_marks.TOL_MARGIN * std_marks.log_spread(marks, g[:2] if g[2] == 0 else g)
    ps.marks = marks
    ps.note = (f"standard on Ch{_channel_of_col(base_order, col)}, sample on "
               f"Ch{_channel_of_col(base_order, sample_col)}; spacing "
               f"{g[0]:.0f}/{g[1]:.0f}/" + ("merged" if ps.merged else f"{g[2]:.0f}")
               + f" scans from your marks in {len(marks)} wells ({', '.join(sorted(marks))})")
    return ps


def corrected_plate(docs, base_order="ACTG", matrix="peaks"):
    """``{well: acgt}`` with the dye overlap removed.

    *matrix* is a :class:`spectral.SpectralMatrix`, or "peaks" to measure the
    plate's own (:func:`spectral.matrix_from_peaks`).  Needs the documents'
    physical ``channels``.  Returns ``(arrays, matrix)``."""
    import spectral
    chans = {w: np.asarray(d.channels, float) for w, d in docs.items()}
    m = matrix
    if isinstance(matrix, str):
        m = spectral.matrix_from_peaks(chans, cut=spectral.PEAKS_CUT) or spectral.identity(
            next(iter(chans.values())).shape[1])
    arrs = {}
    for w, x in chans.items():
        y = m.correct(spectral._flat(x))
        a = np.zeros((len(y), 4))
        for ch in range(1, 5):
            a[:, acgt_index_for_channel(base_order, ch)] = y[:, ch - 1]
        arrs[w] = a
    return arrs, m


def _template_standard(arrs, base_order, tpl, is_channel, sample_channel, name):
    """(PlateStandard, {well: [H1, H2, Het1, Het2]}) placed from a template."""
    import ctce_standard as cs
    std_ch = is_channel or (tpl.channels[0] if tpl.channels else 3)
    smp_ch = sample_channel or (tpl.channels[1] if tpl.channels else 2)
    icol, scol = acgt_index_for_channel(base_order, std_ch), acgt_index_for_channel(base_order, smp_ch)
    traces = {w: a for w, a in arrs.items() if a.ndim == 2 and a.shape[0] > CUT + 500}
    pl = cs.place_plate(traces, tpl, col=icol, rounds=2, sample_col=scol)
    placed = {w: cs.refine(traces[w][:, icol], p.scans) for w, p in pl.items()}
    g = np.median(np.diff(np.array(list(placed.values()), float), axis=1), axis=0) \
        if placed else np.array([0.0, 0.0, 0.0])
    ps = PlateStandard(sample_col=scol, is_col=icol, gaps=g, wells_agree=len(placed),
                       wells_total=len(arrs))
    ps.note = (f"standard on Ch{std_ch}, sample on Ch{smp_ch}; placed from template {name}, "
               f"spacing {g[0]:.0f}/{g[1]:.0f}/{g[2]:.0f} scans, in {len(placed)} of {len(arrs)} wells")
    return ps, placed


def genotype_plate(docs, base_order="ACTG", is_channel=None, sample_channel=None,
                   run_name="", matrix=None, template=None, marks=None) -> Dict[str, dict]:
    """Genotype every well of one plate with no marks -> {well: row}.

    *docs* maps well -> a trace document with an ``acgt`` array (or the array
    itself).  *is_channel* / *sample_channel* (physical 1..4) fix the roles
    when known; otherwise they are found.  *matrix* (None: raw traces) is a
    dye-overlap matrix or "peaks" for the plate's own, applied first (see
    :func:`corrected_plate`; raw traces still score slightly better, see
    docs/GENOTYPING_ENGINE.md).  *template* (a :class:`ctce_standard.Template`
    or a name in ``ctce_standard.TEMPLATES``) places the standard from the
    assay's band proportions instead of a plate vote: for assays whose
    spacing the vote's limits reject, or whose primer region mimics it
    (REV3L #672/#673).  *marks* ({well: bands}; None: the operator's standard
    marks for *run_name* from the mark library, see std_marks; {} for none):
    marked wells keep their bands, and the marks give the plate's channel,
    spacing and gap spread instead of a plate vote.  Rows carry
    ``plate_note``.
    """
    mnote = ""
    if matrix is not None:
        arrs, m = corrected_plate(docs, base_order, matrix)
        mnote = f"; dye overlap removed ({m.name})"
    else:
        arrs = {w: np.asarray(getattr(d, "acgt", d), float) for w, d in docs.items()}
    tpl = None
    if template is not None:
        import ctce_standard as cs
        tpl = cs.TEMPLATES[template] if isinstance(template, str) else template
        ps, tpl_placed = _template_standard(arrs, base_order, tpl, is_channel, sample_channel,
                                            template if isinstance(template, str) else "template")
    else:
        if marks is None:
            import std_marks
            marks = std_marks.bands(run_name) if run_name else {}
        ps = _marked_standard(arrs, base_order, marks, is_channel, sample_channel) if marks else None
        if ps is None:
            ps = find_plate_standard(arrs, base_order, is_channel, sample_channel)
    if ps is not None:
        ps.note += mnote
    out = {}
    if ps is None:
        for w in arrs:
            row = WellCall(w, reason="no internal standard found on this plate").as_row(run_name)
            row["plate_note"] = "no internal standard found on this plate"
            out[w] = row
        return out
    placed, ss, chans = {}, {}, {}
    for w, a in arrs.items():
        if a.ndim != 2 or a.shape[0] <= CUT + 100:
            placed[w] = None
            continue
        y = flatten(a[:, ps.is_col]); s = flatten(a[:, ps.sample_col])
        chans[w] = (y, s)
        if tpl is not None:
            placed[w] = tpl_placed.get(w)
            continue
        if w in ps.marks:
            placed[w] = [int(x) for x in ps.marks[w]]
            continue
        placed[w] = place_standard(y, noise_sigma(y), ps.gaps, s, noise_sigma(s), gap_sd=ps.gap_sd)
    # Position check: the standard drifts from capillary to capillary, but a
    # placement far from where the rest of the plate has it is a primer or
    # dye front that happened to fit the spacing.  Such wells are placed
    # again, searching only near the plate's own position.
    h1s = [h[0] for h in placed.values() if h]
    if len(h1s) >= 5 and tpl is None:
        mid = float(np.median(h1s))
        for w, h in placed.items():
            if h and abs(h[0] - mid) > POSITION_WINDOW and w not in ps.marks:
                y, s = chans[w]
                placed[w] = place_standard(y, noise_sigma(y), ps.gaps, s, noise_sigma(s),
                                           window=(mid - POSITION_WINDOW, mid + POSITION_WINDOW),
                                           gap_sd=ps.gap_sd)
    strength = {}
    for w, (y, s) in chans.items():
        if placed[w]:
            strength[w] = std_strength(y, placed[w])
            s = unbleed(s, y, placed[w])
        ss[w] = (s, noise_sigma(s), float(s[CUT:].max()))
    plate_std = float(np.median(list(strength.values()))) if strength else 0.0
    ps.offset = _sample_offset({w: h for w, h in placed.items() if w in ss}, ss)
    ps.note += f"; sample runs {ps.offset:+.0f} scans from the standard"
    if tpl is None and not ps.merged:
        for w, (y, s0) in chans.items():
            if w in ps.marks or not placed.get(w):
                continue
            fix = _sample_aligned(y, ss[w][0], ss[w][1], placed[w], ps.offset, ps.gaps)
            if fix is not None and fix != placed[w]:
                placed[w] = fix
                strength[w] = std_strength(y, fix)
                s = unbleed(s0, y, fix)
                ss[w] = (s, noise_sigma(s), float(s[CUT:].max()))
    g1 = ps.gaps[0]
    half_h = max(3, int(0.3 * min(g1, 40)))
    for w in arrs:
        wc = WellCall(w)
        hits = placed.get(w)
        if not hits:
            wc.reason = "internal standard not found in this well"
        else:
            s, sig, _ = ss[w]
            wc.std_scans = hits
            wc.sample_sigma = sig

            def peak(c, half):
                c = int(round(c + ps.offset))
                lo, hi = max(0, c - half), min(len(s), c + half + 1)
                return float(max(s[lo:hi].max(), 0.0)) / sig if hi > lo else 0.0

            wc.homo1, wc.homo2 = peak(hits[0], half_h), peak(hits[1], half_h)
            if ps.merged:
                wc.hetero = [peak(hits[2] + ps.gaps[2] / 2.0, max(4, half_h) + int(ps.gaps[2]))]
                wc.flags.append("merged-het")
            else:
                wc.hetero = [peak(x, max(4, half_h)) for x in hits[2:]]
            call, frac2, flags, reason = call_well(wc.homo1, wc.homo2, wc.hetero)
            y = chans[w][0]
            std_h = max(float(y[max(0, b - 3):b + 4].max()) for b in hits[:2]) / noise_sigma(y)
            if tpl is not None and call != "no-call" and PRODUCT_OVER_STD and \
                    max(wc.homo1, wc.homo2) < min(PRODUCT_OVER_STD * std_h, PRODUCT_SURE_SIGMA):
                call, frac2, flags = "no-call", float("nan"), []
                reason = (f"no product: strongest homoduplex {max(wc.homo1, wc.homo2):.0f}x noise, "
                          f"under {PRODUCT_OVER_STD:g}x the standard's band ({std_h:.0f}x) "
                          f"and under {PRODUCT_SURE_SIGMA:g}x noise")
            rel = strength.get(w, 0.0) / plate_std if plate_std > 0 else 0.0
            wc.std_rel = rel
            if rel < STD_ABSENT_REL:
                # Per's "no STD": without its own standard a well cannot be
                # placed or trusted, however clear its product looks
                call, frac2, flags = "no-call", float("nan"), []
                reason = (f"no internal standard in this well ({100 * rel:.0f}% of the "
                          f"plate's typical standard)")
            elif rel < STD_WEAK_REL:
                flags = flags + ["weak-std"]
            wc.call, wc.frac2, wc.reason = call, frac2, reason
            wc.flags = flags + [f for f in wc.flags if f not in flags]
        row = wc.as_row(run_name)
        row["plate_note"] = ps.note
        out[w] = row
    if tpl is not None:
        _extra_alleles(out, placed, ss, ps, dict(tpl.alleles) if tpl.alleles else None,
                       dict(tpl.het_pairs) if tpl.het_pairs else None)
    else:
        # homoduplexes off the standard's two bands: alleles 3, 4, ... in
        # migration order, pooled over the plate (shown as "new allele")
        _extra_alleles(out, placed, ss, ps, minor_flag_only=True)
    _misplaced(out, placed, ss, ps, half_h)
    for row in out.values():
        row["offset"] = round(float(ps.offset), 1)
    return out


def _misplaced(out, placed, ss, ps, half_h):
    """The sample is the standard's fragment, so its main peak sits on one of
    the bands (or on an extra allele).  When it sits on none, the standard was
    placed wrongly in that well and whatever was measured is noise: no call."""
    if not ps.anchored:                  # the offset is a guess on such a plate
        return
    for w, row in out.items():
        hits = placed.get(w)
        if row["call"] == "no-call" or not hits or w not in ss:
            continue
        s, sig = ss[w][0], ss[w][1]
        off = ps.offset
        reach = max(4, half_h) + (int(ps.gaps[2]) if ps.merged else 0) + MISPLACED_SLACK
        # only the standard's own stretch: primer and dye fronts run just ahead of it
        lo = max(0, int(hits[0] + off - reach))
        hi = min(len(s), int(hits[-1] + off + reach + (ps.gaps[2] if ps.merged else 0)))
        if hi - lo < 5:
            continue
        p = lo + int(np.argmax(s[lo:hi]))
        pos = [h + off for h in hits]
        if ps.merged and len(hits) >= 3:
            pos.append(hits[2] + ps.gaps[2] / 2.0 + off)
        span = float(hits[3] - hits[0]) if len(hits) >= 4 else 0.0
        for u in str(row.get("extra_pos") or "").split("/"):
            try:
                pos.append(hits[0] + float(u) * span + off)
            except ValueError:
                pass
        bands = [row["homo1"], row["homo2"]] + [float(x) for x in str(row["hetero"]).split("/") if x]
        if min(abs(p - x) for x in pos) > reach and max(bands) * sig < MISPLACED_REL * s[p]:
            row["call"] = "no-call"
            row["genotype"] = ""
            row["frac2"] = None
            row["reason"] = (f"the sample's main peak (scan {p}) is on none of the standard's "
                             f"bands: standard misplaced in this well?")


# ---------------------------------------------------------------- alleles 3, 4, ...
# A sample homoduplex may run off the standard's two bands: another allele.
# Per numbers them by migration order (2026-12-07): 1 = Homo1, 2 = Homo2,
# 3 = the next homoduplex after Homo2, 4 the one after that.  They are looked
# for between Homo2 and the heteroduplexes, pooled over the plate so the same
# allele gets the same number in every well.
EXTRA_REL = 0.25           # an extra homoduplex is at least this x the well's major one
HET_EXTRA_REL = 0.7        # ...in a 1/2 heterozygote, at this x its weaker homoduplex
FLAG_EXTRA_REL = 0.15      # plate vote: an extra flagged "possible new allele" at this x the major one
EXTRA_GROUP = 0.03         # positions (share of the standard span) closer than this: one allele
HET_REL = 0.06             # a known het's heteroduplex: at least this x the new allele's homoduplex
HET_MIN_SIGMA = 5.0        # ...and this x noise
HET_BALANCE = 3.0          # ...and the two within this factor of each other
HET_SINGLE_REL = 0.5       # one heteroduplex alone will do at this x the new allele's homoduplex
ALLELE_TOL = 0.06          # an extra this close to a template's known allele is that allele (REV3L #668: 0.04 -> 0.06 finds 41 of Per's 49 allele-4 wells, not 34)
STUTTER_AFTER = (6, 30, 0.4)   # a peak 6-30 scans behind one >= 1/0.4 x taller is its +A stutter


def _extra_alleles(out, placed, ss, ps, known=None, het_pairs=None, minor_flag_only=False):
    """Name homoduplexes beyond Homo2 and give every row a ``genotype`` in
    Per's notation ("2", "1/2", "2/4"; "" = no call).

    A position is the homoduplex's distance from Homo1 as a share of the
    well's own standard span (Homo1 -> Hetero2): like a size read off a
    ladder, it holds from capillary to capillary where scans don't.  With
    *known* (the template's alleles, {name: position}) an extra is named by
    the nearest known allele within ``ALLELE_TOL``; one that matches none is
    flagged as a new allele and left out of the genotype.  Without, the
    plate's extras are grouped and numbered 3, 4, ... in migration order.

    With *het_pairs* ({"2/4": ((lo, hi), (lo, hi))}) a new allele joins a het only when
    that het's two heteroduplexes are in the trace (Per's rule).  A homoduplex
    at a known allele's place without them is most likely single-stranded
    DNA, which can sit right there: it is flagged and left out.

    *minor_flag_only* (plate vote, no template to check heteroduplexes
    against): an extra is only flagged "possible new allele N" and the call
    stays -- on Per's SNP plates such peaks were mostly single-stranded DNA
    (counting them as alleles changed 6 of his calls for 1 gain)."""
    from scipy.signal import find_peaks
    found, geo = {}, {}
    for w, row in out.items():
        hits = placed.get(w)
        if not hits or len(hits) < 4 or row["call"] == "no-call" or w not in ss:
            continue
        s, sig, _ = ss[w]
        off = ps.offset
        g1, span = hits[1] - hits[0], float(hits[3] - hits[0])
        h2 = hits[1] + off
        lo = int(h2 + max(15, 0.2 * g1))
        hi = int(hits[2] + off - max(15, 0.15 * (hits[2] - hits[1])))
        if hi - lo < 10 or span <= 0:
            continue
        major = max(row["homo1"], row["homo2"]) * sig
        rel = FLAG_EXTRA_REL if minor_flag_only else EXTRA_REL
        pk, _ = find_peaks(s[lo:hi], prominence=max(5 * sig, rel * major))
        xs = [(lo + int(i), float(s[lo + int(i)])) for i in pk]
        # the +A stutter of Homo2 (or of another extra) is not an allele
        main = [(int(h2), row["homo2"] * sig)]
        keep = []
        for x, h in sorted(xs):
            if any(STUTTER_AFTER[0] <= x - qx <= STUTTER_AFTER[1] and h <= STUTTER_AFTER[2] * qh
                   for qx, qh in main + keep):
                continue
            keep.append((x, h))
        geo[w] = (s, sig, hits[0] + off, span)
        if keep:
            found[w] = [((x - off - hits[0]) / span, h / sig) for x, h in keep]

    def heteroduplexes(w, pair, h_allele):
        """True when both heteroduplexes of *pair* stand out where expected
        (one alone will do when it is strong: the other may merge or run late)."""
        s, sig, x0, span = geo[w]
        tops = []
        for a, b in het_pairs[pair]:
            lo, hi = int(x0 + a * span), min(len(s), int(x0 + b * span) + 1)
            pk, _ = find_peaks(s[lo:hi], prominence=HET_MIN_SIGMA * sig) if hi - lo > 2 else ([], None)
            top = float(s[lo + pk].max()) if len(pk) else 0.0
            tops.append(top if top >= max(HET_MIN_SIGMA, HET_REL * h_allele) * sig else 0.0)
        if min(tops) > 0:
            return max(tops) <= HET_BALANCE * min(tops)
        return max(tops) >= HET_SINGLE_REL * h_allele * sig
    if known:
        def name(u):
            a, c = min(known.items(), key=lambda kv: abs(u - kv[1]))
            return a if abs(u - c) <= ALLELE_TOL else None
    else:
        us = sorted(u for v in found.values() for u, _ in v)
        groups = []
        for u in us:
            if groups and u - groups[-1][-1] < EXTRA_GROUP:
                groups[-1].append(u)
            else:
                groups.append([u])
        centres = [float(np.median(g)) for g in groups]

        def name(u):
            return str(3 + int(np.argmin([abs(u - c) for c in centres])))
    for w, row in out.items():
        if row["call"] == "no-call":
            row["genotype"] = ""
            continue
        hts = {"1": row["homo1"], "2": row["homo2"]}
        new = []
        for u, h in found.get(w, []):
            a = name(u)
            if a is None:
                new.append(u)
            else:
                hts[a] = max(hts.get(a, 0.0), h)
        base = {"hom1": ["1"], "hom2": ["2"], "het": ["1", "2"]}[row["call"]]
        extra = [a for a in hts if a not in ("1", "2")]
        flags = [f for f in row["flags"].split(",") if f]
        if minor_flag_only and extra and row["call"] == "het" and \
                max(h for _, h in found[w]) < HET_EXTRA_REL * min(hts["1"], hts["2"]):
            # a heterozygote's heteroduplexes leave smaller peaks all over the
            # stretch between Homo2 and themselves (OY T5-T9: 10-40% of the
            # homoduplexes, never in a homozygote), and an individual carries
            # no third allele beside a 1/2 -- only a peak as tall as its
            # homoduplexes is worth a flag
            for a in list(extra):
                extra.remove(a)
                del hts[a]
        if minor_flag_only and extra:
            u, h = max(found[w], key=lambda v: v[1])
            more = len(found[w]) - 1
            flags.append(f"possible new allele: homoduplex at {u:.2f} of the standard's span, "
                         f"{h / max(hts['1'], hts['2'], 1e-9):.0%} of the well's own"
                         + (f" (+{more} smaller)" if more else ""))
            for a in list(extra):
                extra.remove(a)
                del hts[a]
        pair = None
        if het_pairs and extra and w in geo:
            for a in list(extra):
                mine = [k for k in het_pairs if a in k.split("/")]
                if not mine:
                    continue
                # a het of *a* with an allele the well shows
                ok = [k for k in mine if set(k.split("/")) - {a} <= set(base)
                      and heteroduplexes(w, k, hts[a])]
                if ok:
                    if row["call"] != "het":      # a clear 1/2 keeps the usual choice
                        pair = pair or ok[0]
                elif max(hts[b] for b in base) >= EXTRA_REL * hts[a]:
                    # no heteroduplexes and the sample's own homoduplex is
                    # there: not a het with *a*, most likely ssDNA
                    flags.append(f"peak at allele {a}'s place without its heteroduplexes "
                                 f"(single-stranded DNA?)")
                    del hts[a]
                    extra.remove(a)
        alle = base + extra
        if pair:
            alle = pair.split("/")
            row["call"] = "het"
            flags += [f"allele {a}" for a in extra]
            row["extra"] = "/".join(f"{a}:{hts[a]:.1f}" for a in extra)
        elif extra:
            top = max(hts[a] for a in alle)
            alle = sorted(alle, key=lambda a: -hts[a])
            alle = [a for a in alle if hts[a] >= EXTRA_REL * top][:2]
            row["call"] = f"hom{alle[0]}" if len(alle) == 1 else "het"
            flags += [f"allele {a}" for a in extra]
            row["extra"] = "/".join(f"{a}:{hts[a]:.1f}" for a in extra)
            if not set(alle) & {"1", "2"}:
                # no Homo1/Homo2 homoduplex of its own: far likelier a misplaced
                # standard than a homozygous new allele (Per's one hom 4 on disk,
                # 060309 Run04 A10, is "4?" with "much ssDNA"; 130309 Run07 F08)
                row["call"] = "no-call"
                row["reason"] = ("only new allele(s) " + "/".join(alle)
                                 + ", no Homo1/Homo2 homoduplex: standard misplaced?")
                alle = []
        if new:
            flags.append("homoduplex at " + "/".join(f"{u:.2f}" for u in new)
                         + " of the span matches no known allele")
        if found.get(w):
            row["extra_pos"] = "/".join(f"{u:.3f}" for u, _ in found[w])
        row["flags"] = ",".join(flags)
        row["genotype"] = "/".join(sorted(alle, key=int))


# ---------------------------------------------------------------- alignment
# Every well carries the same standard, so its bands give each well's time
# axis against the plate's.  Capillaries run at slightly different
# temperatures, and the same fragment then arrives at a different time in
# each (Per's 2005 CEQ 8000 report: peak elution times normalised to the sum
# of the four standard peaks).  Aligning on the standard puts every well on
# one plate axis, so wells overlay and a peak's place is comparable plate-wide.
ALIGN_METHODS = ("scale", "affine", "piecewise")


def _common(std, ref):
    """The bands a well and the reference share (Hetero2 only when both have it)."""
    n = min(len(std), len(ref))
    return np.asarray(std[:n], float), np.asarray(ref[:n], float)


def align_map(std, ref, method="piecewise"):
    """A function taking a well's scans to the plate's reference scans.

    *std*: the well's standard bands; *ref*: the plate's.  *method*:
    "scale" -- one factor, the ratio of the band times' sums (Per's 2005
    normalisation); "affine" -- shift and stretch fitted to the bands;
    "piecewise" -- exact through every band, straight between them and the
    affine slope beyond them."""
    s, r = _common(std, ref)
    if method == "scale":
        k = r.sum() / s.sum()
        return lambda t: np.asarray(t, float) * k
    b, a = np.polyfit(s, r, 1)
    if method == "affine" or len(s) < 2:
        return lambda t: a + b * np.asarray(t, float)
    if method != "piecewise":
        raise ValueError(f"unknown alignment method {method!r}")

    def f(t):
        t = np.asarray(t, float)
        out = np.interp(t, s, r)
        lo, hi = t < s[0], t > s[-1]
        out[lo] = r[0] + b * (t[lo] - s[0])
        out[hi] = r[-1] + b * (t[hi] - s[-1])
        return out
    return f


def plate_reference(std_by_well):
    """The plate's reference band positions: the median of each band over the
    wells where the standard was placed (Hetero2 over the wells that have it)."""
    sets = [list(v) for v in std_by_well.values() if v]
    if not sets:
        return None
    n = max(len(v) for v in sets)
    ref = []
    for k in range(n):
        vals = [v[k] for v in sets if len(v) > k]
        if len(vals) < max(3, len(sets) // 3):
            break
        ref.append(float(np.median(vals)))
    return ref


def std_from_rows(rows):
    return {w: [int(x) for x in str(r.get("std_scans") or "").split("/") if x]
            for w, r in rows.items()}


def align_plate(arrs, rows, method="piecewise", ref=None):
    """Every well's traces resampled onto the plate's reference axis.

    *arrs* is ``{well: (scans, channels)}``, *rows* the :func:`genotype_plate`
    rows (their ``std_scans``).  Returns ``(aligned, ref)``: ``aligned`` maps
    well -> array on the reference scan grid (same length as the well's
    trace), for wells whose standard was placed."""
    std = std_from_rows(rows)
    ref = ref or plate_reference(std)
    out = {}
    if not ref:
        return out, ref
    for w, a in arrs.items():
        s = std.get(w)
        if not s or len(s) < 3:
            continue
        a = np.asarray(getattr(a, "acgt", a), float)
        f = align_map(s, ref, method)
        mapped = f(np.arange(len(a)))              # where each scan lands
        grid = np.arange(len(a), dtype=float)
        # resample: value at reference scan g is the trace where f(t) = g
        out[w] = np.column_stack([np.interp(grid, mapped, a[:, c], left=0.0, right=0.0)
                                  for c in range(a.shape[1])])
    return out, ref
