"""Place a CTCE internal standard from a per-fragment template.

The internal standard is a WT + mutant mix, so it runs as four bands of about
equal height -- Homo1, Homo2, Het1, Het2 -- at positions whose *proportions*
are a property of the fragment, while the overall span stretches from
capillary to capillary (up to ~1.5x within one LCM plate).  So a fragment's
template is the band positions as shares of the span, plus the typical span;
a well's standard is the set of four peaks on the standard channel that fits
those shares best, with a span of its own.

Templates were measured from operator marks (Per, 2026-12-04, 12-15 wells per
plate; ``library/<run>.json``):

=======  ======================  =====================  ============
fragment  plate(s)                shares H1-H2/H2-Het1   span (scans)
=======  ======================  =====================  ============
P1F1     T170 S2, L170 S16       0.33 / 0.49 / 0.18     ~215
P2F6     T231 S2                 0.18 / 0.48 / 0.34     ~205
P5F6     Met231 S66              0.11 / 0.64 / 0.25     ~75
=======  ======================  =====================  ============

On those runs the four equal bands sit on raw Ch1 (with a weaker copy on Ch2);
Ch3/Ch4 carry the spot's own product, one dominant homoduplex riding on one of
the standard's bands.
"""
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.signal import find_peaks

NAMES = ("HOM1", "HOM2", "HET1", "HET2")


@dataclass(frozen=True)
class Template:
    shares: Tuple[float, float, float]    # gaps H1-H2, H2-Het1, Het1-Het2 as shares of the span
    span: float                           # typical H1 -> Het2 distance, scans
    span_range: Tuple[float, float] = (0.7, 1.4)   # allowed span, as multiples of *span*
    window: Optional[Tuple[int, int]] = None      # where Homo1 may sit (scans), for these run settings
    channels: Optional[Tuple[int, int]] = None    # physical (standard, sample) channels, 1..4
    alleles: Tuple[Tuple[str, float], ...] = ()   # known alleles past Homo2: (name, Homo1->allele / span)
    # where each known het's two heteroduplexes may sit, ("2/4", ((lo, hi), (lo, hi)))
    # in the same units: a new allele is only called in a het when they are there
    het_pairs: Tuple[Tuple[str, Tuple[Tuple[float, float], Tuple[float, float]]], ...] = ()
    # scans the standard's band runs after the sample's matching homoduplex
    # (REV3L: 8-16, mostly 9-13, over Per's 56 marked wells)
    anchor_lag: float = 0.0

    @property
    def offsets(self) -> np.ndarray:
        s = np.cumsum((0.0,) + tuple(self.shares))
        return s / s[-1]

    @classmethod
    def from_marks(cls, marks: Sequence[Sequence[float]]) -> "Template":
        g = np.asarray(marks, float)
        span = g[:, 3] - g[:, 0]
        shares = np.median(np.diff(g, axis=1) / span[:, None], axis=0)
        shares = shares / shares.sum()
        return cls(tuple(float(x) for x in shares), float(np.median(span)))


TEMPLATES: Dict[str, Template] = {
    "P1F1": Template((0.33, 0.495, 0.175), 215.0),
    "P2F6": Template((0.18, 0.48, 0.34), 205.0),
    "P5F6": Template((0.11, 0.64, 0.25), 75.0),
    # REV3L SNP primers #672/#673 (2009 genotyping plates, NED standard on Ch3,
    # FAM sample on Ch2).  From Per's marks on 100309 Run03 (9 wells) and Run04
    # (19 wells), 2026-12-07: shares 0.41 / 0.41 / 0.18, span 383-611 scans,
    # Homo1 at 2849-2991.  The window keeps the search off the primer region,
    # whose humps on Ch3 fit the same spacing; it holds for the 2009 run
    # settings of these six runs (10 kV), not for other conditions.
    "REV3L_672": Template((0.413, 0.406, 0.181), 521.0, window=(2500, 3300), channels=(3, 2),
                          anchor_lag=11.0),
    # REV3L primers #668/#669: Per's marks on 090309 Run01 (28 wells, 2026-12-07):
    # shares 0.325 / 0.488 / 0.188, span 455-542, Homo1 at 2725-2937.  Allele 4
    # (Per's "2/4", "1/4") runs at about 0.62 of the span from Homo1 (the engine's
    # extra homoduplex in 6 of his 2/4 and 1/4 wells there: 0.62-0.65; over the ten
    # 2009 #668/#669 plates his allele-4 wells span 0.55-0.65, so 0.62 +- ALLELE_TOL 0.06).
    "REV3L_668": Template((0.325, 0.488, 0.188), 512.0, window=(2400, 3300), channels=(3, 2),
                          anchor_lag=11.0, alleles=(("4", 0.62),),
                          # Per's Ch2 marks on 19 re-checked wells (2026-12-08) put the 2/4
                          # heteroduplexes at 1.05-1.07 / 1.30-1.36 and 1/4 at 1.48 / 1.83; over
                          # his 53 allele-4 wells on ten plates they spread 1.04-1.08 / 1.24-1.42
                          # and 1.43-1.60 / 1.75-1.92
                          het_pairs=(("2/4", ((1.02, 1.10), (1.21, 1.45))),
                                     ("1/4", ((1.41, 1.63), (1.72, 1.96))))),
}

STD_COL = 0            # raw Ch1
CUT = 1900             # scans: nothing earlier is product (primer / dye front)
SHAPE_TOL = 0.035      # one share-of-span is this much "one sigma" of shape error
HEIGHT_W = 1.0         # weight of the bands' unevenness (log max/min height)
MIN_PROM_NOISE = 4.0
MIN_PROM_REL = 0.04    # a band candidate has at least this share of the tallest prominence
LOCAL = 30             # scans: a band's strength is measured over the floor this far around it
SMOOTH = 1.5           # scans: smoothing that rejoins a saturated band's split tips
CLIP = 65000.0
SAMPLE_COL = 2         # raw Ch3: the spot's own product
ANCHOR_SCANS = 6       # the sample's main peak this close to Homo1/Homo2 ...
ANCHOR_BONUS = 4.0     # ... earns this much score
BAND_TOL = 0.12        # a middle band may sit this share of the span off the template
HEIGHT_GAIN = 2.0      # reward for taller bands (log of the weakest band over noise)


def _flat(y: np.ndarray, win: int = 301) -> np.ndarray:
    from scipy.ndimage import minimum_filter1d, uniform_filter1d
    base = uniform_filter1d(minimum_filter1d(y, win), win)
    return y - base


def _noise(y: np.ndarray) -> float:
    d = np.diff(y)
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)) or 1.0


@dataclass
class Placement:
    scans: List[int]
    heights: List[float]
    span: float
    shape_err: float       # rms share error
    evenness: float        # min/max band height
    score: float
    runner_up: Optional[float] = None   # next-best score (lower is better)


def sample_anchor(s: np.ndarray, cut: int = CUT) -> Optional[int]:
    """The scan of the sample channel's tallest product peak.  An LCM spot is
    mostly one genotype, so its main homoduplex runs with the standard's Homo1
    or Homo2 (50 of Per's 55 marked wells)."""
    from scipy.ndimage import gaussian_filter1d
    y = gaussian_filter1d(np.asarray(s, float), SMOOTH)
    if len(y) <= cut:
        return None
    return int(cut + np.argmax(y[cut:]))


# Templates with an anchor_lag (REV3L) also score the sample's other strong
# peaks: a het sample mirrors all four bands about anchor_lag scans early.  The
# tallest product peak, a homoduplex, earns ANCHOR_BONUS at Homo1 or Homo2 as
# before; each other band with a strong sample peak (ANCHOR_REL of the tallest,
# ANCHOR_MIN_SIGMA x noise) before it earns ANCHOR_EACH.  Only peaks from where
# the plate's Homo1 can be (round 1 median - ANCHOR_SD sd) count, and only in
# wells whose product stands at least ANCHOR_PRODUCT x the primer region's
# tallest peak: on the no-product plate 110309 Run05 Ch2 is full of strong junk
# that would pull the standard onto weak Ch3 peaks.  Per's 56 marked wells:
# 45 -> 50 within 3 scans; genotypes see docs/GENOTYPING_ENGINE.md.
ANCHOR_REL = 0.2
ANCHOR_EACH = 2.0
ANCHOR_MIN_SIGMA = 40.0
ANCHOR_SD = 2.0
ANCHOR_PRODUCT = 0.75


def sample_peaks(s: np.ndarray, cut: int = CUT, rel: float = ANCHOR_REL) -> np.ndarray:
    """The sample channel's strong product peaks: at least *rel* of the tallest."""
    from scipy.ndimage import gaussian_filter1d
    y = gaussian_filter1d(np.asarray(s, float), SMOOTH)
    if len(y) <= cut:
        return np.array([], int)
    pk, _ = find_peaks(y, prominence=_noise(y) * ANCHOR_MIN_SIGMA, distance=3)
    pk = pk[pk >= cut]
    return pk[y[pk] >= rel * y[cut:].max()] if len(pk) else pk


def place(y: np.ndarray, tpl: Template, cut: int = CUT,
          prior: Optional[Tuple[float, float]] = None,
          anchor: Optional[int] = None,
          anchors: Optional[Tuple[np.ndarray, Optional[int]]] = None) -> Optional[Placement]:
    """The best template fit among the peaks of *y* (the standard channel).
    *prior* = (centre, sd) of the plate's Homo1 position, when known;
    *anchor* = the sample's main product peak (:func:`sample_anchor`);
    *anchors* = (the sample's strong product peaks, the tallest of them), which
    replaces *anchor* for templates with an ``anchor_lag``."""
    from scipy.ndimage import gaussian_filter1d, minimum_filter1d
    y = gaussian_filter1d(np.minimum(np.asarray(y, float), CLIP), SMOOTH)
    sig = _noise(y)
    # A band's strength is its height over the lowest point within +-LOCAL
    # scans: a ripple on a broad hump stands little above the hump, a band on
    # a hump stands clear, and twin bands a few scans apart (P5F6) both count
    # in full because the floor is taken outside the pair.
    floor = minimum_filter1d(y, 2 * LOCAL + 1)
    pk, _ = find_peaks(y, prominence=MIN_PROM_NOISE * sig, distance=3)
    pk = pk[pk >= max(cut, tpl.window[0] if tpl.window else cut)]
    if len(pk) < 4:
        return None
    strength = y[pk] - floor[pk]
    good = strength >= MIN_PROM_REL * strength.max()
    pk, strength = pk[good], strength[good]
    if len(pk) < 4:
        return None
    h = strength
    off = tpl.offsets
    lo, hi = tpl.span * tpl.span_range[0], tpl.span * tpl.span_range[1]
    best, second = None, None
    for i, p in enumerate(pk):
        if tpl.window and p > tpl.window[1]:
            break
        for j in range(i + 3, len(pk)):
            span = pk[j] - p
            if span < lo:
                continue
            if span > hi:
                break
            tol = max(3.0, BAND_TOL * span)
            # every peak within tolerance of each middle band is tried, not just
            # the nearest: a ripple beside a strong band must not hide it
            near = [[k for k in range(i + 1, j) if abs(pk[k] - (p + o * span)) <= tol]
                    for o in off[1:3]]
            for k1 in near[0]:
                for k2 in near[1]:
                    if k2 <= k1:
                        continue
                    sel = [i, k1, k2, j]
                    xs = pk[sel].astype(float)
                    hs = h[sel]
                    err = float(np.sqrt(np.mean(((xs - p) / span - off) ** 2)))
                    even = float(hs.min() / hs.max())
                    score = (err / SHAPE_TOL) ** 2 + HEIGHT_W * np.log(1 / max(even, 1e-3)) ** 2 \
                        - HEIGHT_GAIN * np.log(hs.min() / sig)
                    if anchors is not None and len(anchors[0]):
                        spk, top = anchors
                        ok = np.abs(xs[:, None] - tpl.anchor_lag - spk[None, :]) <= ANCHOR_SCANS
                        main = bool(ok[:2, spk == top].any())
                        ok[:, spk == top] = False
                        score -= ANCHOR_BONUS * main + ANCHOR_EACH * int(ok.any(axis=1).sum())
                    elif anchor is not None and min(abs(xs[0] - anchor - tpl.anchor_lag),
                                                    abs(xs[1] - anchor - tpl.anchor_lag)) <= ANCHOR_SCANS:
                        score -= ANCHOR_BONUS
                    if prior is not None:
                        score += ((p - prior[0]) / prior[1]) ** 2 / 4
                    cand = Placement([int(x) for x in xs], [float(v) for v in hs], float(span), err, even, float(score))
                    if best is None or cand.score < best.score:
                        if best is not None and (second is None or best.score < second):
                            second = best.score
                        best = cand
                    elif second is None or cand.score < second:
                        second = cand.score
    if best is not None:
        best.runner_up = second
    return best


def place_plate(traces: Dict[str, np.ndarray], tpl: Template, col: int = STD_COL,
                rounds: int = 1, sample_col: Optional[int] = SAMPLE_COL) -> Dict[str, Placement]:
    """Place the standard in every well; a second pass uses the plate's own
    Homo1 positions as a soft prior (the wells of one plate run together)."""
    def anc(a):
        return sample_anchor(a[:, sample_col]) if sample_col is not None and a.shape[1] > sample_col else None

    def ancs(a, lo):
        if lo is None or not tpl.anchor_lag or sample_col is None or a.shape[1] <= sample_col:
            return None
        from scipy.ndimage import gaussian_filter1d
        y = gaussian_filter1d(np.asarray(a[:, sample_col], float), SMOOTH)
        b = int(max(CUT + 1, lo - tpl.anchor_lag))
        if b >= len(y) or y[b:].max() < ANCHOR_PRODUCT * y[CUT:b].max():
            return None        # no clear product: the sample channel holds only primer and junk
        pk = sample_peaks(a[:, sample_col])
        pk = pk[pk >= b]
        # the tallest is a homoduplex: it may only stand for Homo1 or Homo2
        return pk, (int(pk[np.argmax(y[pk])]) if len(pk) else None)
    out = {w: place(a[:, col], tpl, anchor=anc(a)) for w, a in traces.items()}
    out = {w: p for w, p in out.items() if p is not None}
    for _ in range(rounds - 1):
        if len(out) < 8:
            break
        x = np.array([p.scans[0] for p in out.values()], float)
        c = float(np.median(x))
        sd = max(30.0, 1.4826 * float(np.median(np.abs(x - c))))
        lo = c - ANCHOR_SD * sd
        new = {w: place(a[:, col], tpl, prior=(c, sd), anchor=anc(a), anchors=ancs(a, lo))
               for w, a in traces.items()}
        out = {w: p for w, p in new.items() if p is not None}
    return out


REFINE_SCANS = 25      # a band may move this far ...
REFINE_RATIO = 1.3     # ... to a peak this much taller


def refine(y: np.ndarray, scans: Sequence[int], win: int = REFINE_SCANS,
           ratio: float = REFINE_RATIO) -> List[int]:
    """Move each placed band onto a clearly taller peak close by.  The shape
    fit can prefer a small shoulder a few scans off the template over the
    sharp band beside it; Per marks the sharp band (REV3L #672/#673: placements
    within 3 scans of his marks 18/28 -> 23/28)."""
    from scipy.ndimage import gaussian_filter1d
    y = gaussian_filter1d(np.minimum(np.asarray(y, float), CLIP), SMOOTH)
    out = []
    for b in scans:
        lo, hi = max(0, b - win), min(len(y), b + win + 1)
        pk, _ = find_peaks(y[lo:hi])
        j = lo + int(pk[np.argmax(y[lo + pk])]) if len(pk) else b
        out.append(int(j) if len(pk) and y[j] >= ratio * y[b] else int(b))
    return out
