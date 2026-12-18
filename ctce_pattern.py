"""CTCE gen-2, pattern mode: a standard made from a mutant sample.

Some plates carry, as their internal standard, the PCR product of one
prominent mutant (heteroplasmic) sample itself -- Paulo's mtDNA LCM plates
(N170, T170, L170: ATTO532 in Ch4, injected first from its own plate, then
the sample).  Such a standard holds that variant's four duplexes

    P1, P2   the two homoduplexes (they run ahead of the heteroduplexes)
    P3, P4   the two heteroduplexes (close together)

and much else besides: primer, single strands, a broad non-melting peak,
other variants of the standard's sample.  The gaps between the four bands
change two- to threefold between capillaries (each runs at its own
temperature), so the plate-wide ruler of :mod:`ctce_gen2` fails; but a
sample duplex and the standard duplex it matches still meet in every
capillary.

Each well's four bands are found as the set of four standard peaks that best

* keeps the plate's gap pattern (every gap within GAP_TOL of it after one
  common stretch),
* carries the sample on it (co-elution, after the plate's dye offset),
* keeps the standard's own band-height pattern (learnt from the plate), and
* obeys mass action in the sample: het x het ~ homo x homo (Ekstrøm et al.
  2007).

The sample's heights on the four give the main variant's fraction,
(mutant homoduplex + half the heteroduplexes) / all four -- the measure of
the hand-picked keys.  Sample peaks off the four bands are other variants:
placed on the well's P1 -> P4 ruler (0 .. 1, free of capillary speed), pooled
over the plate into recurring species, and marked as having a standard band
under them or not (novel).
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.signal import find_peaks

import ctce_engine as E
import ctce_gen2 as G
import snp_genotyping as sg

K = 4                    # product bands: two homoduplexes, two heteroduplexes
GAP_TOL = 1.25           # each gap within this factor of the plate's, after one stretch
SPAN = (0.6, 1.6)        # the four bands' span against the plate's
MIN_GAP = 15             # scans between two product bands at least
SHARP_MIN = 8.0          # scans FWHM: the sharpness limit is at least this ...
                         # ... and else G.WIDE x the plate's usual sample peak width
CO = 3                   # scans: a sample peak this close to a standard peak co-elutes
N_CAND = 12              # strongest candidate bands tried per well
CAND_MIN = 0.04          # a candidate's strength (standard + sample, each scaled) at least
W_STRONG = 0.3           # score weights: strong bands ...
W_MASS = 0.03            # ... mass action in the sample ...
W_STD = 0.1              # ... the standard's band-height pattern
ITER = 3
OTHER_REL = 0.05         # another variant's peak: at least this share of the four's tallest
OTHER_WIN = (-0.15, 1.6)  # ... between these places on the P1 -> P4 ruler
OTHER_BW = 0.03          # ruler units: peaks of several wells this close are one species
OTHER_WELLS = 3          # a recurring species is seen in at least this many wells
CLIP = E.SAT
MIN_COELUTE = 0.42       # share of the strong sample peaks on a standard peak: below it the
                         # sample does not run on its standard (a failed run: 38 %; good plates
                         # 47-88 % -- late testis runs carry much FAM-only primer among them)
PLATES_FILE = "ctce_plates.json"


# --------------------------------------------------------------------------- #
# the operator's choice of wild type, per run
# --------------------------------------------------------------------------- #
def _plates_path() -> Path:
    import mark_library
    return Path(mark_library.LIBRARY_DIR) / PLATES_FILE


def _run_key(run) -> str:
    return Path(str(run)).name


def _wt_key(k: int) -> str:
    return "wt" if k == K else f"wt{k}"         # a standard of more alleles: its own choice


def wt_choice(run, k: int = K) -> Optional[int]:
    """The homoduplex the operator said is the wild type: its band index
    (0: S1, 1: S2, ...) on a standard of *k* bands."""
    try:
        d = json.loads(_plates_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    v = (d.get(_run_key(run)) or {}).get(_wt_key(k))
    return v if isinstance(v, int) and 0 <= v < k and (k != K or v in (0, 1)) else None


def save_wt_choice(run, wt: int, k: int = K) -> None:
    path = _plates_path()
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        d = {}
    d.setdefault(_run_key(run), {})[_wt_key(k)] = int(wt)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
    tmp.replace(path)


def marked_bands(run) -> Dict[str, Tuple[int, ...]]:
    """The operator's standard marks for *run* (std_marks): per well the four
    product bands (HOM1, HOM2, HET1, HET2), in the standard's scans.  Marks
    are the truth: such a well keeps them."""
    import std_marks
    return std_marks.bands(run, n=K)


def marked_pattern(run) -> Tuple[Tuple[str, ...], Dict[str, Tuple[int, ...]]]:
    """A standard of more than two alleles as the operator marked it
    (HOM1..HOMn, HET1..HETm): (roles in scan order, {well: scans})."""
    import std_marks
    return std_marks.pattern_bands(run)


def _marked_offset(C, marks) -> Optional[float]:
    """Sample minus standard, scans, from the wells' strong sample peaks
    against the operator's marked bands only (not the sample's own bleed in
    the standard channel, which sits at offset ~0)."""
    d = []
    for w, q in marks.items():
        c = C.get(w)
        if c is None or not c["smp"]:
            continue
        f, p = c["f"], np.array(q, float)
        for x in sorted(c["smp"], key=lambda x: -f[x])[:4]:
            v = float(x - p[np.argmin(np.abs(p - x))])
            if abs(v) <= G.DYE_SHIFT_MAX:
                d.append(v)
    if not d:
        return None
    h, e = np.histogram(d, bins=np.arange(-G.DYE_SHIFT_MAX, G.DYE_SHIFT_MAX + 1.01, 1.0))
    k = int(np.argmax(h))
    c0 = (e[k] + e[k + 1]) / 2
    return float(np.median([v for v in d if abs(v - c0) <= 2]))


def _traces(T, chs):
    """Per well: the standard and sample traces, their noise, the standard's
    peaks (all; sharp) and the sample's sharp peaks."""
    E.prepare_run(T)
    st = next(iter(T.values()))["_st"]
    sc = G.fam_shape_channel(st, chs)
    fam = G.fam_leak(T, chs, st["fam"], sc, coeluting=True)
    C, widths = {}, []
    for w, t in T.items():
        s = G.standard_trace(t, chs, fam, sc, leftover=False)   # the sample co-elutes
        f = G.sample_trace(t, chs, st["bleed_in"])
        ss, fs = sg.noise_sigma(s), sg.noise_sigma(f)
        p, _ = find_peaks(s, prominence=G.IS_PEAK_SIGMA * ss, distance=3)
        p = [int(x) for x in p if x >= sg.CUT]
        q, pr = find_peaks(f, prominence=20 * fs, distance=4)
        keep = q >= sg.CUT
        q, pr = q[keep], pr["prominences"][keep]
        widths += [E.fwhm(f, int(x)) for x in q[np.argsort(-pr)[:4]]]
        C[w] = dict(s=s, f=f, ss=ss, fs=fs, std=p, smp_all=[int(x) for x in q])
        t["_s"], t["_f"] = s, f
    lim = max(SHARP_MIN, G.WIDE * float(np.median(widths))) if widths else 12.0
    for c in C.values():
        c["sharp"] = [x for x in c["std"] if E.fwhm(c["s"], x) <= lim]
        c["smp"] = [x for x in c["smp_all"] if E.fwhm(c["f"], x) <= lim]
        c["lim"] = lim
    return C


def coelution(C, off) -> float:
    """Share of the wells' strong sample peaks that sit on a standard peak."""
    n = hit = 0
    for c in C.values():
        if not c["smp"] or not c["std"]:
            continue
        f = c["f"]
        p = np.array(c["std"])
        for x in sorted(c["smp"], key=lambda x: -f[x])[:4]:
            n += 1
            hit += float(np.min(np.abs(p - (x - off)))) <= CO
    return hit / n if n else 0.0


def _dye_offset(C) -> float:
    """Sample minus standard, scans: the mode of each well's strong sample
    peaks against the nearest standard peak."""
    d = []
    for c in C.values():
        if not c["smp"] or not c["std"]:
            continue
        f = c["f"]
        top = sorted(c["smp"], key=lambda x: -f[x])[:4]
        p = np.array(c["std"])
        for x in top:
            v = float(x - p[np.argmin(np.abs(p - x))])
            if abs(v) <= G.DYE_SHIFT_MAX:
                d.append(v)
    if not d:
        return 0.0
    h, e = np.histogram(d, bins=np.arange(-G.DYE_SHIFT_MAX, G.DYE_SHIFT_MAX + 1.01, 1.0))
    k = int(np.argmax(h))
    c0 = (e[k] + e[k + 1]) / 2
    return float(np.median([v for v in d if abs(v - c0) <= 2]))


def _height(f, x) -> float:
    lo, hi = max(0, int(x) - CO), min(len(f), int(x) + CO + 1)
    return float(max(f[lo:hi].max(), 0.0)) if hi > lo else 0.0


def _candidates(c, off, sample=True) -> Dict[int, float]:
    """Standard peaks that may be product bands, with a strength: the
    standard's sharp peak (scaled to the well's sharpest) plus the sample on
    it; a sharp sample peak on a broad standard lump counts too.  *sample*
    False: the standard alone."""
    s, f = c["s"], c["f"]
    smax = max([s[x] for x in c["sharp"]] + [1.0])
    fmax = max([f[x] for x in c["smp"]] + [1.0])
    cand = {x: s[x] / smax for x in c["sharp"]}
    for x in (c["smp"] if sample else []):
        xs = x - off                                    # where its standard would be
        near = [y for y in cand if abs(y - xs) <= CO]
        if near:
            cand[near[0]] += f[x] / fmax
        elif any(abs(y - xs) <= CO for y in c["std"]):
            cand[int(round(xs))] = f[x] / fmax
    keep = sorted(x for x, v in cand.items() if v >= CAND_MIN)
    keep = sorted(sorted(keep, key=lambda x: -cand[x])[:N_CAND])
    return {x: cand[x] for x in keep}


def _std_profile(c, q) -> np.ndarray:
    v = np.log(np.array([max(_height(c["s"], x), c["ss"]) for x in q]))
    return v - v.mean()


def _best_quad(c, cand, off, gaps, prof, tol=None, mass=True):
    """*tol*: per gap, the allowed factor off the plate's gap after one
    common stretch (default GAP_TOL for every gap).  *mass* False: no mass
    action check (four bands of a larger standard)."""
    tol = np.full(K - 1, GAP_TOL) if tol is None else np.asarray(tol, float)
    best = None
    f = c["f"]
    for q in itertools.combinations(sorted(cand), K):
        g = np.diff(q).astype(float)
        if np.any(g < MIN_GAP):
            continue
        st = g.sum() / gaps.sum()
        if not SPAN[0] <= st <= SPAN[1]:
            continue
        if np.any(np.abs(np.log(g / (st * gaps))) > np.log(tol)):
            continue
        sc = float(np.sum((np.log(g / g.sum()) - np.log(gaps / gaps.sum())) ** 2))
        sc -= W_STRONG * sum(np.log(cand[x] + 0.01) for x in q) / K
        h = [max(_height(f, x + off), c["fs"]) for x in q]
        if mass and max(h) > 20 * c["fs"]:
            sc += W_MASS * abs(np.log(h[2] * h[3] / (h[0] * h[1])))
        if prof is not None:
            sc += W_STD * float(np.sum((_std_profile(c, q) - prof) ** 2))
        if best is None or sc < best[0]:
            best = (sc, q)
    return None if best is None else best[1]


def _last_strong(c):
    xs = [x for x in c["sharp"] if c["s"][x] > 0.15 * max(c["s"][y] for y in c["sharp"])]
    return xs[-K:] if len(xs) >= K else None


def fit_quads(C, off, marks=None):
    """Each well's four product bands, the plate's gap and band-height
    patterns.  *marks*: {well: four bands} the operator marked; those wells
    keep them, and they seed the plate's patterns."""
    marks = {w: q for w, q in (marks or {}).items() if w in C}
    tol = None
    if marks:
        gaps = np.median([np.diff(q) for q in marks.values()], 0).astype(float)
        prof = np.median([_std_profile(C[w], q) for w, q in marks.items()], 0)
        import std_marks
        tol = std_marks.tolerance(marks, gaps, GAP_TOL)
    else:
        init = [np.diff(q) for q in (_last_strong(c) for c in C.values() if c["sharp"]) if q]
        if len(init) < 3:
            return None, None, None
        gaps = np.median(init, 0).astype(float)
        prof = None
    Q = {}
    for _ in range(ITER):
        Q = dict(marks)
        for w, c in C.items():
            if w in marks:
                continue
            cand = _candidates(c, off)
            if len(cand) < K:
                continue
            q = _best_quad(c, cand, off, gaps, prof, tol)
            if q is not None:
                Q[w] = tuple(int(x) for x in q)
        if len(Q) < 3:
            return None, None, None
        gaps = np.median([np.diff(q) for q in Q.values()], 0).astype(float)
        prof = np.median([_std_profile(C[w], q) for w, q in Q.items()], 0)
    return Q, gaps, prof


SNAP_REL = 0.45          # a weak band is looked for this share of its nearest gap around its guess
HOM_ALONE = 0.25         # a variant's homoduplex this share of the well counts without heteroduplexes:
                         # p^2 >= 0.25, i.e. mutant fraction >= 50 %; near homoplasmy the
                         # heteroduplexes, p(1-p) each, vanish (99 % mutant: 1 % each), while
                         # from ~3 % to 97 % they show -- together every fraction is covered
MOSTLY_MUTANT = 0.6      # more than this share of the wells mutant: the plate is flagged
FLOOR_MIN = 0.005        # a band's detection floor at least this share of the well ...
FLOOR_K = 4.0            # ... else the plate's background on that band + this many spreads
FLOOR_WELLS = 0.5        # the background: the quietest half of the wells on that band
SNAP_MIN = 4             # ... and at least this many scans


def fit_multi(C, off, marks, roles, strong_marks=None):
    """A standard of more than two alleles (roles from the operator's
    marks): each well's bands.  The standard's four tallest bands (by the
    marks' height pattern) are fitted as the four of an ordinary standard;
    the weaker ones -- a minor allele's homoduplex, heteroduplexes of
    unequal partners -- are put where the marks place them against the
    four, and snapped to the nearest standard peak.  Marked wells keep
    their marks.  *strong_marks*: {well: four bands} marked as a standard of
    two alleles in other wells -- the larger standard's four tallest (MIT149:
    row A marked HOM1 HOM2 HET1 HET2 before B06 was marked with all seven):
    they set the four's spacing and tolerance too, and those wells keep them.  Returns (Q, gaps of the four, profile of the four) or
    Nones."""
    import std_marks
    k = len(roles)
    marks = {w: tuple(q) for w, q in marks.items() if w in C and len(q) == k}
    if not marks:
        return None, None, None
    prof_all = np.median([_std_profile(C[w], q) for w, q in marks.items()], 0)
    strong = sorted(int(i) for i in np.argsort(-prof_all)[:K])
    weak = [i for i in range(k) if i not in strong]
    sm = {w: tuple(q[i] for i in strong) for w, q in marks.items()}
    sm4 = {w: tuple(q) for w, q in (strong_marks or {}).items()
           if w in C and w not in marks and len(q) == K}
    if sm4:          # the same four: their spacing like the others'
        odd = std_marks.outliers({**sm4, **sm})
        sm4 = {w: q for w, q in sm4.items() if w not in odd}
    sm_all = {**sm4, **sm}
    gaps = np.median([np.diff(q) for q in sm_all.values()], 0).astype(float)
    tol = std_marks.tolerance(sm_all, gaps, GAP_TOL)
    ref = np.median([q for q in sm_all.values()], 0).astype(float)
    wu = {i: float(np.median([G.Mapping(np.array(sm[w], float), ref)([marks[w][i]])[0] for w in marks]))
          for i in weak}
    prof = np.median([_std_profile(C[w], q) for w, q in sm.items()], 0)
    tm = {**dict(zip(strong, ref)), **wu}             # every band on the template
    Q = {}
    for _ in range(ITER):
        Q = dict(marks)
        for w, c in C.items():
            if w in marks:
                continue
            # the standard alone places the four: the sample's own
            # variants sit on the weak bands as strongly as on these
            cand = _candidates(c, off, sample=False)
            if w in sm4:
                q4 = sm4[w]
            elif len(cand) < K:
                continue
            else:
                q4 = _best_quad(c, cand, off, gaps, prof, tol, mass=False)
            if q4 is None:
                continue
            full = dict(zip(strong, (float(x) for x in q4)))
            guess = {}
            # the weak bands one by one, nearest the placed ones first, each
            # guessed from all bands placed so far (each gap stretches on its own)
            for i in sorted(weak, key=lambda i: min(abs(tm[i] - tm[j]) for j in strong)):
                js = sorted(full)
                m = G.Mapping(np.array([full[j] for j in js]), np.array([tm[j] for j in js]))
                x0 = float(m.inverse([tm[i]])[0])
                guess[i] = x0
                scale = float(m.inverse([tm[i] + 1.0])[0]) - x0
                gap_u = min(abs(tm[i] - tm[j]) for j in range(k) if j != i)
                r = max(SNAP_MIN, SNAP_REL * gap_u * abs(scale))
                near = [y for y in c["std"] if abs(y - x0) <= r]
                full[i] = float(max(near, key=lambda y: c["s"][y])) if near else x0
            q = tuple(int(round(full[i])) for i in range(k))
            if not all(b > a for a, b in zip(q, q[1:])):      # a snap crossed a band: the guesses
                full.update(guess)
                q = tuple(int(round(full[i])) for i in range(k))
            if all(b > a for a, b in zip(q, q[1:])):
                Q[w] = q
        if len(Q) < 3:
            return None, None, None
        g4 = [np.diff([q[i] for i in strong]) for q in Q.values()]
        gaps = np.median(g4, 0).astype(float)
        prof = np.median([_std_profile(C[w], tuple(q[i] for i in strong)) for w, q in Q.items()], 0)
    return Q, gaps, prof


def _assign_hets(H, homs, hets, std_h):
    """{heteroduplex band: (allele band a, allele band b)}: which pair of
    alleles each heteroduplex comes from.  Mass action: a pair's
    heteroduplexes stand 2 p_a p_b against homoduplexes p_a^2, p_b^2, so in
    the standard each heteroduplex band is about half of 2 sqrt(homo_a x
    homo_b) (the whole of it when the pair's two bands merge into one) --
    the standard decides most, as all its alleles are in it.  The plate's
    wells where two homoduplexes are clearly present (>= 3 % each; most
    wells hold one allele and a little background on every band, which says
    nothing about pairs) check the choice.  At most two bands a pair."""
    pairs = list(itertools.combinations(homs, 2))
    if len(pairs) == 1:
        return {j: pairs[0] for j in hets}
    rows = []
    for h in H.values():
        h = np.array(h, float)
        t = h.sum()
        if t > 0 and sum(h[a] / t >= G.MIN_SHARE for a in homs) >= 2:
            rows.append(h)
    best = None
    for combo in itertools.product(range(len(pairs)), repeat=len(hets)):
        n_of = np.bincount(combo, minlength=len(pairs))
        if n_of.max() > 2:
            continue
        err = 0.0
        for j, pi in zip(hets, combo):
            a, b = pairs[pi]
            full = 2 * np.sqrt(std_h[a] * std_h[b])
            share = 1.0 if n_of[pi] == 1 else 0.5        # a merged pair: one band holds it all
            err += float(np.log(max(std_h[j], 1e-9) / max(share * full, 1e-9)) ** 2)
            r = std_h[j] / max(full, 1e-9)
            for h in rows:
                fl = 0.02 * h.max()
                err += float(np.log((h[j] + fl) / (r * 2 * np.sqrt(h[a] * h[b]) + fl)) ** 2) / len(rows)
        if best is None or err < best[0]:
            best = (err, combo)
    return {j: pairs[pi] for j, pi in zip(hets, best[1])}


def allele_fractions(pm, h) -> Dict[int, float]:
    """{homoduplex band: allele fraction} from one well's heights on the
    bands: an allele's homoduplex plus half of each heteroduplex it is part
    of, over all bands.  On a standard of two alleles this is the hand
    keys' (mutant homo + half the heteroduplexes) / all four."""
    tot = float(sum(h))
    if tot <= 0:
        return {}
    homs = getattr(pm, "homs", [0, 1])
    pairs = getattr(pm, "pairs", None) or {2: (0, 1), 3: (0, 1)}
    out = {a: float(h[a]) for a in homs}
    for j, (a, b) in pairs.items():
        out[a] += 0.5 * h[j]
        out[b] += 0.5 * h[j]
    return {a: v / tot for a, v in out.items()}


def _others(c, q, off, m, bands) -> List[Dict[str, Any]]:
    """The sample's sharp peaks off the four bands, on the P1 -> P4 ruler."""
    f = c["f"]
    top = max(_height(f, x + off) for x in q)
    if top < 20 * c["fs"]:
        return []
    p, _ = find_peaks(f, prominence=max(8 * c["fs"], OTHER_REL * top), distance=4)
    out = []
    span = bands[-1] - bands[0]
    for x in p:
        x = int(x)
        if min(abs(x - off - y) for y in q) <= CO + 1 or E.fwhm(f, x) > c["lim"]:
            continue
        u = float(m([x - off])[0])
        r = (u - bands[0]) / span
        if not OTHER_WIN[0] <= r <= OTHER_WIN[1]:
            continue
        co = any(abs(y - (x - off)) <= CO for y in c["std"])
        out.append(dict(x=x, u=u, r=r, h=float(f[x]), rel=float(f[x] / top), std=co))
    return out


def _pool(others: Dict[str, List[Dict[str, Any]]]) -> List[Dict[str, Any]]:
    """Recurring other peaks: positions on the ruler seen in OTHER_WELLS wells."""
    pts = sorted((o["r"], w, o["std"]) for w, os_ in others.items() for o in os_)
    groups, cur = [], []
    for v in pts:
        if cur and v[0] - cur[-1][0] > OTHER_BW:
            groups.append(cur)
            cur = []
        cur.append(v)
    if cur:
        groups.append(cur)
    out = []
    for g in groups:
        wells = {w for _, w, _ in g}
        if len(wells) >= OTHER_WELLS:
            r = float(np.median([v[0] for v in g]))
            std = sum(s for _, _, s in g) >= 0.5 * len(g)
            out.append(dict(r=r, wells=len(wells), std=std))
    return out


def _species_name(r, std) -> str:
    return f"{'other' if std else 'novel'} @{r:.2f}"


def plate_model(T, channels, wt=None, marks=None, roles=None,
                strong_marks=None) -> Tuple[Optional[G.PlateModel], Dict[str, Any]]:
    """The plate's four product bands and other species, each well mapped
    on them.  *wt*: the homoduplex (0, 1) the operator set as the wild type;
    else the plate's guess.  *marks*: the operator's marked bands per well
    (marked_bands): kept as they are, and the dye offset is read against
    them.  *roles* ("HOM"/"HET" per band, from marked_pattern): a standard
    of more than two alleles, as marked; *marks* are then its bands and
    *wt* a band index.  Returns (PlateModel, per-well data) or (None, {})."""
    roles = tuple(roles) if roles else ("HOM", "HOM", "HET", "HET")
    multi = roles != ("HOM", "HOM", "HET", "HET")
    k = len(roles)
    C = _traces(T, list(channels))
    marks = {w: q for w, q in (marks or {}).items() if w in C}
    import std_marks
    odd = std_marks.outliers(marks)
    marks = {w: q for w, q in marks.items() if w not in odd}
    off = _marked_offset(C, marks) if marks else None
    if off is None:
        off = _dye_offset(C)
    co = coelution(C, off)
    if co < MIN_COELUTE and not marks:
        return None, dict(why=f"the sample does not run on its standard ({100 * co:.0f} % of its "
                              f"strong peaks on a standard peak; good plates 47-88 %) -- a failed run?")
    Q, gaps, prof = fit_multi(C, off, marks, roles, strong_marks) if multi else fit_quads(C, off, marks)
    if not Q:
        return None, {}
    bands = [float(np.median([q[i] for q in Q.values()])) for i in range(k)]
    maps = {w: G.Mapping(np.array(q, float), np.array(bands)) for w, q in Q.items()}
    slope = float(np.median([np.mean(np.diff(bands) / np.diff(q)) for q in Q.values()]))
    pm = G.PlateModel(is_channels=list(channels), region=(int(bands[0]), int(bands[-1])),
                      bands=bands, dye_shift=off * slope, maps=maps)
    pm.measure = "height"
    pm.mode = "pattern"
    # heights on the four; roles
    H, others = {}, {}
    for w, q in Q.items():
        c = C[w]
        H[w] = [_height(c["f"], x + off) for x in q]
        others[w] = _others(c, q, off, maps[w], bands)
    homs = [i for i, r in enumerate(roles) if r == "HOM"]
    hets = [i for i, r in enumerate(roles) if r == "HET"]
    present = np.zeros(k)
    dom = np.zeros(k)
    n = 0
    for w, h in H.items():
        tot = sum(h)
        if tot < 20 * C[w]["fs"]:
            continue
        n += 1
        for i in range(k):
            present[i] += h[i] / tot >= G.MIN_SHARE
        dom[homs[int(np.argmax([h[i] for i in homs]))]] += 1
    pm.homs = homs
    if multi:
        std_h = np.median([[_height(C[w]["s"], x) for x in q] for w, q in marks.items()], 0)
        good = {w: h for w, h in H.items() if sum(h) >= 20 * C[w]["fs"]}
        pm.pairs = _assign_hets(good, homs, hets, std_h)
    else:
        pm.pairs = {2: (0, 1), 3: (0, 1)}
    # the homoduplexes run first; which is the wild type depends on the base
    # change.  On every hand-scored plate (cases 170, 231 and Liver13; four
    # fragments) the wild type was S1, the first: most somatic mtDNA
    # mutations are transitions that leave the mutant duplex less stable, and
    # a less stable duplex runs behind.  So S1, unless the operator says
    # otherwise.  A plate whose S1 is missing from many wells that have S2
    # is flagged: there S2 may be the wild type.
    # On a standard of more alleles the default is the homoduplex that
    # dominates most wells (a tumour's wild type: most samples carry little
    # of its variants).
    pm.wt_uncertain = not multi and n > 0 and present[1] - present[0] >= 0.25 * n
    pm.wt_set = wt in homs
    wt = wt if pm.wt_set else (homs[int(np.argmax([dom[i] for i in homs]))] if multi else 0)
    pm.roles = roles if multi else None
    pm.dominant = {i: int(dom[i]) for i in homs}
    pm.n_scored = n
    for i in range(k):
        kind = ("wt" if i == wt else "homo") if i in homs else "hetero"
        pm.species.append(dict(u=bands[i], band=i + 1, name=_band_name(pm, i) if multi else f"S{i + 1}", kind=kind,
                               alone=0, dominant=int(dom[i]) if i in homs else 0))
    pm.wt = wt
    pool = _pool(others)
    for sp in pool:
        u = bands[0] + sp["r"] * (bands[-1] - bands[0])
        pm.species.append(dict(u=u, band=None, name=_species_name(sp["r"], sp["std"]),
                               kind="other" if sp["std"] else "novel", r=sp["r"], std=sp["std"],
                               wells=sp["wells"]))
    if multi:
        pm.notes.append(
            f"pattern mode: standard of {len(homs)} alleles, as you marked it; {k} bands "
            f"({len(homs)} homoduplexes, {len(hets)} heteroduplexes: "
            + ", ".join(f"{_band_name(pm, j)} of {_band_name(pm, a)}×{_band_name(pm, b)}"
                        for j, (a, b) in sorted(pm.pairs.items()))
            + f"); dye offset {off:+.0f} scans")
    else:
        pm.notes.append(f"pattern mode: standard from a mutant sample; four product bands, "
                        f"gaps {', '.join(f'{g:.0f}' for g in gaps)} scans; dye offset {off:+.0f} scans")
    pm.marked = bool(marks)
    if marks and not multi:
        pm.notes.append(f"standard bands as you marked them in {len(marks)} wells "
                        f"({', '.join(sorted(marks))}); the other wells fitted to their pattern")
    if multi:
        four = sorted(w for w in (strong_marks or {}) if w in Q and w not in marks)
        pm.notes.append(f"standard bands as you marked them in {len(marks)} wells "
                        f"({', '.join(sorted(marks))})"
                        + (f", its four tallest as you marked them in {len(four)} more "
                           f"({', '.join(four)})" if four else "")
                        + "; the other wells fitted to them")
    if odd:
        pm.notes[-1] += "; left out: " + "; ".join(
            f"your standard marks in {w} ({why}: a peak named wrongly, or another band set?)"
            for w, why in sorted(odd.items()))
    pm._pattern = dict(C=C, Q=Q, H=H, others=others, off=off)
    return pm, pm._pattern


def set_wt(T, pm, wt: int) -> Dict[str, Dict[str, Any]]:
    """Make homoduplex *wt* (0: S1, 1: S2, ...) the wild type; the wells again."""
    pm.wt, pm.wt_set = int(wt), True
    for i in getattr(pm, "homs", [0, 1]):
        pm.species[i]["kind"] = "wt" if i == wt else "homo"
    return well_results(T, pm, pm._pattern)


def _band_name(pm, i) -> str:
    """HOM1, HOM2, ... and HET1, ... in elution order (a standard of more
    alleles is named by its bands, not by which one is the wild type)."""
    roles = pm.roles
    return f"{roles[i]}{sum(r == roles[i] for r in roles[:i + 1])}"


def ref_name(pm) -> str:
    return _band_name(pm, pm.wt) if getattr(pm, "roles", None) else f"S{pm.wt + 1}"


def wt_note(pm) -> str:
    if getattr(pm, "roles", None):
        d = getattr(pm, "dominant", {})
        led = ", ".join(f"{_band_name(pm, i)} {d[i]}" for i in sorted(d, key=lambda i: -d[i]) if d[i])
        how = "set by you" if getattr(pm, "wt_set", False) else "the most common on this plate"
        return (f"Reference homoduplex: {ref_name(pm)} ({how}).  Wells led by each homoduplex: "
                f"{led} of {getattr(pm, 'n_scored', 0)}.  Each well's mutant fraction is everything "
                f"but the reference, 0-100 %: a spot whose biggest peak is another homoduplex scores high.")
    if getattr(pm, "wt_set", False):
        return f"Wild type: S{pm.wt + 1} (set by you)"
    if getattr(pm, "wt_uncertain", False):
        return (f"Wild type: S{pm.wt + 1}, but S1 is missing from many wells that have S2: "
                f"S2 may be the wild type here.  Check it (Swap wild type).")
    return f"Wild type: S{pm.wt + 1} (the first homoduplex, as on all hand-scored plates)"


def _variant_peaks(c, m, pm, off, vlist, top):
    """[(peak, variant number, "homo"/"hetero")] the fragment's listed
    variants in one well, measured at their places on the standard's ruler
    (as the standard's own bands are): the top of a sample peak near the
    place (half the list's match tolerance), standing 8 noise units clear."""
    if not vlist or m is None:
        return []
    import ctce_variants as V
    f = c["f"]
    b0, span = pm.bands[0], pm.bands[-1] - pm.bands[0]
    out = []
    for v in vlist:
        places = ([("homo", v["hom_r"])] if v.get("hom_r") is not None else []) + \
            [("hetero", r) for r in v.get("het_r", [])]
        for role, r in places:
            x0 = int(round(float(m.inverse([b0 + r * span])[0]) + off))
            # a listed place is a median over wells: half the match tolerance
            reach = max(CO, int(round(0.5 * V.MATCH * abs(float(m.inverse([b0 + span])[0])
                                                          - float(m.inverse([b0])[0])))))
            lo, hi = max(1, x0 - reach), min(len(f) - 1, x0 + reach + 1)
            if hi <= lo:
                continue
            xa = lo + int(np.argmax(f[lo:hi]))
            if f[xa] < 8 * c["fs"] or f[xa] < f[xa - 1] or f[xa] < f[xa + 1]:
                continue
            if any(abs(xa - o["x"]) <= CO for o, _, _ in out):
                continue
            out.append((dict(x=xa, h=float(f[xa]), r=r, rel=float(f[xa] / max(top, 1e-9))), v["id"], role))
    return out


def band_floors(shares: Dict[str, Sequence[float]]) -> np.ndarray:
    """Per band, the share of a well a peak must reach to be more than the
    plate's background there (stutter, shoulders, junk come back on the same
    band in every well): the quietest half of the wells (FLOOR_WELLS) give
    the background's median and spread; floor = median + FLOOR_K x spread,
    never under FLOOR_MIN.  Replaces a fixed 3 %: a minor variant beside a
    large one (mtDNA: many variants in one spot) has heteroduplexes with
    the reference of p_v x p_ref each -- 5 % beside 40 %: 2.75 %."""
    rows = np.array([list(v) for v in shares.values()], float)
    if rows.size == 0:
        return np.array([])
    out = []
    for col in rows.T:
        low = np.sort(col)[:max(3, int(len(col) * FLOOR_WELLS))]
        med = float(np.median(low))
        spread = 1.4826 * float(np.median(np.abs(low - med)))
        out.append(max(FLOOR_MIN, med + FLOOR_K * spread))
    return np.array(out)


def fragment_variants(pm, H, others) -> List[Dict[str, Any]]:
    """The fragment's variant list for this plate (ctce_variants): the saved
    ones measured under this standard, then those found on the plate that
    the list lacks (pm.found_variants, kept when the operator says so).
    Empty when the plate's run is not known (pm.run)."""
    run = getattr(pm, "run", None)
    if not run:
        return []
    import ctce_variants as V
    ruler = V.ruler_of(pm)
    saved = V.variants(run, ruler)
    ref = {w: float(h[pm.wt]) for w, h in H.items()}
    span = pm.bands[-1] - pm.bands[0]
    band_r = [(b - pm.bands[0]) / span for b in pm.bands]
    found = V.discover(others, ref, saved, V.next_id(run, len(getattr(pm, "homs", [0, 1]))), band_r)
    pm.found_variants = found
    pm.variant_ruler = ruler
    if found:
        pm.notes[-1] += "; variants found here, not yet on the fragment's list (keep them in the " \
            "review): " + "; ".join(
                f"V{v['id']}? homoduplex @{v['hom_r']:.2f}, heteroduplexes "
                f"{', '.join(f'@{x:.2f}' for x in v['het_r'])} in {len(v['wells'])} wells"
                for v in found)
    return saved                 # only kept variants count


def well_results(T, pm, data) -> Dict[str, Dict[str, Any]]:
    """{well: review result} in the form :func:`ctce_gen2.review_run` gives."""
    C, Q, H, others, off = data["C"], data["Q"], data["H"], data["others"], data["off"]
    tots = [sum(h) for h in H.values()]
    plate_total = float(np.median(tots)) if tots else 0.0
    wt = pm.wt
    nb = len(pm.bands)
    ext = [sp for sp in pm.species if sp["band"] is None]
    chs = "+".join(f"Ch{c}" for c in pm.is_channels)
    if pm.notes:                        # read again (swap, variants): the plate note afresh
        if not hasattr(pm, "_base_note"):
            pm._base_note = pm.notes[-1]
        pm.notes[-1] = pm._base_note
    vlist = fragment_variants(pm, H, others)
    # each band's detection floor from the plate's own background (a
    # standard of more alleles, and listed variants; four-band plates keep
    # the fixed 3 %)
    multi = bool(getattr(pm, "roles", None))
    good = {w: h for w, h in H.items() if sum(h) >= 20 * C[w]["fs"]}
    floors = band_floors({w: np.array(h) / sum(h) for w, h in good.items()}) if multi else None
    vfloor = {}
    if vlist:
        vsh = {}
        for w, h in good.items():
            got = {(vid, role, round(o["r"], 4)): o["h"] / sum(h)
                   for o, vid, role in _variant_peaks(C[w], pm.maps.get(w), pm, off, vlist, max(h))}
            vsh[w] = got
        keys = sorted({k for g in vsh.values() for k in g})
        if keys:
            fl = band_floors({w: [g.get(k, 0.0) for k in keys] for w, g in vsh.items()})
            vfloor = dict(zip(keys, fl))
    if multi and floors is not None and len(floors):
        pm.floors = floors
        pm.notes[-1] += "; detection floor on this plate (its own background): " + ", ".join(
            f"{_band_name(pm, j)} {100 * floors[j]:.1f} %" for j in sorted(pm.pairs))
    out = {}
    for w in E.WELLS:
        if w not in T:
            continue
        c = C[w]
        f = c["f"]
        m = pm.maps.get(w)
        peaks, warnings, notes = [], [], list(pm.notes[-1:]) + [wt_note(pm)]
        if getattr(pm, "run", None):
            import ctce_variants as V
            notes.append(f"Fragment: {V.fragment_of(pm.run)} ({len(vlist)} variant"
                         f"{'' if len(vlist) == 1 else 's'} on its list; Fragment… to rename)")
        call, frac = "no call", None
        oth = []
        if w not in Q:
            warnings.append(f"the standard's {'four' if nb == K else nb} product bands were not found in this well")
        else:
            q = Q[w]
            h = H[w]
            tot4 = sum(h)
            # peaks of the fragment's other variants (its variant list) are
            # product too: a spot dominated by a variant the standard lacks
            # (MIT149 B06) is not "no product"
            vpk = _variant_peaks(c, m, pm, off, vlist, max(h))
            vtot = float(sum(o["h"] for o, _, _ in vpk))
            if tot4 + vtot < G.NO_PRODUCT_FRAC * plate_total or tot4 + vtot < 20 * c["fs"]:
                call = "no product"
                warnings.append("product below 10 % of the plate median")
            else:
                for i, x in enumerate(q):
                    if h[i] / tot4 < G.MIN_SHARE:
                        continue
                    sp = pm.species[i]
                    xs = int(x + off)
                    lo, hi = max(0, xs - CO), min(len(f), xs + CO + 1)
                    xa = lo + int(np.argmax(f[lo:hi]))
                    peaks.append(dict(scan=xa, height=h[i], net_height=h[i], area=h[i],
                                      role=G.species_label(sp), species=i, kind=sp["kind"],
                                      novel=False, color=G.KIND_COLOR.get(sp["kind"]),
                                      saturated=bool(T[w]["A"][xa, E.SIG] >= CLIP)))
                fr = allele_fractions(pm, h)
                frac = 1.0 - fr[wt]
                counted = False         # a variant confirmed by its heteroduplexes or homoduplex
                if len(fr) > 2:
                    # a variant counts with a heteroduplex pair of its own:
                    # both bands (the two strand combinations stand
                    # together; background on one band alone is no variant)
                    # above the band's floor -- the plate's background there
                    # and the well's noise; or with its homoduplex at
                    # HOM_ALONE (>= 50 % mutant: near homoplasmy there are
                    # hardly any heteroduplexes)
                    by_pair = {}
                    noise = 8 * c["fs"] / tot4             # the well's own noise
                    for j, ab in pm.pairs.items():
                        fl = max(floors[j], noise) if floors is not None and len(floors) else G.MIN_SHARE
                        by_pair.setdefault(ab, []).append(h[j] / tot4 >= fl)
                    seen = {ab for ab, v in by_pair.items() if all(v)}
                    # a pair confirms an allele only beside the reference or
                    # an allele already confirmed (HOM1 x HOM2 heteroduplexes
                    # in a spot of the reference say nothing of either)
                    conf = {a for a in fr if a != wt and h[a] / tot4 >= HOM_ALONE}
                    known = conf | {wt}
                    grew = True
                    while grew:
                        grew = False
                        for ab in seen:
                            for a, b in (ab, ab[::-1]):
                                if b in known and a not in known:
                                    known.add(a)
                                    conf.add(a)
                                    grew = True
                    frac = float(sum(fr[a] for a in conf))
                    counted = bool(conf)
                    notes.append("Alleles: " + ", ".join(
                        f"{_band_name(pm, a)} {100 * v:.1f} %" + (" (reference)" if a == wt else
                                                      "" if a in conf else " (no heteroduplex: not counted)")
                        for a, v in sorted(fr.items())))
                if vpk:
                    tot = tot4 + vtot
                    mass, hom, hets = {}, {}, {}
                    for o, vid, role in vpk:
                        mass[vid] = mass.get(vid, 0.0) + (1.0 if role == "homo" else 0.5) * o["h"]
                        if role == "homo":
                            hom[vid] = hom.get(vid, 0.0) + o["h"]
                        else:
                            fl = max(vfloor.get((vid, role, round(o["r"], 4)), G.MIN_SHARE),
                                     8 * c["fs"] / tot)
                            hets.setdefault(vid, []).append(o["h"] / tot >= fl)
                    # as the standard's alleles: a variant counts with its
                    # heteroduplexes (every listed one above its floor) or a
                    # homoduplex of HOM_ALONE (mutant fraction >= 50 %)
                    nhet = {v["id"]: len(v.get("het_r", [])) for v in vlist}
                    conf = {vid for vid in mass if hom.get(vid, 0.0) / tot >= HOM_ALONE or (
                        len(hets.get(vid, [])) >= max(1, nhet.get(vid, 1)) and all(hets[vid]))}
                    frac = (frac * tot4 + sum(mass[v] for v in conf)) / tot
                    counted = counted or bool(conf)
                    notes.append("Variants: " + ", ".join(
                        f"V{vid} {100 * v / tot:.1f} %" + ("" if vid in conf else " (no heteroduplex pair: not counted)")
                        for vid, v in sorted(mass.items())))
                for o, vid, role in vpk:
                    name = f"V{vid} {'homo' if role == 'homo' else 'het'}"
                    oth.append(dict(name=name, novel=True, rel=o["rel"]))
                    peaks.append(dict(scan=o["x"], height=o["h"], net_height=o["h"], area=o["h"],
                                      role=name, species=-1, kind="novel", novel=True,
                                      variant=role, variant_said=True, vid=vid,
                                      color=G.KIND_COLOR["novel"],
                                      saturated=bool(T[w]["A"][o["x"], E.SIG] >= CLIP)))
                for o in others.get(w, []):
                    if any(abs(o["x"] - v["x"]) <= CO for v, _, _ in vpk):
                        continue
                    j = None
                    if ext:
                        d = [abs(o["r"] - sp["r"]) for sp in ext]
                        if min(d) <= 2 * OTHER_BW:
                            j = int(np.argmin(d))
                    sp = ext[j] if j is not None else None
                    name = sp["name"] if sp else _species_name(o["r"], o["std"])
                    novel = not o["std"]
                    oth.append(dict(name=name, novel=novel, rel=o["rel"]))
                    k = pm.species.index(sp) if sp else -1
                    peaks.append(dict(scan=o["x"], height=o["h"], net_height=o["h"], area=o["h"],
                                      role=name, species=k, kind="novel" if novel else "other",
                                      novel=novel, color=G.KIND_COLOR["novel" if novel else "other"],
                                      saturated=bool(T[w]["A"][o["x"], E.SIG] >= CLIP)))
                peaks.sort(key=lambda p: p["scan"])
                # the call is the main variant's; other variants are listed
                # (and dotted on the plate map), not hiding its fraction
                if frac >= G.HOM_MUT:
                    call = "homozygous mutant"
                elif frac >= G.MIN_SHARE or (counted and frac > 0):
                    call = "mutant"     # (a confirmed variant under 3 %, above its floor)
                else:
                    call = "wild type"
                if oth:
                    notes.append("Other peaks: " + ", ".join(
                        f"{o['name']} ({100 * o['rel']:.0f} %{', no standard band' if o['novel'] else ''})"
                        for o in oth))
                if any(p["saturated"] for p in peaks):
                    warnings.append("sample clipped: heights and fraction are low for the clipped peak")
        if peaks:
            main = max(peaks, key=lambda p: p["height"])["scan"]
        elif m is not None:
            main = int(m.inverse([pm.bands[0]])[0] + off)
        else:
            main = int(np.argmax(f[sg.CUT:])) + sg.CUT
        main = int(np.clip(main, 0, len(f) - 1))
        ticks, shift = (G._ruler_ticks(pm, m) if m is not None else ([], 0.0))
        H_ = max([p["height"] for p in peaks] + [float(f[main]), 1.0])
        T[w]["_g2"] = dict(ok=w in Q, x=[int(x + off) for x in Q[w]] if w in Q else [None] * nb)
        tr = dict(ys=f, H=float(H_), std=c["s"], std_shift=shift, ticks=ticks, map=m, band=None,
                  dye_shift=pm.dye_shift)
        out[w] = dict(engine=G.ENGINE_VERSION, model=G.ENGINE_VERSION + " pattern",
                      channel=f"Ch2 FAM, ruler {chs} (pattern)", p_mutant=None, call=call,
                      fraction=None if frac is None else round(float(frac), 4), fractions=None,
                      main_scan=main, saturated=any(p["saturated"] for p in peaks),
                      no_product=call in ("no product", "no call"), peaks=peaks, unusual=[],
                      artefacts=[], warnings=warnings, notes=notes, features=None,
                      novel=[o["name"] for o in oth if o["novel"]],
                      others=[o["name"] for o in oth], _trace=tr)
    band = G._other_wells(T, pm, [w for w in Q])
    for w in out:
        out[w]["_trace"]["band"] = band
    # an unmarked plate where most spots read mutant: maybe so (LCM spots
    # of a mutant tissue), maybe misread -- a standard of more than two
    # alleles taken as four bands (MIT149 P1F14 unmarked: 78 of 78), or the
    # reference on the wrong homoduplex; say how to check
    called = [r["call"] for r in out.values() if r["call"] not in ("no product", "no call")]
    mut = sum(c in ("mutant", "homozygous mutant") for c in called)
    if (pm.notes and not getattr(pm, "marked", False) and len(called) >= 12
            and mut > MOSTLY_MUTANT * len(called)):
        pm.notes[-1] += (f" Check: {mut} of {len(called)} wells read as mutant and the standard "
                         "is not marked on this plate. If its standard has more than four bands "
                         "(more than two alleles), mark them with roles (H/X) in a well; if the "
                         "reference is the other homoduplex, press Swap wild type.")
    return out
