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
from typing import Any, Dict, List, Optional, Tuple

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
MARK_TOL_MARGIN = 1.25   # marked plates: gap tolerance = the marks' own spread x this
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


def wt_choice(run) -> Optional[int]:
    """The homoduplex (0: S1, 1: S2) the operator said is the wild type."""
    try:
        d = json.loads(_plates_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    v = (d.get(_run_key(run)) or {}).get("wt")
    return v if v in (0, 1) else None


def save_wt_choice(run, wt: int) -> None:
    path = _plates_path()
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        d = {}
    d.setdefault(_run_key(run), {})["wt"] = int(wt)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
    tmp.replace(path)


BAND_LABELS = ("HOM1", "HOM2", "HET1", "HET2")


def marked_bands(run) -> Dict[str, Tuple[int, ...]]:
    """The operator's standard marks for *run* from the mark library: per
    well the four product bands (HOM1, HOM2, HET1, HET2), in the standard's
    scans.  Marks are the truth: such a well keeps them."""
    import mark_library
    out = {}
    try:
        wells = mark_library.load_run(Path(str(run)).name)
    except Exception:                                           # noqa: BLE001
        return {}
    for w, e in wells.items():
        if not isinstance(e, dict):
            continue
        by = {name.upper(): x for x, name in mark_library._as_pairs(e.get("std"))}
        if all(k in by for k in BAND_LABELS):
            q = tuple(int(by[k]) for k in BAND_LABELS)
            if all(b > a for a, b in zip(q, q[1:])):
                out[w] = q
    return out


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


def _candidates(c, off) -> Dict[int, float]:
    """Standard peaks that may be product bands, with a strength: the
    standard's sharp peak (scaled to the well's sharpest) plus the sample on
    it; a sharp sample peak on a broad standard lump counts too."""
    s, f = c["s"], c["f"]
    smax = max([s[x] for x in c["sharp"]] + [1.0])
    fmax = max([f[x] for x in c["smp"]] + [1.0])
    cand = {x: s[x] / smax for x in c["sharp"]}
    for x in c["smp"]:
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


def _best_quad(c, cand, off, gaps, prof, tol=None):
    """*tol*: per gap, the allowed factor off the plate's gap after one
    common stretch (default GAP_TOL for every gap)."""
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
        if max(h) > 20 * c["fs"]:
            sc += W_MASS * abs(np.log(h[2] * h[3] / (h[0] * h[1])))
        if prof is not None:
            sc += W_STD * float(np.sum((_std_profile(c, q) - prof) ** 2))
        if best is None or sc < best[0]:
            best = (sc, q)
    return None if best is None else best[1]


def _last_strong(c):
    xs = [x for x in c["sharp"] if c["s"][x] > 0.15 * max(c["s"][y] for y in c["sharp"])]
    return xs[-K:] if len(xs) >= K else None


def _marked_tolerance(marks, gaps) -> np.ndarray:
    """Per gap, the tolerance the operator's marks show: how far each marked
    well's gap strays from the plate's after one common stretch, with a
    margin (MARK_TOL_MARGIN); never tighter than GAP_TOL.  Some fragments'
    homoduplex gap varies far more between capillaries than the others."""
    r = []
    for q in marks.values():
        g = np.diff(q).astype(float)
        r.append(np.abs(np.log(g / (g.sum() / gaps.sum() * gaps))))
    worst = np.max(r, 0)
    return np.maximum(GAP_TOL, np.exp(MARK_TOL_MARGIN * worst))


def fit_quads(C, off, marks=None):
    """Each well's four product bands, the plate's gap and band-height
    patterns.  *marks*: {well: four bands} the operator marked; those wells
    keep them, and they seed the plate's patterns."""
    marks = {w: q for w, q in (marks or {}).items() if w in C}
    tol = None
    if marks:
        gaps = np.median([np.diff(q) for q in marks.values()], 0).astype(float)
        prof = np.median([_std_profile(C[w], q) for w, q in marks.items()], 0)
        tol = _marked_tolerance(marks, gaps)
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


def plate_model(T, channels, wt=None, marks=None) -> Tuple[Optional[G.PlateModel], Dict[str, Any]]:
    """The plate's four product bands and other species, each well mapped
    on them.  *wt*: the homoduplex (0, 1) the operator set as the wild type;
    else the plate's guess.  *marks*: the operator's marked bands per well
    (marked_bands): kept as they are, and the dye offset is read against
    them.  Returns (PlateModel, per-well data) or (None, {})."""
    C = _traces(T, list(channels))
    marks = {w: q for w, q in (marks or {}).items() if w in C}
    off = _marked_offset(C, marks) if marks else None
    if off is None:
        off = _dye_offset(C)
    co = coelution(C, off)
    if co < MIN_COELUTE and not marks:
        return None, dict(why=f"the sample does not run on its standard ({100 * co:.0f} % of its "
                              f"strong peaks on a standard peak; good plates 47-88 %) -- a failed run?")
    Q, gaps, prof = fit_quads(C, off, marks)
    if not Q:
        return None, {}
    bands = [float(np.median([q[i] for q in Q.values()])) for i in range(K)]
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
    present = np.zeros(K)
    dom = np.zeros(K)
    n = 0
    for w, h in H.items():
        tot = sum(h)
        if tot < 20 * C[w]["fs"]:
            continue
        n += 1
        for i in range(K):
            present[i] += h[i] / tot >= G.MIN_SHARE
        dom[int(np.argmax(h[:2]))] += 1
    # the homoduplexes run first; which is the wild type depends on the base
    # change.  On every hand-scored plate (cases 170, 231 and Liver13; four
    # fragments) the wild type was S1, the first: most somatic mtDNA
    # mutations are transitions that leave the mutant duplex less stable, and
    # a less stable duplex runs behind.  So S1, unless the operator says
    # otherwise.  A plate whose S1 is missing from many wells that have S2
    # is flagged: there S2 may be the wild type.
    pm.wt_uncertain = n > 0 and present[1] - present[0] >= 0.25 * n
    pm.wt_set = wt in (0, 1)
    wt = wt if pm.wt_set else 0
    for i in range(K):
        kind = ("wt" if i == wt else "homo") if i < 2 else "hetero"
        pm.species.append(dict(u=bands[i], band=i + 1, name=f"S{i + 1}", kind=kind,
                               alone=0, dominant=int(dom[i]) if i < 2 else 0))
    pm.wt = wt
    pool = _pool(others)
    for sp in pool:
        u = bands[0] + sp["r"] * (bands[-1] - bands[0])
        pm.species.append(dict(u=u, band=None, name=_species_name(sp["r"], sp["std"]),
                               kind="other" if sp["std"] else "novel", r=sp["r"], std=sp["std"],
                               wells=sp["wells"]))
    pm.notes.append(f"pattern mode: standard from a mutant sample; four product bands, "
                    f"gaps {', '.join(f'{g:.0f}' for g in gaps)} scans; dye offset {off:+.0f} scans")
    if marks:
        pm.notes.append(f"standard bands as you marked them in {len(marks)} wells "
                        f"({', '.join(sorted(marks))}); the other wells fitted to their pattern")
    pm._pattern = dict(C=C, Q=Q, H=H, others=others, off=off)
    return pm, pm._pattern


def set_wt(T, pm, wt: int) -> Dict[str, Dict[str, Any]]:
    """Make homoduplex *wt* (0: S1, 1: S2) the wild type; the wells again."""
    pm.wt, pm.wt_set = int(wt), True
    for i in (0, 1):
        pm.species[i]["kind"] = "wt" if i == wt else "homo"
    return well_results(T, pm, pm._pattern)


def wt_note(pm) -> str:
    if getattr(pm, "wt_set", False):
        return f"Wild type: S{pm.wt + 1} (set by you)"
    if getattr(pm, "wt_uncertain", False):
        return (f"Wild type: S{pm.wt + 1}, but S1 is missing from many wells that have S2: "
                f"S2 may be the wild type here.  Check it (Swap wild type).")
    return f"Wild type: S{pm.wt + 1} (the first homoduplex, as on all hand-scored plates)"


def well_results(T, pm, data) -> Dict[str, Dict[str, Any]]:
    """{well: review result} in the form :func:`ctce_gen2.review_run` gives."""
    C, Q, H, others, off = data["C"], data["Q"], data["H"], data["others"], data["off"]
    tots = [sum(h) for h in H.values()]
    plate_total = float(np.median(tots)) if tots else 0.0
    wt = pm.wt
    mut = 1 - wt
    ext = [sp for sp in pm.species if sp["band"] is None]
    chs = "+".join(f"Ch{c}" for c in pm.is_channels)
    out = {}
    for w in E.WELLS:
        if w not in T:
            continue
        c = C[w]
        f = c["f"]
        m = pm.maps.get(w)
        peaks, warnings, notes = [], [], list(pm.notes[-1:]) + [wt_note(pm)]
        call, frac = "no call", None
        oth = []
        if w not in Q:
            warnings.append("the standard's four product bands were not found in this well")
        else:
            q = Q[w]
            h = H[w]
            tot4 = sum(h)
            if tot4 < G.NO_PRODUCT_FRAC * plate_total or tot4 < 20 * c["fs"]:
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
                frac = (h[mut] + 0.5 * (h[2] + h[3])) / tot4
                for o in others.get(w, []):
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
                elif frac >= G.MIN_SHARE:
                    call = "mutant"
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
        T[w]["_g2"] = dict(ok=w in Q, x=[int(x + off) for x in Q[w]] if w in Q else [None] * K)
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
    return out
