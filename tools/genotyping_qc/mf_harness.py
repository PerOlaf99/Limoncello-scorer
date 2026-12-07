"""Score a CTCE mutant-fraction engine against the expert LCM keys.

Truth (limoncello-data/answer_keys/):
- tumor_3d_scoring.csv -- T170, N170, L170, T231, LN231, Liver13; mut_percent
- testis5_3d_p2f1/p2f2_scoring.csv -- Testis5; mut_total_percent (up to 3 mutants)
Fractions are the operator's and Paulo's hand-picked peak heights.

One run per section: the first whose layout check (tumor_3d_layout_check.csv)
is not "another layout fits better" and whose folder exists.  Keys sharing ~30
identical values with another sheet (flag SUSPECT) are left out.

Engines map a run folder to {well: fraction 0-1 or None} and say what they
measure: "minor" (min of variant and WT, 0-0.5, compared with
min(mut, wt)) or "mutant" (directional, compared with mut).  Results are
cached per (engine, run) under limoncello-data/ctce_qc/cache/.

    PYTHONPATH=. python tools/genotyping_qc/mf_harness.py [--engine species]
        [--study tumor|testis|all] [--jobs 6] [--limit N]

Per plate: wells scored, Spearman rho, MAE and bias in percentage points,
AUC for "clearly variant" (truth >= 10 %) against "clearly not" (truth < 2 %)
when both exist.  Writes mf_<engine>_wells.csv and mf_<engine>_plates.csv to
limoncello-data/ctce_qc/."""
import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

DATA = Path("/run/media/per/NVMe Disk/limoncello-data")
KEYS = DATA / "answer_keys"
OUT = DATA / "ctce_qc"
CLEAR_VARIANT = 10.0     # % : a well the key calls clearly variant
CLEAR_NONE = 2.0         # % : a well the key calls clearly without


# --------------------------------------------------------------------------- #
# engines
# --------------------------------------------------------------------------- #
def engine_species(run: str) -> dict:
    """The current ctce plate analysis on one run: minor-variant fraction."""
    import ctce
    res = ctce.analyse_plate([Path(run)])
    return {w.well: w.minor_fraction for w in res}


def _snp_rows(run: str) -> dict:
    """snp_genotyping on one run: the internal standard (a WT + mutant mix)
    marks Homo1 / Homo2 / heteroduplexes; rows carry their heights."""
    import snp_genotyping as sg
    from analyzer_core import load_trace
    docs = {f.stem: load_trace(f, base_order="ACTG") for f in sorted(Path(run).glob("*.rsd")) if len(f.stem) == 3}
    return sg.genotype_plate(docs, base_order="ACTG")


def _hets(r) -> float:
    return sum(float(x) for x in str(r.get("hetero") or "").split("/") if x)


def engine_snp_frac2(run: str) -> dict:
    """Homo2 / (Homo1 + Homo2) from the SNP engine's heights (mutant = Homo2)."""
    out = {}
    for w, r in _snp_rows(run).items():
        h1, h2 = float(r.get("homo1") or 0), float(r.get("homo2") or 0)
        out[w] = h2 / (h1 + h2) if r.get("std_scans") and h1 + h2 > 0 else None
    return out


def engine_snp_mass(run: str) -> dict:
    """(Homo2 + heteroduplexes / 2) / all four, by mass action (mutant = Homo2)."""
    out = {}
    for w, r in _snp_rows(run).items():
        h1, h2, ht = float(r.get("homo1") or 0), float(r.get("homo2") or 0), _hets(r)
        tot = h1 + h2 + ht
        out[w] = (h2 + ht / 2) / tot if r.get("std_scans") and tot > 0 else None
    return out


WINDOW = (-0.15, 1.25)   # product window, in standard spans from Homo1
STUTTER = (6, 30, 0.4)   # a peak 6-30 scans behind one >= 1/0.4 x taller: its stutter


def engine_wt_rest(run: str) -> dict:
    """WT = the peak at the standard's Homo1 (the plate's own median spot);
    every other real peak in the product window is a variant.  Stutter
    shoulders are folded into their parent.  MF = variants / (WT + variants)."""
    import plate_overlay as po
    from analyzer_core import load_trace
    from scipy.signal import find_peaks
    docs = {f.stem: load_trace(f, base_order="ACTG") for f in sorted(Path(run).glob("*.rsd")) if len(f.stem) == 3}
    d = po.overlay_data(docs, "ACTG", "piecewise", "sample")
    ref = d["ref"]
    if len(d["traces"]) < 10 or len(ref) < 2:
        return {}
    span = ref[-1] - ref[0]
    lo, hi = ref[0] + WINDOW[0] * span, ref[0] + WINDOW[1] * span
    # the plate's WT spot: where wells put their peak nearest Homo1
    near = []
    for x, y in d["traces"].values():
        m = (x > ref[0] - 15) & (x < ref[0] + 15)
        if m.any():
            near.append(x[m][np.argmax(y[m])])
    wt_x = float(np.median(near)) if near else ref[0]
    out = {}
    for w, (x, y) in d["traces"].items():
        m = (x >= lo) & (x <= hi)
        xs, ys = x[m], y[m]
        if len(ys) < 10 or ys.max() <= 0:
            out[w] = None
            continue
        pk, _ = find_peaks(ys, prominence=0.03 * ys.max(), distance=4)
        peaks = sorted(((xs[i], ys[i]) for i in pk), key=lambda p: p[0])
        kept = []
        for px, py in peaks:   # stutter: just behind a much taller peak
            if any(STUTTER[0] <= px - qx <= STUTTER[1] and py <= STUTTER[2] * qy for qx, qy in kept):
                continue
            kept.append((px, py))
        wt = max((py for px, py in kept if abs(px - wt_x) <= 6), default=0.0)
        rest = sum(py for px, py in kept if abs(px - wt_x) > 6)
        out[w] = rest / (wt + rest) if wt + rest > 0 else None
    return out


# which standard band the WT allele runs with, per (sample, fragment): known
# from normal tissue / the bulk scan, never from the plate itself.  0 = Homo1.
WT_BAND = {("LN231", "P2F6"): 1, ("LN231", "P5F6"): 1, ("T231", "P5F6"): 1}


def engine_alleles(run: str) -> dict:
    """ctce_alleles: allele fractions in migration order; the mutant fraction
    is 1 - the WT allele's share, WT = the allele at band 0 or band 1."""
    import ctce_alleles as ca
    from analyzer_core import load_trace
    docs = {f.stem: load_trace(f, base_order="ACTG") for f in sorted(Path(run).glob("*.rsd")) if len(f.stem) == 3}
    pa = ca.plate_alleles(docs)
    if pa is None:
        return {}
    out = {}
    for band in (0, 1):
        wt = ca.allele_nearest(pa, band)
        out[f"__band{band}__"] = {w: (None if wt is None else ca.mutant_fraction(wa, wt))
                                  for w, wa in pa.wells.items()}
    out["__alleles__"] = [[a.index, round(a.position, 1), a.u, a.wells] for a in pa.alleles]
    out["__heteros__"] = [[a.index, round(a.position, 1), a.u, a.wells] for a in pa.heteros]
    return out


ENGINES = {"species": (engine_species, "minor"),
           "alleles": (engine_alleles, "banded"),
           "snp_frac2": (engine_snp_frac2, "mutant"),
           "snp_mass": (engine_snp_mass, "mutant"),
           "wt_rest": (engine_wt_rest, "mutant")}


# --------------------------------------------------------------------------- #
# truth
# --------------------------------------------------------------------------- #
def _well(w: str) -> str:
    m = re.fullmatch(r"([A-H])0?(\d{1,2})", w.strip())
    return f"{m.group(1)}{int(m.group(2)):02d}" if m else w


def _bad_layout() -> set:
    p = KEYS / "tumor_3d_layout_check.csv"
    if not p.exists():
        return set()
    return {r["run"] for r in csv.DictReader(open(p)) if r["verdict"].startswith("another layout")}


def load_truth(study: str = "all") -> dict:
    """{(study, sample, fragment, slice): {"runs": [...], "wells": {well: mut %}}}"""
    plates = {}
    bad = _bad_layout()

    def add(key, run_field, well, mut):
        p = plates.setdefault(key, {"runs": [], "wells": {}})
        if not p["runs"]:
            p["runs"] = [r for r in run_field.split(" | ") if r and r not in bad and Path(r).is_dir()]
        if mut is not None:
            p["wells"][_well(well)] = mut

    if study in ("all", "tumor"):
        for r in csv.DictReader(open(KEYS / "tumor_3d_scoring.csv")):
            if r["flag"].startswith("SUSPECT"):
                continue
            mut = float(r["mut_percent"]) if r["mut_percent"] else None
            add(("tumor", r["sample"], r["fragment"], r["slice"]), r["runs"], r["well"], mut)
    if study in ("all", "testis"):
        for f in ("testis5_3d_p2f1_scoring.csv", "testis5_3d_p2f2_scoring.csv"):
            for r in csv.DictReader(open(KEYS / f)):
                mut = float(r["mut_total_percent"]) if r["mut_total_percent"] else None
                add(("testis", "Testis5", r["fragment"], r["slice"]), r["runs"], r["well"], mut)
    return {k: v for k, v in plates.items() if v["runs"] and len(v["wells"]) >= 10}


# --------------------------------------------------------------------------- #
# running, with a cache
# --------------------------------------------------------------------------- #
def _cache_path(engine: str, run: str) -> Path:
    safe = re.sub(r"[^\w.-]+", "_", run.split("limoncello-data")[-1].split("NVMe Disk")[-1])[-150:]
    return OUT / "cache" / engine / f"{safe}.json"


def run_engine(args):
    engine, run = args
    cp = _cache_path(engine, run)
    if cp.exists():
        return run, json.loads(cp.read_text())
    try:
        got = ENGINES[engine][0](run)
        got = {w: (v if isinstance(v, (dict, list)) or v is None else float(v)) for w, v in got.items()}
    except Exception as exc:                               # noqa: BLE001
        got = {"__error__": repr(exc)}
    cp.parent.mkdir(parents=True, exist_ok=True)
    cp.write_text(json.dumps(got))
    return run, got


# --------------------------------------------------------------------------- #
# scoring
# --------------------------------------------------------------------------- #
def auc(pos, neg):
    if not pos or not neg:
        return None
    pos, neg = np.asarray(pos), np.asarray(neg)
    gt = (pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()
    return float(gt / (len(pos) * len(neg)))


def score_plate(truth: dict, got: dict, kind: str):
    from scipy.stats import spearmanr
    rows = []
    for w, mut in truth.items():
        t = min(mut, 100.0 - mut) if kind == "minor" else mut
        e = got.get(w)
        rows.append({"well": w, "truth_mut_percent": mut, "truth_compared": round(t, 2),
                     "engine_percent": None if e is None else round(100 * e, 2)})
    ok = [r for r in rows if r["engine_percent"] is not None]
    s = {"wells_key": len(rows), "wells_scored": len(ok)}
    if len(ok) >= 5:
        t = np.array([r["truth_compared"] for r in ok])
        e = np.array([r["engine_percent"] for r in ok])
        s["spearman"] = round(float(spearmanr(t, e).correlation), 3) if np.ptp(t) and np.ptp(e) else None
        s["mae_pp"] = round(float(np.mean(np.abs(e - t))), 2)
        s["bias_pp"] = round(float(np.mean(e - t)), 2)
        a = auc([r["engine_percent"] for r in ok if r["truth_compared"] >= CLEAR_VARIANT],
                [r["engine_percent"] for r in ok if r["truth_compared"] < CLEAR_NONE])
        s["auc_variant"] = None if a is None else round(a, 3)
    return rows, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default="species", choices=sorted(ENGINES))
    ap.add_argument("--study", default="all", choices=["all", "tumor", "testis"])
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    _, kind = ENGINES[a.engine]
    plates = load_truth(a.study)
    keys = sorted(plates)[: a.limit or None]
    todo = [(a.engine, plates[k]["runs"][0]) for k in keys]
    with ProcessPoolExecutor(a.jobs) as ex:
        got = dict(ex.map(run_engine, todo))
    OUT.mkdir(parents=True, exist_ok=True)
    wrows, prows = [], []
    for k in keys:
        run = plates[k]["runs"][0]
        g = got[run]
        study, sample, frag, sl = k
        base = {"study": study, "sample": sample, "fragment": frag, "slice": sl, "run": run}
        if "__error__" in g:
            prows.append({**base, "error": g["__error__"]})
            continue
        if kind == "banded":
            g = g.get(f"__band{WT_BAND.get((sample, frag), 0)}__", {})
        rows, s = score_plate(plates[k]["wells"], g, "mutant" if kind == "banded" else kind)
        wrows += [{**base, **r} for r in rows]
        prows.append({**base, **s})
    for name, rows in (("wells", wrows), ("plates", prows)):
        fields = list(dict.fromkeys(f for r in rows for f in r))
        with open(OUT / f"mf_{a.engine}_{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    # summary per study / sample-fragment
    groups = defaultdict(list)
    for p in prows:
        if "wells_scored" in p:
            groups[(p["study"], p["sample"], p["fragment"])].append(p)
    print(f"engine {a.engine} ({kind}); {len(prows)} plates, "
          f"{sum(1 for p in prows if 'error' in p)} errors")
    print(f"{'study':7s} {'sample':8s} {'frag':6s} {'plates':>6s} {'scored':>7s} {'rho':>6s} {'MAE pp':>7s} {'bias':>6s} {'AUC':>6s}")

    def med(ps, f):
        v = [p[f] for p in ps if p.get(f) is not None and p[f] == p[f]]
        return f"{np.median(v):.2f}" if v else "-"
    for g, ps in sorted(groups.items()):
        sc = sum(p["wells_scored"] for p in ps)
        kw = sum(p["wells_key"] for p in ps)
        print(f"{g[0]:7s} {g[1]:8s} {g[2]:6s} {len(ps):6d} {sc:4d}/{kw:<4d} {med(ps, 'spearman'):>6s} "
              f"{med(ps, 'mae_pp'):>7s} {med(ps, 'bias_pp'):>6s} {med(ps, 'auc_variant'):>6s}")
    allp = [p for ps in groups.values() for p in ps]
    print(f"{'all':23s} {len(allp):6d} {'':9s} {med(allp, 'spearman'):>6s} {med(allp, 'mae_pp'):>7s} "
          f"{med(allp, 'bias_pp'):>6s} {med(allp, 'auc_variant'):>6s}  (medians over plates)")
    print("->", OUT)


if __name__ == "__main__":
    main()
