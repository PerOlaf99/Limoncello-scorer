"""Check that the 3D LCM answer key's wells are the runs' wells.

The key (tumor_3d_scoring.csv, from Paulo's workbooks) names each spot's
well; the coordinate files (Excel/*.csv: x, y, z, MF) do not.  Two checks:

1. exact: the coordinate files hold the same values as the named-well
   workbooks only for one grid layout -- A01 = (x 1350, y 2070), H12 =
   (x 90, y 90) -- and z = -(section - 1) * 12 um (plate 1 = S1 = z 0);
2. from the traces: every well of a run is aligned on its internal
   standard (plate_overlay), and at each aligned scan the height across
   wells is rank-correlated with the key's mutant %.  The mean of the 10
   strongest |rho| is scored for the named layout and the 7 other ways the
   96 spots could have been laid out (rows/columns reversed, row-major vs
   column-major), against 30 random shufflings of the wells (chance).

    PYTHONPATH=. python tools/answer_keys/check_lcm_layout.py [sample:fragment:slice ...]

Writes answer_keys/tumor_3d_layout_check.csv (one row per run)."""
import csv
import collections
import sys
from pathlib import Path

import numpy as np

import plate_overlay as po
from analyzer_core import load_trace

DATA = Path("/run/media/per/NVMe Disk/limoncello-data/answer_keys")
KEY = DATA / "tumor_3d_scoring.csv"
OUT = DATA / "tumor_3d_layout_check.csv"
ROWS = "ABCDEFGH"
NAMED = (False, False, False)


def layouts():
    for fr in (False, True):
        for fc in (False, True):
            for tr in (False, True):
                yield (fr, fc, tr)


def remap(w, o):
    """Well *w* under layout *o*: rows reversed, columns reversed, and/or the
    96 positions walked column-major instead of row-major."""
    fr, fc, tr = o
    r, c = ROWS.index(w[0]), int(w[1:]) - 1
    if tr:
        k = r * 12 + c
        r, c = k % 8, k // 8
    if fr:
        r = 7 - r
    if fc:
        c = 11 - c
    return f"{ROWS[r]}{c + 1:02d}"


def score(M, key_k, wells):
    """Mean of the 10 strongest |rank correlations| between trace height
    and mutant %, over the aligned scan grid."""
    mf = np.array([key_k[w] for w in wells])
    X = np.array([M[w] for w in wells])
    Xr = np.apply_along_axis(lambda c: np.argsort(np.argsort(c)), 0, X).astype(float)
    Xc = Xr - Xr.mean(0)

    def top(m):
        mr = np.argsort(np.argsort(m)).astype(float)
        mc = mr - mr.mean()
        rho = (Xc * mc[:, None]).sum(0) / (np.sqrt((Xc ** 2).sum(0) * (mc ** 2).sum()) + 1e-12)
        return float(np.sort(np.abs(rho))[-10:].mean())
    return top, mf


def main(want):
    key = collections.defaultdict(dict)
    runs = {}
    for r in csv.DictReader(open(KEY)):
        k = f"{r['sample']}:{r['fragment']}:{r['slice']}"
        if r["mut_percent"]:
            key[k][r["well"]] = float(r["mut_percent"])
        runs[k] = [p for p in r["runs"].split(" | ") if p]
    want = want or [k for k in runs if runs[k]]
    rows = []
    for k in want:
        for run in map(Path, runs.get(k, [])):
            row = dict(slice=k, run=str(run), verdict="", named=None, best_layout="", best=None, chance95=None)
            docs = {p.stem: load_trace(p) for p in sorted(run.glob("*.rsd")) if len(p.stem) == 3}
            data = po.overlay_data(docs, "ACTG", "piecewise", "sample")
            if len(data["traces"]) < 20:
                row["verdict"] = "no internal standard"
                rows.append(row); print(k, run.name, row["verdict"], flush=True); continue
            lo, hi = data["xlim"]
            grid = np.arange(lo, hi, 2.0)
            M = {}
            for w, (x, y) in data["traces"].items():
                g = np.clip(np.interp(grid, x, y), 0, None)
                if g.sum() > 0:
                    M[w] = g / g.sum()
            res = {}
            for o in layouts():
                ws = [w for w in key[k] if remap(w, o) in M]
                if len(ws) >= 20:
                    top, mf = score({w: M[remap(w, o)] for w in ws}, key[k], ws)
                    res[o] = top(mf)
            if NAMED not in res or len(res) < 2:
                row["verdict"] = "too few scored wells"
                rows.append(row); print(k, run.name, row["verdict"], flush=True); continue
            ws = [w for w in key[k] if w in M]
            top, mf = score(M, key[k], ws)
            rng = np.random.default_rng(0)
            chance = float(np.percentile([top(rng.permutation(mf)) for _ in range(30)], 95))
            best = max(res, key=res.get)
            row.update(named=round(res[NAMED], 3), best_layout=str(best), best=round(res[best], 3),
                       chance95=round(chance, 3))
            if best == NAMED and res[NAMED] > chance:
                row["verdict"] = "named layout confirmed"
            elif best != NAMED and res[best] > chance + 0.03:
                row["verdict"] = "another layout fits better -- check this plate"
            else:
                row["verdict"] = "inconclusive (too little MF contrast)"
            rows.append(row)
            print(f"{k:20s} {run.name[:36]:36s} {row['verdict']} named {row['named']} best {row['best']} {best} chance {row['chance95']}", flush=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(collections.Counter(r["verdict"] for r in rows), "->", OUT)


if __name__ == "__main__":
    main(sys.argv[1:])
