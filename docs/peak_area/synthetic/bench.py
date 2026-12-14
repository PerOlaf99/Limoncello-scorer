"""Accuracy benchmark of CE peak-area methods on synthetic traces.

Run:  PYTHONPATH=/home/per/Limoncello-scorer:. python bench.py [reps]
Writes results.pkl (one row per method x trace) for analyze.py.
"""
import sys, time, pickle, warnings, os
import numpy as np
from multiprocessing import Pool

warnings.simplefilter("ignore")
import methods as M
import sim

SEED = 20261214
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 150
ONLY = os.environ.get("ONLY")          # substring filter for a partial re-run
OUTF = os.environ.get("OUTF", "results.pkl")
CONDS = ("clean", "dirty")
SMOOTH = [("SG", 7), ("SG", 15), ("G", 7), ("G", 15)]


def method_table():
    """(name, prep key, callable(trace, clicks) -> areas, family)."""
    T = []
    add = lambda n, p, f, fam: T.append((n, p, f, fam))
    # --- P0 raw, local-line (B4) methods: what the GUI does today
    add("P0 | W1 repo valley | B4 line | A0  [CURRENT]", "raw", M.m_repo_valley, "current")
    add("P0 | W0 repo 2nd-deriv | B4 line | A0", "raw", M.m_repo_d2, "current")
    add("P0 | W1 repo valley | repo Gauss fit (A4)", "raw", M.m_repo_gauss, "current")
    add("P0 | W2 2% | B4 line | A0", "raw", lambda z, c: M.m_bounds_raw(z, c, "W2", k=2), "raw")
    add("P0 | W3 2.5 hw | B4 line | A0", "raw", lambda z, c: M.m_bounds_raw(z, c, "W3"), "raw")
    add("P0 | W4 d1 | B4 line | A0", "raw", lambda z, c: M.m_bounds_raw(z, c, "W4"), "raw")
    add("P0 | A7 joint EMG shared (lin bg)", "raw", lambda z, c: M.m_joint(z, c, shared=True), "raw")
    # --- baseline study: same two integrators on every baseline
    for b in M.BASELINES:
        add(f"P1-{b} | W2 2% | A1", b, lambda z, c: M.m_bounds(z, c, "W2", k=2), "baseline")
        add(f"P1-{b} | A7 joint EMG shared", b, lambda z, c: M.m_joint(z, c, shared=True), "baseline")
    # --- full W x A on the current baseline (B0) and the best candidate (arPLS)
    for b in ("B0", "arPLS"):
        add(f"P1-{b} | W0 repo 2nd-deriv | A1", b, lambda z, c: M.m_bounds(z, c, "W0"), "WxA")
        add(f"P1-{b} | W1 repo valley | line | A0", b, M.m_repo_valley, "WxA")
        add(f"P1-{b} | W1 repo valley | A2 drop", b, M.m_repo_valley_zero, "WxA")
        for k in (1, 5):
            add(f"P1-{b} | W2 {k}% | A1", b, lambda z, c, k=k: M.m_bounds(z, c, "W2", k=k), "WxA")
        add(f"P1-{b} | W2 2% | A0 clipped", b, lambda z, c: M.m_bounds(z, c, "W2", k=2, clip=True), "WxA")
        add(f"P1-{b} | W3 2.5 hw | A1", b, lambda z, c: M.m_bounds(z, c, "W3"), "WxA")
        add(f"P1-{b} | W4 d1 | A1", b, lambda z, c: M.m_bounds(z, c, "W4"), "WxA")
        add(f"P1-{b} | A3 tangent skim", b, M.m_skim, "WxA")
        add(f"P1-{b} | A4 single Gauss fit", b, M.m_single_gauss, "WxA")
        add(f"P1-{b} | A5 single EMG fit", b, M.m_single_emg, "WxA")
        add(f"P1-{b} | A6 joint Gauss", b, lambda z, c: M.m_joint(z, c, model="gauss"), "WxA")
        add(f"P1-{b} | A6 joint EMG", b, lambda z, c: M.m_joint(z, c), "WxA")
    # --- despiked before arPLS (not in the shared matrix: extra)
    add("P1-DS+arPLS | W2 2% | A1", "DS+arPLS", lambda z, c: M.m_bounds(z, c, "W2", k=2), "extra")
    add("P1-DS+arPLS | A7 joint EMG shared", "DS+arPLS", lambda z, c: M.m_joint(z, c, shared=True), "extra")
    add("P1-DS+arPLS | W1 repo valley | line | A0", "DS+arPLS", M.m_repo_valley, "extra")
    # --- smoothing after arPLS correction
    for kind, w in SMOOTH:
        key = f"arPLS+{kind}{w}"
        add(f"P2-{key} | W2 2% | A1", key, lambda z, c: M.m_bounds(z, c, "W2", k=2), "smooth")
        add(f"P2-{key} | W1 repo valley | line | A0", key, M.m_repo_valley, "smooth")
        add(f"P2-{key} | A7 joint EMG shared", key, lambda z, c: M.m_joint(z, c, shared=True), "smooth")
    return T


def repo_valley_shift(z, clicks, d):
    rp = M.RepoPicker(z)
    out = []
    for c in clicks:
        v = rp.numeric_peak(c)
        if v is None or abs(v["apex"] - c) > 3:
            out.append(np.nan)
        else:
            out.append(M.integrate(z, v["left"] - d, v["right"] + d, base="line", clip=True))
    return out


def sens_table():
    """Methods re-run with the bounds moved outward (+d) and inward (-d)."""
    return [
        ("P0 | W1 repo valley | B4 line | A0  [CURRENT]", "raw", lambda z, c, d: repo_valley_shift(z, c, d)),
        ("P0 | W2 2% | B4 line | A0", "raw", lambda z, c, d: M.m_bounds_raw(z, c, "W2", k=2, shift=d)),
        ("P1-B0 | W2 2% | A1", "B0", lambda z, c, d: M.m_bounds(z, c, "W2", k=2, shift=d)),
        ("P1-arPLS | W2 2% | A1", "arPLS", lambda z, c, d: M.m_bounds(z, c, "W2", k=2, shift=d)),
        ("P1-arPLS | W3 2.5 hw | A1", "arPLS", lambda z, c, d: M.m_bounds(z, c, "W3", shift=d)),
        ("P1-arPLS | W4 d1 | A1", "arPLS", lambda z, c, d: M.m_bounds(z, c, "W4", shift=d)),
        ("P1-arPLS | A7 joint EMG shared", "arPLS", lambda z, c, d: M.m_joint(z, c, shared=True, wshift=d)),
    ]


def preps(y):
    out = {"raw": y}
    for b, f in M.BASELINES.items():
        out[b] = y - f(y)
    yd = M.despike(y)
    out["DS+arPLS"] = yd - M.bl_arPLS(yd)
    for kind, w in SMOOTH:
        out[f"arPLS+{kind}{w}"] = M.smooth(out["arPLS"], kind, w)
    return out


def job(args):
    si, sc, cond, rep = args
    rng = np.random.default_rng([SEED, si, CONDS.index(cond), rep])
    d = sim.scenario(sc, rng, cond)
    P = preps(d["y"])
    rows = []
    tr = sim.ratio_of(d["true"], d["kind"], d["true"])
    meta = dict(scen=sc, cond=cond, rep=rep, kind=d["kind"], true=d["true"],
                heights=d["heights"], noise=d["noise"], drift=d["drift"],
                spiked=d["spiked"], true_ratio=tr,
                big_ratio=float(d["true"].max() / d["true"].min()))
    for name, pk, f, fam in method_table():
        if ONLY and ONLY not in name:
            continue
        t = time.perf_counter()
        try:
            a = np.asarray(f(P[pk], d["clicks"]), float)
        except Exception:
            a = np.full(len(d["clicks"]), np.nan)
        dt = time.perf_counter() - t
        rows.append(dict(meta, method=name, family=fam, areas=a,
                         ratio=sim.ratio_of(a, d["kind"], d["true"]),
                         t_per_peak=dt / len(d["clicks"])))
    sens = []
    if rep < max(30, REPS // 3):
        for name, pk, f in sens_table():
            if ONLY and ONLY not in name:
                continue
            try:
                a0 = np.asarray(f(P[pk], d["clicks"], 0), float)
                ap = np.asarray(f(P[pk], d["clicks"], 2), float)
                am = np.asarray(f(P[pk], d["clicks"], -2), float)
            except Exception:
                continue
            sens.append(dict(meta, method=name, a0=a0, ap=ap, am=am))
    return rows, sens


if __name__ == "__main__":
    jobs = [(si, sc, cond, r) for si, sc in enumerate(sim.SCENARIOS) for cond in CONDS for r in range(REPS)]
    t0 = time.time()
    rows, sens = [], []
    with Pool(6) as pool:
        for i, (r, s) in enumerate(pool.imap_unordered(job, jobs, chunksize=4)):
            rows += r
            sens += s
            if i % 200 == 0:
                print(f"{i}/{len(jobs)}  {time.time()-t0:.0f}s", flush=True)
    with open(OUTF, "wb") as fh:
        pickle.dump(dict(rows=rows, sens=sens, seed=SEED, reps=REPS), fh)
    print("done", len(rows), "rows", f"{time.time()-t0:.0f}s")
