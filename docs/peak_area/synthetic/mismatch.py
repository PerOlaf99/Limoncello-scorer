"""Model-mismatch check: the main benchmark draws peaks from the same EMG
family the fits use.  Here peaks are bi-Gaussian (sigma_R = sigma + tau) plus
a 15 % long exponential tail (EMG with tau = 4 sigma): not an EMG, so the fits
must cope with the wrong shape -- closer to real CE peaks."""
import sys, pickle, numpy as np, warnings
from multiprocessing import Pool
warnings.simplefilter("ignore")
import methods as M, sim, bench

def comp_mis(A, mu, sig, tau):
    x = sim.X
    sR = sig + tau
    bg = 2.0 / (np.sqrt(2 * np.pi) * (sig + sR)) * np.where(x < mu, np.exp(-0.5 * ((x - mu) / sig) ** 2),
                                                           np.exp(-0.5 * ((x - mu) / sR) ** 2))
    return A * (0.85 * bg + 0.15 * M.emg(x, 1.0, mu, sig, 4 * sig))
sim.comp = comp_mis

KEEP = ["P0 | W1 repo valley | B4 line | A0  [CURRENT]", "P0 | W2 2% | B4 line | A0",
        "P1-B0c | W2 2% | A1", "P1-arPLS | W2 2% | A1", "P1-arPLS | W3 2.5 hw | A1",
        "P1-arPLS | A3 tangent skim", "P1-arPLS | A6 joint Gauss", "P1-arPLS | A6 joint EMG",
        "P1-arPLS | A7 joint EMG shared", "P1-DS+arPLS | A7 joint EMG shared",
        "P2-arPLS+SG7 | A7 joint EMG shared"]
SCN = ["single_tail", "doublet_Rs0.75", "doublet_Rs1.0", "rider", "shoulder", "ctce4"]

def job(a):
    si, sc, cond, rep = a
    rng = np.random.default_rng([bench.SEED + 1, si, bench.CONDS.index(cond), rep])
    d = sim.scenario(sc, rng, cond)
    P = bench.preps(d["y"])
    out = []
    tr = sim.ratio_of(d["true"], d["kind"], d["true"])
    for name, pk, f, fam in bench.method_table():
        if name not in KEEP:
            continue
        try:
            ar = np.asarray(f(P[pk], d["clicks"]), float)
        except Exception:
            ar = np.full(len(d["clicks"]), np.nan)
        out.append(dict(scen=sc, cond=cond, method=name, areas=ar, true=d["true"], heights=d["heights"],
                        noise=d["noise"], ratio=sim.ratio_of(ar, d["kind"], d["true"]), true_ratio=tr, kind=d["kind"]))
    return out

if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    jobs = [(si, sc, c, r) for si, sc in enumerate(SCN) for c in bench.CONDS for r in range(R)]
    import os
    if os.path.exists("results_mismatch.pkl") and "--rerun" not in sys.argv:
        rows = pickle.load(open("results_mismatch.pkl", "rb"))
    else:
        rows = []
        with Pool(6) as p:
            for o in p.imap_unordered(job, jobs, chunksize=2):
                rows += o
        pickle.dump(rows, open("results_mismatch.pkl", "wb"))
    L = ["| method | " + " | ".join(f"{s} {c}" for s in SCN for c in ("clean", "dirty")) + " |",
         "|---|" + "---|" * (2 * len(SCN))]
    for m in KEEP:
        cells = []
        for s in SCN:
            for c in ("clean", "dirty"):
                rs = [r for r in rows if r["method"] == m and r["scen"] == s and r["cond"] == c]
                if rs[0]["kind"] == "none":
                    e = [100 * abs(r["areas"][0] / r["true"][0] - 1) for r in rs if np.isfinite(r["areas"][0])]
                    cells.append(f"{np.median(e):.1f}" if e else "-")
                else:
                    a = np.array([(r["ratio"], r["true_ratio"]) for r in rs])
                    ok = np.isfinite(a[:, 0])
                    v = np.median(100 * np.abs(a[ok, 0] / a[ok, 1] - 1)) if ok.any() else np.nan
                    cells.append(f"{v:.1f}" + (f" ({100*(1-ok.mean()):.0f}F)" if ok.mean() < 0.95 else ""))
        L.append(f"| {m} | " + " | ".join(cells) + " |")
    open("mismatch_table.md", "w").write(f"Median |MF rel err| % (single_tail: |area err| %), non-EMG peaks, {R} reps\n\n" + "\n".join(L) + "\n")
    print("\n".join(L))
