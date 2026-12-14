"""Pick lam for ALS/arPLS and m for SNIP on a separate seed (not used in the benchmark)."""
import numpy as np, time
import methods as M, sim
rng = np.random.default_rng(999)
cands = {"B0": M.bl_B0, "B0c": M.bl_B0c, "RB": M.bl_RB,
         **{f"ALS{l:g}": (lambda y, l=l: M.bl_ALS(y, lam=l)) for l in (1e5, 1e6, 1e7, 1e8)},
         **{f"arPLS{l:g}": (lambda y, l=l: M.bl_arPLS(y, lam=l)) for l in (1e5, 1e6, 1e7, 1e8)},
         **{f"SNIP{m}": (lambda y, m=m: M.bl_SNIP(y, m)) for m in (20, 40, 60)}}
res = {k: [] for k in cands}
tm = {k: 0.0 for k in cands}
for rep in range(40):
    for sc in sim.SCENARIOS:
        for cond in ("clean", "dirty"):
            d = sim.scenario(sc, rng, cond)
            lo, hi = max(0, min(d["clicks"]) - 40), min(sim.N, max(d["clicks"]) + 50)
            for k, f in cands.items():
                t = time.perf_counter(); b = f(d["y"]); tm[k] += time.perf_counter() - t
                e = b[lo:hi] - d["baseline"][lo:hi]
                # integrated baseline error in the cluster window vs the true signal area there
                res[k].append((np.mean(e) / d["noise"], np.sum(e) / d["signal"][lo:hi].sum()))
for k in cands:
    a = np.array(res[k])
    print(f"{k:10s} bias/noise med {np.median(a[:,0]):6.2f}  |int err|/signal med {100*np.median(np.abs(a[:,1])):6.2f}%  p90 {100*np.percentile(np.abs(a[:,1]),90):6.2f}%  t={1000*tm[k]/len(a):.1f}ms")
