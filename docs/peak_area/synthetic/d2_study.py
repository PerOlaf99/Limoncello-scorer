"""Why the 2nd-derivative bounds (W0) underperform: where onset/end land and
how much true area they capture, vs SNR, for single peaks; plus the share of
cases where they just fall back to the valley bounds."""
import numpy as np, warnings
warnings.simplefilter("ignore")
import methods as M, sim
rng = np.random.default_rng(7)
rows = []
for rep in range(400):
    sc = "single_tail" if rep % 2 else "single_sym"
    cond = "clean" if rep % 4 < 2 else "dirty"
    d = sim.scenario(sc, rng, cond)
    y = d["y"]
    rp = M.RepoPicker(y)
    v = rp.numeric_peak(d["clicks"][0])
    if v is None:
        continue
    sig = d["signal"]
    tot = sig.sum()
    cap_d2 = sig[v["onset"]:v["end"] + 1].sum() / tot
    cap_val = sig[v["left"]:v["right"] + 1].sum() / tot
    a_d2 = M.integrate(y, v["onset"], v["end"], base="line", clip=True) / d["true"][0] - 1
    a_val = v["area"] / d["true"][0] - 1
    fb = (v["onset"] == v["left"]) + (v["end"] == v["right"])
    snr = d["heights"][0] / d["noise"]
    # where the d2 rule puts the bounds, in units of the 1%-height extent
    nz = np.flatnonzero(sig > 0.01 * sig.max())
    rows.append((snr, cap_d2, cap_val, a_d2, a_val, fb, v["onset"] - nz[0], v["end"] - nz[-1],
                 v["left"] - nz[0], v["right"] - nz[-1], cond))
a = np.array([r[:10] for r in rows], float)
cond = np.array([r[10] for r in rows])
out = ["SNR bin | n | true area inside d2 bounds % | inside valley bounds % | d2 area err med (p10,p90) % | valley area err med % | bounds fell back to valley (of 2) | onset-foot, end-foot (scans, med) | valley left-foot,right-foot"]
for lo, hi in ((3, 30), (30, 300), (300, 1e5)):
    m = (a[:, 0] >= lo) & (a[:, 0] < hi)
    if m.sum() == 0:
        continue
    b = a[m]
    out.append(f"{lo:g}-{hi:g} | {m.sum()} | {100*np.median(b[:,1]):.1f} | {100*np.median(b[:,2]):.1f} | "
               f"{100*np.median(b[:,3]):.1f} ({100*np.percentile(b[:,3],10):.1f},{100*np.percentile(b[:,3],90):.1f}) | "
               f"{100*np.median(b[:,4]):.1f} | {np.mean(b[:,5]):.2f} | {np.median(b[:,6]):.0f}, {np.median(b[:,7]):.0f} | {np.median(b[:,8]):.0f}, {np.median(b[:,9]):.0f}")
open("d2_study.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
