"""Example traces: current valley/2nd-derivative bounds vs threshold bounds vs joint EMG fit."""
import numpy as np, warnings
warnings.simplefilter("ignore")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import methods as M, sim

def pick(sc, cond, seed, want):
    rng = np.random.default_rng(seed)
    for _ in range(400):
        d = sim.scenario(sc, rng, cond)
        if want(d):
            return d

cases = [("doublet_Rs0.75", "clean", lambda d: 5 < d["true"].max() / d["true"].min() < 12 and d["heights"].max() > 3000),
         ("rider", "dirty", lambda d: d["drift"] == "curved" and d["heights"].max() > 8000),
         ("shoulder", "clean", lambda d: 2 < d["true"].max() / d["true"].min() < 5 and d["heights"].max() > 3000)]
fig, axes = plt.subplots(len(cases), 1, figsize=(9, 9))
for ax, (sc, cond, want) in zip(axes, cases):
    d = pick(sc, cond, 3, want)
    y = d["y"]; b = M.bl_arPLS(y); z = y - b; s = M.noise_sigma(z)
    lo, hi = min(d["clicks"]) - 45, max(d["clicks"]) + 60
    xs = np.arange(lo, hi)
    ax.plot(xs, y[lo:hi], color="#191919", lw=1.2, label="trace (raw)")
    ax.plot(xs, d["baseline"][lo:hi], color="#999999", lw=1, ls=":", label="true baseline")
    ax.plot(xs, b[lo:hi], color="#00b894", lw=1.2, label="arPLS baseline")
    rp = M.RepoPicker(y)
    txt = []
    B2 = M.resolve_overlaps(z, d["clicks"], [M.bounds_for(z, c, s, "W2", k=2) for c in d["clicks"]])
    for i, c in enumerate(d["clicks"]):
        v = rp.numeric_peak(c)
        if v is not None and abs(v["apex"] - c) <= 3:
            ax.plot([v["left"], v["right"]], [y[v["left"]], y[v["right"]]], color="#ec4647", lw=1.5,
                    label="current: valley line" if i == 0 else None)
            for e in (v["onset"], v["end"]):
                ax.axvline(e, color="#ec4647", lw=0.8, ls="--", label="current: 2nd-deriv onset/end" if (i == 0 and e == v["onset"]) else None)
            ea = 100 * (v["area"] / d["true"][i] - 1)
        else:
            ea = np.nan
        l2, h2 = B2[i]
        ax.plot([l2, h2], [b[l2] - 0.04 * y[lo:hi].max() * (1 + i % 2)] * 2, color="#257de0", lw=3, solid_capstyle="butt",
                label="W2 2% bounds (arPLS)" if i == 0 else None)
        w2a = 100 * (M.integrate(z, l2, h2) / d["true"][i] - 1)
        txt.append(f"peak {i+1}: valley {ea:+.0f}%  W2 {w2a:+.0f}%")
    res = M.fit_cluster(z, d["clicks"], s, "emg", shared=True, return_model=True)
    if isinstance(res, tuple):
        areas, comps, xf, f = res
        ax.plot(xf, f + b[xf.astype(int)], color="#f47230", lw=1.2, ls="--", label="A7 joint EMG fit")
        for A, m, sg, ta in comps:
            ax.fill_between(xf, b[xf.astype(int)], M.emg(xf, A, m, sg, ta) + b[xf.astype(int)], color="#f47230", alpha=0.15, lw=0)
        txt = [t + f"  A7 {100*(a/tr-1):+.1f}%" for t, a, tr in zip(txt, areas, d["true"])]
    ax.set_title(f"{sc} / {cond}  (SIMULATED; true areas {', '.join(f'{a:.0f}' for a in d['true'])})", fontsize=9)
    ax.text(0.99, 0.95, "\n".join(txt), transform=ax.transAxes, ha="right", va="top", fontsize=8,
            family="monospace")
    ax.set_xlim(lo, hi)
    ax.set_xlabel("scan"); ax.set_ylabel("V")
axes[0].legend(fontsize=7, loc="upper left", frameon=False)
fig.tight_layout(); fig.savefig("fig_examples.png", dpi=130)
print("ok")
