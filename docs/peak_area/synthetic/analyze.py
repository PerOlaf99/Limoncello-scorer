"""Tables + figures from results.pkl.  Writes tables.md and fig_*.png."""
import pickle, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sim

R = pickle.load(open("results.pkl", "rb"))
rows, sens = R["rows"], R["sens"]
import os
if os.path.exists("results_p0fix.pkl"):      # partial re-run replaces those methods
    F = pickle.load(open("results_p0fix.pkl", "rb"))
    names = {r["method"] for r in F["rows"]}
    rows = [r for r in rows if r["method"] not in names] + F["rows"]
    sn = {r["method"] for r in F["sens"]}
    sens = [r for r in sens if r["method"] not in sn] + F["sens"]
SC = sim.SCENARIOS
OUT = []
pr = lambda s="": OUT.append(s)


def peak_errors(rs, minor_only=False):
    """Relative errors (%) of detectable peaks (true height >= 5 noise sigma)."""
    e, fail = [], 0
    n = 0
    for r in rs:
        idx = range(len(r["true"]))
        if minor_only:
            idx = [int(np.argmin(r["true"]))]
        for i in idx:
            if r["heights"][i] < 5 * r["noise"]:
                continue
            n += 1
            a = r["areas"][i]
            if not np.isfinite(a) or a <= 0:
                fail += 1
                continue
            e.append(100 * (a / r["true"][i] - 1))
    return np.array(e), fail, n


def stats(rs):
    e, fail, n = peak_errors(rs)
    em, _, _ = peak_errors(rs, minor_only=True)
    out = dict(n=n, fail=100 * fail / max(n, 1))
    if e.size:
        out.update(bias=np.median(e), mdae=np.median(np.abs(e)), p90=np.percentile(np.abs(e), 90),
                   rmse=np.sqrt(np.mean(np.clip(e, -100, 100) ** 2)), gross=100 * np.mean(np.abs(e) > 50))
    if em.size and rs[0]["kind"] != "none":
        out["minor_mdae"] = np.median(np.abs(em))
    rat = [(r["ratio"], r["true_ratio"]) for r in rs if r["kind"] != "none"]
    if rat:
        a = np.array(rat, float)
        ok = np.isfinite(a[:, 0])
        out["rfail"] = 100 * (1 - ok.mean())
        rel = 100 * np.abs(a[ok, 0] / a[ok, 1] - 1)
        pp = 100 * np.abs(a[ok, 0] - a[ok, 1])
        if rel.size:
            out.update(r_md=np.median(rel), r_p90=np.percentile(rel, 90), pp_md=np.median(pp),
                       r_bias=np.median(100 * (a[ok, 0] / a[ok, 1] - 1)))
    out["ms"] = 1000 * np.median([r["t_per_peak"] for r in rs])
    return out


G = collections.defaultdict(list)
for r in rows:
    G[(r["method"], r["scen"], r["cond"])].append(r)
methods = list(dict.fromkeys(r["method"] for r in rows))
fam = {r["method"]: r["family"] for r in rows}
S = {k: stats(v) for k, v in G.items()}
f = lambda v, d=1: "-" if v is None or not np.isfinite(v) else f"{v:.{d}f}"


def score(m, sc, cond):
    """Ranking score: ratio scenarios -> median + p90/4 of |MF rel err| (+ fail
    penalty); single peaks -> median + p90/4 of |area err|."""
    s = S[(m, sc, cond)]
    if "r_md" in s:
        return s["r_md"] + s["r_p90"] / 4 + s["rfail"]
    return s.get("mdae", np.nan) + s.get("p90", np.nan) / 4 + s["fail"]


pr(f"# Synthetic benchmark tables (seed {R['seed']}, {R['reps']} replicates per scenario x condition)\n")
pr("Errors in %. Peak error = area/true-1 for peaks with true height >= 5 noise sigma. "
   "MF = minor fraction (pair: minor/(sum); ctce4: mass-action p). "
   "MF rel = |MF_est/MF_true - 1|. fail = NaN/<=0 area (or wrong peak picked).\n")

# --- overall table
pr("## 1. Overall (equal weight per scenario)\n")
pr("| method | clean: MF rel med | clean: peak MdAE | dirty: MF rel med | dirty: MF rel p90 | dirty: peak MdAE | dirty: minor MdAE | fail % (all) | ms/peak |")
pr("|---|---|---|---|---|---|---|---|---|")
overall = {}
for m in methods:
    v = {}
    for cond in ("clean", "dirty"):
        ss = [S[(m, sc, cond)] for sc in SC]
        v[cond] = dict(r=np.nanmean([s.get("r_md", np.nan) for s in ss]),
                       r90=np.nanmean([s.get("r_p90", np.nan) for s in ss]),
                       p=np.nanmean([s.get("mdae", np.nan) for s in ss]),
                       mi=np.nanmean([s.get("minor_mdae", np.nan) for s in ss]),
                       fail=np.mean([s["fail"] for s in ss]),
                       ms=np.median([s["ms"] for s in ss]))
    overall[m] = v
order = sorted(methods, key=lambda m: overall[m]["clean"]["r"] + overall[m]["dirty"]["r"])
for m in order:
    c, d = overall[m]["clean"], overall[m]["dirty"]
    pr(f"| {m} | {f(c['r'])} | {f(c['p'])} | {f(d['r'])} | {f(d['r90'])} | {f(d['p'])} | {f(d['mi'])} | {f((c['fail']+d['fail'])/2)} | {f(d['ms'],2)} |")

# --- per-scenario best
pr("\n## 2. Best 5 methods per scenario (ranked on MF error, or area error for single peaks), plus the current default\n")
CUR = [m for m in methods if "[CURRENT]" in m][0]
for sc in SC:
    for cond in ("clean", "dirty"):
        rank = sorted(methods, key=lambda m: score(m, sc, cond))
        pr(f"### {sc} / {cond}\n")
        pr("| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |")
        pr("|---|---|---|---|---|---|---|---|---|---|")
        show = rank[:5] + ([CUR] if CUR not in rank[:5] else [])
        for m in show:
            s = S[(m, sc, cond)]
            pr(f"| {rank.index(m)+1} | {m} | {f(s.get('r_md'))} | {f(s.get('r_p90'))} | {f(s.get('r_bias'))} | {f(s.get('bias'))} | {f(s.get('mdae'))} | {f(s.get('p90'))} | {f(s.get('minor_mdae'))} | {f(s['fail'])} |")
        pr()

# --- compact matrix for selected methods
SEL = [CUR, "P0 | W0 repo 2nd-deriv | B4 line | A0", "P0 | W1 repo valley | repo Gauss fit (A4)",
       "P0 | W2 2% | B4 line | A0", "P1-B0 | W2 2% | A1", "P1-arPLS | W2 2% | A1",
       "P1-arPLS | W3 2.5 hw | A1", "P1-arPLS | W4 d1 | A1", "P1-arPLS | A3 tangent skim",
       "P1-arPLS | A5 single EMG fit", "P1-arPLS | A6 joint Gauss", "P1-arPLS | A6 joint EMG",
       "P1-arPLS | A7 joint EMG shared", "P2-arPLS+SG7 | W2 2% | A1", "P2-arPLS+SG7 | A7 joint EMG shared"]
SEL = [m for m in SEL if m in methods]
for cond in ("clean", "dirty"):
    pr(f"\n## 3. Median |MF rel err| % (single peaks: median |area err| %) -- {cond}\n")
    pr("| method | " + " | ".join(SC) + " |")
    pr("|---|" + "---|" * len(SC))
    for m in SEL:
        cells = []
        for sc in SC:
            s = S[(m, sc, cond)]
            cells.append(f(s.get("r_md", s.get("mdae"))) + (f" ({f(s['rfail'],0)}F)" if s.get("rfail", 0) >= 5 else ""))
        pr(f"| {m} | " + " | ".join(cells) + " |")

# --- baseline study
pr("\n## 4. Baseline study (dirty traces): median |error| % of the SMALLER peak / of MF; per-peak bias\n")
pr("| baseline | integrator | single_sym bias | rider minor MdAE | rider MF rel | ctce4 MF rel | doublet_Rs1.0 MF rel | small-peak (<20 sigma) MdAE | all-peak bias |")
pr("|---|---|---|---|---|---|---|---|---|")
for b in ["B0", "B0c", "ALS", "arPLS", "SNIP", "RB"]:
    for integ in ("W2 2% | A1", "A7 joint EMG shared"):
        m = f"P1-{b} | {integ}"
        sm = []
        for sc in SC:
            for r in G[(m, sc, "dirty")]:
                for i in range(len(r["true"])):
                    if 5 * r["noise"] <= r["heights"][i] < 20 * r["noise"] and np.isfinite(r["areas"][i]):
                        sm.append(100 * abs(r["areas"][i] / r["true"][i] - 1))
        allb = np.nanmean([S[(m, sc, "dirty")].get("bias", np.nan) for sc in SC])
        pr(f"| {b} | {integ} | {f(S[(m,'single_sym','dirty')].get('bias'))} | {f(S[(m,'rider','dirty')].get('minor_mdae'))} | {f(S[(m,'rider','dirty')].get('r_md'))} | {f(S[(m,'ctce4','dirty')].get('r_md'))} | {f(S[(m,'doublet_Rs1.0','dirty')].get('r_md'))} | {f(np.median(sm) if sm else np.nan)} | {f(allb)} |")
# by drift type
pr("\n### 4b. W2 2% | A1, median |peak err| % by drift type (dirty, all scenarios)\n")
pr("| baseline | linear | curved | step |")
pr("|---|---|---|---|")
for b in ["raw-line(B4)", "B0", "B0c", "ALS", "arPLS", "SNIP", "RB"]:
    m = "P0 | W2 2% | B4 line | A0" if b.startswith("raw") else f"P1-{b} | W2 2% | A1"
    cells = []
    for dr in ("linear", "curved", "step"):
        rs = [r for sc in SC for r in G[(m, sc, "dirty")] if r["drift"] == dr]
        e, _, _ = peak_errors(rs)
        cells.append(f(np.median(np.abs(e))))
    pr(f"| {b} | " + " | ".join(cells) + " |")

# --- smoothing
pr("\n## 5. Smoothing (after arPLS): median |MF rel err| % and per-peak bias, dirty traces\n")
pr("| prep | W2 2%: MF rel (avg over scen) | W2 2%: peak bias | W2: doublet_Rs0.75 MF rel | valley: MF rel | A7: MF rel | A7: peak bias |")
pr("|---|---|---|---|---|---|---|")
for key in ["arPLS", "arPLS+SG7", "arPLS+SG15", "arPLS+G7", "arPLS+G15"]:
    p = "P1" if key == "arPLS" else "P2"
    w2 = f"{p}-{key} | W2 2% | A1"
    va = f"{p}-{key} | W1 repo valley | line | A0"
    a7 = f"{p}-{key} | A7 joint EMG shared"
    g = lambda m, k: np.nanmean([S[(m, sc, "dirty")].get(k, np.nan) for sc in SC]) if m in methods else np.nan
    pr(f"| {key} | {f(g(w2,'r_md'))} | {f(g(w2,'bias'))} | {f(S[(w2,'doublet_Rs0.75','dirty')].get('r_md'))} | {f(g(va,'r_md'))} | {f(g(a7,'r_md'))} | {f(g(a7,'bias'))} |")

# --- sensitivity
pr("\n## 6. Boundary sensitivity: median (p90) |area change| % when both bounds move 2 scans out / in (fit: window +-2)\n")
pr("| method | clean | dirty | dirty, minor peak only |")
pr("|---|---|---|---|")
SG_ = collections.defaultdict(list)
for s in sens:
    SG_[(s["method"], s["cond"])].append(s)
for m in dict.fromkeys(s["method"] for s in sens):
    cells = []
    for cond, minor in (("clean", False), ("dirty", False), ("dirty", True)):
        d = []
        for s in SG_[(m, cond)]:
            idx = [int(np.argmin(s["true"]))] if minor else range(len(s["true"]))
            for i in idx:
                if s["heights"][i] < 5 * s["noise"] or not (np.isfinite(s["a0"][i]) and s["a0"][i] > 0):
                    continue
                for a in (s["ap"][i], s["am"][i]):
                    if np.isfinite(a):
                        d.append(100 * abs(a / s["a0"][i] - 1))
        cells.append(f"{np.median(d):.2f} ({np.percentile(d, 90):.1f})" if d else "-")
    pr(f"| {m} | " + " | ".join(cells) + " |")

open("tables.md", "w").write("\n".join(OUT))
print("\n".join(OUT[:80]))

# ------------------------------------------------------------------ figures
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
# Fig 1: heatmap of median |MF err| for selected methods (dirty + clean)
fig, axes = plt.subplots(1, 2, figsize=(13, 6.2), sharey=True)
for ax, cond in zip(axes, ("clean", "dirty")):
    M_ = np.array([[S[(m, sc, cond)].get("r_md", S[(m, sc, cond)].get("mdae", np.nan)) for sc in SC] for m in SEL])
    im = ax.imshow(np.log10(np.clip(M_, 0.1, 300)), cmap="Blues", vmin=-1, vmax=np.log10(300), aspect="auto")
    for i in range(M_.shape[0]):
        for j in range(M_.shape[1]):
            v = M_[i, j]
            fr = S[(SEL[i], SC[j], cond)].get("rfail", 0)
            ax.text(j, i, ("-" if not np.isfinite(v) else (f"{v:.0f}" if v >= 10 else f"{v:.1f}")) + (f"\n{fr:.0f}%F" if fr >= 10 else ""),
                    ha="center", va="center", fontsize=7,
                    color="white" if np.isfinite(v) and v > 15 else "#191919")
    ax.set_xticks(range(len(SC)), SC, rotation=40, ha="right")
    ax.set_title(f"{cond} traces", fontsize=10)
axes[0].set_yticks(range(len(SEL)), SEL)
fig.suptitle("Median |error| %: minor-fraction error (singles: area error). SIMULATED traces, "
             f"{R['reps']} replicates/cell. Darker = worse. 'xx%F' = share of traces where the method failed (wrong/no peak) -- error is over the rest.", fontsize=9)
fig.tight_layout()
fig.savefig("fig_heatmap.png", dpi=130)

# Fig 3: baseline study boxplot, small peaks dirty
fig, ax = plt.subplots(figsize=(7, 3.6))
data, labels = [], []
for b in ["raw-line(B4)", "B0", "B0c", "ALS", "arPLS", "SNIP", "RB"]:
    m = "P0 | W2 2% | B4 line | A0" if b.startswith("raw") else f"P1-{b} | W2 2% | A1"
    e = []
    for sc in SC:
        for r in G[(m, sc, "dirty")]:
            for i in range(len(r["true"])):
                if 5 * r["noise"] <= r["heights"][i] < 30 * r["noise"] and np.isfinite(r["areas"][i]):
                    e.append(100 * (r["areas"][i] / r["true"][i] - 1))
    data.append(np.clip(e, -100, 200)); labels.append(b)
ax.boxplot(data, showfliers=False, whis=(10, 90), medianprops=dict(color="#257de0", lw=2))
ax.set_xticks(range(1, len(labels) + 1), labels)
ax.axhline(0, color="#999999", lw=0.8)
ax.set_ylabel("area error % (small peaks, 5-30 sigma)")
ax.set_title("Baseline choice dominates small-peak area (dirty SIMULATED traces, W2 2% bounds)\nbox = IQR, whiskers = 10-90 %", fontsize=9)
fig.tight_layout(); fig.savefig("fig_baselines.png", dpi=130)
print("figures written")
