import sys, json, csv
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import ctce_engine as E
idx96 = json.load(open("t96_index.json")); idxS = json.load(open("sids_index.json"))
rows = [r for r in csv.DictReader(open("second_pair.csv")) if r["label"] == "mut" and r["n_pairs"] == "2"]
for r in rows:
    d = json.loads(r["detail"]); r["d"] = d; r["h2"] = min(d["second"][2], d["second"][3])
rows.sort(key=lambda r: -r["h2"])
seen, pick = set(), []
for r in rows:
    k = (r["group"], r["fragment"], r["well"])
    if k in seen: continue
    seen.add(k); pick.append(r)
    if len(pick) == 16: break
def folder(r):
    ds = idx96[r["fragment"]] if r["study"] == "96T" else idxS[f"{r['group'][4:]}|{r['fragment']}"]
    return next(d for d in ds if d.rstrip("/").endswith(r["run"]))
fig, axs = plt.subplots(4, 4, figsize=(20, 13))
for ax, r in zip(axs.flat, pick):
    T = E.load_run(folder(r)); st = E.prepare_run(T); t = T[r["well"]]
    m = t["m"]; x = np.arange(m - 60, m + 360); H = t["H"]
    prof = np.array([T[w]["prof"] for w in T if "prof" in T[w]])
    ax.fill_between(m + E.OFF, np.percentile(prof, 10, 0), np.percentile(prof, 90, 0), color="#ccc", lw=0)
    ax.plot(x, t["ys"][x] / H, color="k", lw=0.9)
    for key, col in (("first", "#c1121f"), ("second", "#7b2cbf")):
        a, b = r["d"][key][:2]
        for o in (a, b): ax.axvline(m + o, color=col, lw=1.2, alpha=0.7)
    ax.set_ylim(-0.01, 1.1); ax.set_xlim(m - 60, m + 360)
    ax.set_title(f"{r['group']} {r['fragment']} {r['well']} {r['run'][-5:]}  p={float(r['p']):.2f}", fontsize=9)
fig.suptitle("Scorer-called mutants with a second symmetric pair (red = first pair, purple = second); y = fraction of main, full height")
fig.tight_layout(); fig.savefig("/tmp/claude-1000/s/238367381203/scratchpad/second_pairs.png", dpi=70)
for r in pick: print(r["group"], r["fragment"], r["well"], r["run"], r["d"])
