"""Build the review set: most confident disagreements between the engine
(cross-validated, combined model) and the scorers, with one PNG per case.

Writes review/cases.json and review/img/<id>.png
"""
import sys, csv, json, collections, os
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
import gen_engine as GE

OUT = Path("review"); (OUT / "img").mkdir(parents=True, exist_ok=True)
N_EACH, PER_PLATE = 30, 3

rows = list(csv.DictReader(open("all_predictions.csv")))
sidx = json.load(open("sids_index.json")); tidx = GE.unique_runs(json.load(open("t96_index.json")))
t96_fine = {}
exec(open("train_t96.py").read().split("FEAT =")[0], g := {}); t96_lab = g["lab"]

# aggregate per (study, plate, fragment, well): keep the run with the highest p
agg = {}
for r in rows:
    k = (r["study"], r["plate_or_sidsplate"], r["fragment"], r["well"]); p = float(r["p_mutant_cv"])
    if k not in agg or p > agg[k]["p"]:
        agg[k] = dict(study=r["study"], group=r["plate_or_sidsplate"], fragment=r["fragment"], well=r["well"],
                      label=r["label"], p=p, run=r["run"], offsets=r["offsets"], nruns=0)
    agg[k]["nruns"] += 1


def pick(cands, key, reverse):
    out, per = [], collections.Counter()
    for c in sorted(cands, key=key, reverse=reverse):
        pk = (c["study"], c["run"])
        if per[pk] >= PER_PLATE: continue
        per[pk] += 1; out.append(c)
        if len(out) == N_EACH: break
    return out


cases = []
for study in ("96T", "SIDS"):
    A = [a for a in agg.values() if a["study"] == study]
    for c in pick([a for a in A if a["label"] == "wt"], lambda a: a["p"], True): c["kind"] = "false call"; cases.append(c)
    for c in pick([a for a in A if a["label"] == "mut"], lambda a: a["p"], False): c["kind"] = "miss"; cases.append(c)


def run_dir(c):
    if c["study"] == "96T":
        ds = tidx[c["fragment"]]
    else:
        ds = sidx[f"{c['group'][4:]}|{c['fragment']}"]
    for d in ds:
        if Path(d).name == c["run"]: return d
    return ds[0]


plates = collections.defaultdict(list)
for c in cases: plates[run_dir(c)].append(c)
for i, (d, cs) in enumerate(plates.items()):
    T = GE.load_plate(d)
    am = np.median([int(np.argmax(t["ys"])) for t in T.values()])
    for t in T.values():
        t["m"] = GE.main_apex(t["ys"], int(am - 400), int(am + 400)); t["h"] = t["ys"][t["m"]]
    hmed = np.median([t["h"] for t in T.values()])
    X = np.arange(-120, 381)
    prof = {w: np.interp(t["m"] + X, np.arange(len(t["ys"])), t["ys"]) / max(t["h"], 1e-9)
            for w, t in T.items() if t["h"] > 0.1 * hmed}
    P = np.array(list(prof.values())); lo, mid, hi = np.percentile(P, [10, 50, 90], axis=0)
    for c in cs:
        w = c["well"]; t = T.get(w)
        cid = f"{c['study']}-{c['group']}-{c['fragment']}-{w}".replace(" ", "")
        c["id"] = cid
        fig, ax = plt.subplots(2, 1, figsize=(9, 3.8), gridspec_kw=dict(height_ratios=[1, 2]), sharex=True)
        for a in ax:
            a.fill_between(X, lo, hi, color="#b9bec7", alpha=0.55, lw=0, label="plate 10-90%")
            a.plot(X, mid, color="#8a909a", lw=0.8)
        if t is not None and w in prof:
            y = prof[w]
            for a in ax: a.plot(X, y, color="#0b4f8a", lw=1.1)
            for o in (c["offsets"] or "").split():
                o = int(o)
                if -120 <= o <= 380:
                    ax[1].annotate("", xy=(o, min(np.interp(o, X, y) + 0.004, 0.118)), xytext=(o, min(np.interp(o, X, y) + 0.02, 0.135)),
                                   arrowprops=dict(arrowstyle="-|>", color="#c1121f", lw=1.2))
            sat = t["raw"].max() >= GE.SAT if "raw" in t else False
            ax[0].set_title(f"main peak {int(t['h'])} ({100*t['h']/hmed:.0f}% of plate median){'  saturated' if sat else ''}",
                            fontsize=9, loc="right", color="#555")
        ax[0].set_ylim(-0.05, 1.15); ax[1].set_ylim(-0.01, 0.14)
        ax[1].set_xlabel("scans from the main peak"); ax[1].set_ylabel("share of main", fontsize=8); ax[0].set_ylabel("full", fontsize=8)
        for a in ax:
            a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8); a.axvline(0, color="#ccc", lw=0.6, zorder=0)
        fig.tight_layout(pad=0.4)
        fig.savefig(OUT / "img" / f"{cid}.png", dpi=80); plt.close(fig)
    print(f"{i+1}/{len(plates)} {Path(d).name}", flush=True)

for c in cases:
    if c["study"] == "96T":
        c["scorer"] = {"mut": "Mut", "low": "Low mut"}.get(t96_lab.get((c["fragment"], c["well"])), "wild type")
    else:
        c["scorer"] = "mutation (1)" if c["label"] == "mut" else "wild type (blank)"
json.dump([{k: c[k] for k in ("id", "study", "group", "fragment", "well", "run", "kind", "scorer", "p", "nruns", "offsets")}
           for c in cases], open(OUT / "cases.json", "w"), indent=0)
print(len(cases), "cases")
