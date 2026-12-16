"""Train/test the general engine on Christian's MutScan96Tumors scores.

Labels: 1 = Mut, 2 = Low mut, 3 = no PCR, blank = wild type; other codes
are left out.  Cross-validation groups by FRAGMENT (5 folds), so every
fragment is scored by a model that never saw that fragment.
"""
import sys, csv, collections
sys.path.insert(0, "/tmp/claude-1000/s/238367381203/scratchpad")
import numpy as np
from xlsx_grid import grid
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import confusion_matrix

G = grid("/run/media/per/SIDS/Chris/MutScan96Tumors.xlsx")["Raw Data"]
hdr = {c: G[(1, c)] for c in range(3, 99) if (1, c) in G}
def num(x):
    try: return int(float(x))
    except Exception: return None
lab = {}
for r in range(2, 213):
    P, F = num(G.get((r, 1))), num(G.get((r, 2)))
    if not P or not F: continue
    for c, h in hdr.items():
        w = f"{h[0]}{int(h[1:]):02d}"
        v = G.get((r, c))
        code = {None: "wt", "1": "mut", "2": "low", "3": "nopcr"}.get(v.strip() if isinstance(v, str) else v, "other")
        lab[(f"P{P}F{F}", w)] = code

FEAT = ["main_rel", "H_rel", "sat", "n_sig", "zmax_before", "zmax_after", "hmax_before", "hmax_after",
        "extra_frac", "pair_ratio_off", "pair_ratio_h", "pair_min_h", "shape_dev",
        "share_min", "share_mean", "plate_sig_rate"]
rows = list(csv.DictReader(open("t96_features.csv")))
# how common is each well's peak pattern on its plate?  A peak shared by many
# wells is a shared variant / plate artefact, not a somatic mutation.
by_plate = collections.defaultdict(list)
for r in rows: by_plate[r["plate"]].append(r)
for pl, R in by_plate.items():
    offs = [[int(o) for o in (r.get("offsets") or "").split()] for r in R]
    n = len(R)
    for r, os_ in zip(R, offs):
        shares = []
        for o in os_:
            k = sum(1 for other in offs if any(abs(o - x) <= max(4, 0.04 * abs(o)) for x in other))
            shares.append(k / n)
        r["share_min"] = min(shares) if shares else 0.0     # the rarest of its peaks
        r["share_mean"] = float(np.mean(shares)) if shares else 0.0
        r["plate_sig_rate"] = sum(1 for x in offs if x) / n  # how noisy the plate is
for r in rows: r["label"] = lab.get((r["fragment"], r["well"]), "missing")
print("labels on the traces:", collections.Counter(r["label"] for r in rows))

# --- 1. no PCR: rule ---------------------------------------------------------
cm = collections.Counter((r["label"], r["no_product"]) for r in rows if r["label"] in ("wt", "mut", "low", "nopcr"))
tp = cm[("nopcr", "1")]; fn = cm[("nopcr", "0")]; fp = sum(cm[(l, "1")] for l in ("wt", "mut", "low"))
print(f"\nNO PCR rule (main < 10% of plate median): found {tp}/{tp+fn} of Christian's no-PCR wells; "
      f"{fp} wells Christian scored (wt/mut/low) flagged as no product")
print("   of those:", {l: cm[(l, '1')] for l in ('wt', 'mut', 'low')})

# --- 2. mutant (mut+low) vs wild type -------------------------------------
D = [r for r in rows if r["label"] in ("wt", "mut", "low") and r["no_product"] == "0"]
X = np.array([[float(r[k] or 0) for k in FEAT] for r in D])
y = np.array([r["label"] != "wt" for r in D], int)
g = np.array([r["fragment"] for r in D])
print(f"\nmutant vs wild type: {len(D)} wells, {y.sum()} mutant ({collections.Counter(r['label'] for r in D)})")
models = {"gradient boosting": lambda: HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, class_weight="balanced"),
          "logistic regression": lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))}
gkf = GroupKFold(n_splits=5)
for name, mk in models.items():
    prob = np.zeros(len(y))
    for tr, te in gkf.split(X, y, g):
        m = mk().fit(X[tr], y[tr]); prob[te] = m.predict_proba(X[te])[:, 1]
    print(f"  {name}:")
    for thr in (0.5, 0.7, 0.9):
        p = prob >= thr
        TP = int((p & (y == 1)).sum()); FP = int((p & (y == 0)).sum()); FN = int((~p & (y == 1)).sum())
        rec_mut = np.mean(p[[r['label'] == 'mut' for r in D]]); rec_low = np.mean(p[[r['label'] == 'low' for r in D]])
        print(f"    threshold {thr}: recall {TP/(TP+FN):.2f} (Mut {rec_mut:.2f}, Low {rec_low:.2f}), "
              f"precision {TP/max(TP+FP,1):.2f}, false calls {FP} of {int((y==0).sum())} wt wells ({100*FP/(y==0).sum():.1f}%)")
    if name == "gradient boosting":
        gb_prob = prob
# per-fragment view, and save predictions
with open("t96_predictions.csv", "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["fragment", "plate", "well", "christian", "p_mutant", "extra_frac", "offsets"])
    for r, p in zip(D, gb_prob): wr.writerow([r["fragment"], r["plate"], r["well"], r["label"], round(float(p), 3), r["extra_frac"], r["offsets"]])

# --- 3. Mut vs Low among Christian's mutants: does extra_frac separate them? ----
M = [r for r in D if r["label"] in ("mut", "low")]
ef = {l: np.array([float(r["extra_frac"] or 0) for r in M if r["label"] == l]) for l in ("mut", "low")}
print(f"\nMut vs Low by extra area fraction: Mut median {100*np.median(ef['mut']):.1f}% (IQR {100*np.percentile(ef['mut'],25):.1f}-{100*np.percentile(ef['mut'],75):.1f}), "
      f"Low median {100*np.median(ef['low']):.1f}% (IQR {100*np.percentile(ef['low'],25):.1f}-{100*np.percentile(ef['low'],75):.1f})")
best = max(((t, np.mean(ef['mut'] >= t) + np.mean(ef['low'] < t)) for t in np.linspace(0.005, 0.3, 120)), key=lambda x: x[1])
print(f"  best single cut {100*best[0]:.1f}%: balanced accuracy {best[1]/2:.2f}")

# feature importance (permutation, on one fit)
from sklearn.inspection import permutation_importance
m = models["gradient boosting"]().fit(X, y)
pi = permutation_importance(m, X, y, n_repeats=5, random_state=0, scoring="balanced_accuracy")
print("\nfeature importance:", sorted(((FEAT[i], round(v, 3)) for i, v in enumerate(pi.importances_mean)), key=lambda t: -t[1]))
