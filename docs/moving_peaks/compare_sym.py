import numpy as np, train_all as TA
from sklearn.model_selection import GroupKFold
SYM = ["sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed", "sym_gap_w", "sym_off_ratio"]
BASE = list(TA.FEAT)
T = TA.load_96t(); S = TA.load_sids()
use = lambda R: [r for r in R if r["y"] in ("wt", "mut") and r["no_product"] == "0"]
Tt, St = use(T), use(S)
def X_(R, F): return np.array([[float(r.get(k) or 0) for k in F] for r in R]), np.array([r["y"] == "mut" for r in R], int)
def agg(R, p):
    a = {}
    for r, q in zip(R, p):
        if r["key"] not in a or q > a[r["key"]][1]: a[r["key"]] = (r["y"] == "mut", q)
    return np.array([v[0] for v in a.values()]), np.array([v[1] for v in a.values()])
def at_fp(y, p):
    return "  ".join(f"{100*fp:.0f}% FP: {100*np.mean(p[y] > np.quantile(p[~y], 1-fp)):.0f}%" for fp in (0.01, 0.02, 0.05))
for name, F in (("without symmetry", BASE), ("with symmetry", BASE + SYM)):
    print(name)
    Xa, ya = X_(Tt, F); Xb, yb = X_(St, F)
    g = np.array([r["fragment"] for r in Tt]); pr = np.zeros(len(ya))
    for tr, te in GroupKFold(5).split(Xa, ya, g): pr[te] = TA.model().fit(Xa[tr], ya[tr]).predict_proba(Xa[te])[:, 1]
    print("  96T within (by fragment):", at_fp(*agg(Tt, pr)))
    print("  96T -> SIDS            :", at_fp(*agg(St, TA.model().fit(Xa, ya).predict_proba(Xb)[:, 1])))
# how symmetric are Christian's mutants by the new measure?
for l in ("mut", "wt"):
    v = [r for r in Tt if r["y"] == l and float(r["sym_min_h"] or 0) > 0]
    hr = np.array([float(r["sym_hr"]) for r in v]); ar = np.array([float(r["sym_ar"]) for r in v]); sq = np.array([float(r["sym_squeezed"]) for r in v])
    print(f"96T {l}: best pair height ratio median {np.median(hr):.2f}, area ratio median {np.median(ar):.2f}, squeezed {100*sq.mean():.0f}%")
