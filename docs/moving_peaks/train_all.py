"""General engine: train/test across two independently scored studies.

96T  : Christian's MutScan96Tumors (1 Mut, 2 Low mut, 3 no PCR, blank wt)
SIDS : SIDS_mtDNA_mutations_291018 (1 mutation, 1? uncertain, x bad/no
       product, blank wt; fragment columns with a quality note in row 1 are
       'unreliable': their wt wells are not used)

A well's call is aggregated over all runs of that plate x fragment (max).
"""
import sys, csv, json, collections
sys.path.insert(0, "/tmp/claude-1000/s/238367381203/scratchpad")
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold

FEAT = ["main_rel", "H_rel", "sat", "n_sig", "zmax_before", "zmax_after", "hmax_before", "hmax_after",
        "extra_frac", "pair_ratio_off", "pair_ratio_h", "pair_min_h", "shape_dev",
        "share_min", "share_mean", "plate_sig_rate",
        # heteroduplex symmetry (Per): equal area, and equal height unless one
        # sits on something or the two are squeezed together
        "sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed", "sym_gap_w", "sym_off_ratio"]


def add_share(rows):
    by = collections.defaultdict(list)
    for r in rows: by[r["plate"]].append(r)
    for R in by.values():
        offs = [[int(o) for o in (r.get("offsets") or "").split()] for r in R]; n = len(R)
        rate = sum(1 for x in offs if x) / n
        for r, os_ in zip(R, offs):
            sh = [sum(1 for o2 in offs if any(abs(o - x) <= max(4, 0.04 * abs(o)) for x in o2)) / n for o in os_]
            r["share_min"] = min(sh) if sh else 0.0
            r["share_mean"] = float(np.mean(sh)) if sh else 0.0
            r["plate_sig_rate"] = rate


def load_96t():
    exec(open("train_t96.py").read().split("FEAT =")[0], g := {})
    lab = g["lab"]
    rows = list(csv.DictReader(open("t96_features.csv"))); add_share(rows)
    out = []
    for r in rows:
        l = lab.get((r["fragment"], r["well"]), "missing")
        l = {"wt": "wt", "mut": "mut", "low": "mut", "nopcr": "bad"}.get(l, "skip")
        r["y"] = l; r["key"] = ("96T", r["fragment"], r["well"]); r["study"] = "96T"; r["fine"] = "low" if lab.get((r["fragment"], r["well"])) == "low" else ""
        out.append(r)
    return out


BAD_COL = {"P2F11", "P3F7", "P3F11", "P3F21", "P4F10", "P4F13", "P4F15", "P4F21", "P4F22", "P4F23", "P4F24",
           "P4F25", "P5F6", "P5F8", "P5F10", "P5F13", "P5F17", "P5F18", "P6F4", "P6F7", "P7F10", "P7F17"}
BAD_COL_PLATE = {("3", "P5F22"), ("3", "P5F23"), ("3", "P6F2"), ("4", "P8F1")}


def load_sids():
    lab = json.load(open("sids_labels.json"))
    rows = list(csv.DictReader(open("sids_features.csv"))); add_share(rows)
    out = []
    for r in rows:
        v = lab.get(f"{r['sids_plate']}|{r['fragment']}|{r['well']}")
        if v is None: l = "skip"
        elif v == "1": l = "mut"
        elif v == "": l = "wt"
        elif v.lower().startswith("x") or v == "`x": l = "bad"
        elif v == "1?": l = "unsure"
        else: l = "skip"
        unreliable = r["fragment"] in BAD_COL or (r["sids_plate"], r["fragment"]) in BAD_COL_PLATE
        if unreliable and l == "wt": l = "skip"
        r["y"] = l; r["key"] = ("SIDS" + r["sids_plate"], r["fragment"], r["well"]); r["study"] = "SIDS"; r["fine"] = ""
        out.append(r)
    return out


def xy(rows):
    X = np.array([[float(r.get(k) or 0) for k in FEAT] for r in rows]); y = np.array([r["y"] == "mut" for r in rows], int)
    return X, y


def model():
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, class_weight="balanced")


def score(rows, prob, title):
    agg = {}
    for r, p in zip(rows, prob):
        k = r["key"]
        if k not in agg or p > agg[k][1]: agg[k] = (r["y"], p, r["fine"])
    y = np.array([v[0] == "mut" for v in agg.values()]); p = np.array([v[1] for v in agg.values()])
    print(f"  {title}: {len(y)} wells, {y.sum()} mutants")
    for thr in (0.5, 0.7, 0.9):
        c = p >= thr; TP = (c & y).sum(); FP = (c & ~y).sum()
        print(f"    thr {thr}: found {TP/y.sum():.2f} of mutants, precision {TP/max(c.sum(),1):.2f}, "
              f"false calls {FP} ({100*FP/(~y).sum():.1f}% of wt)")
    return agg


if __name__ == "__main__":
    T = load_96t(); S = load_sids()
    print("96T labels:", collections.Counter(r["y"] for r in T)); print("SIDS labels:", collections.Counter(r["y"] for r in S))
    use = lambda R: [r for r in R if r["y"] in ("wt", "mut") and r["no_product"] == "0"]
    Tt, St = use(T), use(S)
    # bad / no product: how well does the no-product rule match?
    for name, R in (("96T", T), ("SIDS", S)):
        c = collections.Counter((r["y"], r["no_product"]) for r in R if r["y"] in ("wt", "mut", "bad"))
        print(f"{name} no-product rule: flags {c[('bad','1')]} of {c[('bad','1')]+c[('bad','0')]} 'bad' wells; "
              f"flags {c[('wt','1')]+c[('mut','1')]} wt/mut wells")
    print("\n(a) train 96T -> test SIDS")
    Xa, ya = xy(Tt); Xb, yb = xy(St)
    m = model().fit(Xa, ya); pS = m.predict_proba(Xb)[:, 1]; score(St, pS, "SIDS")
    print("\n(b) train SIDS -> test 96T")
    m = model().fit(Xb, yb); pT = m.predict_proba(Xa)[:, 1]; score(Tt, pT, "96T")
    print("\n(c) both, 5-fold grouped by fragment")
    A = Tt + St; X, y = xy(A); g = np.array([r["fragment"] for r in A]); prob = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, g):
        prob[te] = model().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    score([r for r in A if r["study"] == "96T"], prob[[r["study"] == "96T" for r in A]], "96T part")
    score([r for r in A if r["study"] == "SIDS"], prob[[r["study"] == "SIDS" for r in A]], "SIDS part")
    # SIDS '1?' wells: what does the combined model say?
    U = [r for r in S if r["y"] == "unsure" and r["no_product"] == "0"]
    mfull = model().fit(X, y); pu = mfull.predict_proba(xy(U)[0])[:, 1] if U else []
    if U:
        agg = {}
        for r, p in zip(U, pu): agg[r["key"]] = max(agg.get(r["key"], 0), p)
        v = np.array(list(agg.values()))
        print(f"\nSIDS '1?' wells ({len(v)}): engine p>=0.5 for {np.mean(v>=0.5):.2f}, p>=0.9 for {np.mean(v>=0.9):.2f}")
    with open("all_predictions.csv", "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["study", "plate_or_sidsplate", "fragment", "run", "well", "label", "p_mutant_cv", "offsets"])
        for r, p in zip(A, prob): wr.writerow([r["study"], r["key"][0], r["fragment"], r["plate"], r["well"], r["y"], round(float(p), 3), r["offsets"]])
