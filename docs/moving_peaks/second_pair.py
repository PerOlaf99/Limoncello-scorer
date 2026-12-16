"""Data check: how often does a well show a SECOND symmetric heteroduplex
pair (a second mutant)?  Compared between wells the scorers called mutant
and wild-type wells (chance level).  Pairs: both peaks unusual for the run
(z >= 5) after the main peak, symmetric (sqrt(height ratio x area ratio)
>= 0.6, heights only when squeezed), and not sharing a peak with the first.
"""
import sys, json, math, csv, collections
sys.path.insert(0, "/home/per/Limoncello-scorer")
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import ctce_engine as E
import gen_engine as GE

SYM_MIN = 0.6
SHARE_MAX = 0.10      # a peak in >= 10 % of the run's wells is a plate pattern, not a mutant


def pairs_of(after):
    out = []
    for i1 in range(len(after)):
        for i2 in range(i1 + 1, len(after)):
            a, b = sorted((after[i1], after[i2]))
            hr = min(a[2], b[2]) / max(a[2], b[2]); ar = min(a[4], b[4]) / max(a[4], b[4], 1e-9)
            squeezed = (b[0] - a[0]) < 2.5 * (a[5] + b[5]) / 2
            sym = hr if squeezed else math.sqrt(hr * ar)
            out.append((min(a[2], b[2]) * sym, sym, a, b))
    return sorted(out, key=lambda x: -x[0])


def run_pairs(folder):
    try:
        T = E.load_run(folder)
        if len(T) < 24: return {}
        st = E.prepare_run(T)
        res = {}
        S = {}
        for w, t in T.items():
            f, sig = E.well_features(w, t, st)
            if not f.get("no_product"): S[w] = sig
        n = len(S)
        def share(o):
            return sum(any(abs(o - x[0]) <= max(4, 0.04 * abs(o)) for x in sg) for sg in S.values()) / n
        for w, sig in S.items():
            after = [s for s in sig if s[0] > 0 and share(s[0]) < SHARE_MAX]
            P = [p for p in pairs_of(after) if p[1] >= SYM_MIN]
            if not P: res[w] = (0, None); continue
            first = P[0]; used = {first[2][0], first[3][0]}
            second = next((p for p in P[1:] if p[2][0] not in used and p[3][0] not in used), None)
            res[w] = (2 if second else 1, dict(
                first=(first[2][0], first[3][0], round(first[2][2], 4), round(first[3][2], 4)),
                second=None if not second else (second[2][0], second[3][0], round(second[2][2], 4), round(second[3][2], 4)),
                n_after=len(after)))
        return res
    except Exception as e:
        print("ERR", folder, e, file=sys.stderr); return {}


if __name__ == "__main__":
    jobs = []
    for f, ds in GE.unique_runs(json.load(open("t96_index.json"))).items():
        for d in ds: jobs.append(("96T", "96T", f, d))
    for key, dirs in json.load(open("sids_index.json")).items():
        k, f = key.split("|"); seen = {}
        for d in dirs: seen.setdefault(Path(d).name, d)
        for d in seen.values(): jobs.append(("SIDS", "SIDS" + k, f, d))
    lab = {}
    for r in csv.DictReader(open("all_predictions.csv")):
        lab[(r["plate_or_sidsplate"], r["fragment"], r["run"], r["well"])] = (r["label"], float(r["p_mutant_cv"]))
    print(len(jobs), "runs", flush=True)
    rows = []
    with ProcessPoolExecutor(5) as ex:
        for (st, grp, f, d), res in zip(jobs, ex.map(run_pairs, [j[3] for j in jobs], chunksize=2)):
            for w, (n, det) in res.items():
                l = lab.get((grp, f, Path(d).name, w))
                if l is None: continue
                rows.append(dict(study=st, group=grp, fragment=f, run=Path(d).name, well=w, label=l[0], p=l[1], n_pairs=n,
                                 detail=json.dumps(det)))
    with open("second_pair.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    print(len(rows), "labelled wells")
    for st in ("96T", "SIDS"):
        for l in ("mut", "wt"):
            R = [r for r in rows if r["study"] == st and r["label"] == l]
            c = collections.Counter(r["n_pairs"] for r in R)
            print(f"{st:4s} {l:3s}: {len(R):6d} well-runs   one pair {100*c[1]/len(R):5.1f} %   two pairs {100*c[2]/len(R):5.2f} %")
        R = [r for r in rows if r["study"] == st and r["label"] == "mut" and r["n_pairs"] >= 1]
        c2 = sum(r["n_pairs"] == 2 for r in R)
        W = [r for r in rows if r["study"] == st and r["label"] == "wt" and r["n_pairs"] >= 1]
        print(f"     of wells WITH a first pair: mutants {100*c2/len(R):.1f} % have a second; wild type {100*sum(r['n_pairs']==2 for r in W)/len(W):.1f} %")
