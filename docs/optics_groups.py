"""Group runs by their measured optics and write models/optics_groups.json.

Input: the CSV of docs/optics_fingerprint_survey.py.  Features are FAM's
PMT-independent ratios -- log10(Ch3/Ch1) (both PMT 1) and log10(Ch4/Ch2)
(both PMT 2) -- clustered (DBSCAN) separately per laser mode, because a
blue-only run and a green-and-blue run with the same filters do not look
alike.  Runs whose green laser was left off are their own group.  Groups have
no names: nobody recorded the physical filters, so the operator names them
when he recognises one (the card offers it).

    python docs/optics_groups.py fingerprints.csv models/optics_groups.json
"""
import collections
import csv
import json
import re
import sys

import numpy as np
from sklearn.cluster import DBSCAN

EPS, MIN = 0.05, 8
src, out = sys.argv[1], sys.argv[2]
rows = [r for r in csv.DictReader(open(src)) if r.get("2>1") not in ("", "None", None)]


def g(r, k):
    return float(r[k])


def laser_class(r):
    las = (r.get("laser") or "").lower()
    if "green" in las:
        return "green-off" if g(r, "2>3") < 0.001 and g(r, "2>4") < 0.001 else "green+blue"
    return "blue" if las else "unknown"


def year(name):
    m = re.match(r"(\d{2})(\d{2})(\d{2})", name)
    return f"20{m.group(3)}" if m and 1 <= int(m.group(2)) <= 12 else ""


groups, gid = [], 0
for cls in ("blue", "green+blue", "green-off", "unknown"):
    sub = [r for r in rows if laser_class(r) == cls]
    if not sub:
        continue
    if cls == "green-off":
        labels = np.zeros(len(sub), int)
        X = np.zeros((len(sub), 2))
    else:
        sub = [r for r in sub if min(g(r, "2>1"), g(r, "2>3"), g(r, "2>4")) >= 0.0005]
        X = np.array([[np.log10(g(r, "2>3") / g(r, "2>1")), np.log10(g(r, "2>4"))] for r in sub])
        labels = DBSCAN(eps=EPS, min_samples=MIN).fit_predict(X) if len(sub) >= MIN else -np.ones(len(sub), int)
    for lab in sorted(set(labels) - {-1}):
        idx = np.where(labels == lab)[0]
        mem = [sub[i] for i in idx]
        gid += 1
        yrs = collections.Counter(year(r["run"]) for r in mem if year(r["run"]))
        groups.append(dict(
            id=gid, name="", laser=cls, n_runs=len(mem),
            centroid=[round(float(v), 3) for v in np.median(X[idx], 0)],
            spread=[round(float(v), 3) for v in np.maximum(X[idx].std(0), 0.02)],
            fam={k: round(float(np.median([g(r, k) for r in mem])), 4) for k in ("2>1", "2>3", "2>4")},
            stated=collections.Counter(r.get("chem", "") for r in mem).most_common(3),
            years=sorted(yrs.items()),
            folders=[f for f, _ in collections.Counter(
                r["folder"].replace("/run/media/per/NVMe Disk/", "") for r in mem).most_common(4)],
            examples=[r["run"] for r in mem[:: max(1, len(mem) // 5)][:5]]))
json.dump(dict(features=["log10 FAM Ch3/Ch1", "log10 FAM Ch4/Ch2"], eps=EPS, groups=groups),
          open(out, "w"), indent=1)
print(len(groups), "groups;", sum(g_["n_runs"] for g_ in groups), "runs grouped of", len(rows))
for g_ in groups:
    print(f'{g_["id"]:3d} {g_["laser"]:10s} {g_["n_runs"]:5d} FAM {g_["fam"]} {g_["stated"][:1]} {g_["years"][:6]}')
