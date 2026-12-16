import csv, sys, collections
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
from pathlib import Path
import analyzer_core as ac
from genotyping import PeakPicker
F = "/home/per/Limoncello-scorer/110214_P2F6_96tumorsRun01_and_1_more_peaks_20261215.csv"
rows = list(csv.DictReader(open(F, encoding="utf-8-sig")))
docs, pks, corr = {}, {}, {}
def get(f, ch):
    if f not in docs:
        d = ac.load_trace(Path(f)); docs[f] = d
        pks[f] = PeakPicker(d, Path(f))
    k = (f, ch)
    if k not in corr:
        y = np.asarray(docs[f].acgt[:, ch], float)
        corr[k] = (y, y - ac.background_baseline(y, 101))
    return pks[f], corr[k]
def fw_bounds(yc, p):
    h = yc[p] / 2; l = r = p
    while l > 0 and yc[l] > h: l -= 1
    while r < len(yc) - 1 and yc[r] > h: r += 1
    return r - l
res = []
for x in rows:
    ch = int(x["channel"]) - 1; f = x["file"]; p = int(x["scan"])
    pk, (y, yc) = get(f, ch)
    w = np.arange(max(0, p - 3), min(len(y), p + 4))
    v = pk._numeric_peak(y, w, ch)
    if v is None: continue
    L, R = v["left"], v["right"]
    fw = fw_bounds(yc, p)
    res.append(dict(run=Path(f).parent.name, well=x["well"], scan=p, stored=float(x["area_Vscan"]),
                    valley=v["area"], L=L, R=R, on=int(x["start_scan"]), en=int(x["end_scan"]), fw=fw,
                    b0_valley=yc[L:R + 1].sum(),
                    b0_fwhm=yc[max(0, p - fw):p + fw + 1].sum(),
                    b0_d2=yc[int(x["start_scan"]):int(x["end_scan"]) + 1].sum()))
print("picks re-found:", len(res), "of", len(rows))
ok = [r for r in res if abs(r["valley"] - r["stored"]) / r["stored"] < 0.02]
print("stored = raw valley-to-valley with straight line:", len(ok), "of", len(res))
print("valley span / FWHM: median %.1f, p90 %.1f;  d2 span / FWHM: median %.1f" % (
    np.median([(r['R']-r['L'])/max(r['fw'],1) for r in res]), np.percentile([(r['R']-r['L'])/max(r['fw'],1) for r in res],90),
    np.median([(r['en']-r['on'])/max(r['fw'],1) for r in res])))
for k in ("b0_valley", "b0_fwhm", "b0_d2"):
    q = [r[k] / r["stored"] for r in res]
    print(f"{k:10}/stored  median {np.median(q):.2f}  p10 {np.percentile(q,10):.2f}  p90 {np.percentile(q,90):.2f}")
# MF per well in P2F6 mutants (minor peaks / total)
print("\nP2F6 mutant wells: minor fraction (small peaks / all), stored vs B0 apex±1FWHM vs B0 valley")
g = collections.defaultdict(list)
for r in res:
    if "P2F6" in r["run"]: g[(r["run"][-5:], r["well"])].append(r)
diffs = collections.defaultdict(list)
for (run, w), v in sorted(g.items(), key=lambda t: (t[0][1], t[0][0])):
    if len(v) != 3: continue
    v = sorted(v, key=lambda r: r["scan"])
    def mf(k): return 100 * (v[1][k] + v[2][k]) / sum(r[k] for r in v)
    a, b, c = mf("stored"), mf("b0_fwhm"), mf("b0_valley")
    diffs["fwhm"].append(b - a); diffs["valley"].append(c - a)
    print(f"  {run} {w}: stored {a:5.1f} %   B0 FWHM {b:5.1f} %   B0 valley {c:5.1f} %")
for k, d in diffs.items(): print(k, "minus stored: median %.2f pp, range %.2f..%.2f" % (np.median(d), min(d), max(d)))
# replicate agreement Run01 vs Run02 for each method
print("\nRun01 vs Run02, same well (12 mutant wells): mean |difference| in minor fraction")
for k in ("stored", "b0_fwhm", "b0_valley"):
    dd = []
    for w in {w for (_, w) in g}:
        a, b = g.get(("Run01", w)), g.get(("Run02", w))
        if a and b and len(a) == len(b) == 3:
            m = [100 * sum(sorted(v, key=lambda r: r['scan'])[i][k] for i in (1, 2)) / sum(r[k] for r in v) for v in (a, b)]
            dd.append(abs(m[0] - m[1]))
    print(f"  {k:10} {np.mean(dd):.2f} pp  (n={len(dd)})")
