import sys, csv, collections
sys.path.insert(0, "/tmp/claude-1000/s/238367381203/scratchpad/mp")
import numpy as np
from pathlib import Path
import engine as E
F = "/home/per/Limoncello-scorer/110214_P2F6_96tumorsRun01_and_1_more_peaks_20261215.csv"
marks = collections.defaultdict(list)
for x in csv.DictReader(open(F, encoding="utf-8-sig")):
    if "P2F6" in x["file"]: marks[(Path(x["file"]).parent.name, x["well"])].append((int(x["scan"]), float(x["height_V"])))
# 1 mark = wild type; 3 = wild type + 2 heteroduplexes; 4 = wild type, mutant homoduplex, 2 heteroduplexes.
# Wild type = the tallest mark; heteroduplexes = the last two; homoduplex = the one left over.
role = {}
for k, s in marks.items():
    s = sorted(s); wtp = max(s, key=lambda t: t[1])[0]
    role[k] = dict(wt=wtp, hets=[t[0] for t in s[-2:]] if len(s) >= 3 else [],
                   homo=[t[0] for t in s[:-2] if t[0] != wtp][0] if len(s) == 4 else None)
marks = {k: sorted(t[0] for t in s) for k, s in marks.items()}
ROOT = Path("/run/media/per/NVMe Disk/Chris_96")
runs = ["110214_P2F6_96tumorsRun01", "110214_P2F6_96tumorsRun02"]
wells = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
allres = {}
for run in runs:
    ms = [role[k]["wt"] for k in marks if k[0] == run]
    lo, hi = min(ms) - 250, max(ms) + 250
    tr = {w: E.trace(ROOT / run / f"{w}.rsd") for w in wells if (ROOT / run / f"{w}.rsd").exists()}
    mains = {w: E.find_main(ys, lo, hi) for w, (yc, ys) in tr.items()}
    Hmed = np.median([tr[w][1][mains[w]] for w in tr])
    nop = [w for w in tr if tr[w][1][mains[w]] < 0.10 * Hmed]   # no product: no call
    print(run[-5:], "no product:", nop)
    for w in nop: del tr[w], mains[w]
    wt = [w for w in tr if len(marks.get((run, w), [])) == 1]
    prof = {w: E.profile(tr[w][1], mains[w]) for w in wt}
    env_all = E.envelope(list(prof.values()))
    for w, (yc, ys) in tr.items():
        env = E.envelope([p for k, p in prof.items() if k != w]) if w in prof else env_all
        r = E.detect_env(yc, ys, mains[w], env)
        r.update(E.quantify(yc, r)); allres[(run, w)] = r
conf = collections.Counter(); pos_err = []
for (run, w), s in marks.items():
    s = sorted(s); r = allres[(run, w)]
    truth = "wt" if len(s) == 1 else "mut"; conf[(truth, r["call"])] += 1
    if truth == "mut" and r["call"] == "mut": pos_err += [abs(a - b) for a, b in zip(s[-2:], r["hets"])]
    bad = truth != r["call"] or (r["hets"] and truth == "mut" and max(abs(a - b) for a, b in zip(s[-2:], r["hets"])) > 5)
    if len(s) == 4 and r["call"] == "mut":
        print("  4-peak", run[-5:], w, "wt", role[(run, w)]["wt"], "engine", r["main"], "| homo", role[(run, w)]["homo"], "engine", r["homo_mut"])
    if bad: print("  MISMATCH", run[-5:], w, "marks", s, "engine", r["call"], r["main"], r["hets"])
print("marked wells (wt scored leave-one-out), truth -> engine:", dict(conf))
print("heteroduplex position error: median %.1f, p90 %.1f scans" % (np.median(pos_err), np.percentile(pos_err, 90)))
for run in runs:
    muts = [(w, round(100 * allres[(run, w)]["het_frac"], 1)) for w in wells if (run, w) not in marks and allres.get((run, w), {}).get("call") == "mut"]
    print(run[-5:], "unmarked wells called mutant (het %):", muts)
for run in runs:
    for w in wells: allres.setdefault((run, w), dict(call="no product", het_frac=0.0, p=0.0))
same = [w for w in wells if allres[(runs[0], w)]["call"] == allres[(runs[1], w)]["call"]]
print("same call in both runs:", len(same), "/ 96")
print("differ:", [(w, round(100*allres[(runs[0], w)]["het_frac"],1), round(100*allres[(runs[1], w)]["het_frac"],1)) for w in wells if w not in same])
both = [w for w in wells if allres[(runs[0], w)]["call"] == "mut" == allres[(runs[1], w)]["call"]]
d = [100*(allres[(runs[1], w)]["p"] - allres[(runs[0], w)]["p"]) for w in both]
print("mutant in both: n=%d, mutant allele fraction p Run02-Run01: mean %.2f, SD %.2f pp" % (len(both), np.mean(d), np.std(d)))
import pickle; pickle.dump(allres, open("p2f6_res2.pkl", "wb"))
