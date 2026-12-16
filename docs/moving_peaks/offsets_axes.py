"""Per's marked peaks on 110214_P2F6: predict each peak's Run02 offset from the
main peak out of its Run01 offset with ONE plate-wide stretch; compare the
prediction error in scan units vs charge units vs front-relative units."""
import sys; sys.path.insert(0, "/home/per/Limoncello-scorer"); sys.path.insert(0, ".")
import numpy as np, front as FR, csv, collections
from pathlib import Path
root = Path("/run/media/per/NVMe Disk/Chris_96")
marks = collections.defaultdict(list)
for r in csv.DictReader(open("/home/per/Limoncello-scorer/110214_P2F6_96tumorsRun01_and_1_more_peaks_20261215.csv", encoding="utf-8-sig")):
    if "P2F6" in r["file"]: marks[(Path(r["file"]).parent.name, r["well"])].append((int(r["scan"]), float(r["height_V"])))
wells = sorted({w for (_, w) in marks})
ax = {}
for n in "12":
    for w in wells:
        ax[(n, w)] = FR.axes(root / f"110214_P2F6_96tumorsRun0{n}" / f"{w}.rsd")
pairs = []   # (well, run1 peak scan, run1 main, run2 peak, run2 main)
for w in wells:
    a = sorted(marks.get((f"110214_P2F6_96tumorsRun01", w), [])); b = sorted(marks.get((f"110214_P2F6_96tumorsRun02", w), []))
    if len(a) != len(b) or len(a) < 3: continue
    ma = max(a, key=lambda t: t[1])[0]; mb = max(b, key=lambda t: t[1])[0]
    for (pa, _), (pb, _) in zip(a, b):
        if pa == ma: continue
        pairs.append((w, pa, ma, pb, mb))
defs = {"scan": lambda n, w, x: float(x),
        "charge Q": lambda n, w, x: ax[(n, w)][1][x],
        "Q / Q(front)": lambda n, w, x: ax[(n, w)][1][x] / ax[(n, w)][1][ax[(n, w)][2]],
        "scan / front": lambda n, w, x: x / ax[(n, w)][2]}
for name, fn in defs.items():
    o1 = np.array([fn("1", w, pa) - fn("1", w, ma) for w, pa, ma, pb, mb in pairs])
    o2 = np.array([fn("2", w, pb) - fn("2", w, mb) for w, pa, ma, pb, mb in pairs])
    s = np.median(o2 / o1); rel = o2 / (s * o1) - 1
    dw = {}
    for (w, *_), r in zip(pairs, rel): dw.setdefault(w, []).append(r)
    print(f"{name:13s} stretch {s:.3f}; per-peak deviation from plate stretch: SD {100*np.std(rel):.1f}%, "
          f"p90 |dev| {100*np.percentile(np.abs(rel), 90):.1f}%;  D04 extra peak: {100*dw['D04'][1 if False else 0]:+.0f}%")
