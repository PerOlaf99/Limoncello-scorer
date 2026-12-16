import sys, csv, collections, pickle
sys.path.insert(0, "/tmp/claude-1000/s/238367381203/scratchpad/mp")
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
import engine as E
F = "/home/per/Limoncello-scorer/110214_P2F6_96tumorsRun01_and_1_more_peaks_20261215.csv"
marks = collections.defaultdict(list)
for x in csv.DictReader(open(F, encoding="utf-8-sig")):
    if "P2F6" in x["file"]: marks[(Path(x["file"]).parent.name, x["well"])].append(int(x["scan"]))
ROOT = Path("/run/media/per/NVMe Disk/Chris_96")
fig, axs = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
for ax, run in zip(axs, ["110214_P2F6_96tumorsRun01", "110214_P2F6_96tumorsRun02"]):
    for (r, w), s in marks.items():
        if r != run: continue
        s = sorted(s); main = s[1] if len(s) == 4 else s[0]
        yc, ys = E.trace(ROOT / run / f"{w}.rsd")
        x = np.arange(-80, 300); seg = ys[main - 80:main + 300] / ys[main]
        kind = "wt" if len(s) == 1 else ("strong" if len(s) == 4 else "mut")
        col = {"wt": "#1f77b4", "mut": "#d62728", "strong": "#2ca02c"}[kind]
        ax.plot(x, 100 * seg, color=col, lw=0.8, alpha=0.6)
        for q in s: ax.plot(q - main, 100 * ys[q] / ys[main], "o", ms=3, color=col)
    ax.set_ylim(-1, 12); ax.set_title(f"{run}: blue wt, red mutant, green strong mutant (aligned on main, % of main height)")
    ax.grid(alpha=0.3)
axs[1].set_xlabel("scans from main peak")
plt.tight_layout(); plt.savefig("/tmp/claude-1000/s/238367381203/scratchpad/mp/aligned.png", dpi=90)
