"""Does smoothing conserve peak area?  Noise-free peaks, every repo smoother.
Area over the whole support, area inside the unsmoothed peak's fixed 1% bounds,
and apex height, relative to the unsmoothed peak."""
import numpy as np, warnings
warnings.simplefilter("ignore")
import methods as M
x = np.arange(400.0)
rows = []
for sig in (1.5, 2.5, 4.0):
    for tr in (0.0, 1.0):
        f = M.emg(x, 1000.0, 200, sig, max(tr * sig, 0.01)) if tr else M.gauss(x, 1000.0, 200, sig)
        a = np.flatnonzero(f > 0.01 * f.max()); lo, hi = a[0], a[-1]
        for kind in ("SG", "G", "MA", "Med"):
            for w in (7, 15, 31):
                g = M.smooth(f, kind, w)
                rows.append((sig, tr, kind, w, 100 * (g.sum() / f.sum() - 1),
                             100 * (g[lo:hi + 1].sum() / f[lo:hi + 1].sum() - 1),
                             100 * (g.max() / f.max() - 1)))
with open("smooth_study.txt", "w") as fh:
    fh.write("sigma tau/sig smoother win | dArea total % | dArea in fixed 1% bounds % | dHeight %\n")
    for r in rows:
        fh.write(f"{r[0]:4.1f} {r[1]:3.1f} {r[2]:4s} {r[3]:3d} | {r[4]:7.2f} | {r[5]:7.2f} | {r[6]:7.2f}\n")
print(open("smooth_study.txt").read())
