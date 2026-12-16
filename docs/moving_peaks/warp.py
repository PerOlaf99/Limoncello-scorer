"""Plate stretch from whole-profile warping: for each well, the factor s that
best correlates Run01's profile (offsets x s) with Run02's, from +lo to +hi scans."""
import sys, numpy as np, moving as M
def best_s(p1, p2, lo=40, hi=330, grid=np.exp(np.linspace(np.log(0.4), np.log(2.5), 300))):
    O = M.OFF; x2 = np.arange(lo, hi); y2 = np.interp(x2, O, p2)
    y2 = y2 - y2.mean()
    cc = []
    for s in grid:
        y1 = np.interp(x2 / s, O, p1); y1 = y1 - y1.mean()
        cc.append(float((y1 * y2).sum() / (np.linalg.norm(y1) * np.linalg.norm(y2) + 1e-12)))
    k = int(np.argmax(cc)); return grid[k], cc[k]
if __name__ == "__main__":
    R1, R2 = M.Run(sys.argv[1]), M.Run(sys.argv[2])
    out = {w: best_s(R1.res[w], R2.res[w]) for w in R1.prof if w in R2.prof}
    s = np.array([v[0] for v in out.values()]); c = np.array([v[1] for v in out.values()])
    good = c > 0.5
    print(R1.name, "->", R2.name)
    print("  per-well best stretch: median %.3f (IQR %.3f-%.3f), wells with corr>0.5: %d/%d" % (
        np.median(s[good]), *np.percentile(s[good], [25, 75]), good.sum(), len(s)))
    med = np.median(s[good])
    odd = sorted(((w, v) for w, v in out.items() if v[1] > 0.5 and abs(np.log(v[0] / med)) > 0.2), key=lambda t: t[0])
    print("  wells whose whole pattern stretches differently (>20%):", [(w, round(v[0], 2)) for w, v in odd])
