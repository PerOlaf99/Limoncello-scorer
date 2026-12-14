"""Load the 4 runs, baseline (B0, SNIP), smooth, and compute the trace-intrinsic anchors.
-> prep.pkl   {(run,well): dict(y,z0,z2,g0, apex, cent, sp)}"""
import sys, pickle
sys.path.insert(0, '/tmp/claude-1000/s/238367381203/scratchpad/area/real')
from multiprocessing import Pool
from common import *            # trace(), per_rows(), np
from methods import b0, snip
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

RUNS = ["010823_mt_nucl_#19_20_dil_curveRun01", "010823_mt_nucl_#19_20_dil_curveRun02",
        "021123_mt_nucl_#19_20Run01", "021123_mt_nucl_#19_20Run02"]
WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
LO, HI = 2100, 3300


def anchors(g):
    """(b) apex of the tallest band in LO..HI on the B0-corrected, sigma-1 smoothed trace;
    centroid of the C1 cluster (apex +-25 scans, iterated twice) - robust to which band of the doublet is taller;
    sp = distance between the two C1 bands (local peak spacing, for a stretch)."""
    apex = LO + int(np.argmax(g[LO:HI]))
    c = float(apex)
    for _ in range(2):
        i0, i1 = int(round(c)) - 25, int(round(c)) + 26
        w = np.clip(g[i0:i1], 0, None)
        c = float(np.sum(np.arange(i0, i1) * w) / np.sum(w))
    pk, _ = find_peaks(g[apex - 35:apex + 36], prominence=0.02 * g[apex], distance=4)
    pk = pk + apex - 35
    part = [p for p in pk if 6 <= abs(p - apex) <= 30 and g[p] >= 0.25 * g[apex]]
    sp = float(abs(max(part, key=lambda p: g[p]) - apex)) if part else np.nan
    return apex, c, sp


def do(k):
    run, well = k
    y = trace(run, well)
    z0 = y - b0(y); z2 = y - snip(y); g0 = gaussian_filter1d(z0, 1.0)
    apex, cent, sp = anchors(g0)
    tail = np.diff(z0[3000:3500]); noise = 1.4826 * np.median(np.abs(tail - np.median(tail))) / np.sqrt(2)
    return k, dict(y=y.astype(np.float32), z0=z0.astype(np.float32), z2=z2.astype(np.float32),
                   g0=g0.astype(np.float32), apex=apex, cent=cent, sp=sp, noise=float(noise))


if __name__ == '__main__':
    jobs = [(r, w) for r in RUNS for w in WELLS]
    with Pool(6) as P:
        out = dict(P.map(do, jobs, chunksize=8))
    pickle.dump(out, open('prep.pkl', 'wb'))
    print(len(out))
