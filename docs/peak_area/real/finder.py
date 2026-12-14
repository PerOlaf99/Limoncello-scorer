"""Automatic location of the duplex clusters C1 (big doublet) and C2 (small doublet, ~+80..+160 scans).
Only used to choose WHICH cluster to measure; all boundary/area methods are run afterwards."""
from common import *
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from analyzer_core import background_baseline

def locate(y, lo=2100, hi=3200):
    yc = y - background_baseline(y, 101)
    s = gaussian_filter1d(yc, 1.5)
    pk, pr = find_peaks(s[lo:hi], prominence=max(40, 0.003*s[lo:hi].max()), distance=4)
    pk = pk + lo
    if len(pk) == 0: return None
    order = pk[np.argsort(-s[pk])][:8]
    best=None
    for a in order:
        # doublet partner of C1 within 8..30 scans
        part=[p for p in pk if 6<=abs(p-a)<=30 and s[p]>=0.25*s[a]]
        if not part: continue
        b=max(part,key=lambda p:s[p])
        c1=(min(a,b),max(a,b))
        # C2: tallest peak 70..170 scans after the later C1 sub-peak
        c2c=[p for p in pk if c1[1]+70<=p<=c1[1]+170]
        if not c2c: continue
        c2max=max(s[p] for p in c2c)
        c2a=min([p for p in c2c if s[p]>=0.5*c2max]); r=s[c2a]/s[a]   # earliest strong peak = C2's first band
        if not (0.015<=r<=0.5): continue
        part2=[p for p in pk if 6<=abs(p-c2a)<=30 and s[p]>=0.25*s[c2a]]
        if not part2: continue
        c2b=max(part2,key=lambda p:s[p])
        c2=(min(c2a,c2b),max(c2a,c2b))
        score=s[a]
        if best is None or score>best[0]: best=(score,c1,c2)
    if best is None: return None
    return dict(c1=best[1], c2=best[2])
