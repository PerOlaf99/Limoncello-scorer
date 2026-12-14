import sys, csv, re
sys.path.insert(0,'/home/per/Limoncello-scorer')
import numpy as np
from pathlib import Path
import analyzer_core as ac
CTCE=Path("/run/media/per/NVMe Disk/CTCE data")
COL=2   # load_trace default TGCA, column 2 == Per's "channel 3" (verified: region_area reproduces his areas exactly)
_cache={}
def trace(run, well):
    k=(run,well)
    if k not in _cache:
        d=ac.load_trace(CTCE/run/f"{well}.rsd")
        _cache[k]=np.asarray(d.acgt[:,COL],float)
    return _cache[k]
def num(s):
    s=s.strip().strip('"')
    if s=="": return None
    if s.count(',')==1 and '.' not in s: s=s.replace(',','.')
    return float(s)
def per_rows():
    rows=[]
    seen=set()
    for fn in ["More_measure_#19_20.csv","A01_four_runs_#19_20.csv"]:
        with open(f"/home/per/Limoncello-scorer/{fn}",encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                key=(r['run'],r['well'],int(r['start_scan']),int(r['end_scan']))
                if key in seen: continue
                seen.add(key)
                rows.append(dict(run=r['run'],well=r['well'],start=int(r['start_scan']),end=int(r['end_scan']),
                    peak=int(r['peak_scan']),height=num(r['height_V']),area=num(r['area_Vscan'])))
    return rows
