"""Dilution-curve redo (Per: DNA diluted, MF constant; columns 1-12 = dilution steps, rows A-H = replicates).
MF = C2/(C1+C2) per well for the main methods; writes dil_results.pkl"""
import pickle, warnings, time
from multiprocessing import Pool
from common import *
from methods import *
from scipy.signal import find_peaks
import analyzer_core as ac, genotyping as G
warnings.filterwarnings('ignore')
RUNS=["010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02",
      "040723_mt_nucl_#19_20_dil_curveRun01","040723_mt_nucl_#19_20_dil_curveRun02"]
PER={}
for r in per_rows(): PER.setdefault((r['run'],r['well']),[]).append(r)

def locate_dil(y, lo=2100, hi=3200):
    """as finder.locate but C2 may be a single band (one strand family dropping out at low copy number)."""
    yc=y-b0(y); s=gaussian_filter1d(yc,1.5)
    pk,_=find_peaks(s[lo:hi],prominence=max(40,0.003*s[lo:hi].max()),distance=4); pk=pk+lo
    if len(pk)==0: return None
    best=None
    for a in pk[np.argsort(-s[pk])][:8]:
        part=[p for p in pk if 6<=abs(p-a)<=30 and s[p]>=0.25*s[a]]
        if not part: continue
        b=max(part,key=lambda p:s[p]); c1=(min(a,b),max(a,b))
        c2c=[p for p in pk if c1[1]+70<=p<=c1[1]+170]
        if not c2c: continue
        mx=max(s[p] for p in c2c); c2a=min([p for p in c2c if s[p]>=0.5*mx]); r=s[c2a]/s[a]
        if not (0.015<=r<=0.5): continue
        part2=[p for p in pk if 6<=abs(p-c2a)<=30 and s[p]>=0.25*s[c2a]]
        c2=(min(c2a,max(part2,key=lambda p:s[p])),max(c2a,max(part2,key=lambda p:s[p]))) if part2 else (c2a,c2a)
        if best is None or s[a]>best[0]: best=(s[a],c1,c2)
    return None if best is None else dict(c1=best[1],c2=best[2])

def emg_fit_window(z,s,e,a,b):
    """joint EMG fit (2 peaks, or 1 if a==b) inside the given window, linear baseline term; returns total area or nan."""
    if a!=b:
        f1,f2,ok=multi_fit(z,s,e,a,b,'emg',linear=True); return f1+f2 if ok else np.nan
    xs=np.arange(s,e+1).astype(float); yv=z[s:e+1]; sg0=2.0
    def res(p): return _emg(xs,p[0],p[1],p[2],p[3])+p[4]+p[5]*(xs-s)-yv
    p0=[max(z[a],1)*sg0*2.5,a-1,sg0,2.0,0.0,0.0]
    try:
        r=least_squares(res,p0,bounds=([0,a-8,0.7,0.05,-np.inf,-np.inf],[np.inf,a+4,20,30,np.inf,np.inf]),max_nfev=600,x_scale='jac')
        rr=1-np.sum(r.fun**2)/np.sum((yv-yv.mean())**2)
        return float(r.x[0]) if (r.success and rr>0.9) else np.nan
    except Exception: return np.nan

def do(args):
    run,well=args
    y=trace(run,well); L=locate_dil(y)
    out=dict(run=run,well=well,row=well[0],col=int(well[1:]),loc=L,A={},single_c2=None)
    if L is None: return out
    out['single_c2']=L['c2'][0]==L['c2'][1]
    B0=b0(y); B2=snip(y); z0=y-B0; z2=y-B2
    g0=gaussian_filter1d(z0,1.0); g2=gaussian_filter1d(z2,1.0)
    doc=ac.load_trace(CTCE/run/f"{well}.rsd"); pp=G.PeakPicker(doc,CTCE/run/f"{well}.rsd")
    for cl in ('c1','c2'):
        a,b=[int(v) for v in L[cl]]
        A={}
        # current picker: each distinct sub-peak to its own valley
        cur=[]
        for p in sorted({a,b}):
            v=pp._numeric_peak(y,np.arange(p-8,p+9),COL); cur.append(np.nan if v is None else v['area'])
        A['current picker']=float(np.sum(cur))
        s,e=w_valley(g0,a,b); A['raw+line valley']=a_sum(y,s,e,True)
        s2,e2=w_d2(y,a,b,s,e); A['raw+line d2']=a_sum(y,s2,e2,True)
        A['B0 valley']=a_sum(z0,s,e,False)
        sf,ef=w_fwhm(g0,a,b,1.0); A['B0 apex±1FWHM']=a_sum(z0,sf,ef,False)
        sn,en=w_fwhm(g2,a,b,1.0); A['SNIP apex±1FWHM']=a_sum(z2,sn,en,False)
        A['2-EMG in valley window (B0)']=emg_fit_window(z0,s,e,a,b)
        for r in PER.get((run,well),[]):
            if r['start']<=a and b<=r['end']:
                A['Per hand (raw+line)']=r['area']; A['Per bounds, B0']=a_sum(z0,r['start'],r['end'],False)
        out['A'][cl]=A
    return out

if __name__=='__main__':
    jobs=[(r,f"{row}{c:02d}") for r in RUNS for row in "ABCDEFGH" for c in range(1,13)]
    with Pool(6) as P: res=P.map(do,jobs,chunksize=4)
    pickle.dump(res,open('dil_results.pkl','wb'))
    import collections
    print(collections.Counter((r['run'][:6]+r['run'][-2:],r['col'],r['loc'] is not None) for r in res if r['loc'] is None))
