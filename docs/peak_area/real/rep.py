"""Reproducibility (010823 R1/R2, same plate same conditions) and temperature robustness (021123 R1/R2).
Per well: C1/C2 areas for the main methods + their bounds.  -> rep_results.pkl"""
import pickle, warnings
from multiprocessing import Pool
from common import *
from methods import *
from dil import locate_dil, emg_fit_window, PER
import analyzer_core as ac, genotyping as G
warnings.filterwarnings('ignore')
RUNS=["010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02",
      "021123_mt_nucl_#19_20Run01","021123_mt_nucl_#19_20Run02"]
METH=['current picker','raw+line valley','raw+line d2','B0 valley','B0 apex±1FWHM','B0+offset valley','SNIP apex±1FWHM','2-EMG shared shape, valley window']

def offset(z,a,b,half=150):
    """median residual of the B0-corrected trace on peak-free scans near the cluster"""
    lo,hi=max(0,a-half),min(len(z),b+half); seg=z[lo:hi]
    d=np.diff(seg); noise=1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(2)
    peak=seg>5*noise+np.median(seg)
    # grow peak mask by 10 scans
    m=np.convolve(peak.astype(float),np.ones(21),'same')>0
    free=seg[~m]
    return float(np.median(free)) if free.size>20 else 0.0

def do(args):
    run,well=args
    y=trace(run,well); L=locate_dil(y)
    out=dict(run=run,well=well,row=well[0],col=int(well[1:]),loc=L,A={},bnd={},snr=0)
    if L is None: return out
    B0=b0(y); B2=snip(y); z0=y-B0; z2=y-B2; g0=gaussian_filter1d(z0,1.0); g2=gaussian_filter1d(z2,1.0)
    tail=np.diff(z0[3000:3500]); noise=1.4826*np.median(np.abs(tail-np.median(tail)))/np.sqrt(2)
    out['snr']=float(max(z0[p] for p in L['c2'])/max(noise,1e-9))
    doc=ac.load_trace(CTCE/run/f"{well}.rsd"); pp=G.PeakPicker(doc,CTCE/run/f"{well}.rsd")
    for cl in ('c1','c2'):
        a,b=[int(v) for v in L[cl]]; A={}; Bd={}
        cur=[];cb=[]
        for p in sorted({a,b}):
            v=pp._numeric_peak(y,np.arange(p-8,p+9),COL)
            cur.append(np.nan if v is None else v['area']); cb.append(None if v is None else (v['left'],v['right']))
        A['current picker']=float(np.sum(cur)); Bd['current picker']=cb
        s,e=w_valley(g0,a,b); A['raw+line valley']=a_sum(y,s,e,True); Bd['raw+line valley']=(s,e)
        s2,e2=w_d2(y,a,b,s,e); A['raw+line d2']=a_sum(y,s2,e2,True); Bd['raw+line d2']=(s2,e2)
        A['B0 valley']=a_sum(z0,s,e,False); Bd['B0 valley']=(s,e)
        sf,ef=w_fwhm(g0,a,b,1.0); A['B0 apex±1FWHM']=a_sum(z0,sf,ef,False); Bd['B0 apex±1FWHM']=(sf,ef)
        off=offset(z0,a,b); out.setdefault('off',{})[cl]=off
        A['B0+offset valley']=a_sum(z0-off,s,e,False); Bd['B0+offset valley']=(s,e)
        sn,en=w_fwhm(g2,a,b,1.0); A['SNIP apex±1FWHM']=a_sum(z2,sn,en,False); Bd['SNIP apex±1FWHM']=(sn,en)
        A['2-EMG shared shape, valley window']=emg_fit_window(z0,s,e,a,b); Bd['2-EMG shared shape, valley window']=(s,e)
        for r in PER.get((run,well),[]):
            if r['start']<=a and b<=r['end']:
                A['Per hand (raw+line)']=r['area']; A['Per bounds, B0']=a_sum(z0,r['start'],r['end'],False); Bd['Per hand (raw+line)']=(r['start'],r['end'])
        out['A'][cl]=A; out['bnd'][cl]=Bd
    return out

if __name__=='__main__':
    jobs=[(r,f"{row}{c:02d}") for r in RUNS for row in "ABCDEFGH" for c in range(1,13)]
    with Pool(6) as P: res=P.map(do,jobs,chunksize=4)
    pickle.dump(res,open('rep_results.pkl','wb'))
    offs=[v for r in res if r.get('off') for v in r['off'].values()]
    print('located',sum(r['loc'] is not None for r in res),'/',len(res),' median offset',np.median(offs))
