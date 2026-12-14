"""Run every boundary x area x preprocessing combination on every located cluster.
Output: results.pkl (list of dict rows)."""
import time, pickle, warnings
from multiprocessing import Pool
from common import *
from finder import locate
from methods import *
import analyzer_core as ac
import genotyping as G
warnings.filterwarnings('ignore')

RUNS={'REP':["021123_mt_nucl_#19_20Run01","021123_mt_nucl_#19_20Run02"],
      'DIL':["010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02",
             "040723_mt_nucl_#19_20_dil_curveRun01","040723_mt_nucl_#19_20_dil_curveRun02"],
      'GRAD':["130323_mt_nucl_#19_20_grad_50_65CRun01","130323_mt_nucl_#19_20_grad_50_65CRun02","130323_mt_nucl_#19_20_grad_50_65CRun03"]}
WELLS=[f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1,13)]
PER={}
for r in per_rows(): PER.setdefault((r['run'],r['well']),[]).append(r)

PRE=[('P0',None,None,True),            # raw + local line between bounds (= Per / current)
     ('P1-B0',  'B0',None,False),('P1-B1','B1',None,False),('P1-B2','B2',None,False),
     ('P1-B0+B4','B0',None,True),
     ('P2-B0-SG7','B0','SG:7',False),('P2-B0-SG15','B0','SG:15',False),
     ('P2-B0-G7','B0','G:7',False),('P2-B0-G15','B0','G:15',False),
     ('P2-B1-SG7','B1','SG:7',False),('P2-B1-SG15','B1','SG:15',False),('P2-B1-G7','B1','G:7',False)]
FITPRE=['P0','P1-B0','P1-B1']
WS=['W0','W1','W2-1','W2-2','W2-5','W3-1','W3-1.5','W4','W5']

def bounds(wname,g,z,a,b,per):
    if wname=='W1': return w_valley(g,a,b)
    if wname=='W0':
        l,r=w_valley(g,a,b); return w_d2(z,a,b,l,r)
    if wname.startswith('W2'): return w_thresh(g,a,b,float(wname[3:]))
    if wname.startswith('W3'): return w_fwhm(g,a,b,float(wname[3:]))
    if wname=='W4': return w_d1(g,a,b)
    if wname=='W5': return per
    raise ValueError

def per_bounds(run,well,a,b):
    for r in PER.get((run,well),[]):
        if r['start']<=a and b<=r['end']: return (r['start'],r['end']),r['area']
    return None,None

def do_well(args):
    group,run,well=args
    try: y=trace(run,well)
    except Exception as ex: return [dict(group=group,run=run,well=well,fail='load')]
    L=locate(y)
    if L is None: return [dict(group=group,run=run,well=well,fail='locate')]
    out=[]
    bases={'B0':b0(y)}; t=time.perf_counter(); bases['B1']=arpls(y); tb1=time.perf_counter()-t
    t=time.perf_counter(); bases['B2']=snip(y); tb2=time.perf_counter()-t
    sig={}
    for name,B,S,local in PRE:
        z=y if B is None else smooth(y-bases[B],S)
        gB=bases['B0'] if B is None else bases[B]
        g=gaussian_filter1d(y-gB,1.0)
        sig[name]=(z,g,local)
    # current picker on each sub-peak
    try:
        doc=ac.load_trace(CTCE/run/f"{well}.rsd"); pp=G.PeakPicker(doc,CTCE/run/f"{well}.rsd")
    except Exception: pp=None
    for cl in ('c1','c2'):
        a,b=[int(v) for v in L[cl]]
        perb,perarea=per_bounds(run,well,a,b)
        row=dict(group=group,run=run,well=well,cluster=cl,a=a,b=b,per_bounds=perb,per_area=perarea,
                 t_B1=tb1,t_B2=tb2,res={},sub={},bnd={},shift={},timing={})
        if pp is not None:
            cur=[]
            for p in (a,b):
                w=np.arange(max(0,p-8),min(len(y),p+9))
                t=time.perf_counter(); v=pp._numeric_peak(y,w,COL); row['timing']['CUR']=time.perf_counter()-t
                cur.append(v)
            row['cur']=[None if v is None else {k:v[k] for k in ('apex','left','right','onset','end','area')} for v in cur]
        for name,(z,g,local) in sig.items():
            for wn in WS:
                if wn=='W5' and perb is None: continue
                try:
                    t=time.perf_counter()
                    s,e=bounds(wn,g,z,a,b,perb); s=max(1,s); e=min(len(y)-2,e)
                    tb=time.perf_counter()-t
                    t=time.perf_counter(); A0=a_sum(z,s,e,local); ta=time.perf_counter()-t
                    A1=a_trap(z,s,e,local)
                    p1,p2=perp_split(z,s,e,a,b,local)
                except Exception as ex:
                    continue
                row['bnd'][(name,wn)]=(s,e)
                row['res'][(name,wn,'A0')]=A0; row['res'][(name,wn,'A1')]=A1
                row['sub'][(name,wn,'A2')]=(p1,p2)
                row['timing'][(wn,'A0')]=tb+ta
                if wn in ('W5','W2-1','W1') and name in ('P0','P1-B0','P1-B1','P2-B0-SG7','P2-B1-SG7'):
                    sh=[]
                    for ds in (-2,2):
                        for de in (-2,2):
                            sh.append(a_sum(z,s+ds,e+de,local)/A0-1 if A0>0 else np.nan)
                    sh2=[a_sum(z,s+d,e+d,local)/A0-1 if A0>0 else np.nan for d in (-2,2)]
                    row['shift'][(name,wn)]=(float(np.nanmax(np.abs(sh))),float(np.nanmax(np.abs(sh2))))
                if name in FITPRE and wn in ('W2-1','W5'):
                    t=time.perf_counter(); g1=gauss_single(z,s,e,a,b); row['timing'][('A4')]=time.perf_counter()-t
                    row['sub'][(name,wn,'A4')]=g1; row['res'][(name,wn,'A4')]=float(np.nansum(g1))
                    for kind,lab in (('gauss','A6g'),('emg','A6e')):
                        t=time.perf_counter(); f1,f2,ok=multi_fit(z,s,e,a,b,kind,linear=True); row['timing'][lab]=time.perf_counter()-t
                        row['sub'][(name,wn,lab)]=(f1,f2) if ok else (np.nan,np.nan)
                        row['res'][(name,wn,lab)]=f1+f2 if ok else np.nan
        out.append(row)
    return out

if __name__=='__main__':
    jobs=[(g,r,w) for g,rs in RUNS.items() for r in rs for w in WELLS]
    t=time.time()
    with Pool(6) as P: res=P.map(do_well,jobs,chunksize=4)
    rows=[x for r in res for x in r]
    pickle.dump(rows,open('results.pkl','wb'))
    print(len(rows),'rows',time.time()-t,'s', sum(1 for r in rows if 'fail' in r),'fails')
