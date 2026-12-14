"""Analysis of dil_results.pkl -> dil_metrics.pkl + printed tables"""
import pickle,numpy as np,sys
from scipy import stats
from common import trace
from methods import b0
res=pickle.load(open('dil_results.pkl','rb'))
METH=['current picker','raw+line valley','raw+line d2','B0 valley','B0 apex±1FWHM','SNIP apex±1FWHM','2-EMG in valley window (B0)','Per hand (raw+line)','Per bounds, B0']
R1,R2="010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02"
# C2 signal-to-noise (method-independent): C2 apex height over B0 / robust noise of the flat tail
for r in res:
    if r['loc'] is None: r['snr']=0; continue
    y=trace(r['run'],r['well']); z=y-b0(y); tail=np.diff(z[3000:3500]); noise=1.4826*np.median(np.abs(tail-np.median(tail)))/np.sqrt(2)
    r['snr']=float(max(z[p] for p in r['loc']['c2'])/max(noise,1e-9)); r['c1h']=float(max(z[p] for p in r['loc']['c1']))
def mf(r,m):
    if r['loc'] is None or m not in r['A'].get('c1',{}) or m not in r['A'].get('c2',{}): return np.nan
    a,b=r['A']['c1'][m],r['A']['c2'][m]
    return b/(a+b)*100 if np.isfinite(a) and np.isfinite(b) and a>0 and b>0 else np.nan
SNR_MIN=10
out={}
for run in [R1,R2]+sys.argv[1:]:
    rr=[r for r in res if r['run']==run]
    det={c:(sum(1 for r in rr if r['col']==c and r['loc'] is not None), sum(1 for r in rr if r['col']==c and r['snr']>=SNR_MIN)) for c in range(1,13)}
    out[(run,'det')]=det
    for m in METH:
        cols={}
        for c in range(1,13):
            v=np.array([mf(r,m) for r in rr if r['col']==c and r['snr']>=SNR_MIN]); v=v[np.isfinite(v)]
            cols[c]=(len(v),v.mean() if len(v) else np.nan,v.std(ddof=1) if len(v)>1 else np.nan,v)
        # slope over cols 1..10 (cols 11-12 unassignable)
        X=[];Y=[];LA=[]
        for r in rr:
            if r['col']<=10 and r['snr']>=SNR_MIN:
                v=mf(r,m)
                if np.isfinite(v): X.append(r['col']); Y.append(v); LA.append(np.log10(r['A']['c1']['B0 valley']+r['A']['c2']['B0 valley']))
        X,Y,LA=map(np.array,(X,Y,LA))
        def ci(x,y):
            if len(x)<5: return (np.nan,np.nan,np.nan)
            s=stats.linregress(x,y); t=stats.t.ppf(.975,len(x)-2); return (s.slope,s.slope-t*s.stderr,s.slope+t*s.stderr)
        plat=np.concatenate([cols[c][3] for c in (1,2,3,4)]) if all(cols[c][0] for c in (1,2,3,4)) else np.array([])
        out[(run,m)]=dict(cols=cols,slope_col=ci(X,Y),slope_log=ci(LA,Y),plateau=plat.mean() if len(plat) else np.nan,
                          rng=(np.nanmax([cols[c][1] for c in range(1,11)])-np.nanmin([cols[c][1] for c in range(1,11)])) if len(X) else np.nan,n=len(X))
# temperature robustness: same well R1 vs R2
for m in METH:
    d=[]
    for r1 in [r for r in res if r['run']==R1 and r['col']<=10]:
        r2=next(r for r in res if r['run']==R2 and r['well']==r1['well'])
        if r1['snr']>=SNR_MIN and r2['snr']>=SNR_MIN:
            a,b=mf(r1,m),mf(r2,m)
            if np.isfinite(a) and np.isfinite(b): d.append((r1['col'],b-a))
    d=np.array(d)
    out[('temp',m)]=dict(n=len(d),mean=d[:,1].mean() if len(d) else np.nan,sd=d[:,1].std(ddof=1) if len(d)>1 else np.nan,
        mean_hi=d[d[:,0]<=6,1].mean() if len(d) else np.nan, sd_hi=d[d[:,0]<=6,1].std(ddof=1) if (len(d) and (d[:,0]<=6).sum()>1) else np.nan,
        sd_lo=d[d[:,0]>=7,1].std(ddof=1) if (len(d) and (d[:,0]>=7).sum()>1) else np.nan)
pickle.dump(out,open('dil_metrics.pkl','wb'))
for run in [R1,R2]:
    print(run[-5:],'located/C2 SNR>=%d per col:'%SNR_MIN,out[(run,'det')])
    for m in METH:
        o=out[(run,m)]
        print('%-28s n=%3d slope/col %+.2f [%+.2f,%+.2f]  slope/log10area %+.2f [%+.2f,%+.2f] plateau %.2f range %.2f'%((m,o['n'])+o['slope_col']+o['slope_log']+(o['plateau'],o['rng'])))
        print('   ', ' '.join('%d:%s'%(c,'%.1f±%.1f(%d)'%(o['cols'][c][1],o['cols'][c][2],o['cols'][c][0]) if o['cols'][c][0] else '-') for c in range(1,13)))
for m in METH: print('temp',m,{k:(round(v,2) if isinstance(v,float) else v) for k,v in out[('temp',m)].items()})
