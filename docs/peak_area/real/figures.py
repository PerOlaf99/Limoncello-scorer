"""Report figures: fig_d2_wells.png, fig_runpairs.png, fig_shift.png"""
import pickle, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
from common import trace
BLUE,ORANGE,AQUA,GRAY,TXT='#257de0','#f47230','#00b894','#999999','#191919'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bbbbbb','text.color':TXT})
rows=[r for r in pickle.load(open('results.pkl','rb')) if 'fail' not in r]
def find(run,well,cl): return next(r for r in rows if r['run'].startswith(run) and r['well']==well and r['cluster']==cl)

# --- Fig 1: why the current 2nd-derivative bounds fail
cases=[('010823_mt_nucl_#19_20_dil_curveRun01','A01','c1'),('021123_mt_nucl_#19_20Run01','A01','c2'),('010823_mt_nucl_#19_20_dil_curveRun01','A05','c2')]
fig,axs=plt.subplots(2,3,figsize=(15,6.5),gridspec_kw=dict(height_ratios=[2.2,1]),sharex='col')
for j,(run,well,cl) in enumerate(cases):
    r=find(run,well,cl); y=trace(run,well)
    s5,e5=r['per_bounds']; lo,hi=s5-30,e5+30; x=np.arange(lo,hi)
    ax=axs[0,j]; ax.plot(x,y[lo:hi],color=TXT,lw=1)
    ax.axvspan(s5,e5,color=GRAY,alpha=.18,lw=0,label="Per's hand region (W5)")
    c1,c2=r['cur']
    for c,col in ((c1,BLUE),(c2,ORANGE)):
        ax.axvline(c['left'],color=col,ls='-',lw=1.2); ax.axvline(c['right'],color=col,ls='-',lw=1.2)
        ax.axvline(c['onset'],color=col,ls=':',lw=2); ax.axvline(c['end'],color=col,ls=':',lw=2)
    cur=c1['area']+c2['area']
    ax.set_title(f"{run[:6]} {run[-5:]} {well} cluster {cl[-1]}\npicker sum = {cur/r['per_area']*100:.0f}% of Per; "
                 f"d2 bound = valley bound: {sum(c['onset']==c['left'] for c in (c1,c2))+sum(c['end']==c['right'] for c in (c1,c2))}/4",fontsize=8.5)
    if j==0:
        ax.plot([],[],color=BLUE,lw=1.2,label='current valley bounds, sub-peak 1'); ax.plot([],[],color=ORANGE,lw=1.2,label='current valley bounds, sub-peak 2')
        ax.plot([],[],color=GRAY,ls=':',lw=2,label='current d2 onset/end (dotted)'); ax.legend(fontsize=7,frameon=False,loc='upper right')
    ax.set_ylabel('signal (raw)')
    yy=savgol_filter(y,7,2,mode='interp'); d2=np.gradient(np.gradient(yy)); s2=1.4826*np.median(np.abs(d2-np.median(d2)))
    ax=axs[1,j]; ax.plot(x,d2[lo:hi],color=TXT,lw=.9); ax.axhline(3*s2,color=ORANGE,lw=1); ax.axhline(0,color=GRAY,lw=.6)
    ax.axvspan(s5,e5,color=GRAY,alpha=.18,lw=0); ax.set_ylabel('2nd derivative'); ax.set_xlabel('scan')
    ax.text(lo+2,3*s2,' 3·MAD threshold',color=TXT,fontsize=7,va='bottom')
    ax.set_ylim(np.percentile(d2[lo:hi],1)*1.1,np.percentile(d2[lo:hi],99)*1.1)
plt.tight_layout(); plt.savefig('fig_d2_wells.png',dpi=110)

# --- Fig 2: run-to-run MF, current-style vs recommended
R=pickle.load(open('metrics.pkl','rb'))
import analyze as A  # reuse pair helpers (re-runs analysis quickly)
fig,axs=plt.subplots(1,3,figsize=(14,4.6),sharex=True,sharey=True)
for ax,key,lab in zip(axs,[('P0','W1','A0'),('P0','CUR','A0'),('P1-B0','W3-1','A0')],
                      ['raw + local line, valley bounds (P0/W1/A0)','current picker, sum of sub-peaks (CUR)','baseline-corrected B0, apex±1·FWHM (P1-B0/W3-1/A0)']):
    pts=[]
    for (r1,r2,l),col in zip(A.RUNPAIRS,[BLUE,ORANGE,AQUA,'#6a4ce2','#ee7fac']):
        d=A.pair_diffs(key,r1,r2); a=np.array([v for v in d.values() if np.all(np.isfinite(v))])*100
        ax.scatter(a[:,0],a[:,1],s=14,color=col,alpha=.8,edgecolors='white',linewidths=.5,label=l); pts.append(a)
    a=np.vstack(pts); cvr=np.std(a[:,0]-a[:,1],ddof=1)/np.sqrt(2)/a.mean()
    ax.plot([0,40],[0,40],color=GRAY,lw=.8); ax.set_xlim(0,30); ax.set_ylim(0,30)
    ax.set_title(f"{lab}\nrun-to-run CV(MF) = {cvr*100:.1f}%  (n={len(a)} well pairs)",fontsize=8.5); ax.set_xlabel('MF run A (%)')
axs[0].set_ylabel('MF run B, same well (%)'); axs[0].legend(fontsize=7,frameon=False)
plt.tight_layout(); plt.savefig('fig_runpairs.png',dpi=110)

# --- Fig 3: ±2-scan boundary shift sensitivity
sh=R['shift']; keys=[('P0','W5'),('P1-B0','W5'),('P0','W1'),('P1-B0','W1'),('P0','W2-1'),('P1-B0','W2-1')]
labs=["raw+local line,\nPer's bounds","B0-corrected,\nPer's bounds","raw+local line,\nvalley","B0-corrected,\nvalley","raw+local line,\n1% threshold","B0-corrected,\n1% threshold"]
fig,ax=plt.subplots(figsize=(9,3.8))
med=[sh[k][0]*100 for k in keys]; p90=[sh[k][1]*100 for k in keys]
xs=np.arange(len(keys)); ax.bar(xs-0.18,med,0.34,color=BLUE,label='median'); ax.bar(xs+0.18,p90,0.34,color=ORANGE,label='90th percentile')
for xx,v in zip(xs,p90): ax.text(xx+0.18,v,f'{v:.1f}',ha='center',va='bottom',fontsize=7)
for xx,v in zip(xs,med): ax.text(xx-0.18,v,f'{v:.1f}',ha='center',va='bottom',fontsize=7)
ax.set_xticks(xs); ax.set_xticklabels(labs,fontsize=7.5); ax.set_ylabel('max |area change| (%)'); ax.legend(frameon=False,fontsize=8)
ax.set_title('Area change when start/end are moved ±2 scans (all clusters)',fontsize=9)
plt.tight_layout(); plt.savefig('fig_shift.png',dpi=110)
print('ok')
