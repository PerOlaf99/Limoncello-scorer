"""Final dilution tables (markdown) + figure fig_dilution.png"""
import pickle,numpy as np
from dil_an import res,mf,METH,R1,R2,SNR_MIN,out
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
X_PP,Y_CV=2.0,25.0
REF=(5,6)
def colstats(run,m):
    return out[(run,m)]['cols']
def stable(run,m):
    cs=colstats(run,m); ref=np.concatenate([cs[c][3] for c in REF]).mean()
    last=None
    for c in range(REF[0],13):
        n,mu,sd,v=cs[c]
        if n<4 or abs(mu-ref)>X_PP or sd/mu*100>Y_CV: break
        last=c
    return ref,last
# common wells for the temperature comparison
main=[m for m in METH if not m.startswith('Per')]
common=[]
for r1 in [r for r in res if r['run']==R1 and r['col']<=10]:
    r2=next(r for r in res if r['run']==R2 and r['well']==r1['well'])
    if r1['snr']>=SNR_MIN and r2['snr']>=SNR_MIN and all(np.isfinite(mf(r1,m)) and np.isfinite(mf(r2,m)) for m in main): common.append((r1,r2))
lines=[]
lines.append(f"| method | slope pp/column R1 [95% CI] | slope R2 [95% CI] | range of column means, cols 1–10 (R1/R2) | CV per column R1, cols 1→10 (%) | lowest stable column R1/R2 | R2−R1 per well: mean ± SD (robust SD), n={len(common)} |")
lines.append("|---|---|---|---|---|---|---|")
for m in METH:
    o1,o2=out[(R1,m)],out[(R2,m)]
    cvs=' '.join('%.0f'%(o1['cols'][c][2]/o1['cols'][c][1]*100) if o1['cols'][c][0]>1 else '–' for c in range(1,11))
    if m.startswith('Per'):
        t=out[('temp',m)]; temp=f"{t['mean']:+.2f} ± {t['sd']:.2f} (n={t['n']}, Per's wells only)"
        lines.append(f"| {m} | n=4 wells only | – | {o1['rng']:.1f} / {o2['rng']:.1f} (4 wells) | – | – | {temp} |"); continue
    d=np.array([mf(b,m)-mf(a,m) for a,b in common]); rsd=1.4826*np.median(np.abs(d-np.median(d)))
    s1,s2=stable(R1,m)[1],stable(R2,m)[1]
    lines.append(f"| {m} | {o1['slope_col'][0]:+.2f} [{o1['slope_col'][1]:+.2f}, {o1['slope_col'][2]:+.2f}] | {o2['slope_col'][0]:+.2f} [{o2['slope_col'][1]:+.2f}, {o2['slope_col'][2]:+.2f}] | {o1['rng']:.1f} / {o2['rng']:.1f} | {cvs} | {s1} / {s2} | {d.mean():+.2f} ± {d.std(ddof=1):.2f} ({rsd:.2f}) |")
open('dil_table.md','w').write('\n'.join(lines)+'\n')
print('\n'.join(lines))
# single-band C2 counts / C2 snr per column
for run in (R1,R2):
    print(run[-5:],'C2 single band per col:',{c:sum(1 for r in res if r['run']==run and r['col']==c and r['loc'] and r['single_c2']) for c in range(1,13)})
# figure
BL,OR,AQ,VI='#257de0','#f47230','#00b894','#6a4ce2'
show=[('raw+line valley',OR),('B0 valley',BL),('B0 apex±1FWHM',AQ),('2-EMG in valley window (B0)',VI)]
fig,axs=plt.subplots(1,2,figsize=(14,5),sharey=True)
plt.rcParams.update({'font.size':9})
for ax,run,lab in zip(axs,(R1,R2),('Run01','Run02 (re-injection, same conditions)')):
    for k,(m,col) in enumerate(show):
        cs=out[(run,m)]['cols']; off=(k-1.5)*0.18
        for c in range(1,13):
            n,mu,sd,v=cs[c]
            if n==0: continue
            ax.scatter(np.full(len(v),c+off),v,s=10,color=col,alpha=.35,edgecolors='none')
            if n>1: ax.errorbar(c+off,mu,yerr=sd,fmt='o',color=col,ms=5,capsize=2,lw=1.2,mec='white',mew=.8,label=m if c==1 else None)
    ax.axvspan(10.5,12.6,color='#999999',alpha=.12,lw=0)
    ax.set_xticks(range(1,13)); ax.set_xlabel('dilution column (1 = most DNA); grey = cols 11–12, C1/C2 pattern not assignable'); ax.set_title(f'010823 {lab}: MF per well, mean ± SD of rows A–H',fontsize=9)
    ax.set_ylim(0,36); ax.spines[['top','right']].set_visible(False)
axs[0].set_ylabel('MF = C2/(C1+C2) (%)'); axs[0].legend(frameon=False,fontsize=8,loc='upper left')
plt.tight_layout(); plt.savefig('fig_dilution.png',dpi=110)
