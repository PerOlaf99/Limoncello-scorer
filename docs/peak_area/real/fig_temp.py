"""fig_temp_overlay.png: one 021123 well at both CTCE temperatures with each method's bounds"""
import pickle,sys,numpy as np
from common import trace
from methods import b0
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
res={(r['run'],r['well']):r for r in pickle.load(open('rep_results.pkl','rb'))}
well=sys.argv[1] if len(sys.argv)>1 else 'A01'
runs=[("021123_mt_nucl_#19_20Run01",'R1, CTCE 55–52 °C','#257de0'),("021123_mt_nucl_#19_20Run02",'R2, CTCE 56–53 °C','#f47230')]
M=[('current picker','#666666'),('raw+line valley','#f47230'),('raw+line d2','#ee7fac'),('B0 valley','#257de0'),('B0 apex±1FWHM','#00b894'),('SNIP apex±1FWHM','#6a4ce2'),('Per hand (raw+line)','#191919')]
def mf(r,m):
    a=r['A']['c1'].get(m,np.nan); b=r['A']['c2'].get(m,np.nan); return b/(a+b)*100
fig,axs=plt.subplots(2,2,figsize=(14,8),gridspec_kw=dict(width_ratios=[1.3,1]))
for i,(run,lab,col) in enumerate(runs):
    r=res[(run,well)]; y=trace(run,well); B=b0(y)
    for j,cl in enumerate(('c1','c2')):
        ax=axs[i,j]; a,b=r['loc'][cl]; lo,hi=a-45,b+50; x=np.arange(lo,hi)
        ax.plot(x,y[lo:hi],color=col,lw=1.2,label='raw trace'); ax.plot(x,B[lo:hi],color='#999999',lw=1,ls='--',label='B0 baseline')
        top=y[lo:hi].max(); bot=min(y[lo:hi].min(),B[lo:hi].min())
        for k,(m,mc) in enumerate(M):
            bd=r['bnd'][cl].get(m)
            if bd is None: continue
            yy=bot-(k+1)*0.07*(top-bot)
            segs=bd if m=='current picker' else [bd]
            for sg in segs:
                if sg: ax.plot(sg,[yy,yy],color=mc,lw=3,solid_capstyle='butt')
            if j==0: ax.text(lo-1,yy,f"{m}  (MF {mf(r,m):.1f}%)",ha='right',va='center',fontsize=7.5,color='#191919')
        ax.set_ylim(bot-(len(M)+1)*0.07*(top-bot),top*1.05); ax.set_xlim(lo-1 if j else lo-1,hi)
        tk=[t for t in ax.get_yticks() if 0<=t<=top*1.05]; ax.set_yticks(tk)
        ax.set_title(f"021123 {well} {lab} — cluster {cl[-1]}",fontsize=9); ax.spines[['top','right']].set_visible(False)
        if i==1: ax.set_xlabel('scan (peaks move between temperatures)')
axs[0,0].legend(frameon=False,fontsize=7,loc='upper right')
plt.tight_layout(); plt.subplots_adjust(left=0.2); plt.savefig('fig_temp_overlay.png',dpi=105)
