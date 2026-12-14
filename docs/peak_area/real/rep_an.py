"""Tables for reproducibility (010823) and temperature robustness (021123)."""
import pickle,numpy as np
from rep import METH
res=pickle.load(open('rep_results.pkl','rb'))
I={(r['run'],r['well']):r for r in res}
D1,D2="010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02"
T1,T2="021123_mt_nucl_#19_20Run01","021123_mt_nucl_#19_20Run02"
ALL=METH+['Per hand (raw+line)','Per bounds, B0']
WELLS=[f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1,13)]
def area(r,cl,m):
    v=r['A'].get(cl,{}).get(m,np.nan); return v if np.isfinite(v) and v>0 else np.nan
def mf(r,m):
    a,b=area(r,'c1',m),area(r,'c2',m); return b/(a+b)*100
def same_layout(r1,r2,tol=5):
    """positional, method-neutral check that the same clusters were found in both runs of an identical plate"""
    l1,l2=r1['loc'],r2['loc']
    d=lambda l:(l['c1'][1]-l['c1'][0], l['c2'][0]-l['c1'][0], l['c2'][1]-l['c2'][0])
    return all(abs(x-y)<=tol for x,y in zip(d(l1),d(l2)))
def pcv(x1,x2):
    """pooled paired CV: RMS over wells of |x1-x2|/sqrt2 / mean(x1,x2)"""
    c=np.abs(x1-x2)/np.sqrt(2)/((x1+x2)/2); return np.sqrt(np.nanmean(c**2))*100
def rep_table(maxcol,screen):
    pairs=[(I[(D1,w)],I[(D2,w)]) for w in WELLS if int(w[1:])<=maxcol and I[(D1,w)]['loc'] and I[(D2,w)]['loc']
           and I[(D1,w)]['snr']>=10 and I[(D2,w)]['snr']>=10 and (not screen or same_layout(I[(D1,w)],I[(D2,w)]))]
    rows=[]
    for m in ALL:
        P=[(a,b) for a,b in pairs if all(np.isfinite(area(x,c,m)) for x in (a,b) for c in ('c1','c2'))]
        if len(P)<3: continue
        A1={c:np.array([area(a,c,m) for a,b in P]) for c in ('c1','c2')}; A2={c:np.array([area(b,c,m) for a,b in P]) for c in ('c1','c2')}
        # plate-median normalisation (medians over ALL located wells of that run, this method)
        def med(run,c): return np.nanmedian([area(r,c,m) for r in res if r['run']==run and r['loc'] and r['col']<=maxcol])
        n1={c:A1[c]/med(D1,c) for c in A1}; n2={c:A2[c]/med(D2,c) for c in A2}
        M1=np.array([mf(a,m) for a,b in P]); M2=np.array([mf(b,m) for a,b in P]); d=M2-M1
        rows.append((m,len(P),pcv(A1['c1'],A2['c1']),pcv(A1['c2'],A2['c2']),pcv(n1['c1'],n2['c1']),pcv(n1['c2'],n2['c2']),pcv(M1,M2),d.mean(),d.std(ddof=1),len(pairs)))
    return rows
def temp_table(screen):
    out=[]
    for m in ALL:
        d=[]
        for w in WELLS:
            if int(w[1:])>11: continue
            a,b=I[(T1,w)],I[(T2,w)]
            if not (a['loc'] and b['loc'] and a['snr']>=10 and b['snr']>=10): continue
            x,y=mf(a,m),mf(b,m)
            if not (np.isfinite(x) and np.isfinite(y)): continue
            if screen:
                cx=np.nanmedian([mf(a,k) for k in METH[:7]]); cy=np.nanmedian([mf(b,k) for k in METH[:7]])
                if abs(np.log(cx/cy))>np.log(1.5): continue
            d.append(y-x)
        d=np.array(d)
        if len(d)>=3: out.append((m,len(d),d.mean(),d.std(ddof=1),1.4826*np.median(np.abs(d-np.median(d)))))
    return out
L=[]
for maxcol in (8,10):
    for screen in (True,False):
        rows=rep_table(maxcol,screen)
        L.append(f"\n**010823 R1 vs R2, columns 1–{maxcol}, {'same-layout screen' if screen else 'no screen'}** ({rows[0][-1]} well pairs with both runs located, C2 SNR ≥ 10; n per method in column 2)\n")
        L.append("| method | n | CV C1 area | CV C2 area | CV C1 area, plate-median normalised | CV C2 area, normalised | CV MF | R2−R1 MF, mean ± SD (pp) |")
        L.append("|---|---|---|---|---|---|---|---|")
        for m,n,c1,c2,n1,n2,cm,dm,ds,_ in rows:
            L.append(f"| {m} | {n} | {c1:.1f}% | {c2:.1f}% | {n1:.1f}% | {n2:.1f}% | {cm:.1f}% | {dm:+.2f} ± {ds:.2f} |")
for screen in (True,False):
    L.append(f"\n**021123 R1 (CTCE 55–52) vs R2 (56–53), columns 1–11, {'consensus screen (×1.5)' if screen else 'no screen'}**\n")
    L.append("| method | n wells | R2−R1 MF mean (pp) | SD (pp) | robust SD (pp) |"); L.append("|---|---|---|---|---|")
    for m,n,a,s,r in temp_table(screen): L.append(f"| {m} | {n} | {a:+.2f} | {s:.2f} | {r:.2f} |")
open('rep_tables.md','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
