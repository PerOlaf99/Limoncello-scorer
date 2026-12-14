"""Split the earlier pooled 236-pair run-to-run table into true replicate (010823) vs changed-condition pairs."""
import numpy as np, pickle
import analyze as A
L=["| method | 010823 R1/R2 true replicate: CV(MF), n | changed-condition pairs pooled (040723, 021123, 130323×2): CV(MF), n | all 5 pooled (old table) |","|---|---|---|---|"]
for k in [('P0','CUR','A0'),('P0','W1','A0'),('P0','W0','A0'),('P1-B0','W1','A0'),('P1-B0','W3-1','A0'),('P1-B2','W3-1','A0'),('P1-B1','W1','A0'),('P0','W2-1','A6e')]:
    rep=[];chg=[]
    for r1,r2,lab in A.RUNPAIRS:
        d=A.pair_diffs(k,r1,r2); a=[v for v in d.values() if np.all(np.isfinite(v))]
        (rep if r1.startswith('010823') else chg).extend(a)
    f=lambda a:(np.std(np.subtract(*np.array(a).T),ddof=1)/np.sqrt(2)/np.mean(a)*100,len(a))
    r,c=f(rep),f(chg); al=f(rep+chg)
    L.append(f"| `{'/'.join(k)}` | {r[0]:.1f}% ({r[1]}) | {c[0]:.1f}% ({c[1]}) | {al[0]:.1f}% ({al[1]}) |")
open('split_pooled.md','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
