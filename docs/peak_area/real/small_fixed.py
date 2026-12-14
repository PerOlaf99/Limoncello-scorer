"""Baseline choice vs peak size with the boundaries held fixed (B0-guided W1 bounds) -> pure baseline effect."""
import pickle,numpy as np
from common import trace
from methods import b0,arpls,snip,a_sum
rows=[r for r in pickle.load(open('results.pkl','rb')) if 'fail' not in r]
out=[]
done={}
for r in rows:
    if ('P1-B0','W1') not in r['bnd']: continue
    s,e=r['bnd'][('P1-B0','W1')]
    k=(r['run'],r['well'])
    if k not in done:
        y=trace(*k); done={k:(y,b0(y),arpls(y),snip(y))}
    y,B0,B1,B2=done[k]
    ref=a_sum(y-B0,s,e,False)
    out.append((r['cluster'],ref,a_sum(y,s,e,True)/ref,a_sum(y-B1,s,e,False)/ref,a_sum(y-B2,s,e,False)/ref))
o=np.array([(x[0]=='c2',)+tuple(x[1:]) for x in out],float)
qs=np.percentile(o[:,1],[0,10,25,50,75,90,100])
print('area bins (B0 area):',[int(q) for q in qs])
print('bin   n   raw+local/B0   arPLS/B0   SNIP/B0')
for i in range(6):
    m=(o[:,1]>=qs[i])&(o[:,1]<=qs[i+1]); print(i,m.sum(),' '.join('%.3f [%.3f-%.3f]'%(np.median(o[m,j]),np.percentile(o[m,j],10),np.percentile(o[m,j],90)) for j in (2,3,4)))
pickle.dump(o,open('small_fixed.pkl','wb'))
