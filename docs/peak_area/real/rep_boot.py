"""paired bootstrap: CV(MF) difference vs raw+line valley on 010823 (cols 1-8, same-layout screen) and SD of the temp difference on 021123"""
import numpy as np
from rep_an import *
rng=np.random.default_rng(0)
pairs=[(I[(D1,w)],I[(D2,w)]) for w in WELLS if int(w[1:])<=8 and I[(D1,w)]['loc'] and I[(D2,w)]['loc'] and I[(D1,w)]['snr']>=10 and I[(D2,w)]['snr']>=10 and same_layout(I[(D1,w)],I[(D2,w)])]
ref='raw+line valley'
for m in METH:
    P=[(a,b) for a,b in pairs if all(np.isfinite(mf(x,k)) for x in (a,b) for k in (m,ref))]
    X=np.array([[mf(a,m),mf(b,m),mf(a,ref),mf(b,ref)] for a,b in P])
    f=lambda X:pcv(X[:,0],X[:,1])-pcv(X[:,2],X[:,3])
    bs=[f(X[rng.integers(0,len(X),len(X))]) for _ in range(2000)]
    print('%-36s dCV(MF) %+.1f pp [%+.1f, %+.1f] n=%d'%(m,f(X),*np.percentile(bs,[2.5,97.5]),len(X)))
