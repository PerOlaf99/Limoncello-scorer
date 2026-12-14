"""Baselines, smoothing, boundary finders and area estimators (all self-contained, numpy/scipy only)."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.signal import savgol_filter
from scipy.optimize import least_squares
from scipy.special import erfc
import sys; sys.path.insert(0,'/home/per/Limoncello-scorer')
from analyzer_core import background_baseline

# ---------------------------------------------------------------- baselines
def b0(y):                       # current analyzer_core opening, width 101
    return background_baseline(y, 101)

def arpls(y, lam=1e5, ratio=1e-3, niter=30):
    """Baek et al. 2015 asymmetrically reweighted penalized least squares."""
    y=np.asarray(y,float); n=len(y); D=sparse.diags([1,-2,1],[0,-1,-2],shape=(n,n-2)); H=lam*D.dot(D.T)
    w=np.ones(n)
    for _ in range(niter):
        W=sparse.spdiags(w,0,n,n); z=spsolve((W+H).tocsc(), w*y)
        d=y-z; dn=d[d<0]
        if dn.size<2: break
        m,s=dn.mean(),dn.std()+1e-9
        wt=1.0/(1.0+np.exp(np.clip(2*(d-(2*s-m))/s,-50,50)))
        if np.linalg.norm(w-wt)/np.linalg.norm(w)<ratio: w=wt; break
        w=wt
    return z

def snip(y, half=25):
    """Ryan et al. 1988 SNIP with LLS transform, decreasing window (Morhac)."""
    v=np.log(np.log(np.sqrt(np.maximum(y,0)+1)+1)+1)
    n=len(v)
    for p in range(half,0,-1):
        a=np.empty(n); a[:]=v
        m=(v[:-2*p]+v[2*p:])/2.0
        a[p:n-p]=np.minimum(v[p:n-p],m)
        v=a
    return (np.exp(np.exp(v)-1)-1)**2-1

BASELINES={'B0':b0,'B1':arpls,'B2':snip}

def smooth(z, kind):
    if kind is None or kind=='none': return z
    k,w=kind.split(':'); w=int(w)
    if k=='SG': return savgol_filter(z,w,3,mode='interp')
    if k=='G':  return gaussian_filter1d(z,w/4.0,mode='nearest',truncate=2.0)  # same as smooth_display "Gaussian"
    raise ValueError(kind)

# ---------------------------------------------------------------- boundaries
# each takes guide g (baseline-corrected, lightly smoothed), the cluster sub-peak apexes (a,b),
# returns (start, end) inclusive scans
def _outer(g,a,b):
    top=max(g[a],g[b]); return top

def w_thresh(g,a,b,k):
    top=_outer(g,a,b); th=k/100.0*top; n=len(g)
    s=a
    while s>0 and g[s]>th and a-s<150: s-=1
    e=b
    while e<n-1 and g[e]>th and e-b<150: e+=1
    return s,e

def w_valley(g,a,b,cap=60):
    """valley-to-valley at cluster level: walk outward on a 5-scan moving average until it turns up
    (after it has dropped below 50% of the outer apex) or settles."""
    ys=uniform_filter1d(g,5,mode='nearest'); n=len(g)
    def walk(p,step):
        top=ys[p]; i=p; armed=False
        while 0<i+step<n-1 and abs(i-p)<cap:
            i+=step
            if ys[i]<0.5*top: armed=True
            if armed and ys[i+step]>=ys[i]: break
        return i
    return walk(a,-1), walk(b,+1)

def w_fwhm(g,a,b,m):
    def hw(p,step):
        h=g[p]/2; i=p
        while 0<i<len(g)-1 and g[i]>h and abs(i-p)<60: i+=step
        return abs(i-p)
    fl=2*hw(a,-1); fr=2*hw(b,+1)
    return int(round(a-m*fl)), int(round(b+m*fr))

def w_d1(g,a,b,k=3.0):
    """first-derivative bounds: beyond the outer inflection, stop where |slope| < k*noise(slope)."""
    d1=np.gradient(gaussian_filter1d(g,1.0)); s1=1.4826*np.median(np.abs(d1-np.median(d1)))
    n=len(g)
    i=a; 
    while i>1 and not (d1[i]>0 and g[i]<0.5*g[a]): i-=1   # get onto the lower flank
    while i>1 and d1[i]>k*s1 and a-i<150: i-=1
    j=b
    while j<n-2 and not (d1[j]<0 and g[j]<0.5*g[b]): j+=1
    while j<n-2 and -d1[j]>k*s1 and j-b<150: j+=1
    return i,j

def w_d2(z,a,b,left,right):
    """current genotyping.PeakPicker._d2/_onset_end recipe (SG 7/2, gradient twice, 3*MAD),
    searching inward from the valley bounds (left,right)."""
    yy=savgol_filter(z,7,2,mode='interp'); d2=np.gradient(np.gradient(yy))
    s2=1.4826*np.median(np.abs(d2-np.median(d2))); th=3*s2
    on=None
    for i in range(left,max(left,a-1)):
        if d2[i]>th and d2[i+1]>th: on=i;break
    en=None
    for i in range(right,b+1,-1):
        if d2[i]>th and d2[i-1]>th: en=i;break
    return (left if on is None else on),(right if en is None else en)

# ---------------------------------------------------------------- areas
def a_sum(z,s,e,local):
    xs=np.arange(s,e+1)
    bl=np.linspace(z[s],z[e],e-s+1) if local else 0.0
    return float(np.sum(np.clip(z[xs]-bl,0,None)))

def a_trap(z,s,e,local):
    xs=np.arange(s,e+1)
    bl=np.linspace(z[s],z[e],e-s+1) if local else 0.0
    return float(np.trapezoid(z[xs]-bl))

def perp_split(z,s,e,a,b,local):
    """perpendicular drop at the minimum between the two sub-peaks; returns (area1, area2)"""
    v=a+int(np.argmin(z[a:b+1]))
    xs=np.arange(s,e+1); bl=np.linspace(z[s],z[e],e-s+1) if local else np.zeros(e-s+1)
    q=np.clip(z[xs]-bl,0,None)
    return float(q[:v-s].sum()), float(q[v-s:].sum())

def gauss_single(z,s,e,a,b):
    """current-style (_gauss_fit): one Gaussian+offset per sub-peak over its own perpendicular-drop span."""
    v=a+int(np.argmin(z[a:b+1])); out=[]
    for (lo,hi,p) in ((s,v,a),(v,e,b)):
        xs=np.arange(lo,hi+1); yv=z[xs]
        if xs.size<5: out.append(np.nan); continue
        f=lambda q: q[0]*np.exp(-(xs-q[1])**2/(2*q[2]**2))+q[3]-yv
        try:
            r=least_squares(f,[z[p]-min(yv),p,max(2,(hi-lo)/4),min(yv)],max_nfev=400)
            A,mu,sg,_=r.x; out.append(abs(A*sg)*np.sqrt(2*np.pi))
        except Exception: out.append(np.nan)
    return tuple(out)

def _emg(x,h,mu,sg,tau):
    """exponentially modified Gaussian with area h (tail to the right), log-space erfcx form"""
    from scipy.special import erfcx
    tau=max(tau,1e-3); sg=max(sg,1e-3)
    zz=(mu-x)/(np.sqrt(2)*sg)+sg/(np.sqrt(2)*tau)
    # h/(2tau)*exp(arg)*erfc(zz) == h/(2tau)*exp(-((x-mu)/sg)^2/2)*erfcx(zz)
    out=np.empty_like(np.asarray(x,float))
    pos=zz>=0
    out[pos]=h/(2*tau)*np.exp(-0.5*((x[pos]-mu)/sg)**2)*erfcx(zz[pos])
    arg=(mu-x[~pos])/tau+sg*sg/(2*tau*tau)
    out[~pos]=h/(2*tau)*np.exp(arg)*erfc(zz[~pos])
    return out

def multi_fit(z,s,e,a,b,kind='gauss',linear=True):
    """joint fit of both sub-peaks (+ linear baseline if `linear`).  Returns (area1, area2, ok)."""
    xs=np.arange(s,e+1).astype(float); yv=z[s:e+1]
    sg0=max(1.5,(b-a)/3.0)
    if kind=='gauss':
        def model(q):
            m=q[0]*np.exp(-(xs-q[1])**2/(2*q[2]**2))+q[3]*np.exp(-(xs-q[4])**2/(2*q[5]**2))
            return m
        q0=[z[a],a,sg0,z[b],b,sg0]; lb=[0,a-6,0.7,0,b-6,0.7]; ub=[np.inf,a+6,25,np.inf,b+6,25]
        area=lambda q:(q[0]*q[2]*np.sqrt(2*np.pi), q[3]*q[5]*np.sqrt(2*np.pi))
    else:  # EMG, shared sigma and tau (same fragment family)
        def model(q):
            return _emg(xs,q[0],q[1],q[2],q[4])+_emg(xs,q[3],q[5],q[2],q[4])
        A0=z[a]*sg0*2.5; B0=z[b]*sg0*2.5
        q0=[A0,a-1,sg0,B0,2.0,b-1]; lb=[0,a-8,0.7,0,0.05,b-8]; ub=[np.inf,a+4,20,np.inf,30,b+4]
        area=lambda q:(q[0],q[3])
    nb=2 if linear else 0
    def res(p):
        q=p[:len(q0)]; base=(p[-2]+p[-1]*(xs-s)) if linear else 0
        return model(q)+base-yv
    p0=list(q0)+([min(yv[0],yv[-1]),(yv[-1]-yv[0])/max(1,e-s)] if linear else [])
    lbb=lb+([-np.inf,-np.inf] if linear else []); ubb=ub+([np.inf,np.inf] if linear else [])
    p0=np.clip(p0,np.array(lbb)+1e-9,np.array(ubb)-1e-9)
    try:
        r=least_squares(res,p0,bounds=(lbb,ubb),max_nfev=600,x_scale='jac')
        a1,a2=area(r.x[:len(q0)])
        rr=1-np.sum(r.fun**2)/np.sum((yv-yv.mean())**2)
        return float(a1),float(a2),bool(r.success and rr>0.9)
    except Exception:
        return np.nan,np.nan,False
