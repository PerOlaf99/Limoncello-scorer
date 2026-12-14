"""Turn results.pkl into the comparison tables (tables.md + metrics.json)."""
import pickle, json, numpy as np, collections
rows=[r for r in pickle.load(open('results.pkl','rb')) if 'fail' not in r]
W={}   # (run,well) -> {'c1':row,'c2':row}
for r in rows: W.setdefault((r['run'],r['well']),{})[r['cluster']]=r
pairs={k:v for k,v in W.items() if 'c1' in v and 'c2' in v}
keys=sorted({k for r in rows for k in r['res'] if k[1]!='W5'})
col=lambda w:int(w[1:])

def rcv(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)]
    return 1.4826*np.median(np.abs(x-np.median(x)))/np.median(x) if len(x)>3 else np.nan
def cv(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)]
    return np.std(x,ddof=1)/np.mean(x) if len(x)>3 else np.nan

def val(run,well,cl,key):
    p=pairs.get((run,well)); 
    if not p: return np.nan
    v=p[cl]['res'].get(key,np.nan)
    return v if (v is not None and np.isfinite(v) and v>0) else np.nan
def mf(run,well,key):
    a=val(run,well,'c1',key); b=val(run,well,'c2',key); return b/(a+b)

# consensus MF (median over all non-fit keys) -> method-independent outlier screen (finder errors)
cons={}
for k in pairs:
    m=[mf(*k,kk) for kk in keys if kk[2] in ('A0',)]
    cons[k]=np.nanmedian(m)
def screened(run,wells):
    v=np.array([cons[(run,w)] for w in wells if (run,w) in cons]); med=np.median(v); mad=1.4826*np.median(np.abs(v-med))
    return [w for w in wells if (run,w) in cons and abs(cons[(run,w)]-med)<=3*mad]

REP=["021123_mt_nucl_#19_20Run01","021123_mt_nucl_#19_20Run02"]
DIL=["010823_mt_nucl_#19_20_dil_curveRun01","010823_mt_nucl_#19_20_dil_curveRun02","040723_mt_nucl_#19_20_dil_curveRun01","040723_mt_nucl_#19_20_dil_curveRun02"]
GRAD=["130323_mt_nucl_#19_20_grad_50_65CRun01","130323_mt_nucl_#19_20_grad_50_65CRun02","130323_mt_nucl_#19_20_grad_50_65CRun03"]
RUNPAIRS=[(DIL[0],DIL[1],'010823 R1/R2 (true replicate)'),(DIL[2],DIL[3],'040723 R1/R2'),(REP[0],REP[1],'021123 R1/R2'),(GRAD[0],GRAD[1],'130323 R1/R2'),(GRAD[1],GRAD[2],'130323 R2/R3')]
WELLS=[f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1,13)]
repw={run:screened(run,[w for w in WELLS if col(w)<=11]) for run in REP}

M={}
for key in keys:
    d={}
    # 1 well-to-well (96-replicate plate)
    c1=[];c2=[];m_=[];m_r=[]
    for run in REP:
        ws=repw[run]
        for rw in "ABCDEFGH":
            wr=[w for w in ws if w[0]==rw]
            c1.append(cv([val(run,w,'c1',key) for w in wr])); c2.append(cv([val(run,w,'c2',key) for w in wr]))
            m_.append(cv([mf(run,w,key) for w in wr])); m_r.append(rcv([mf(run,w,key) for w in wr]))
    d['cv_c1_well']=np.nanmean(c1); d['cv_c2_well']=np.nanmean(c2); d['cv_mf_well']=np.nanmean(m_); d['rcv_mf_well']=np.nanmean(m_r)
    d['mf_rep']=np.nanmedian([mf(run,w,key) for run in REP for w in repw[run]])
    d['n_rep']=sum(np.isfinite([mf(run,w,key) for w in repw[run]]).sum() for run in REP)
    # 2 run-to-run (same well re-injected)
    rr=[];ra=[]; npair=0
    for r1,r2,_ in RUNPAIRS:
        ws=[w for w in WELLS if (r1,w) in pairs and (r2,w) in pairs and abs(np.log(cons[(r1,w)]/cons[(r2,w)]))<np.log(1.5)]
        if r1 in DIL: ws=[w for w in ws if col(w)<=8]
        x=np.array([mf(r1,w,key) for w in ws]); y=np.array([mf(r2,w,key) for w in ws]); ok=np.isfinite(x)&np.isfinite(y)
        if ok.sum()>3:
            dd=(x-y)[ok]; rr.append(np.std(dd,ddof=1)/np.sqrt(2)/np.mean((x+y)[ok]/2)); npair+=ok.sum()
        a1=np.array([val(r1,w,'c1',key) for w in ws]); a2=np.array([val(r2,w,'c1',key) for w in ws]); ok=np.isfinite(a1)&np.isfinite(a2)
        if ok.sum()>3:
            lr=np.log(a1[ok]/a2[ok]); ra.append(np.std(lr-np.median(lr),ddof=1)/np.sqrt(2))
    d['cv_mf_run']=np.nanmean(rr); d['cv_c1_run']=np.nanmean(ra); d['n_runpairs']=int(npair)
    # 3 dilution curve: columns 1..8, rows = replicates
    within=[]; slopes=[]; llslope=[]; llr2=[]
    for run in DIL:
        ws=screened(run,[w for w in WELLS if col(w)<=8])
        for c in range(1,9):
            within.append(cv([mf(run,w,key) for w in ws if col(w)==c]))
        # within-row (= same capillary row) MF trend vs log amount, and log-log C2~C1 with row offsets
        A=np.array([val(run,w,'c1',key) for w in ws]); B=np.array([val(run,w,'c2',key) for w in ws]); rws=np.array([w[0] for w in ws]); ok=np.isfinite(A)&np.isfinite(B)
        if ok.sum()>8:
            la,lb=np.log10(A[ok]),np.log10(B[ok]); rr_=rws[ok]
            Xd=np.column_stack([la]+[(rr_==q).astype(float) for q in sorted(set(rr_))])
            beta,res_,*_=np.linalg.lstsq(Xd,lb,rcond=None); pred=Xd@beta
            llslope.append(beta[0]); llr2.append(1-np.sum((lb-pred)**2)/np.sum((lb-lb.mean())**2))
            m=B[ok]/(A[ok]+B[ok]); Xm=np.column_stack([np.log10(A[ok]+B[ok])]+[(rr_==q).astype(float) for q in sorted(set(rr_))])
            slopes.append(np.linalg.lstsq(Xm,m,rcond=None)[0][0]*100)
        continue
        A=np.array([val(run,w,'c1',key) for w in ws]); B=np.array([val(run,w,'c2',key) for w in ws]); ok=np.isfinite(A)&np.isfinite(B)
        if ok.sum()>8:
            la,lb=np.log10(A[ok]),np.log10(B[ok]); p=np.polyfit(la,lb,1); llslope.append(p[0])
            llr2.append(np.corrcoef(la,lb)[0,1]**2)
            m=B[ok]/(A[ok]+B[ok]); slopes.append(np.polyfit(np.log10(A[ok]+B[ok]),m,1)[0]*100)
    d['cv_mf_dil_within']=np.nanmedian(within); d['dil_loglog_slope']=np.nanmean(llslope); d['dil_loglog_r2']=np.nanmean(llr2)
    d['dil_mf_trend_pp_per_decade']=np.nanmean(slopes)
    # 4 agreement with Per (area of the same cluster)
    pa=[];pm=[]
    for r in rows:
        if r['per_bounds'] and key in r['res'] and np.isfinite(r['res'][key]) and r['res'][key]>0:
            pa.append(r['res'][key]/r['per_area']-1)
    for (run,well),p in pairs.items():
        if p['c1']['per_bounds'] and p['c2']['per_bounds']:
            pmf=p['c2']['per_area']/(p['c1']['per_area']+p['c2']['per_area']); m=mf(run,well,key)
            if np.isfinite(m): pm.append((m-pmf)*100)
    pa=np.array(pa); pm=np.array(pm)
    d['per_area_bias']=np.mean(pa) if len(pa) else np.nan; d['per_area_loa']=1.96*np.std(pa,ddof=1) if len(pa)>2 else np.nan
    d['per_mf_bias_pp']=np.mean(pm) if len(pm) else np.nan; d['per_mf_loa_pp']=1.96*np.std(pm,ddof=1) if len(pm)>2 else np.nan
    d['n_per']=len(pa); d['n_per_mf']=len(pm)
    # failures
    tot=len(rows); fails=sum(1 for r in rows if not (key in r['res'] and np.isfinite(r['res'][key]) and r['res'][key]>0))
    d['fail_frac']=fails/tot
    M[key]=d

# Per's own W5 reproducibility (only wells he measured)
def w5():
    out={}
    for key in [('P0','W5','A0'),('P1-B0','W5','A0'),('P1-B1','W5','A0'),('P0','W5','A6e'),('P0','W5','A6g'),('P0','W2-1','A0'),('P1-B0','W2-1','A0'),('P1-B0','W1','A0'),('P0','W1','A0'),('P0','W0','A0')]:
        dd=[]
        for r1,r2,_ in RUNPAIRS:
            for w in WELLS:
                if (r1,w) in pairs and (r2,w) in pairs and pairs[(r1,w)]['c1']['per_bounds'] and pairs[(r2,w)]['c1']['per_bounds'] and pairs[(r1,w)]['c2']['per_bounds'] and pairs[(r2,w)]['c2']['per_bounds']:
                    k5=key
                    x,y=mf(r1,w,k5),mf(r2,w,k5)
                    if np.isfinite(x) and np.isfinite(y): dd.append((x,y,r1[:6],w))
        if dd:
            a=np.array([[x,y] for x,y,_,_ in dd])
            out[str(key)]=dict(n=len(dd),cv_run=float(np.std(a[:,0]-a[:,1],ddof=1)/np.sqrt(2)/a.mean()),pairs=[(r,w,round(x*100,2),round(y*100,2)) for x,y,r,w in dd])
    return out

# sub-peak (doublet) fraction reproducibility on the 96-replicate plate
def subfrac():
    out={}
    sk=sorted({k for r in rows for k in r['sub']})
    for cl in ('c1','c2'):
        for k in sk+['CUR']:
            vals=[]
            for run in REP:
                v=[]
                for w in repw[run]:
                    r=pairs[(run,w)][cl]
                    if k=='CUR':
                        c=r.get('cur')
                        if not c or None in c: v.append(np.nan); continue
                        s1,s2=c[0]['area'],c[1]['area']
                    else:
                        s=r['sub'].get(k)
                        if s is None: v.append(np.nan); continue
                        s1,s2=s
                    v.append(s2/(s1+s2) if np.isfinite(s1) and np.isfinite(s2) and s1+s2>0 else np.nan)
                vals.append(v)
            out[(cl,k)]=dict(cv=np.nanmean([cv(v) for v in vals]),med=np.nanmedian(np.concatenate(vals)),
                            fail=float(np.mean(~np.isfinite(np.concatenate(vals)))))
    return out

def shifts():
    out=collections.defaultdict(list)
    for r in rows:
        for k,v in r['shift'].items(): out[k].append(v)
    return {k:(float(np.nanmedian([x[0] for x in v])),float(np.nanpercentile([x[0] for x in v],90)),float(np.nanmedian([x[1] for x in v]))) for k,v in out.items()}

def smoothing():
    out={}
    for pre in ['P2-B0-SG7','P2-B0-SG15','P2-B0-G7','P2-B0-G15','P2-B1-SG7','P2-B1-SG15','P2-B1-G7']:
        ref='P1-B0' if '-B0-' in pre else 'P1-B1'
        for wn in ['W2-1','W1','W5','W0']:
            rat=[r['res'][(pre,wn,'A0')]/r['res'][(ref,wn,'A0')] for r in rows if (pre,wn,'A0') in r['res'] and (ref,wn,'A0') in r['res'] and r['res'][(ref,wn,'A0')]>0]
            if rat: out[(pre,wn)]=(float(np.median(rat)),float(np.percentile(rat,5)),float(np.percentile(rat,95)))
    return out

def small_peaks():
    # C2 area under each baseline relative to P0 (local line) with the same boundary W2-1; binned by C2 height proxy
    out={}
    c2=[r for r in rows if r['cluster']=='c2' and ('P0','W2-1','A0') in r['res']]
    h=np.array([r['res'][('P1-B0','W2-1','A0')] for r in c2])
    bins=np.percentile(h,[0,33,67,100])
    for pre in ['P1-B0','P1-B1','P1-B2','P1-B0+B4']:
        rr=np.array([r['res'].get((pre,'W2-1','A0'),np.nan)/r['res'][('P0','W2-1','A0')] for r in c2])
        out[pre]=[float(np.nanmedian(rr[(h>=bins[i])&(h<=bins[i+1])])) for i in range(3)]
    out['bins']=[float(b) for b in bins]
    return out

def timing():
    t=collections.defaultdict(list)
    for r in rows:
        for k,v in r['timing'].items(): t[str(k)].append(v)
        t['B1 arPLS (whole trace)'].append(r['t_B1']); t['B2 SNIP (whole trace)'].append(r['t_B2'])
    return {k:float(np.median(v))*1e3 for k,v in t.items()}

def varcomp(key):
    """MF variance components on 021123 R1/R2: well-to-well, run-to-run (same well), method (spread over a method family per trace)"""
    ws=[w for w in WELLS if col(w)<=11 and (REP[0],w) in pairs and (REP[1],w) in pairs and abs(np.log(cons[(REP[0],w)]/cons[(REP[1],w)]))<np.log(1.5)]
    X=np.array([[mf(REP[0],w,key),mf(REP[1],w,key)] for w in ws]); X=X[np.all(np.isfinite(X),1)]
    run_var=np.var(X[:,0]-X[:,1],ddof=1)/2
    tot_var=np.var(X.ravel(),ddof=1)
    well_var=max(0,np.var(X.mean(1),ddof=1)-run_var/2)
    return dict(n=len(X),sd_run_pp=np.sqrt(run_var)*100,sd_well_pp=np.sqrt(well_var)*100,mean_pp=X.mean()*100)
def method_sd():
    fam=[k for k in keys if k[2]=='A0' and k[0] in ('P0','P1-B0','P1-B1','P1-B2','P2-B0-SG7') and k[1] in ('W0','W1','W3-1','W3-1.5','W4')]
    sds=[]
    for run in REP:
        for w in repw[run]:
            v=[mf(run,w,k) for k in fam]; sds.append(np.nanstd(v))
    return float(np.median(sds)*100), len(fam)

res=dict(M=M,w5=w5(),sub=subfrac(),shift=shifts(),smooth=smoothing(),small=small_peaks(),time=timing(),
         vc={str(k):varcomp(k) for k in [('P0','W2-1','A0'),('P1-B0','W2-1','A0'),('P0','W1','A0'),('P1-B0','W1','A0')]},
         method_sd=method_sd(), nwells={r:len(repw[r]) for r in REP})
pickle.dump(res,open('metrics.pkl','wb'))
print('done')

# ---- extra: per-run-pair breakdown + paired bootstrap vs the current automatic method, d2 capture vs height
SEL=[('P0','W5','A0'),('P0','CUR','A0'),('P0','CURd2','A0'),('P0','W1','A0'),('P0','W0','A0'),('P1-B0','W1','A0'),('P1-B0','W0','A0'),('P1-B0','W3-1','A0'),('P1-B0','W3-1.5','A0'),
     ('P1-B0','W4','A0'),('P1-B0','W2-5','A0'),('P1-B0','W2-1','A0'),('P1-B1','W1','A0'),('P1-B1','W3-1','A0'),('P1-B2','W1','A0'),('P1-B2','W3-1','A0'),('P1-B0+B4','W1','A0'),
     ('P2-B0-SG7','W1','A0'),('P2-B0-SG7','W3-1','A0'),('P2-B0-G15','W3-1','A0'),('P0','W2-1','A4'),('P0','W2-1','A6g'),('P0','W2-1','A6e'),('P1-B1','W2-1','A6e'),('P1-B0','W1','A1')]
def pair_diffs(key,r1,r2):
    ws=[w for w in WELLS if (r1,w) in pairs and (r2,w) in pairs and abs(np.log(cons[(r1,w)]/cons[(r2,w)]))<np.log(1.5)]
    if r1 in DIL: ws=[w for w in ws if col(w)<=8]
    return {w:(mf(r1,w,key),mf(r2,w,key)) for w in ws}
breakdown={}
for key in SEL:
    b={}
    for r1,r2,lab in RUNPAIRS:
        d=pair_diffs(key,r1,r2); a=np.array([v for v in d.values() if np.all(np.isfinite(v))])
        b[lab]=(np.std(a[:,0]-a[:,1],ddof=1)/np.sqrt(2)/a.mean(), len(a)) if len(a)>3 else (np.nan,len(a))
    breakdown[key]=b
# paired bootstrap of run-to-run CV(MF) difference vs ('P0','W1','A0'), pooled over run pairs
rng=np.random.default_rng(1)
def pooled(key):
    out=[]
    for r1,r2,lab in RUNPAIRS:
        d=pair_diffs(key,r1,r2)
        for w,v in d.items(): out.append((lab,w,v[0],v[1]))
    return out
ref={(l,w):(x,y) for l,w,x,y in pooled(('P0','W1','A0'))}
boot={}
for key in SEL:
    cur={(l,w):(x,y) for l,w,x,y in pooled(key)}
    common=[k for k in cur if k in ref and np.all(np.isfinite(cur[k])) and np.all(np.isfinite(ref[k]))]
    A=np.array([cur[k] for k in common]); B=np.array([ref[k] for k in common])
    f=lambda X:np.std(X[:,0]-X[:,1],ddof=1)/np.sqrt(2)/X.mean()
    bs=[]
    for _ in range(1000):
        i=rng.integers(0,len(A),len(A)); bs.append(f(A[i])-f(B[i]))
    boot[key]=(f(A),f(B),np.percentile(bs,2.5),np.percentile(bs,97.5),len(A))
# d2 capture vs height (P0): A(W0)/A(W1) and current-picker CURd2/CUR
cap=[]
for r in rows:
    k0,k1=('P0','W0','A0'),('P0','W1','A0')
    if k0 in r['res'] and r['res'][k1]>0:
        h=r['res'][('P1-B0','W1','A0')]
        cap.append((r['cluster'],h,r['res'][k0]/r['res'][k1], r['res'].get(('P0','CURd2','A0'),np.nan)/r['res'][k1], r['res'].get(('P0','CUR','A0'),np.nan)/r['res'][k1]))
res.update(breakdown=breakdown,boot=boot,cap=cap,SEL=SEL)
pickle.dump(res,open('metrics.pkl','wb'))
print('extra done')
