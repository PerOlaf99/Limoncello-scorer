"""Anchored ("read it like a ladder") cluster windows.
Every anchor method gives a per-well map  x = t + k*u  (u = reference coordinate, x = scan in this well).
Templates = Per's hand bounds expressed in u.  Windows = template mapped back into each well.
-> windows.pkl : per (template-set, anchor, run, well): c1/c2 windows + areas + flags"""
import sys, pickle
sys.path.insert(0, '/tmp/claude-1000/s/238367381203/scratchpad/area/real')
import numpy as np
from methods import a_sum
from prep import RUNS, WELLS

P = pickle.load(open('prep.pkl', 'rb'))
REP = {(r['run'], r['well']): r for r in pickle.load(open('/tmp/claude-1000/s/238367381203/scratchpad/area/real/rep_results.pkl', 'rb'))}
D1, D2, T1, T2 = RUNS
SP0 = 18.0          # nominal C1 band spacing; only sets the scale of u for the 'cent+sp' anchor

# ---------------------------------------------------------------- Per's hand bounds (C1 and C2 rows)
PERB = {}
for k, r in REP.items():
    b1 = r['bnd'].get('c1', {}).get('Per hand (raw+line)'); b2 = r['bnd'].get('c2', {}).get('Per hand (raw+line)')
    if b1 and b2:
        PERB[k] = {'c1': b1, 'c2': b2}
PER_D = sorted(k for k in PERB if k[0] in (D1, D2))
PER_T = sorted(k for k in PERB if k[0] in (T1, T2))

# ---------------------------------------------------------------- cross-correlation anchor
KGRID = np.round(np.arange(0.70, 1.3501, 0.005), 3)


def _h(run, well):
    return np.sqrt(np.clip(P[(run, well)]['g0'].astype(float), 0, None))   # sqrt so C2 counts, not only C1


def _ncc(sig, tpl):
    """Pearson r of tpl against every start position of sig."""
    n = len(tpl); t = (tpl - tpl.mean()) / (tpl.std() * n)
    num = np.correlate(sig, t, 'valid')
    cs = np.cumsum(np.r_[0, sig]); cs2 = np.cumsum(np.r_[0, sig ** 2])
    m = (cs[n:] - cs[:-n]) / n; v = (cs2[n:] - cs2[:-n]) / n - m ** 2
    return num / np.sqrt(np.maximum(v, 1e-12))


XC_CACHE = {}


def xcorr(run, well, ref, stretch):
    key = (run, well, ref, stretch)
    if key in XC_CACHE: return XC_CACHE[key]
    b = PERB[ref]; u0 = b['c1'][0] - 40; u1 = b['c2'][1] + 40
    href = _h(*ref); sig = _h(run, well)
    best = (-2, 0, 1)
    for k in (KGRID if stretch else [1.0]):
        L = int(round(k * (u1 - u0)))
        tpl = np.interp(u0 + np.arange(L + 1) / k, np.arange(len(href)), href)
        r = _ncc(sig, tpl)
        lo, hi = 1700, min(len(r), 3500 - L)
        j = lo + int(np.argmax(r[lo:hi]))
        if r[j] > best[0]: best = (float(r[j]), j - k * u0, k)
    XC_CACHE[key] = best        # (r, t, k)
    return best


def amap(anchor, run, well, ref=None):
    """(t, k, found)"""
    p = P[(run, well)]
    if anchor == 'none': return 0.0, 1.0, True
    if anchor == 'apex': return float(p['apex']), 1.0, True
    if anchor == 'cent': return p['cent'], 1.0, True
    if anchor == 'cent+sp':
        return p['cent'], (p['sp'] / SP0 if np.isfinite(p['sp']) else 1.0), bool(np.isfinite(p['sp']))
    if anchor in ('xc', 'xc+st'):
        r, t, k = xcorr(run, well, ref, anchor == 'xc+st'); return t, k, r >= 0.5
    raise ValueError(anchor)


ANCHORS = ['none', 'apex', 'cent', 'cent+sp', 'xc', 'xc+st']


def template(anchor, members, ref):
    """mean over members of Per's bounds in u."""
    U = {'c1': [], 'c2': []}
    for m in members:
        t, k, f = amap(anchor, *m, ref=ref)
        # sanity rule for building the template (uses Per's bounds only): an intrinsic anchor must sit inside
        # his C1 region, an xcorr anchor must be found; otherwise this member is skipped
        if anchor in ('apex', 'cent', 'cent+sp') and not (PERB[m]['c1'][0] <= t <= PERB[m]['c1'][1]): continue
        if not f: continue
        for c in U: U[c].append([(PERB[m][c][0] - t) / k, (PERB[m][c][1] - t) / k])
    if not U['c1']: return None
    return {c: np.mean(U[c], 0) for c in U}


def window(tu, t, k, n):
    s, e = int(round(t + k * tu[0])), int(round(t + k * tu[1]))
    return max(1, min(s, n - 3)), max(2, min(e, n - 2))


def measure(run, well, W):
    p = P[(run, well)]; y = p['y'].astype(float); z0 = p['z0'].astype(float); z2 = p['z2'].astype(float); g = p['g0'].astype(float)
    out = {}
    rep = REP[(run, well)]
    for c, (s, e) in W.items():
        if e <= s + 2:
            out[c] = dict(win=(s, e), raw=np.nan, B0=np.nan, SNIP=np.nan, edge=True, miss=None); continue
        seg = g[s:e + 1]; top = seg.max()
        edge = bool(max(g[s], g[e]) > 0.25 * top)
        miss = None
        if rep['loc'] is not None and rep['snr'] >= 10:
            a, b = rep['loc'][c]; miss = not (s < a and b < e)
        out[c] = dict(win=(s, e), raw=a_sum(y, s, e, True), B0=a_sum(z0, s, e, False), SNIP=a_sum(z2, s, e, False),
                      edge=edge, miss=miss)
    return out


def run_set(tset_name, runs, members, refs, single=None):
    """members: Per (run,well) list used for templates.  Leave-one-WELL-out for Per's wells (both runs dropped).
    refs: (main ref, alt ref used when the scored well is the main ref's well).
    single: if given, use only this member (template sensitivity; no LOO)."""
    res = {}
    for anchor in ANCHORS:
        for run in runs:
            # 'none' = fixed absolute scans: template from Per's wells of this same run
            mem_run = [m for m in members if m[0] == run] if anchor == 'none' else members
            for well in WELLS:
                ref = refs[1] if well == refs[0][1] and refs[0][0] in runs else refs[0]
                if single is not None:
                    mem = [single]
                    if anchor == 'none' and (run, single[1]) in PERB: mem = [(run, single[1])]
                    if anchor in ('xc', 'xc+st'): ref = single
                else:
                    mem = [m for m in mem_run if m[1] != well]
                if not mem: continue
                tu = template(anchor, mem, ref)
                if tu is None: continue
                t, k, found = amap(anchor, run, well, ref)
                n = len(P[(run, well)]['y'])
                W = {c: window(tu[c], t, k, n) for c in tu}
                r = measure(run, well, W); r.update(found=found, t=t, k=k, ref=ref)
                res[(tset_name, anchor, run, well)] = r
    return res


if __name__ == '__main__':
    print('Per 010823 wells:', PER_D); print('Per 021123 wells:', PER_T)
    R = {}
    refD = ((D1, 'A01'), (D1, 'A02')); refT = ((T1, 'A01'), (T1, 'A02'))
    R.update(run_set('D-mean-LOO', [D1, D2], PER_D, refD))
    R.update(run_set('T-own-mean-LOO', [T1, T2], PER_T, refT))
    # transferred: 010823 template applied to the 021123 plate (no LOO needed: other plate)
    R.update(run_set('T-from-D', [T1, T2], PER_D, ((D1, 'A01'), (D1, 'A01'))))
    for m in PER_D:
        R.update(run_set(f'D-single:{m[0][-5:]}:{m[1]}', [D1, D2], PER_D, refD, single=m))
    pickle.dump(dict(R=R, PERB=PERB, XC=XC_CACHE), open('windows.pkl', 'wb'))
    print(len(R))
