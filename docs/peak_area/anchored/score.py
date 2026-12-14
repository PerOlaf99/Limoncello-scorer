"""Score anchored windows: 010823 replicate CVs (+ paired bootstrap vs B0 valley / SNIP apex+-1FWHM),
021123 temperature pair, template sensitivity, failure counts.  -> tables.md, scores.pkl"""
import pickle, numpy as np
from prep import RUNS, WELLS
D1, D2, T1, T2 = RUNS
W = pickle.load(open('windows.pkl', 'rb')); R = W['R']
REP = {(r['run'], r['well']): r for r in pickle.load(open('/tmp/claude-1000/s/238367381203/scratchpad/area/real/rep_results.pkl', 'rb'))}
ANCH = ['none', 'apex', 'cent', 'cent+sp', 'xc', 'xc+st']
ANAME = {'none': 'no anchor (fixed scans/run)', 'apex': 'C1 tallest-band apex (shift)', 'cent': 'C1 centroid (shift)',
         'cent+sp': 'C1 centroid + stretch by C1 band spacing', 'xc': 'xcorr to template well (shift)',
         'xc+st': 'xcorr to template well (shift+stretch)'}
AREAS = ['raw', 'B0', 'SNIP']
ARNAME = {'raw': 'raw+line', 'B0': 'B0 sum', 'SNIP': 'SNIP sum'}
COMP = ['B0 valley', 'SNIP apex±1FWHM', 'raw+line valley']
rng = np.random.default_rng(1)


def pos(x): return x if np.isfinite(x) and x > 0 else np.nan


def get(src, run, well, c):
    """area for 'method' src = (tset, anchor, area) or comparator name"""
    if isinstance(src, tuple):
        r = R.get((src[0], src[1], run, well))
        return np.nan if r is None or not r['found'] else pos(r[c][src[2]])
    return pos(REP[(run, well)]['A'].get(c, {}).get(src, np.nan))


def mfv(src, run, well):
    a, b = get(src, run, well, 'c1'), get(src, run, well, 'c2'); return b / (a + b) * 100


def pcv_terms(x1, x2):
    return (np.abs(x1 - x2) / np.sqrt(2) / ((x1 + x2) / 2)) ** 2


def pcv(x1, x2): return np.sqrt(np.mean(pcv_terms(x1, x2))) * 100


def same_layout(r1, r2, tol=5):
    d = lambda l: (l['c1'][1] - l['c1'][0], l['c2'][0] - l['c1'][0], l['c2'][1] - l['c2'][0])
    return all(abs(x - y) <= tol for x, y in zip(d(r1['loc']), d(r2['loc'])))


def wellset(kind, maxcol, r1=D1, r2=D2):
    out = []
    for w in WELLS:
        if int(w[1:]) > maxcol: continue
        a, b = REP[(r1, w)], REP[(r2, w)]
        loc = a['loc'] is not None and b['loc'] is not None and a['snr'] >= 10 and b['snr'] >= 10
        if kind == 'all': out.append(w)
        elif kind == 'loc' and loc: out.append(w)
        elif kind == 'scr' and loc and same_layout(a, b): out.append(w)
    return out


def rep_stats(src, wells):
    ok = [w for w in wells if all(np.isfinite(get(src, r, w, c)) for r in (D1, D2) for c in ('c1', 'c2'))]
    if len(ok) < 3: return None
    A = {(r, c): np.array([get(src, r, w, c) for w in ok]) for r in (D1, D2) for c in ('c1', 'c2')}
    N = {k: v / np.median(v) for k, v in A.items()}
    M1 = np.array([mfv(src, D1, w) for w in ok]); M2 = np.array([mfv(src, D2, w) for w in ok])
    return dict(n=len(ok), wells=ok, c1=pcv(A[(D1, 'c1')], A[(D2, 'c1')]), c2=pcv(A[(D1, 'c2')], A[(D2, 'c2')]),
                n1=pcv(N[(D1, 'c1')], N[(D2, 'c1')]), n2=pcv(N[(D1, 'c2')], N[(D2, 'c2')]),
                mf=pcv(M1, M2), dm=np.mean(M2 - M1), ds=np.std(M2 - M1, ddof=1), terms=pcv_terms(M1, M2), ok=ok)


def boot(srcA, srcB, wells, nb=4000):
    ok = [w for w in wells if all(np.isfinite(get(s, r, w, c)) for s in (srcA, srcB) for r in (D1, D2) for c in ('c1', 'c2'))]
    tA = rep_stats(srcA, ok)['terms']; tB = rep_stats(srcB, ok)['terms']
    d0 = np.sqrt(tA.mean()) * 100 - np.sqrt(tB.mean()) * 100
    idx = rng.integers(0, len(ok), (nb, len(ok)))
    d = np.sqrt(tA[idx].mean(1)) * 100 - np.sqrt(tB[idx].mean(1)) * 100
    return len(ok), d0, np.percentile(d, 2.5), np.percentile(d, 97.5)


def fail_stats(tset, anchor, runs, maxcol):
    """edge: window edge > 25% of the window max (cuts a band or sits on a neighbour);
    miss: a band the finder located (C2 SNR>=10) lies outside the window; nf: anchor not found."""
    E = {'c1': 0, 'c2': 0}; M = {'c1': 0, 'c2': 0}; nm = 0; n = 0; nf = 0
    for run in runs:
        for w in WELLS:
            if int(w[1:]) > maxcol: continue
            r = R.get((tset, anchor, run, w))
            if r is None: continue
            if not r['found']: nf += 1; continue
            n += 1
            for c in E:
                E[c] += r[c]['edge']
            if r['c1']['miss'] is not None:
                nm += 1
                for c in M: M[c] += r[c]['miss']
    return dict(n=n, nf=nf, e1=E['c1'], e2=E['c2'], nm=nm, m1=M['c1'], m2=M['c2'])


def temp_stats(src, wells):
    d = []
    for w in wells:
        x, y = mfv(src, T1, w), mfv(src, T2, w)
        if np.isfinite(x) and np.isfinite(y): d.append(y - x)
    d = np.array(d)
    if len(d) < 3: return None
    return len(d), d.mean(), d.std(ddof=1), 1.4826 * np.median(np.abs(d - np.median(d)))


def temp_sets():
    allw = [w for w in WELLS if int(w[1:]) <= 11]
    cons = []
    meth7 = ['current picker', 'raw+line valley', 'raw+line d2', 'B0 valley', 'B0 apex±1FWHM', 'B0+offset valley', 'SNIP apex±1FWHM']
    for w in allw:
        a, b = REP[(T1, w)], REP[(T2, w)]
        if not (a['loc'] and b['loc'] and a['snr'] >= 10 and b['snr'] >= 10): continue
        cx = np.nanmedian([mfv(k, T1, w) for k in meth7]); cy = np.nanmedian([mfv(k, T2, w) for k in meth7])
        if abs(np.log(cx / cy)) <= np.log(1.5): cons.append(w)
    return allw, cons


if __name__ == '__main__':
    L = []; S = {}
    L.append("## 010823 Run01 vs Run02 (true replicate), template = mean of Per's 010823 wells, leave-one-well-out\n")
    for maxcol in (8, 10):
        for kind, kname in (('all', 'all wells where the anchor is found'), ('loc', 'finder located + C2 SNR ≥ 10 (no screen)'), ('scr', 'same-layout screen (as earlier table)')):
            ws = wellset(kind, maxcol)
            L.append(f"\n**columns 1–{maxcol}, {kname}** ({len(ws)} candidate wells)\n")
            L.append("| anchor | area | n | CV C1 | CV C2 | CV C1 norm | CV C2 norm | CV MF | R2−R1 MF mean ± SD (pp) |")
            L.append("|---|---|---|---|---|---|---|---|---|")
            for a in ANCH:
                for ar in AREAS:
                    s = rep_stats(('D-mean-LOO', a, ar), ws)
                    S[(maxcol, kind, a, ar)] = s
                    if s: L.append(f"| {ANAME[a]} | {ARNAME[ar]} | {s['n']} | {s['c1']:.1f}% | {s['c2']:.1f}% | {s['n1']:.1f}% | {s['n2']:.1f}% | **{s['mf']:.1f}%** | {s['dm']:+.2f} ± {s['ds']:.2f} |")
            if kind != 'all':
                for m in COMP:
                    s = rep_stats(m, ws); S[(maxcol, kind, m)] = s
                    if s: L.append(f"| *comparator* {m} | – | {s['n']} | {s['c1']:.1f}% | {s['c2']:.1f}% | {s['n1']:.1f}% | {s['n2']:.1f}% | **{s['mf']:.1f}%** | {s['dm']:+.2f} ± {s['ds']:.2f} |")
    # bootstrap
    L.append("\n## Paired bootstrap ΔCV(MF) (anchored minus comparator, pp, 95 % CI; 4000 resamples of wells)\n")
    L.append("| set | anchor | area | vs B0 valley: n, Δ [CI] | vs SNIP apex±1·FWHM: n, Δ [CI] |"); L.append("|---|---|---|---|---|")
    for maxcol in (8, 10):
        for kind in ('loc', 'scr'):
            ws = wellset(kind, maxcol)
            for a in ['cent', 'apex', 'cent+sp', 'xc', 'xc+st']:
                for ar in ('B0', 'raw'):
                    cells = []
                    for m in ('B0 valley', 'SNIP apex±1FWHM'):
                        n, d, lo, hi = boot(('D-mean-LOO', a, ar), m, ws); cells.append(f"{n}, {d:+.1f} [{lo:+.1f}, {hi:+.1f}]")
                    L.append(f"| cols 1–{maxcol} {kind} | {ANAME[a]} | {ARNAME[ar]} | {cells[0]} | {cells[1]} |")
    # template sensitivity
    L.append("\n## Template sensitivity: CV(MF), B0 sum, each single Per well as the template (cols 1–8)\n")
    singles = sorted({k[0] for k in R if k[0].startswith('D-single')})
    L.append("| anchor | set | " + " | ".join(s.replace('D-single:', '') for s in singles) + " | mean-LOO |")
    L.append("|---|---|" + "---|" * (len(singles) + 1))
    for a in ANCH:
        for kind in ('all', 'scr'):
            ws = wellset(kind, 8); cells = []
            for sg in singles:
                s = rep_stats((sg, a, 'B0'), ws); cells.append(f"{s['mf']:.1f} ({s['n']})" if s else '–')
            s = S[(8, kind, a, 'B0')]
            L.append(f"| {ANAME[a]} | {kind} | " + " | ".join(cells) + f" | {s['mf']:.1f} ({s['n']}) |" if s else " | – |")
    # failures
    L.append("\n## Failures (window edge > 25 % of window max = cuts a band / neighbour inside; miss = finder's band outside window)\n")
    L.append("| template | anchor | runs, cols | wells scored | anchor not found | C1 edge | C2 edge | finder-checked | C1 miss | C2 miss |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for tset, runs, mc in (('D-mean-LOO', (D1, D2), 8), ('D-mean-LOO', (D1, D2), 10), ('T-own-mean-LOO', (T1, T2), 11), ('T-from-D', (T1, T2), 11)):
        for a in ANCH:
            f = fail_stats(tset, a, runs, mc)
            pc = lambda x, n: f"{x} ({100 * x / max(n, 1):.0f}%)"
            L.append(f"| {tset} | {ANAME[a]} | {'010823' if runs[0] == D1 else '021123'} 1–{mc} | {f['n']} | {f['nf']} | {pc(f['e1'], f['n'])} | {pc(f['e2'], f['n'])} | {f['nm']} | {pc(f['m1'], f['nm'])} | {pc(f['m2'], f['nm'])} |")
    # temperature
    allw, cons = temp_sets()
    L.append(f"\n## 021123 Run01 (55–52) vs Run02 (56–53): R2−R1 MF per well, columns 1–11\n")
    L.append("| template | anchor | area | all wells: n, mean, SD, robust SD | consensus screen: n, mean, SD, robust SD |"); L.append("|---|---|---|---|---|")
    for tset in ('T-own-mean-LOO', 'T-from-D'):
        for a in ANCH:
            for ar in ('B0', 'raw'):
                c = []
                for ws in (allw, cons):
                    t = temp_stats((tset, a, ar), ws); c.append(f"{t[0]}, {t[1]:+.2f}, {t[2]:.2f}, {t[3]:.2f}" if t else '–')
                L.append(f"| {tset} | {ANAME[a]} | {ARNAME[ar]} | {c[0]} | {c[1]} |")
    for m in COMP:
        c = []
        for ws in (allw, cons):
            t = temp_stats(m, ws); c.append(f"{t[0]}, {t[1]:+.2f}, {t[2]:.2f}, {t[3]:.2f}" if t else '–')
        L.append(f"| *comparator* | {m} | – | {c[0]} | {c[1]} |")
    # tracking: window centre vs finder cluster centre
    L.append("\n**Does the window track the peak shift?** Median |window centre − finder band-pair centre| (scans), consensus wells\n")
    L.append("| template | anchor | Run01 C1 | Run01 C2 | Run02 C1 | Run02 C2 |"); L.append("|---|---|---|---|---|---|")
    for tset in ('T-own-mean-LOO', 'T-from-D'):
        for a in ANCH:
            cells = []
            for run in (T1, T2):
                for c in ('c1', 'c2'):
                    v = []
                    for w in cons:
                        r = R.get((tset, a, run, w))
                        if r is None or not r['found']: continue
                        s, e = r[c]['win']; f = REP[(run, w)]['loc'][c]; v.append(abs((s + e) / 2 - (f[0] + f[1]) / 2))
                    cells.append(f"{np.median(v):.1f}" if v else '–')
            L.append(f"| {tset} | {ANAME[a]} | " + " | ".join(cells) + " |")
    open('tables.md', 'w').write('\n'.join(L) + '\n')
    pickle.dump(S, open('scores.pkl', 'wb'))
    print('\n'.join(L))
