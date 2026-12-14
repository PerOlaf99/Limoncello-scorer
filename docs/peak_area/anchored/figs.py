import pickle, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from score import *
P = pickle.load(open('prep.pkl', 'rb')); S = pickle.load(open('scores.pkl', 'rb')); PERB = W['PERB']
BLUE, ORANGE, AQUA, GREY = '#257de0', '#f47230', '#00b894', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY})

# ---------- 1. gallery
def pick():
    good, bad = [], []
    for w in wellset('scr', 8):
        r = R[('D-mean-LOO', 'cent', D1, w)]
        (good if not r['c2']['miss'] and not r['c1']['miss'] else bad).append(w)
    return good, bad
good, bad = pick()
print('cent good C2 (R1, scr8):', len(good), good, '\nbad:', len(bad))
sel = [(D1, 'A01', 'Per well, LOO template'), (D1, 'B01', 'good: C2 distance close to template')]
sel += [(D1, 'D05', 'C2 closer than template'), (D1, bad[3], 'miss'), (D2, 'A06', 'tallest band = other product'), (D1, 'G08', 'low amount')]
fig, axs = plt.subplots(len(sel), 1, figsize=(9, 2.1 * len(sel)))
for ax, (run, w, lab) in zip(axs, sel):
    g = P[(run, w)]['g0']; rc = R[('D-mean-LOO', 'cent', run, w)]; rx = R[('D-mean-LOO', 'xc+st', run, w)]
    lo = int(min(rc['c1']['win'][0], rx['c1']['win'][0])) - 60; hi = int(max(rc['c2']['win'][1], rx['c2']['win'][1])) + 60
    loc = REP[(run, w)]['loc']
    if loc: lo = min(lo, loc['c1'][0] - 60); hi = max(hi, loc['c2'][1] + 60)
    x = np.arange(lo, hi); ax.plot(x, g[lo:hi], color='#191919', lw=1)
    top = g[lo:hi].max()
    for r, col, yy, nm in ((rc, BLUE, 1.02, 'C1 centroid shift'), (rx, ORANGE, 1.10, 'xcorr shift+stretch')):
        for c in ('c1', 'c2'):
            s, e = r[c]['win']; ax.axvspan(s, e, ymin=0, ymax=1, color=col, alpha=0.13, lw=0)
            ax.plot([s, e], [yy * top] * 2, color=col, lw=3, solid_capstyle='round', label=nm if c == 'c1' else None)
    if loc:
        for c in ('c1', 'c2'):
            for p in loc[c]: ax.plot(p, g[p], 'v', color=AQUA, ms=6, label='finder bands' if (c == 'c1' and p == loc['c1'][0]) else None)
    ax.set_ylim(-0.03 * top, 1.18 * top); ax.set_xlim(lo, hi)
    # inset zoom on C2 height
    ax.set_title(f"{run[-5:]} {w} – {lab}", loc='left', fontsize=9)
    ax.set_ylabel('B0 signal')
axs[0].legend(loc='upper right', frameon=False, ncol=3, fontsize=8)
axs[-1].set_xlabel('scan')
fig.tight_layout(); fig.savefig('fig_gallery.png', dpi=130)

# ---------- 2. C1->C2 spacing map
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={'width_ratios': [1.5, 1]})
M = np.full((8, 10), np.nan); d1 = []; d2 = []
for i, r in enumerate('ABCDEFGH'):
    for j in range(10):
        w = f"{r}{j + 1:02d}"; a, b = REP[(D1, w)], REP[(D2, w)]
        if a['loc'] and a['snr'] >= 10: M[i, j] = a['loc']['c2'][0] - a['loc']['c1'][0]
        if w in wellset('scr', 10): d1.append(a['loc']['c2'][0] - a['loc']['c1'][0]); d2.append(b['loc']['c2'][0] - b['loc']['c1'][0])
im = axs[0].imshow(M, cmap='Blues', aspect='auto')
for i in range(8):
    for j in range(10):
        if np.isfinite(M[i, j]): axs[0].text(j, i, f"{M[i, j]:.0f}", ha='center', va='center', fontsize=7, color='white' if M[i, j] > 115 else '#191919')
for w in ('A01', 'A02', 'A05', 'A06'): axs[0].add_patch(plt.Rectangle((int(w[1:]) - 1.5, -0.5), 1, 1, fill=False, ec=ORANGE, lw=2))
axs[0].set_xticks(range(10)); axs[0].set_xticklabels(range(1, 11)); axs[0].set_yticks(range(8)); axs[0].set_yticklabels(list('ABCDEFGH'))
axs[0].set_title('010823 Run01: C1→C2 first-band distance (scans); orange = Per\'s template wells', loc='left', fontsize=9)
plt.colorbar(im, ax=axs[0], fraction=0.04)
axs[1].plot(d1, d2, 'o', color=BLUE, ms=5, mec='white'); lim = [min(d1 + d2) - 5, max(d1 + d2) + 5]
axs[1].plot(lim, lim, color=GREY, lw=1); axs[1].set_xlim(lim); axs[1].set_ylim(lim)
axs[1].set_xlabel('Run01 distance (scans)'); axs[1].set_ylabel('Run02 distance (scans)')
axs[1].set_title(f'same well, two injections (screened, n={len(d1)}, r={np.corrcoef(d1, d2)[0, 1]:.2f})', loc='left', fontsize=9)
fig.tight_layout(); fig.savefig('fig_spacing.png', dpi=130)

# ---------- 3. CV(MF) summary, cols 1-8 screened
rows = [(ANAME[a] + ', ' + ARNAME[ar], S[(8, 'scr', a, ar)]['mf']) for a in ANCH for ar in ('raw', 'B0')]
rows += [(m + ' (comparator)', S[(8, 'scr', m)]['mf']) for m in COMP]
rows = rows[::-1]
fig, ax = plt.subplots(figsize=(8, 5))
for i, (n, v) in enumerate(rows):
    col = GREY if 'comparator' in n else (BLUE if 'B0' in n else ORANGE)
    ax.plot([0, v], [i, i], color=col, lw=2); ax.plot(v, i, 'o', color=col, ms=7); ax.text(v + 1.5, i, f"{v:.0f}%", va='center', fontsize=8)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlabel('run-to-run CV of MF, 010823 R1 vs R2 (%)'); ax.set_xlim(0, 120)
ax.set_title('Anchored windows vs automatic bounds\n010823 cols 1–8, same-layout screen, 34 wells\nblue = B0 sum, orange = raw+line, grey = earlier best automatic methods', loc='left', fontsize=9)
fig.tight_layout(); fig.savefig('fig_cv.png', dpi=130)
