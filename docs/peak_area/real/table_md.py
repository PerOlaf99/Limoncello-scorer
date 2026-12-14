import pickle,numpy as np
R=pickle.load(open('metrics.pkl','rb')); M=R['M']; B=R['boot']
names={('P0','CUR','A0'):'CURRENT picker: sum of sub-peak areas (own valley, raw, local line)',
('P0','CURd2','A0'):'current d2 onset(sub1)→end(sub2), raw, local line',
('P0','W1','A0'):'raw, valley-to-valley cluster, local line (B4)',('P0','W0','A0'):'raw, d2 bounds, local line',
('P1-B0+B4','W1','A0'):'B0-corrected + local line, valley',
('P1-B0','W1','A0'):'B0-corrected, valley, sum',('P1-B0','W1','A1'):'B0-corrected, valley, trapezoid',('P1-B0','W0','A0'):'B0-corrected, d2 bounds',('P1-B0','W3-1','A0'):'B0-corrected, apex±1·FWHM',
('P1-B0','W3-1.5','A0'):'B0-corrected, apex±1.5·FWHM',('P1-B0','W4','A0'):'B0-corrected, 1st-derivative bounds',('P1-B0','W2-5','A0'):'B0-corrected, 5% height threshold',('P1-B0','W2-1','A0'):'B0-corrected, 1% height threshold',
('P1-B1','W1','A0'):'arPLS-corrected, valley',('P1-B1','W3-1','A0'):'arPLS-corrected, apex±1·FWHM',('P1-B2','W1','A0'):'SNIP-corrected, valley',('P1-B2','W3-1','A0'):'SNIP-corrected, apex±1·FWHM',
('P2-B0-SG7','W1','A0'):'B0 + SG7 smooth, valley',('P2-B0-SG7','W3-1','A0'):'B0 + SG7 smooth, apex±1·FWHM',('P2-B0-G15','W3-1','A0'):'B0 + Gauss15 smooth, apex±1·FWHM',
('P0','W2-1','A4'):'single Gaussian per sub-peak (current _gauss_fit style)',('P0','W2-1','A6g'):'joint 2-Gaussian fit + linear bl',('P0','W2-1','A6e'):'joint 2-EMG fit + linear bl',('P1-B1','W2-1','A6e'):'arPLS + joint 2-EMG fit'}
print('| method (P/W/A) | run-to-run CV(MF) pooled [Δ vs raw/valley, 95% CI] | n pairs | CV(C1 area) run-to-run* | within-row well CV(MF) | dilution log-log slope C2~C1 / R² | MF trend pp/decade | area bias vs Per (±LoA) | MF bias vs Per pp (±LoA) | fail % |')
print('|---|---|---|---|---|---|---|---|---|---|')
for k in R['SEL']:
    if k not in names: continue
    m=M.get(k); b=B[k]
    if m is None: continue
    print(f"| {names[k]} `{'/'.join(k)}` | {b[0]*100:.1f}% [{(b[0]-b[1])*100:+.1f}, CI {b[2]*100:+.1f}..{b[3]*100:+.1f}] | {b[4]} | {m['cv_c1_run']*100:.1f}% | {m['cv_mf_well']*100:.0f}% | {m['dil_loglog_slope']:.2f} / {m['dil_loglog_r2']:.2f} | {m['dil_mf_trend_pp_per_decade']:+.1f} | {m['per_area_bias']*100:+.1f}% (±{m['per_area_loa']*100:.0f}%) | {m['per_mf_bias_pp']:+.2f} (±{m['per_mf_loa_pp']:.2f}) | {m['fail_frac']*100:.0f} |")
