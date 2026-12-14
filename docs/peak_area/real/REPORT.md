# Peak AREA on real MegaBACE CTCE traces: variation and reproducibility

The #19/#20 mt/nuclear plates, measured by the real-data agent. Code and data are in this folder.

## Verdict (short)

1. **Subtract a global baseline first. The local straight line is the biggest error source.** For each well, MF = C2/(C1+C2), the two duplex clusters Per measures. Its run-to-run CV for the same well falls from **19.0 %** with raw trace + local line (Per's / the current recipe) to **14.9 %** after the existing `analyzer_core.background_baseline` (B0, opening width 101). The paired bootstrap 95 % CI for that difference is −6.6..−1.8 pp, n = 236 well pairs over 5 run pairs. **Caution: those 236 pairs mix one true replicate pair (010823 R1/R2: same plate, same conditions) with four changed-condition pairs (040723 R1/R2 with CTCE 54–51 vs 55–52, 021123 with 55–52 vs 56–53, and 130323 R1/R2 and R2/R3 with stepped CTCE temperatures).** The split is in the next section and in "Reproducibility vs temperature robustness, redone" at the end. On the true replicate pair, with the strict cluster selection used here, the CV falls from 14.4 % to 9.0 % (n = 48). With the more inclusive well selection of the redo, the drop is smaller: 18.2 % → 17.0 %, CI includes 0, and SNIP gets 14.5 %. The reason is in the ±2-scan test. With a local line drawn between two raw samples, the area moves by a median of **11 %** (90th percentile **36 %**) when Per's own bounds are shifted ±2 scans. On the B0-corrected trace the same shift moves it by **0.9 %** (2.5 %).
2. **Boundary method matters less once the baseline is right, with one exception: height thresholds.** Valley-to-valley, 2nd-derivative, 1st-derivative and apex±1–1.5·FWHM all land at 13.9–15.2 %. The k %-of-height thresholds (1/2/5 %) fail on C2 (48–95 % CV), because C2 sits among other bands and the threshold walk runs into its neighbours. Best measured: **B0 + apex±1·FWHM, 13.9 %**, and SNIP + apex±1·FWHM, 13.3 %. Both are within the CI of B0 + valley.
3. **The current automatic picker is the worst non-fit method** (27.5 % pooled run-to-run CV). On these doublet clusters it measures each sub-peak to its "own valley". That cuts the tails, so it reports only 75 % (C1) and 85 % (C2) of the cluster area, and −12 % ± 24 % against Per's hand areas.
4. **Smoothing conserves area** (SG7 / Gauss7: median ratio 1.000, 5–95 % range 0.999–1.002) and changes no CV. Wide windows (SG15 / G15) shift the area by up to ±1–2 % at tight hand bounds. Smoothing is fine for display and for picking bounds. It does not improve the area.
5. **Fits do not pay off here.** A single Gaussian per sub-peak (current `_gauss_fit` style) gives 110 % CV. A joint 2-Gaussian fit fails on 34 % of clusters, and a joint 2-EMG fit fails on 18 %. Even on the fits that converge, MF CV is no better than plain summation (25–63 %), and the run is 10–20 ms per peak against <0.1 ms. One caveat: the fit window was the 1 % threshold window, which is itself too wide for C2. Fits inside valley windows were not tested.
6. **arPLS (λ = 1e5) is not robust enough as a default.** On some plates it treats the slow hump under the clusters as peak, which inflates small peaks by 10–30 %. Run-to-run CV reaches 51 % on 010823. SNIP (half-width 25) behaves like B0.

## Data used

- **Per's 58 hand regions** (both CSVs, deduplicated). `genotyping.region_area` on the raw trace (`load_trace` default TGCA, column 2) **reproduces every one of his areas exactly**, so W5/A0 *is* his method. 31 of the regions map onto my automatic C1/C2 clusters, giving 15 complete MF pairs and 7 run-to-run pairs.
- **Re-injections of the same plate** (the main reproducibility set): **010823 dil-curve R1/R2 is the only true reproducibility pair** (same plate, same conditions; both headers say 55–52 °C, and Per confirmed it). The changed-condition pairs are 040723 dil-curve R1/R2 (CTCE 54–51 vs 55–52), 021123 "96 replicates" R1/R2 (55–52 vs 56–53, a deliberate temperature change that visibly moves the peaks) and 130323 gradient R1/R2/R3 (53–50 / 54–51 / 55–52). Those pairs measure robustness to the condition change, not precision. Wells were paired only if the cross-method consensus MF agreed within ×1.5 between runs. That screen is method-neutral and removes cluster-location failures.
- **Dilution curve layout.** The run comment says only "dilution curve 1-12, replicates A-H". Dilution factors are not recorded anywhere I could see. Columns 1–8 show the expected C1 + C2 pattern. In columns 9–12 the pattern changes (no C2 doublet), so I could not identify the clusters and left them out. So **no absolute linearity is possible**. Instead I used the C2-vs-C1 log-log slope across amounts (row offsets removed) and the MF trend per decade of amount.
- **Not used:** the KINGSTON 2022 runs (different amplicons and cluster patterns, no hand references) and the MF answer keys (out of time).
- **Small-sample warnings.** Per-referenced pairs: n = 7–15. The well-to-well CVs are dominated by real between-well/row differences. Rows C/D/F give a systematically lower MF on *two different plates*, which points to a capillary/row effect, so "replicate wells" are not true replicates. Use the run-to-run column for ranking.

## Key table

Pooled run-to-run CV of MF uses the same well pairs for every method. **Note: this pool = 1 true replicate pair (010823, n = 48 wells) + 4 changed-condition pairs (n = 188); it is split right below the table.** Δ is against raw + valley + local line. *Area CV is after removing each plate's overall injection scale. "Fail" means no finite area.

| method (P/W/A) | run-to-run CV(MF) pooled [Δ vs raw/valley, 95% CI] | n pairs | CV(C1 area) run-to-run* | within-row well CV(MF) | dilution log-log slope C2~C1 / R² | MF trend pp/decade | area bias vs Per (±LoA) | MF bias vs Per pp (±LoA) | fail % |
|---|---|---|---|---|---|---|---|---|---|
| CURRENT picker: sum of sub-peak areas (own valley, raw, local line) `P0/CUR/A0` | 27.5% [+8.5, CI -2.1..+20.7] | 236 | 19.2% | 54% | 0.69 / 0.50 | -4.5 | -11.6% (±24%) | +0.57 (±2.46) | 0 |
| current d2 onset(sub1)→end(sub2), raw, local line `P0/CURd2/A0` | 21.3% [+2.3, CI -1.9..+7.2] | 236 | 20.4% | 45% | 0.70 / 0.45 | -4.2 | +6.8% (±11%) | +0.06 (±1.10) | 0 |
| raw, valley-to-valley cluster, local line (B4) `P0/W1/A0` | 19.0% [+0.0, CI +0.0..+0.0] | 236 | 20.2% | 43% | 0.65 / 0.43 | -4.9 | +9.8% (±13%) | -0.05 (±1.33) | 0 |
| raw, d2 bounds, local line `P0/W0/A0` | 18.2% [-0.8, CI -1.8..+0.3] | 236 | 19.8% | 43% | 0.70 / 0.46 | -3.9 | +7.7% (±11%) | -0.19 (±1.13) | 0 |
| B0-corrected, valley, sum `P1-B0/W1/A0` | 14.9% [-4.1, CI -6.6..-1.8] | 236 | 16.5% | 42% | 0.70 / 0.47 | -3.9 | +11.4% (±16%) | -0.21 (±1.31) | 0 |
| B0-corrected, d2 bounds `P1-B0/W0/A0` | 14.7% [-4.3, CI -6.5..-2.1] | 236 | 16.4% | 42% | 0.71 / 0.47 | -3.7 | +10.8% (±15%) | -0.25 (±1.24) | 0 |
| B0-corrected, apex±1·FWHM `P1-B0/W3-1/A0` | 13.9% [-5.1, CI -7.6..-2.4] | 236 | 15.8% | 42% | 0.68 / 0.46 | -4.1 | +9.0% (±14%) | -0.01 (±1.29) | 0 |
| B0-corrected, apex±1.5·FWHM `P1-B0/W3-1.5/A0` | 14.8% [-4.2, CI -7.4..-0.8] | 236 | 15.4% | 42% | 0.69 / 0.45 | -3.9 | +10.9% (±17%) | -0.14 (±1.51) | 0 |
| B0-corrected, 1st-derivative bounds `P1-B0/W4/A0` | 15.2% [-3.8, CI -6.7..-0.6] | 236 | 16.7% | 43% | 0.68 / 0.46 | -4.1 | +11.0% (±15%) | -0.23 (±1.27) | 0 |
| B0-corrected, 5% height threshold `P1-B0/W2-5/A0` | 47.7% [+28.7, CI +7.2..+48.2] | 236 | 14.2% | 57% | 0.74 / 0.45 | -1.8 | +10.9% (±25%) | -0.26 (±1.97) | 0 |
| B0-corrected, 1% height threshold `P1-B0/W2-1/A0` | 95.4% [+76.4, CI +63.2..+88.2] | 236 | 14.2% | 74% | 0.88 / 0.38 | +10.0 | +13.3% (±27%) | -0.33 (±1.99) | 0 |
| arPLS-corrected, valley `P1-B1/W1/A0` | 32.7% [+13.7, CI -1.4..+28.7] | 236 | 15.4% | 42% | 0.94 / 0.62 | +2.4 | +19.0% (±21%) | -0.17 (±1.38) | 0 |
| arPLS-corrected, apex±1·FWHM `P1-B1/W3-1/A0` | 38.0% [+19.0, CI -0.8..+33.9] | 236 | 14.8% | 48% | 0.95 / 0.57 | +5.4 | +14.4% (±19%) | +0.10 (±1.22) | 0 |
| SNIP-corrected, valley `P1-B2/W1/A0` | 15.3% [-3.7, CI -5.7..-1.4] | 236 | 16.7% | 39% | 0.68 / 0.48 | -4.5 | +15.2% (±18%) | +0.03 (±1.28) | 0 |
| SNIP-corrected, apex±1·FWHM `P1-B2/W3-1/A0` | 13.3% [-5.7, CI -8.3..-3.2] | 236 | 16.0% | 38% | 0.68 / 0.47 | -4.6 | +11.9% (±17%) | +0.21 (±1.22) | 0 |
| B0-corrected + local line, valley `P1-B0+B4/W1/A0` | 18.6% [-0.4, CI -1.2..+0.4] | 236 | 19.9% | 44% | 0.65 / 0.43 | -4.6 | +8.4% (±12%) | -0.07 (±1.31) | 0 |
| B0 + SG7 smooth, valley `P2-B0-SG7/W1/A0` | 14.9% [-4.1, CI -6.7..-1.9] | 236 | 16.5% | 42% | 0.70 / 0.47 | -3.9 | +11.4% (±16%) | -0.21 (±1.30) | 0 |
| B0 + SG7 smooth, apex±1·FWHM `P2-B0-SG7/W3-1/A0` | 13.9% [-5.1, CI -7.7..-2.4] | 236 | 15.8% | 42% | 0.68 / 0.46 | -4.1 | +9.1% (±14%) | -0.01 (±1.29) | 0 |
| B0 + Gauss15 smooth, apex±1·FWHM `P2-B0-G15/W3-1/A0` | 14.0% [-5.0, CI -7.5..-2.4] | 236 | 15.7% | 42% | 0.68 / 0.45 | -4.2 | +7.0% (±15%) | -0.01 (±1.27) | 0 |
| single Gaussian per sub-peak (current _gauss_fit style) `P0/W2-1/A4` | 110.3% [+91.4, CI +64.1..+110.9] | 236 | 177.2% | 82% | -0.00 / 0.10 | +8.0 | +2.8% (±48%) | +0.66 (±2.74) | 0 |
| joint 2-Gaussian fit + linear bl `P0/W2-1/A6g` | 62.6% [+50.3, CI +32.5..+65.3] | 94 | 28.1% | 34% | 0.38 / 0.39 | +9.3 | +1.6% (±35%) | +0.68 (±1.89) | 34 |
| joint 2-EMG fit + linear bl `P0/W2-1/A6e` | 25.3% [+13.5, CI +5.1..+21.3] | 152 | 15.4% | 42% | 0.47 / 0.31 | -8.3 | +33.9% (±180%) | +1.39 (±5.33) | 18 |
| arPLS + joint 2-EMG fit `P1-B1/W2-1/A6e` | 22.4% [+13.7, CI +1.7..+24.9] | 9 | 10.6% | 7% | 0.74 / 0.94 | -6.9 | +19.3% (±78%) | +2.37 (±8.86) | 49 |
| B0-corrected, valley, trapezoid `P1-B0/W1/A1` | 14.9% [-4.1, CI -6.5..-1.9] | 236 | 16.5% | 42% | 0.70 / 0.47 | -3.9 | +11.4% (±15%) | -0.21 (±1.30) | 0 |

**The pooled run-to-run column split by pair type** (same well pairs as the table; `split_pooled.py`):

| method | 010823 R1/R2 true replicate: CV(MF), n | changed-condition pairs pooled (040723, 021123, 130323×2): CV(MF), n | all 5 pooled (old table) |
|---|---|---|---|
| `P0/CUR/A0` | 13.2% (48) | 30.5% (188) | 27.5% (236) |
| `P0/W1/A0` | 14.4% (48) | 19.8% (188) | 19.0% (236) |
| `P0/W0/A0` | 14.6% (48) | 18.9% (188) | 18.2% (236) |
| `P1-B0/W1/A0` | 9.0% (48) | 15.9% (188) | 14.9% (236) |
| `P1-B0/W3-1/A0` | 8.7% (48) | 14.9% (188) | 13.9% (236) |
| `P1-B2/W3-1/A0` | 9.4% (48) | 14.1% (188) | 13.3% (236) |
| `P1-B1/W1/A0` | 51.3% (48) | 21.3% (188) | 32.7% (236) |
| `P0/W2-1/A6e` | 17.5% (33) | 27.9% (119) | 25.3% (152) |

The ranking is the same in both groups: global-baseline summation < raw + local line < current picker. The one exception is arPLS, which breaks on the true replicate pair. Changed-condition pairs roughly double the CV.

How to read the other columns:

- **Dilution slope.** Every sound method gives a log-log slope of 0.68–0.71 and an MF trend of −4 pp per decade of amount. Because this is method-independent, it is chemistry (C2 grows less than proportionally with C1), not integration. arPLS and the 1 % threshold push the slope towards 1 only because they inflate small peaks.
- **Bias vs Per.** Automatic cluster bounds give ~+10 % more area than Per's regions (he stops at the foot of the tails). Because both clusters gain alike, MF bias is ≈0 pp (±1.3 pp).

**Per's own hand bounds, run-to-run** (7 wells: 4 true replicates from 010823 and 3 temperature-changed wells from 021123): raw + local line (his method) gives 8.1 %. The same bounds on the B0-corrected trace give **4.9 %**. Automatic valley bounds give 4.1 % raw and 4.0 % on B0.

**Variance components**, MF on the 021123 plate (B0/valley, n = 50 screened wells, mean MF 7.9 %): run-to-run SD **1.2 pp** (raw + local line: 1.9 pp), well-to-well SD 3.5 pp. Spread between 25 reasonable method variants on the same trace: median SD **0.9 pp**. Integration is therefore *not* the dominant noise once the baseline is global. Well/PCR/capillary variation is.

**Baseline choice vs peak size**, with the boundaries held fixed (`small_fixed.py`). Ratio to the B0 area:

| B0 area bin (decile) | raw + local line | arPLS | SNIP |
|---|---|---|---|
| smallest 10 % (<16k) | 0.98 (0.80–1.20) | 1.10 (0.86–2.93) | 1.14 (1.05–1.55) |
| 25–50 % | 1.00 (0.84–1.05) | 1.14 (1.01–1.48) | 1.05 (1.01–1.17) |
| largest 10 % | 0.99 (0.90–1.02) | 1.07 (1.04–1.12) | 1.01 (1.00–1.04) |

The small peaks (C2, which sets MF) take the largest and most variable baseline effect.

**Doublet split** (sub-peak fraction inside a cluster, 021123 plate CV): perpendicular drop on B0 + apex±1·FWHM gives 12.4 % (C1). The 2-EMG fit gives 9.0 % but fails on 6 % (C1) and 42 % (C2). The current picker gives 15.6 % / 19.0 %. Single Gaussians give 22 % / 44 %.

**Runtime per peak** (median): bounds + sum is 0.02–0.06 ms (d2 0.8 ms, 1st derivative 0.24 ms). Fits take 9–20 ms. The whole-trace baseline costs B0 <1 ms, SNIP 0.4 ms, arPLS 83 ms.

## Why the 2nd-derivative bounds underperform (`fig_d2_wells.png`)

![d2](fig_d2_wells.png)

Three wells are shown: 010823 R1 A01 C1, 021123 R1 A01 C2, and 010823 R1 A05 C2.

1. **The threshold is set by the noise of the whole trace, not by the peak.** 3·MAD of d2 over 3,600 mostly flat scans is tiny compared with a peak's curvature. d2 is already above the threshold at the valley sample, so onset = valley (left) and end = valley (right). Across 3,014 sub-peaks the "onset" equals the valley bound **76 %** of the time and the "end" **69 %**. It mostly adds nothing to the valley search. Where it differs, a noise ripple is what triggers it.
2. **On doublets the inner bounds meet at the shared valley.** d2 is strongly positive there, so each sub-peak's area is cut at the dip. The overlapping tail of each sub-peak goes to the other or is lost under the local line. The current picker's cluster sum is 93 % / 103 % / 86 % of Per's area in the three panels, and 75 % of the valley-to-valley area on average.
3. **The lift-off point scales with peak height.** A fixed absolute threshold catches a big peak far out on its foot, but a small one only near μ ± √3σ. Small peaks are therefore truncated relatively more, which biases MF (small/big) and adds well-to-well noise.
4. **The real problem is downstream:** whichever bounds are chosen, the area is taken above a straight line between two single raw samples. That is what makes the result jump when the bounds move (`fig_shift.png`).

![shift](fig_shift.png)

![runpairs](fig_runpairs.png)

## Recommendation for the GUI

**Default:** baseline-corrected with the existing `background_baseline(y, 101)` (B0), cluster valley-to-valley bounds (W1) or apex ± 1·FWHM (W3), area = plain sum of the corrected signal with **no extra local line**. Expected run-to-run CV(MF) is 14–15 % pooled, 9–17 % on the true replicate pair 010823 R1/R2, depending on which wells are included, and 4–5 % on Per's well-behaved wells. It is fast, never fails, and its MF bias against Per is ≈0 pp.

**User-selectable options:**

| Signal | Bounds | Area | Measured run-to-run CV(MF) | Use |
|---|---|---|---|---|
| raw | hand / valley | above local line (current) | 19.0 % (hand bounds 8.1 %, n = 7) | backwards compatibility with old numbers |
| **baseline-corrected (B0)** | **valley** or **apex±1·FWHM** | **sum** | **14.9 % / 13.9 %** | **default** |
| baseline-corrected (B0) | hand drag | sum (no local line) | 4.9 % (n = 7) vs 8.1 % raw | hand measurement: same drag, about half the noise |
| baseline-corrected (SNIP, half-width 25) | apex±1·FWHM | sum | 13.3 % | alternative baseline for very sloped backgrounds |
| baseline-corrected + smoothed (SG7 or Gauss7) | as above | sum | identical (area ratio 1.000) | display / easier bound picking. Avoid windows ≥15 at tight hand bounds (±1–2 %) |
| B0-corrected | valley | perpendicular drop between sub-peaks | sub-peak fraction CV 12–15 % | homo vs hetero split inside one cluster |
| (advanced) B0-corrected | valley | joint 2-EMG fit | 9 % sub-fraction CV when it converges, 6–42 % fail | expert only, with a convergence/R² flag |

**Not to offer:** the k %-height thresholds, arPLS at default λ, single-Gaussian area, and the d2 onset/end as an area bound (keep it for display if wanted).

## Files

- `common.py` (trace loading, Per CSV parser), `finder.py` (automatic C1/C2 location), `methods.py` (B0/arPLS/SNIP, smoothing, W0–W4 bounds, A0/A1/A2/A4/A6 areas).
- `measure.py` → `results.pkl`; `addcur.py` adds the actual `genotyping.PeakPicker` results; `analyze.py` → `metrics.pkl`; `table_md.py` → `key_table.md`; `small_fixed.py`; `figures.py`; `table_all.txt` (all 100+ combinations).
- **Pruned:** B3 rolling ball (B0 is already a flat-element morphological opening), A3 tangent skim (no rider peaks here, and the two sub-peaks are comparable in height), A5 single EMG (folded into the joint A6 EMG), Simpson (equals the trapezoid; A1 trapezoid = A0 to <0.1 %), A7 (no literature method looked better than "global baseline + sum"; ApexTrack-style curvature bounds are W0).
- **Caveats:** the cluster finder is heuristic. It fails on 11 % of wells (dilution columns 9–12 mostly) and sometimes picks a wrong C2. That noise is common-mode across methods and is screened as described above. Within-plate "replicates" have real row structure.

## Dilution curve redone with the real design (010823 #19/#20)

**Design (from Per):** DNA was diluted and MF was not. Columns 1→12 are dilution steps and rows A–H are replicates. Run01 and Run02 are the same plate re-injected under the same conditions, a true reproducibility pair. (A relayed message briefly said Run02 was at a different temperature; Per has since corrected that. The temperature-change plate is 021123.) The C1 area confirms the direction:

| | col 1–5 | col 6 | col 7 | col 8 | col 9 | col 10 |
|---|---|---|---|---|---|---|
| median C1 area, Run01 | ~600–700k (the PCR end-point is saturated) | 422k | 214k | 116k | 109k | 132k |

Because of that saturation, C1+C2 area is no measure of input at the high end. I therefore used **column** as the x axis (slope in pp per dilution step). The slopes against log10(C1+C2 area) are in `dil_an.py` output.

**Method:** a relaxed cluster finder lets C2 be a single band. That happens at low copy number; it was the reason columns 9–10 failed before. Wells need C2 signal-to-noise ≥ 10. The 2-EMG fit now runs inside the B0 valley window. Code: `dil.py`, `dil_an.py`, `dil_table.py`.

**How "stable" was judged:**
- Columns 1–4 are not a usable plateau for *any* method: replicate CV is 34–86 %.
- The well-to-well spread there is real and reproducible. The same wells give the same MF in both runs (e.g. C01 2.6/2.6, D01 3.0/3.2, A01 7.4/7.5), with rows C/D/F low, so it comes from PCR/biology, not integration.
- So the reference plateau is columns 5–6, which have the tightest CV (7–11 %).
- A column counts as stable if its mean is within **±2 pp** of that plateau and its CV is **<25 %**. Columns are walked towards less DNA until the first failure.

| method | slope pp/column R1 [95% CI] | slope R2 [95% CI] | range of column means, cols 1–10 (R1/R2) | CV per column R1, cols 1→10 (%) | lowest stable column R1/R2 | R2−R1 per well (re-injection, same conditions): mean ± SD (robust SD), n=57 |
|---|---|---|---|---|---|---|
| current picker | +0.69 [+0.41, +0.98] | +0.55 [+0.21, +0.89] | 8.0 / 7.4 | 34 74 44 55 9 20 17 46 30 33 | 7 / 5 | -0.28 ± 2.25 (0.58) |
| raw+line valley | +0.42 [+0.09, +0.76] | +0.34 [-0.13, +0.81] | 6.9 / 8.5 | 38 84 71 56 7 19 22 33 40 43 | 7 / 6 | -0.69 ± 2.64 (0.76) |
| raw+line d2 | +0.41 [+0.07, +0.75] | +0.30 [-0.16, +0.76] | 6.7 / 8.3 | 36 86 71 57 11 22 38 37 32 44 | 6 / 5 | -0.62 ± 2.64 (0.66) |
| B0 valley | +0.40 [+0.07, +0.74] | +0.31 [-0.05, +0.66] | 7.2 / 6.9 | 41 73 73 47 8 22 14 42 37 39 | 7 / 5 | -0.46 ± 2.11 (0.76) |
| B0 apex±1FWHM | +0.42 [+0.10, +0.75] | +0.29 [-0.15, +0.73] | 7.4 / 7.5 | 42 73 65 47 8 21 13 43 35 38 | 7 / 5 | -0.44 ± 2.08 (0.72) |
| SNIP apex±1FWHM | +0.47 [+0.15, +0.80] | +0.35 [-0.08, +0.78] | 7.6 / 8.3 | 38 69 63 46 9 22 19 39 34 38 | 7 / 6 | -0.50 ± 2.13 (0.81) |
| 2-EMG in valley window (B0) | +0.98 [+0.64, +1.32] | +0.70 [+0.40, +1.01] | 9.7 / 8.3 | 44 82 39 57 8 24 20 29 33 22 | 6 / 6 | -0.51 ± 3.00 (0.79) |
| Per hand (raw+line) | n=4 wells only | – | 6.4 / 5.5 (4 wells) | – | – | -0.02 ± 0.61 (n=4, Per's wells only) |
| Per bounds, B0 | n=4 wells only | – | 5.3 / 5.1 (4 wells) | – | – | +0.25 ± 0.30 (n=4, Per's wells only) |

Column CVs for Run02 behave the same way (see `dil_an.py` output). The R2−R1 column (re-injection reproducibility, not temperature) uses the 57 wells (columns 1–10) where every method gave a value; the robust SD is 1.4826·MAD.

![dilution](fig_dilution.png)

**Findings:**
1. **No method gives a flat curve, and all of them bend the same way.** MF is ~5 % in columns 1–2, ~11 % in columns 5–6 and ~8–10 % in columns 7–10. The slope is **+0.3 to +0.5 pp per column** for every summation method. The CIs touch 0 in Run02 but not in Run01. Because the shape is the same for every method, it is chemistry or PCR, not integration.
   - The current picker (+0.55/+0.69) and the 2-EMG fit (+0.70/+0.98) are significantly *steeper*: they amplify the trend.
   - Raw+line, B0 and SNIP summation are indistinguishable from one another here (slopes within ±0.05 pp/col, ranges 6.7–8.5 pp).
2. **Precision vs copy number** (CV across rows A–H):
   - columns 5–7: 7–22 %;
   - columns 8–10: 30–45 % for every method;
   - columns 1–4: also 34–86 %, but that spread is real between wells (see above).
   - The last stable column (±2 pp, CV<25 %) is **7** in Run01 for all summation methods and the current picker, and 5–6 in Run02. It is not method-limited.
3. **Columns 9–10 are low copy number, as Per suspected.** C1 shrinks to a 100–130k area, and C2 is often only one of its two bands: 4/7 and 2/7 wells in Run01, which is stochastic strand/allele dropout. MF is measurable but noisy (CV 30–45 %).
   **Columns 11–12 are not just smaller peaks.** The trace there is dominated by other products: a large cluster at ~2150 and single peaks at ~2410/2570. The expected C2 doublet is absent in most wells (5–7 of 6–7 assigned wells have a single or near-noise "C2"). The column-12 "MF" of ~1.3 % is therefore noise or misassignment, and column 11 swings 1–30 %. These columns are below the working range for MF; I would not report MF there.
4. **Re-injection reproducibility (Run01 vs Run02, same conditions)** is about equal across summation methods. The mean shift is −0.4 to −0.7 pp. The SD of the per-well difference is **2.1 pp for B0 valley / B0 apex±1·FWHM** and 2.1 for SNIP, against 2.6 for raw+line (valley or d2), 2.25 for the current picker and 3.0 for the 2-EMG fit. Robust SDs are 0.6–0.8 pp for all methods. The real temperature test (021123) is in the next section.
5. **Per's hand bounds** (4 wells, columns 1, 2, 5, 6): R2−R1 = −0.02 ± 0.61 pp raw, and +0.25 ± 0.30 pp on the B0-corrected trace with the same bounds.

**Effect on the recommendation:** none. B0-corrected + valley or apex±1·FWHM + sum stays the default. Here it ties raw+line on flatness, and it is slightly better on re-injection reproducibility (SD 2.1 vs 2.6 pp). The 2-EMG fit and the current picker exaggerate the dilution trend and should not be the default. For the GUI, add a low-copy flag: C2 seen as a single band, or C1 area below ~150k (≈column 8 and beyond), marks an MF as imprecise (CV >30 %).

## Reproducibility vs temperature robustness, redone with the correct labels

**Labels (confirmed by Per):**
- **010823 R1/R2:** the same plate under the same conditions, a true reproducibility pair. Areas *and* MF should match.
- **021123 R1/R2:** the same plate at CTCE 55–52 vs 56–53 °C. The peaks move and the cluster shape changes a little (`fig_temp_overlay.png`).

Code: `rep.py` → `rep_results.pkl`, `rep_an.py` → `rep_tables.md`, `rep_boot.py`, `fig_temp.py`. It uses the relaxed cluster finder of the dilution section and requires C2 SNR ≥ 10.

**How the methods were set up:**
- "B0+offset" adds back the median residual on peak-free scans within ±150 scans of the cluster (median offset 36 counts, i.e. B0 sits low, as the synthetic agent found).
- The 2-EMG fit shares σ and τ between the two bands and is fitted inside the B0 valley window.
- **Same-layout screen:** the C1 band spacing, the C1→C2 distance and the C2 band spacing must agree within 5 scans between the two runs. This is a method-neutral check that the same clusters were found on an identical plate.
- Paired CV = RMS over wells of |x1−x2|/√2/mean.


**010823 R1 vs R2, columns 1–8, same-layout screen** (34 well pairs with both runs located, C2 SNR ≥ 10; n per method in column 2)

| method | n | CV C1 area | CV C2 area | CV C1 area, plate-median normalised | CV C2 area, normalised | CV MF | R2−R1 MF, mean ± SD (pp) |
|---|---|---|---|---|---|---|---|
| current picker | 34 | 14.1% | 20.3% | 11.1% | 18.8% | 18.5% | +0.11 ± 2.78 |
| raw+line valley | 34 | 14.7% | 23.1% | 11.6% | 19.6% | 18.2% | -0.22 ± 2.91 |
| raw+line d2 | 34 | 14.6% | 22.2% | 11.8% | 19.0% | 17.2% | -0.19 ± 2.82 |
| B0 valley | 34 | 13.7% | 22.5% | 10.5% | 20.4% | 17.0% | +0.08 ± 2.36 |
| B0 apex±1FWHM | 34 | 13.9% | 22.3% | 10.4% | 20.6% | 16.8% | +0.16 ± 2.31 |
| B0+offset valley | 34 | 13.7% | 22.7% | 10.3% | 20.6% | 17.6% | +0.08 ± 2.36 |
| SNIP apex±1FWHM | 34 | 14.0% | 20.2% | 10.2% | 17.6% | 14.5% | +0.10 ± 2.18 |
| 2-EMG shared shape, valley window | 32 | 14.9% | 23.9% | 10.7% | 19.5% | 18.5% | -0.63 ± 3.13 |

**010823 R1 vs R2, columns 1–8, no screen** (60 well pairs with both runs located, C2 SNR ≥ 10; n per method in column 2)

| method | n | CV C1 area | CV C2 area | CV C1 area, plate-median normalised | CV C2 area, normalised | CV MF | R2−R1 MF, mean ± SD (pp) |
|---|---|---|---|---|---|---|---|
| current picker | 60 | 17.2% | 32.7% | 14.6% | 31.5% | 30.3% | +0.01 ± 4.16 |
| raw+line valley | 60 | 19.1% | 33.5% | 15.6% | 30.8% | 31.5% | +0.11 ± 6.63 |
| raw+line d2 | 60 | 19.1% | 35.1% | 15.7% | 33.2% | 33.4% | +0.23 ± 6.63 |
| B0 valley | 60 | 16.8% | 33.2% | 13.6% | 30.6% | 29.1% | -0.14 ± 5.22 |
| B0 apex±1FWHM | 60 | 17.2% | 33.4% | 14.1% | 30.5% | 30.0% | +0.04 ± 6.11 |
| B0+offset valley | 60 | 16.7% | 35.4% | 13.3% | 33.0% | 31.7% | -0.19 ± 5.50 |
| SNIP apex±1FWHM | 60 | 16.8% | 32.0% | 13.3% | 29.9% | 28.7% | +0.22 ± 6.05 |
| 2-EMG shared shape, valley window | 50 | 17.4% | 25.6% | 12.5% | 19.6% | 20.7% | -0.60 ± 3.10 |
| Per hand (raw+line) | 4 | 17.6% | 17.4% | 3.0% | 3.0% | 4.6% | -0.02 ± 0.61 |
| Per bounds, B0 | 4 | 17.4% | 15.3% | 0.9% | 2.1% | 3.1% | +0.25 ± 0.30 |

**010823 R1 vs R2, columns 1–10, same-layout screen** (40 well pairs with both runs located, C2 SNR ≥ 10; n per method in column 2)

| method | n | CV C1 area | CV C2 area | CV C1 area, plate-median normalised | CV C2 area, normalised | CV MF | R2−R1 MF, mean ± SD (pp) |
|---|---|---|---|---|---|---|---|
| current picker | 40 | 13.9% | 19.2% | 10.7% | 17.5% | 17.2% | +0.15 ± 2.58 |
| raw+line valley | 40 | 15.2% | 22.0% | 10.9% | 20.7% | 16.8% | -0.11 ± 2.69 |
| raw+line d2 | 40 | 14.8% | 21.0% | 10.6% | 18.0% | 15.9% | -0.09 ± 2.61 |
| B0 valley | 40 | 13.6% | 21.3% | 11.3% | 18.8% | 15.8% | +0.09 ± 2.18 |
| B0 apex±1FWHM | 40 | 13.7% | 21.1% | 11.2% | 18.6% | 15.6% | +0.16 ± 2.15 |
| B0+offset valley | 40 | 13.6% | 21.5% | 11.0% | 19.6% | 16.3% | +0.08 ± 2.18 |
| SNIP apex±1FWHM | 40 | 13.7% | 19.2% | 10.6% | 16.2% | 13.4% | +0.10 ± 2.01 |
| 2-EMG shared shape, valley window | 37 | 15.1% | 22.7% | 9.5% | 18.9% | 17.5% | -0.43 ± 2.97 |

**010823 R1 vs R2, columns 1–10, no screen** (72 well pairs with both runs located, C2 SNR ≥ 10; n per method in column 2)

| method | n | CV C1 area | CV C2 area | CV C1 area, plate-median normalised | CV C2 area, normalised | CV MF | R2−R1 MF, mean ± SD (pp) |
|---|---|---|---|---|---|---|---|
| current picker | 72 | 16.9% | 30.1% | 14.5% | 28.7% | 28.2% | +0.04 ± 3.88 |
| raw+line valley | 72 | 20.2% | 31.0% | 16.8% | 30.2% | 30.1% | +0.17 ± 6.15 |
| raw+line d2 | 72 | 19.5% | 32.5% | 16.2% | 31.0% | 31.7% | +0.21 ± 6.13 |
| B0 valley | 72 | 16.5% | 30.7% | 14.7% | 28.4% | 27.2% | -0.10 ± 4.80 |
| B0 apex±1FWHM | 72 | 16.4% | 30.9% | 14.4% | 28.4% | 27.8% | +0.05 ± 5.60 |
| B0+offset valley | 72 | 16.5% | 32.8% | 14.5% | 31.3% | 29.5% | -0.16 ± 5.05 |
| SNIP apex±1FWHM | 72 | 16.1% | 29.5% | 13.5% | 27.5% | 26.5% | +0.21 ± 5.54 |
| 2-EMG shared shape, valley window | 57 | 17.2% | 24.3% | 12.3% | 19.0% | 19.9% | -0.51 ± 3.00 |
| Per hand (raw+line) | 4 | 17.6% | 17.4% | 3.0% | 3.0% | 4.6% | -0.02 ± 0.61 |
| Per bounds, B0 | 4 | 17.4% | 15.3% | 0.9% | 2.1% | 3.1% | +0.25 ± 0.30 |

**021123 R1 (CTCE 55–52) vs R2 (56–53), columns 1–11, consensus screen (×1.5)**

| method | n wells | R2−R1 MF mean (pp) | SD (pp) | robust SD (pp) |
|---|---|---|---|---|
| current picker | 55 | +0.07 | 6.30 | 1.89 |
| raw+line valley | 55 | +0.57 | 1.66 | 1.13 |
| raw+line d2 | 55 | +0.40 | 1.67 | 1.07 |
| B0 valley | 55 | +0.81 | 1.53 | 1.21 |
| B0 apex±1FWHM | 55 | +0.88 | 1.62 | 1.53 |
| B0+offset valley | 55 | +0.88 | 1.49 | 1.38 |
| SNIP apex±1FWHM | 55 | +1.04 | 2.72 | 1.41 |
| 2-EMG shared shape, valley window | 50 | +0.64 | 3.45 | 2.60 |
| Per hand (raw+line) | 3 | +0.44 | 1.42 | 1.02 |
| Per bounds, B0 | 3 | +0.38 | 0.92 | 0.69 |

**021123 R1 (CTCE 55–52) vs R2 (56–53), columns 1–11, no screen**

| method | n wells | R2−R1 MF mean (pp) | SD (pp) | robust SD (pp) |
|---|---|---|---|---|
| current picker | 87 | +3.25 | 15.63 | 3.03 |
| raw+line valley | 88 | +2.05 | 9.23 | 2.64 |
| raw+line d2 | 88 | +1.78 | 9.06 | 2.47 |
| B0 valley | 88 | +2.71 | 9.20 | 2.97 |
| B0 apex±1FWHM | 88 | +2.83 | 9.67 | 3.13 |
| B0+offset valley | 88 | +2.86 | 9.41 | 2.96 |
| SNIP apex±1FWHM | 88 | +2.73 | 10.17 | 2.54 |
| 2-EMG shared shape, valley window | 75 | +2.98 | 8.50 | 4.30 |
| Per hand (raw+line) | 3 | +0.44 | 1.42 | 1.02 |
| Per bounds, B0 | 3 | +0.38 | 0.92 | 0.69 |

**Paired bootstrap, 010823 columns 1–8 with the screen** (ΔCV(MF) against raw + line valley, 95 % CI):

| method | ΔCV(MF) [95 % CI] |
|---|---|
| raw + line d2 | −1.0 [−2.3, +0.1] |
| B0 valley | −1.1 [−6.6, +2.3] |
| B0 apex±1·FWHM | −1.4 [−7.3, +2.3] |
| B0+offset | −0.6 [−6.1, +3.2] |
| **SNIP apex±1·FWHM** | **−3.7 [−7.6, −0.6]** |
| current picker | +0.3 [−5.1, +5.2] |
| 2-EMG | +2.3 [−4.1, +7.7] |

![temperature overlay](fig_temp_overlay.png)

**Findings:**
1. **True reproducibility (010823):**
   - Absolute areas repeat to ~14 % (C1) and 20–23 % (C2). Plate-median normalisation brings this to ~10–12 % / 18–21 %, so a good part of the area noise is injection amount.
   - MF repeats to 15–18 % CV (SD of R2−R1 ≈ 2.2–2.9 pp) in columns 1–8 with the screen, with no systematic shift (|mean| ≤ 0.2 pp, except the EMG at −0.6).
   - The global-baseline methods are at or below raw + line on every metric. Only SNIP apex±1·FWHM is significantly better (CV(MF) 14.5 vs 18.2 %, SD 2.18 vs 2.91 pp). The B0+offset fix changes nothing measurable.
   - Without the screen (well-location errors included), the CVs roughly double for every method. The 2-EMG fit then looks best only because its fit failures drop the hard wells (n = 50 of 60).
   - Per's 4 hand-measured wells repeat to 4.6 % (raw+line) or 3.1 % (same bounds, B0) after normalisation. They are clean high-amount wells.
2. **Temperature robustness (021123):**
   - With the consensus screen: raw + line, raw + d2, B0 valley and B0+offset are all at **SD 1.5–1.7 pp** (robust SD 1.1–1.4) per well. MF reads +0.4 to +0.9 pp higher at the higher temperature for all methods, so part of the difference is real chemistry: the band shape changes.
   - B0 valley has the lowest SD (1.53), raw+line the smallest mean shift (+0.57).
   - SNIP apex±1·FWHM (SD 2.7), the 2-EMG fit (3.5) and the current picker (6.3) are clearly less robust to moving peaks.
   - Unscreened, every method has SD ~9 pp because of location errors (the 021123 R2 traces are often hard to assign).

**Effect on the recommendation:**
- The default stays **B0-corrected + cluster valley bounds + plain sum**. It is never worse than raw + line on true reproducibility, and it is the most temperature-robust.
- Above all, it removes the ±2-scan sensitivity of hand bounds: 11 % → 0.9 % median area change.
- The evidence for it over raw + line on *true* replicates is weaker than the pooled table suggested: −1 to −5 pp CV(MF) depending on the well selection, with the CI including 0 in the inclusive set.
- SNIP apex±1·FWHM is the most reproducible on the true replicate pair but less robust to temperature, so keep it as an option, not the default.
- The B0 offset fix is harmless but brings no measurable gain on real MF.
