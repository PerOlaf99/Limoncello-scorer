# Peak area: how to measure it (study of 2026-12-14)

Per asked: the 2nd-derivative bounds don't look good. Is there a better, more modern way to
get the area under a peak? Compare the options, on raw, baseline-corrected, and
baseline-corrected + smoothed traces. Look at variation and reproducibility.

Two agents worked in parallel:

- **Synthetic study:** simulated traces with known areas, about 60 methods.
  Full report: [`peak_area/synthetic/REPORT.md`](peak_area/synthetic/REPORT.md).
- **Real-data study:** the #19/#20 mt/nuclear plates, measured against Per's 58 hand
  regions and against re-injections of the same plate.
  Full report: [`peak_area/real/REPORT.md`](peak_area/real/REPORT.md).

Scripts, tables and figures were copied there from the scratchpad. The `.pkl` result files
were not copied; the scripts regenerate them, and the reports say how.

A third test, cluster windows placed from an anchor (it failed), is in
[Windows placed from an anchor](#windows-placed-from-an-anchor) below.

## Data and labels (confirmed by Per)

- **010823 dil-curve Run01/Run02:** the same plate, re-injected under the same conditions,
  so a **true reproducibility pair**. Areas and MF should match.
  - Columns 1–12 are DNA dilution steps; rows A–H are replicates.
  - The DNA was diluted, but the mutant fraction was not, so MF should stay constant across
    the columns.
  - Both run headers say CTCE 55–52.
- **021123 "96 replicates" Run01/Run02:** the same plate at two CTCE temperatures,
  55–52 vs 56–53. The peaks move. This pair tests robustness to a change in conditions,
  not precision.
- 040723 R1/R2 (54–51 vs 55–52) and 130323 R1/R2/R3 (stepped temperatures) are also
  changed-condition pairs.
- MF = C2 / (C1 + C2):
  - C1 is the big duplex doublet;
  - C2 is the small doublet 80–160 scans later;
  - the trace is `load_trace(...).acgt[:, 2]`.
  `genotyping.region_area` on that trace reproduces Per's hand areas exactly.

## Verdict

1. **Where the cluster bounds go matters more than the area formula.**
   - On the true replicate pair (010823, columns 1–8, 34 wells), MF varies 14.5–18.5 % run to
     run with every automatic method.
   - With Per's own hand bounds it varies only 3–5 %, but that is on 4 wells
     (columns 1, 2, 5, 6).
   - Integration differences between sensible methods are about 0.9 pp SD.
     Well, PCR and capillary variation is larger.
2. **The 2nd-derivative bounds should go.** They are poor in both studies:
   - The threshold (3·MAD of d2) is set by the noise of the whole trace, so on real peaks
     it is already exceeded at the valley. The "onset" equals the valley bound in 76 % of
     sub-peaks, and the "end" in 69 %.
   - On doublets, the inner bounds meet at the shared dip and cut each sub-peak's tail.
   - On medium-SNR synthetic peaks they sit inside the foot and lose about 11 % of the area.
     The low tails carry 10–30 % of an EMG's area.
   - Curvature marks where the peak's shape changes, not where the signal returns to
     baseline.
3. **The current automatic picker is the worst automatic method.**
   - It measures each sub-peak to its own valley, which cuts the tails.
   - It reports 75 % (C1) and 85 % (C2) of the cluster area.
   - On synthetic overlaps, its MF error is 35–117 % and it fails in 10–96 % of traces.
   - It is the least robust to temperature: the SD of the MF change is 6.3 pp, against
     about 1.5 for the others.
4. **Subtracting a global baseline removes the sensitivity of the hand-drag bounds.**
   - With a straight line between two raw samples, moving the bounds ±2 scans changes the
     area by a median of 11 % (90th percentile 36 %).
   - On the B0-corrected trace (`background_baseline(y, 101)`), the same move changes it by
     0.9 % (90th percentile 2.5 %).
5. **Smoothing conserves area** with linear filters and small windows: SG7 and Gauss7 give
   ratio 1.000. Smoothing helps display and picking bounds, but not the area itself.
   - Avoid the median filter: it does not conserve area.
   - Avoid wide windows (15 or more), which shift the area 1–2 % at tight bounds.
6. **Height thresholds (1/2/5 % of the apex) fail on real data:** 48–95 % CV, because C2
   sits among other bands.
7. **Curve fits do not pay off on real data**, although the synthetic study liked them:
   - The joint EMG fit with a shared shape (A7) has 0.3–4 % MF error on simulated EMG peaks.
   - That error rises 3–5× on non-EMG peaks.
   - On real replicates it is no better than a plain sum (18.5 %), and it is less robust
     to temperature (3.5 pp).
8. **arPLS is not robust enough** as a baseline at the default λ: it reaches 51 % CV on 010823.
9. **B0 sits about 2σ of noise low**, which adds 4–6 % to every area. That is real but
   harmless for MF: an offset fix changed nothing measurable on real data.

## Key numbers on real data

| Method | MF CV, replicates 010823 (cols 1–8, 34 wells) | SD of the MF change, 021123 (temperature, 55 wells) |
|---|---|---|
| Current picker | 18.5 % | 6.30 pp |
| Raw + straight line, valley bounds | 18.2 % | 1.66 pp |
| Raw + straight line, d2 bounds | 17.2 % | 1.67 pp |
| **B0-corrected, valley bounds, sum** | 17.0 % | **1.53 pp** |
| B0-corrected, apex ± 1·FWHM | 16.8 % | 1.62 pp |
| B0 + offset fix, valley | 17.6 % | 1.49 pp |
| **SNIP, apex ± 1·FWHM** | **14.5 %** (the only one significantly better: −3.7 pp, CI −7.6..−0.6) | 2.72 pp |
| Joint 2-EMG fit, shared shape | 18.5 % | 3.45 pp |
| Per's hand bounds, raw + line | 4.6 % (n = 4) | 1.42 pp (n = 3) |
| Per's hand bounds, B0-corrected | 3.1 % (n = 4) | 0.92 pp (n = 3) |

- **Absolute areas:** they repeat to about 14 % (C1) and 20–23 % (C2) between the
  replicate runs. Normalising to the plate median brings that to about 10 % and 18–21 %,
  so part of the area noise is the injected amount.
- **Without the same-layout screen**, when a cluster is found in the wrong place, every
  method's CV roughly doubles. Finding the clusters is the weak point.

![run pairs](peak_area/real/fig_runpairs.png)
![bound shift](peak_area/real/fig_shift.png)

## Dilution curve (010823)

- **No method gives a flat MF.** MF is about 5 % in columns 1–2, about 11 % in columns 5–6,
  and 8–10 % in columns 7–10.
  - The slope is +0.3 to +0.5 pp per column for every summation method.
  - Because the shape is the same for every method, the cause is chemistry or PCR, not
    integration.
  - The current picker and the EMG fit make the trend steeper.
- **Columns 1–5 are saturated:** the C1 area is 600–700k there, so the area is no measure
  of input at the high end.
- **The well-to-well spread in columns 1–4 is real** and repeats between the runs:
  rows C, D and F read low on two plates, which points to a row or capillary effect.
- **Precision across rows by column:**
  - columns 5–7: CV 7–22 %;
  - columns 8–10: CV 30–45 %, whatever the method.
  - The last column that stays within ±2 pp of the plateau with CV below 25 % is column 7
    (Run01) and 5–6 (Run02).
- **Columns 9–10 have a low copy number:** C2 often shows only one of its two bands, a
  stochastic dropout.
- **Columns 11–12 are below the working range:** the expected C2 doublet is missing and
  other products dominate. Do not report MF there.

![dilution](peak_area/real/fig_dilution.png)

## Proposal for the GUI (not built yet)

**Default:** subtract the B0 baseline (`background_baseline(y, 101)`), set the cluster
bounds, and take a plain sum of the unsmoothed corrected trace, with no straight line
between bounds.

Area options for the user to choose from:

| Signal | Bounds | Area | Use |
|---|---|---|---|
| Raw | hand or valley | above a straight line (today) | To match old numbers |
| **B0-corrected** | **valley, apex ± 1·FWHM, or hand** | **sum** | **Default** |
| SNIP-corrected (half-width 25) | apex ± 1·FWHM | sum | Most reproducible on replicates, less robust when peaks move |
| Corrected + smoothed (SG7 or Gauss7) | as above | sum of the unsmoothed trace | Display and picking bounds |
| B0-corrected | valley | perpendicular drop | Splitting homo vs hetero inside a cluster |
| B0-corrected | valley window | joint EMG, shared shape | Expert only, with a flag when the fit is poor |

**Drop:**
- the 2nd-derivative bounds as an area limit (they can stay for display);
- the % of height thresholds;
- arPLS at the default λ;
- the single-Gaussian area.

**Add:**
- **Low-copy flag:** mark an MF as imprecise (CV above 30 %) when C2 shows a single band,
  or C1 is below about 150k area (about column 8 and beyond on 010823).
- **Consistent bounds:** this is the main lever. A fixed geometry relative to an anchor
  was tested and failed (next section). What remains:
  - a better automatic cluster finder that finds C2 in each well;
  - easy hand correction on the B0-corrected trace, which is insensitive to small bound
    shifts.

## Windows placed from an anchor

Per's "read it like a ladder" rule: define the C1/C2 windows once from Per's hand bounds,
then shift them into every well by one anchor. Tables, figures and code are in
[`peak_area/anchored/`](peak_area/anchored/tables.md). The agent wrote no REPORT.md; this
section is the summary.

**Result: it does not work across the whole plate. MF gets 2–3× worse than with automatic
bounds.**

- Every anchored variant is significantly worse than the automatic bounds, in every set of
  wells. The paired bootstrap Δ is +17 to +80 pp, and no confidence interval touches 0.
- **No internal standard can be used on these plates:**
  - channels 0, 1 and 3 are crosstalk copies of channel 2;
  - `library/` holds no IS marks for 010823 (only display alignments) and no file for 021123;
  - `find_plate_standard` finds nothing usable.
- **The C1→C2 distance differs from well to well**, rather than being fixed by the assay:
  - it spans 70–176 scans on one plate (10–90 %: 77–134 scans);
  - the re-injection reproduces it at r = 0.99, so it is a real property of each well;
  - it follows the layout: columns 1–2 are at about 120–139 scans, columns 4–8 mostly at
    about 75–105.
- **The C2 window therefore misses:**
  - the C2 window is only about 35 scans wide;
  - Per's four template wells are all in row A (114–133 scans);
  - so with a C1 anchor, C2 falls outside the window in 77–82 % of the checked wells.
- **C1 itself is placed well from the anchor:**
  - C1 is missed in only 6 % of wells;
  - the C1 area CV is 15 % (9.4 % normalised), the same as with automatic bounds.

| Anchor (B0-corrected sum, 010823 cols 1–8, screened, n = 34, leave-one-out template) | MF CV |
|---|---|
| No anchor (fixed scans per run) | 80 % |
| C1 apex, shift | 44 % |
| C1 centroid, shift | 42 % |
| C1 centroid + stretch by the C1 band spacing | 71 % |
| Cross-correlation, shift | 58 % |
| Cross-correlation, shift + stretch | 35 % |
| Raw + straight line, any anchor | 55–93 % |
| *B0 valley, automatic (for comparison)* | *17.0 %* |
| *SNIP apex ± 1·FWHM, automatic* | *14.5 %* |

- **Columns 1–10** (n = 40): C1 centroid 44 %, cross-correlation shift + stretch 39 %.
  For comparison, B0 valley gives 15.8 % and SNIP 13.4 %.
- **Template from a single well:** 23–84 %.
- **Per's own four wells**, each scored with a template from the other three:
  13–31 %, against 3–5 % with his own bounds.
- **021123 temperature pair:**
  - the temperature change moves C1→C2 from about 150 to about 118 scans;
  - a template from 010823 is 12–30 scans off there, which gives an SD of 4–5 pp;
  - the closest variant (cross-correlation shift + stretch, template from the same run,
    raw + line) gives 1.77 pp, against 1.53 for B0 valley.

![C1-C2 spacing](peak_area/anchored/fig_spacing.png)
![anchored CV](peak_area/anchored/fig_cv.png)

**What this means:** the 3–5 % from Per's hand bounds comes from his judgement in each well.
A fixed geometry cannot reproduce it. The GUI should therefore:

- find C2 in each well, not place it at a fixed distance;
- let the user correct the bounds by hand on the B0-corrected trace, where moving a bound
  ±2 scans changes the area by only about 1 %;
- skip the "same offsets in every well" plate-wide drag.

**Open question for Per:** why does the C1→C2 distance vary from 75 to 140 scans within
one plate, and does it follow the dilution? If C2 is the same product in every well, it is
worth knowing what moves it. If it is not, the C2 identification needs a rule.

*Caveats:*
- n is small: 34–40 screened wells.
- The template comes from four wells, all in row A.
- The miss counts rely on the heuristic cluster finder.
- The cross-correlation anchor was not tuned, and it sometimes locks onto the wrong band
  pair.

## Caveats

- The synthetic peaks are EMGs, the same family as the fit. Real peaks differ, as the
  mismatch test and the real data show.
- Per's hand-bound advantage rests on 4 wells (010823) and 3 wells (021123).
  Those are clean wells with a high amount of DNA.
- The cluster finder in the real-data study is heuristic. It fails on 11 % of wells, mostly
  columns 9–12, and sometimes picks the wrong C2. The same-layout screen removes those
  wells, the same way for every method.
- Replicate wells within one plate are not true replicates (there is row structure).
  Rank methods by run-to-run differences, not by well-to-well spread.
