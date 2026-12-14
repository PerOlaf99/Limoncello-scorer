# Peak-area methods for MegaBACE CTC-CE traces: accuracy on synthetic data

**Everything here is measured on SIMULATED traces with known areas.** Real-data
reproducibility is being tested separately and has to confirm these results
before anything changes in the GUI.

## Verdict (short)

1. **The current default (raw trace, repo valley bounds, local line, clipped sum) is fine
   for isolated peaks and poor for anything that overlaps.** Single peaks: 0.3-3.7 % median
   area error. Doublets at Rs <= 1, riders and CTCE clusters: the minor-fraction (MF) error
   is 35-117 %, and the picker fails outright in 10-96 % of traces. A failure here means it
   returns the neighbour, or nothing, for a minor peak that has no top of its own or is under
   5 % of the window (MIN_PEAK_FRAC).
2. **The best method overall is a joint EMG fit of the whole cluster (A7):** one shared
   sigma/tau per cluster, robust soft-L1 loss, a linear background term, and up to 2 extra
   components added where the residual shows something (+A shoulders), each assigned to the
   main it trails. It runs on the baseline-corrected trace. Median MF error is 0.3-4 % in
   every overlap scenario except Rs = 0.5 (10-12 %) and riders (10-13 %). It costs about
   11 ms per peak.
3. **Caveat that matters:** the simulated peaks are EMGs, the same family the fit uses. In a
   check with *non-EMG* peaks (bi-Gaussian plus a 15 % long tail), A7 is still the best or
   near-best on doublets and shoulders, but its error rises 3-5x (MF 2-18 %; CTCE cluster
   about 15 %). A 1-5 % rider on a big tail is then not measured well by *any* method
   (>= 38 %).
4. **The baseline matters more than the boundary rule for small peaks.**
   `background_baseline` (B0, a morphological opening) sits about 2 sigma of noise *below*
   the true baseline. That adds +4-6 % to every integrated area and about +30 % to small
   peaks. arPLS, or B0 plus a one-line offset fix (B0c), removes the bias. Fits hardly care
   because they carry their own linear background.
5. **Smoothing does not make areas more accurate.** Linear smoothers (Savitzky-Golay,
   Gaussian, moving average) conserve total area exactly (0.00 %). Inside fixed bounds they
   lose area once the window is wide (Gaussian 15: -1.5 to -8 %; MA 31: up to -50 %). The
   median filter is not area-conserving (-3 to -11 % at window 7). On noisy traces,
   smoothing first never improved threshold or fit areas. It only helped the valley finder,
   by removing noise dips (MF error 77 -> 37-49 %).
6. **The 2nd-derivative bounds (W0) are worse than plain valleys.** The reasons are
   explained concretely below.

## Setup

- Simulator `sim.py` was calibrated on a real run (010823 ... Run01 A01: FWHM 4-20 scans,
  homoduplex pairs about 18 scans apart, heights to 55 kV, noise 3-10 V). Peaks are EMG with
  sigma 2-4.5 scans and tau/sigma 0-2.5.
- Scenarios:
  - `single_sym`, `single_tail`
  - `doublet_Rs{0.5,0.75,1.0,1.5}`, with area ratio 1-50 (random)
  - `rider`: a 1-5 % peak on the tail of a strongly tailing main
  - `shoulder`: two species, each with a +A shoulder of 10-40 % at 6-12 scans; the truth
    is the species total, as in `ctce.species_areas`
  - `ctce4`: Homo1/Homo2/Het1/Het2 with mass-action areas, p = 2-50 %; hets are broader;
    the truth is p from the true areas
- Each scenario was run as **clean** (flat offset, noise 2-8 V) and **dirty** (noise
  8-40 V, linear, curved-hump or step drift, and 1-3 spikes in 30 % of traces). That gives
  150 replicates x 9 scenarios x 2 conditions = 2,700 traces and 60 methods. Seed 20261214.
- Clicks are placed at the true apex +-1 scan, the way a user clicks.
- Metrics:
  - area error for peaks >= 5 sigma high
  - **MF error**: |MF_est / MF_true - 1|; the pair MF is minor/(sum), the CTCE MF is p
  - failure rate (NaN, <= 0, or the wrong peak picked)
  - boundary sensitivity (bounds moved +-2 scans)
  - runtime per peak
- Repo functions are called read-only: `PeakPicker._numeric_peak`, `_onset_end` logic,
  `_gauss_fit`, `background_baseline`, `smooth_display`. The picker is given a fake doc with
  3,581 scans, so the spacing is 14.3 scans as in a real run.

**Pruned combinations.** The full WxA grid was run only on B0 (current) and arPLS (the best
candidate). The other baselines (ALS, SNIP, rolling ball, B0c) were each run with one
integrator (W2 2 %) and one fit (A7). Smoothing was run only after arPLS. A2 (perpendicular
drop) is built into W2-W4 and into "valley + zero baseline": when a valley comes before the
threshold, or neighbouring bounds overlap, they are cut at the (hidden) valley. Simpson
integration was not run separately: at 1-scan sampling it equals the trapezoid to < 0.1 %.
For A7 I chose **constrained deconvolution** (shared shape, robust loss, residual-driven
extra components) rather than Haarhoff-Van der Linde or a full Bayesian fit. Neighbouring
fragments in one CE cluster have nearly the same dispersion, so a shared sigma/tau removes
the main ambiguity of unresolved fits. The robust loss handles spikes, and the extra
components handle +A shoulders. A wavelet/CWT approach is a detector rather than an area
estimator, so it was left out.

## Key table: median MF error % (single peaks: area error %)

Taken from `tables.md` section 3 (150 replicates). "xF" = failure %, and the error is over
the non-failed traces only.

| method | single_tail | Rs0.5 | Rs0.75 | Rs1.0 | Rs1.5 | rider | shoulder | ctce4 |
|---|---|---|---|---|---|---|---|---|
| **clean** | | | | | | | | |
| CURRENT (P0 valley, line, A0) | 3.0 | 5 (96F) | 99 (49F) | 45 (18F) | 3.4 (19F) | 70 (63F) | 14 | 35 |
| P0 2nd-deriv (W0) | 6.3 | 5 (96F) | 97 (49F) | 43 (18F) | 5.1 (19F) | 62 (63F) | 16 | 33 |
| P0 repo Gauss fit | 8.5 | 1 (96F) | 152 (76F) | 217 (69F) | 0.7 (21F) | 108 (93F) | 10 (36F) | 84 |
| arPLS + threshold 2 % (W2) | 0.9 | 20 | 23 | 6.2 | 0.6 | 319 | 2.8 | 1.5 |
| arPLS + apex +- 2.5 half-width (W3) | 2.4 | 20 | 24 | 6.2 | 0.5 | 25 | 5.3 | 1.7 |
| arPLS + tangent skim (A3) | 0.9 | 101 | 88 | 52 | 5.1 | 171 | 11 | 4.3 |
| arPLS + joint EMG, free shapes (A6) | 0.1 | 22 | 2.0 | 0.4 | 0.4 | **1.1** | 1.0 | 0.7 |
| **arPLS + joint EMG shared (A7)** | 0.1 | **9.6** | 3.7 | 2.5 | 2.0 | 9.5 | **0.3** | 0.9 |
| **dirty** | | | | | | | | |
| CURRENT | 3.7 | 253 (85F) | 117 (35F) | 37 (11F) | 5.1 (10F) | 66 (59F) | 21 | 42 |
| B0 + W2 2 % | 4.1 | 25 | 26 | 7.7 | 11 | 226 | 12 | 24 |
| arPLS + W2 2 % | 1.4 | 21 | 24 | 7.2 | 3.9 | 209 | 9.5 | 9.1 |
| arPLS + W3 | 2.9 | 20 | 27 | 6.7 | 3.7 | 41 | 9.8 | 8.0 |
| arPLS + A6 joint EMG | 0.6 | 29 | 9.6 | 2.6 | 1.7 | **5.0** | 3.8 | 4.9 |
| **arPLS + A7** | 0.7 | **12** | **4.4** | 3.5 | 2.9 | 13 | 2.2 | **2.9** |

**Non-EMG peaks** (`mismatch_table.md`, 60 replicates):

| method | Rs0.75 clean/dirty | Rs1.0 | rider | shoulder | ctce4 |
|---|---|---|---|---|---|
| CURRENT | 96 (68F) / 89 (35F) | 58 / 83 | 88 / 80 (60-80F) | 9 / 22 | 24 / 34 |
| arPLS + W2 | 47 / 41 | 22 / 28 | 257 / 226 | 10 / 17 | 42 / 35 |
| arPLS + W3 | 55 / 44 | 19 / 26 | 92 / 126 | 10 / 14 | 29 / 36 |
| arPLS + tangent skim | 99 / 88 | 66 / 69 | 118 / 113 | 13 / 15 | **8 / 15** |
| arPLS + A6 joint EMG | 67 / 52 | 20 / 17 | **21** / 60 | 6 / 8 | 48 / 22 |
| **arPLS + A7** | **18 / 15** | **7 / 9** | 57 / **45** | **2 / 5** | 15 / 16 |

Other results:

- **Baseline** (dirty traces, W2 integration, median |area error|): raw + local line
  25-28 % | B0 7.7-9.8 % | B0c 3.8-4.3 % | arPLS 3.4-4.7 % | ALS 5.8-9.1 % |
  SNIP 7.1-8.9 % | RB 6.0-6.8 %.
  - On single peaks, B0 has a +6.1 % median bias against +0.5 % for B0c and +0.2 % for
    arPLS. See `fig_baselines.png`.
  - With A7, the choice of baseline changes the MF by < 1 percentage point.
- **Boundary sensitivity** (both bounds moved +-2 scans; median and p90 area change):
  - local line on raw (manual-drag style): 13-17 % (p90 53-67 %)
  - current valley picker: 3-6 % (p90 24-37 %)
  - corrected trace with W2/W3/W4: 5-6 % (p90 about 35 %)
  - A7, fit window moved: 0.03-0.2 % (p90 < 2 %)
- **Runtime per peak:**
  - integration (W2/W3): 0.1 ms
  - repo valley: 0.6 ms
  - W0 and W4: 0.8 ms
  - arPLS: about 9 ms per 700-scan trace
  - A7: 11 ms; A6: 14 ms
  - A full 96-well plate with 4-8 peaks per well takes about 5-10 s with A7.

## Why the 2nd-derivative bounds underperform (concretely)

`_onset_end` scans in from each valley and takes the first scan where the SG-7/2 second
derivative exceeds 3 x MAD(d2), with the MAD taken over the *whole* trace.
`d2_study.py` (single peaks) shows what happens:

1. **At low SNR (3-30) the threshold is never reached.** d2 scales with height/sigma^2, and
   for small peaks it stays inside the noise band, so 1.6 of the 2 bounds fall back to the
   valleys. W0 then *is* W1, with the same noise: p10-p90 -22 ... +32 %.
2. **At medium SNR (30-300) the bounds are placed too far in.** The first d2 > 3*MAD scan
   from the valley lies in the concave-up foot, about 3 scans inside the 1 % foot on the
   tail side. That point is still several % of the height above baseline. The local line is
   drawn between onset and end, so it cuts off the foot *and* the band under the line.
   Result: median -10.9 % (p10 -31 %) against +2.3 % for plain valleys. Tailing peaks are
   hit hardest, because their tail is concave-up over a long stretch at a low level.
3. **At high SNR it is merely redundant** (-0.7 %).
4. **On real traces it reacts to things that are not the peak.** d2 is computed on the raw
   trace, so spikes, a step or a curved hump all exceed the threshold. Between two
   overlapping peaks the valley is itself concave-up, so the "end" of one peak and the
   "onset" of the next lock onto the valley region. That is no better than W1, and it
   inherits all of W1's failures (shoulders without a dip, VALLEY_CAP truncation).
5. **In summary:** curvature marks where the shape changes, not where the signal reaches
   baseline. Using it as an integration limit throws away the low tails, which carry
   10-30 % of an EMG's area.

## Recommended default and GUI options

**Default: baseline-corrected (arPLS, lambda = 1e6) + "Fit (EMG, shared shape)" (A7).**
Fit neighbouring clicked peaks within 60 scans of each other together. Show the fitted
components and the residual, and flag the fit when the residual stays above about
5 sigma, so the user sees when the model does not match.

Options:

| Preprocess | What it does | Notes |
|---|---|---|
| Raw | trace as recorded, line between bounds | Only with the Valley rule, for legacy comparison |
| **Baseline-corrected** (default) | arPLS. Legacy opening only with the offset fix (B0c: + median residual) | Removes the 4-6 % positive bias of B0 |
| Baseline-corrected + smoothed | SG 7 for display and for *finding* bounds | Integrate the unsmoothed corrected trace (finding bounds on the smoothed trace and integrating the unsmoothed one was not benchmarked separately). Avoid median and wide Gaussian/MA |

| Area rule | Expected accuracy (synthetic; MF median error, clean / dirty) | When to use |
|---|---|---|
| Valley (current) | isolated peaks 0.3-4 %; overlaps 35-117 %, often fails | Back-compatibility, resolved peaks (Rs >= 1.5) |
| Threshold 2 % + perpendicular drop (W2), or apex +- 2.5 half-widths (W3) | resolved 0.5-4 %; Rs 1.0 about 7 %; Rs <= 0.75 20-27 %; rider 25-320 % (W3 is much better on riders); ctce4 2-9 % | Fast and transparent; good for resolved or 1:1 doublets |
| Tangent skim | ctce4 4-10 % (best of all methods with non-EMG peaks: 8-15 %); riders 96-171 % | Only for a small peak skimmed off a big tail; not for doublets |
| **Fit (EMG, shared shape)** (default) | 0.1-4 % on most scenarios, Rs 0.5 10-12 %, rider 10-13 %; non-EMG peaks 2-18 % | Overlapping homo/hetero bands, +A shoulders, CTCE clusters |
| Fit (EMG, free shapes) | best on riders (1-5 % EMG; 21-60 % non-EMG), worse on Rs <= 0.75 | Option for a minor peak with a different shape |

Also worth adding: report the MF +- SE from the fit covariance. The fit code already has the
Jacobian for it; I did not benchmark coverage.

## Limits (be careful)

- **Synthetic is not real.** The peak family matches the fit model in the main run. The
  mismatch run shows errors grow 3-5x, and real peaks may be further from EMG (fronting,
  saturation flat-tops above about 50 kV, matrix effects).
- Noise is close to white (slightly correlated). Real low-frequency wander is only modelled
  as linear, hump or step drift.
- Clicks were +-1 scan from the true apex, and the joint fit got the right number of
  clicked peaks. Extra components were found automatically.
- The current picker's VALLEY_CAP and spacing depend on run length; I fixed them at 3,581
  scans.
- Truth for shoulders is "species = main + shoulder" (the `ctce.species_areas` convention).
  Under a main-only convention the ranking for that scenario would differ.
- arPLS lambda and SNIP m were tuned on a separate seed (`calib_baseline.py`). lambda = 1e5
  scored slightly better there; 1e6 was kept to protect broader real peaks.

## Files

All files are in `/tmp/claude-1000/s/238367381203/scratchpad/area/synthetic/`:

- `methods.py`: every baseline, boundary rule, integrator and fit; the repo shim
- `sim.py`: the simulator
- `bench.py`: the main run, which writes `results.pkl`
- `analyze.py`: writes `tables.md` (full tables, best 5 per scenario) and the figures
- `mismatch.py`: the non-EMG run (`mismatch_table.md`)
- `d2_study.py`, `smooth_study.py`, `calib_baseline.py`: side studies (`*.txt`)
- Figures: `fig_heatmap.png` (method x scenario), `fig_examples.png` (bounds and fits on 3
  traces), `fig_baselines.png`

To reproduce:
`cd` to the folder, then run
`PYTHONPATH=/home/per/Limoncello-scorer:. /home/per/Limoncello-scorer/.venv/bin/python bench.py 150`.
Then run `ONLY="P0 | W" OUTF=results_p0fix.pkl ... bench.py 150` (a re-run of the raw-trace
W2-W4 rows after a fix that subtracts a local floor), then `analyze.py`, then
`mismatch.py 60`. The main run takes about 21 minutes on 6 cores.
