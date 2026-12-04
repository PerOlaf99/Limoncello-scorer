# Fragment sizing QC — automatic ladder detection (2026-11-25)

This file records how the automatic ladder detection in `fragment_sizing.py`
(commit 337feda; band correction added later) was checked against the MegaBACE archive. The sizing method
itself is described in `README.md` under *Fragment sizing → How it works*.

Raw outputs are kept outside the repository, in
`limoncello-data/fragment_sizing/qc_20261125/`:

| File | Contents |
|---|---|
| `auto_wells.csv`, `auto_bands.csv` | All 167 runs, one row per well / per ladder band |
| `rerun_wells.csv`, `rerun2_wells.csv` (+ `_bands`) | Rerun of the 97 problem runs with the final detection code |
| `problem_runs.txt` | The runs that were rerun |
| `summarize_rerun.py` | Before/after table per run |

To reproduce: `python3 tools/fragment_sizing_qc/validate_auto.py OUT.csv BANDS.csv [runlist.txt]`.

## What the engine does now

- **`--ladder auto` is the default.** For each run folder the engine tries every
  known kit (ET400-R, ET550-R, ET900-R, Promega ILS 500/600, GeneScan 400HD/500
  ROX, MapMarker 1000, Beckman SS400) in every channel. It works through wells
  spread over the plate until one kit/channel combination fits cleanly in 6
  wells. It tests at least 8 wells and at most 32.
- **A kit is named only if it fits at least 3 test wells.** If two kits fit
  almost equally well, the result says *kit uncertain*.
- **A fit must explain the tall peaks.** A ladder fit is accepted only if it
  leaves few unexplained tall peaks: at most 0.25 per band.

  | Trace | Unexplained tall peaks per band |
  |---|---|
  | True ladder | 0–0.09 |
  | Wrong kit | 0.19–0.41 |
  | Sample channel | 1.9–20 |

  This test stops kits being "fitted" to busy sample channels, and it stops
  ROX bleed into the neighbouring channel being taken for the ladder.
- **Plate rescue.** Once a run has at least 3 clean wells, the engine builds a
  template of where each band sits. It then re-fits weak wells to that
  template, allowing a stretch and shift plus a quadratic correction. A rescue
  is refused unless the rescued bands are at least 1.5× taller than the other
  peaks in their span.

## Validation on all 167 runs

| Measure | Result |
|---|---|
| Wells outside cell ID runs falsely passed as laddered | 326 before → 1 now |
| Clean cell ID wells | 4,213 |
| … of which rescued by the plate template | 408 |
| Leave-one-out sizing error, median | 0.61 bp |
| Leave-one-out sizing error, 90th percentile | 0.95 bp |

Runs without a ladder still report "no size standard recognised", and nothing
in them is sized. These are the CWOT, cap coating, control plate, PTEN, qPCR
and P1 ligation runs.

## Findings per run

**Cell ID plates that used to fail and now size**

| Run | Ladder | Clean wells |
|---|---|---|
| 191012_cell_id_rekjøring2 | ET550-R, **channel 3** | 43 |
| 231012_cellid_rekjøring3 | ET550-R ch1 | 62 |
| 250213_cell_id_p224_225_p229-234 | ET550-R ch1 | 51 |
| 251012_cell_id_rekjøring_4 Run01 / Run02 | ET550-R ch1 | 39 / 14 |
| 310311cellID | ET550-R ch1 | 36 |
| 060912_cell_id_NY | ET550-R, **channel 3** | 24 |
| 261112cellIDplate221112 | ET550-R ch1 | 20 |
| 151112_cell_id_rerun1 Run02 | ET550-R ch1 | 12 |

**The ladder is not always in channel 1.** 191012, 060912 and 210912 have
ET550-R in channel 3. Detection handles this by itself.

**080611 is not a false ladder.** ROX bleeds into channel 2 at about 10% of its
height. The real ladder is in channel 1, and detection now picks channel 1.

**050213: use Paulo's copy.** The MB2-backup copy of
`050213_cell_id_p320-328Run01` is truncated: its files are about 5 KB instead of
127 KB, and nothing in it can be sized. Paulo's copy sizes 43 clean wells.

**The kit is uncertain on some runs.**

| Run | ET550-R | Promega ILS 600 | Note |
|---|---|---|---|
| Cell_id_test_av_ILS600 | 2 clean wells | 9 clean wells | Both leave 0.05 unexplained. The run name and the clean-well count both point to ILS 600. |
| 050313_cell_id_genetisk_plate1 | 7 clean wells, 0.09 unexplained | 11 clean wells, 0.18 unexplained | Genuinely ambiguous. Check in the GUI before trusting the sizes. |

**Weak plates — do not trust the kit label.** The rerun found only 1–2 clean
test wells on these runs:

- 151112 Run01
- 170611cellid
- 23012012_MB2_Cell_ID_GFØ
- 220213 buffer test
- 220413_CWOT_PCR

The rerun named a kit for them, sometimes an exotic one (Beckman, ILS 500).
The rule that a kit needs at least 3 test wells was added after this rerun.
With it, these runs report no ladder or *kit uncertain*.

## ET550-R band lengths against the clean wells

**Method.** The check used 4,099 clean ET550-R cell ID wells from 82 runs. A
well counts if it shows at least 20 of the 22 bands. For each band, the engine
predicted its length from a local cubic in scan, fitted through the three bands
on each side. It then averaged the difference between that prediction and the
listed length.

A single band that sits off also pulls its neighbours' residuals the other
way. To separate that, the offsets were solved together, with a ridge penalty.
Smooth trends cannot be seen this way, because the per-well curve absorbs
them. Only a band that sits out of line with its neighbours shows up.

**250–550 bp: the listed lengths hold.** Every band is within ±0.26 bp in
every period, and the spread between runs is tight. The largest offsets are a
regular +0.18 at 450 and −0.26 at 475. Both are well below the 0.6 bp typical
sizing error, so no change is needed.

**100–175 bp: two ladder behaviours, split by date.**

| Runs | 125 bp | 150 bp | 175 bp |
|---|---|---|---|
| 2011 to June 2012 (28 runs) | 0.0 | −0.1 | −0.3 |
| September 2012 to 2013 (50 runs) | **+1.4** (raw +2.3) | −0.9 | −0.7 |

In the later runs the 125 bp band migrates about 2 bp long. In 130213, for
example, 100→125→150→175 sit about 180, 160 and 183 scans apart; in 2011
runs the gaps are an even 134, 140 and 143. The 125 band is also lower
relative to its neighbours: 0.87 against 1.18 of the well's median band.

The peaks are clean and single in both periods. Overlays are in
`band125.png` in the QC folder. Run settings do not explain the split:
almost all runs in both periods used 10 kV, 75 min and 60 °C. That points to
a change of ladder lot, or of polymer, in summer 2012.

The split is not perfectly clean:

- 220513 and 22032013 are 2013 runs but behave like the early runs;
- 090511 Run02 and 050311 are early runs with 125 running −2.5 bp;
- 280411 sits at +0.9.

**Looking for the cause (instrument, array, ladder lot).** The per-run
offsets are in `band125_by_run.csv` in the QC folder, together with each
run's backup folder and the size of its `CDErr.txt` and `TotalErr.txt`
logs. The lab ran two MegaBACEs, MB1 and MB2. Cell ID was run by Geir Frode
Øy ("gfø" in run names).

- **Last unshifted run:** `cell_id_12.06.2012` (−0.9 bp). **First shifted
  run:** `050912_cell_id_gfø` (+1.5 bp). There are no ET550-R runs in between,
  so the change happened between 12 June and 5 September 2012.
- **The instrument cannot be read from the data.** The `.rsd` files name only
  the dye set (GT DyeSet2: ET-ROX, FAM, NED, HEX). The backup folders are
  mixed: runs named "MB2" (`17022012_MB2_Cell_Id`, `22122011mb2gfø`) sit in
  `Data_MB1`. Early runs in `Data_MB1` and in `OLD DATA MB2` both sit near
  0 bp. All later runs (`MB2_ALL_DATA…/ALL RUNs Backup`, `MagaBace2_Paulo`)
  sit near +2 bp.
- **Capillary detection errors, September to November 2012.** From 050912
  (about 25,000 lines in `CDErr.txt`) to 211112, almost every run has
  10,000–460,000 capillary detection errors. Before that, runs had 2 to a few
  thousand. From December 2012 the logs are clean again, but the 125 band
  stays at +2 bp. So the errors do not cause the shift, but they point to a
  physical change on the instrument in late summer 2012: a new capillary
  array, polymer or service work.
- **Run settings** are the same before and after (10 kV, 75 min, 60 °C as
  set). The actual temperature is not logged. A single band moving while its
  neighbours stay put fits a change in how that fragment folds, which
  depends on the polymer, the denaturing conditions and the real
  temperature, or a ladder lot made differently. A plain temperature or
  voltage change would shift every band a little.

To settle it, the lab logbook should be checked for 12 June – 5 September
2012:

1. which MegaBACE (MB1 or MB2) ran cell ID before and after;
2. capillary array changes or service visits;
3. polymer (LPA) type or lot, and buffer;
4. the ET550-R lot.

The best test is the two 2013 runs without the shift, 22032013 (−0.5 bp) and
220513 (−0.8 bp). Both have clean error logs. If they ran on the other
instrument, or with an older ladder or polymer lot, that names the cause.

**Temperature is ruled out (checked 2026-11-27).** The `.rsd` file stores only
the first temperature setting. A cycled run is started at the high
temperature, and the cycling is done by a macro file that is not linked to the
run file. So a run named `…_54-51C` shows 54 °C in its file. A cycled run can
only be recognised by a regular ripple in the current during the first ~20
minutes. `temperature_cycling` in `analyzer_core.py` looks for exactly that.

- **No cell ID run was cycled.** All 83 runs come out "constant" on their
  first 4 wells (score ≤ 0.23; cycling needs ≥ 0.30). That includes the
  `cell_id_probemacro` runs of September and October 2012.
- **The set temperature does not follow the shift:**

  | Period | Set temperature | 125 bp offset |
  |---|---|---|
  | Mar–Aug 2011 | 55 °C | about 0 |
  | Dec 2011 – Jun 2012 | 60 °C | about 0 |
  | Sep 2012 on | 60 °C (three runs at 50 °C, one at 55 °C) | about +2 |

  Going from 55 to 60 °C in late 2011 did not move the band. After September
  2012 it is shifted at 50, 55 and 60 °C alike. The two unshifted 2013 runs,
  22032013 and 220513, were at 60 °C like their neighbours.
- The `54-51C` runs in the logbook (rs11730582, October 2012 onward) are SNP
  assays cycled from 54 °C. They are not cell ID runs.

The logbook has no ladder change marked for summer 2012. That leaves something
that changed then and stayed changed: the ladder lot (a new tube under the same
catalogue number may not have been logged), the polymer or buffer, or the
capillary array. The burst of capillary detection errors from September to
November 2012 fits an array or polymer change best.

The `191112_test_av_rox_std_46-56C` runs (Run01–03), `221012_rs11_rox_std_test`
and `260213_rs11730582_ET-ROX` looked like tests of the size standard at other
temperatures, but they cannot answer the question. Like the other rs11730582
SNP runs, they are short CTCE runs (50 min, about 4,000–5,400 scans) with only
a few ROX peaks between scans ~1,600 and ~2,900, not a full ladder.
Automatic detection rightly finds no size standard in any of the 30 runs.

**Effect.** The sizing curve passes through every anchor. In the later runs it
is therefore bent by about 2 bp around 125 bp. A sample fragment near 125 bp
is sized up to about 2 bp short of where the neighbouring bands put it; at
110–140 bp the error is smaller. Sizes outside 100–175 bp are not affected.

**Fix: per-run band correction (`run_band_corrections`, on by default).**
The fix needs a run with at least 8 clean wells. In such a run, each band is
measured against its neighbours in every clean well, with at least two
neighbours on each side. A band is corrected when two things hold:

- its median offset is at least 0.75 bp and at most 4 bp;
- at least 75% of the wells agree on the direction.

Bands are corrected one at a time, the worst first, up to 3 per run. That
order matters, because one band off pulls its neighbours' offsets the other
way. The correction is kept only if it lowers the run's typical
(leave-one-out) sizing error.

The corrected lengths are used for the curve, the sizes and the fit quality.
The band table keeps `band_bp` (listed) and adds `band_used_bp` (used). The
run's note lists the corrections, e.g. `125 -> 127.17 bp`.

| Run | Bands corrected | Typical sizing error |
|---|---|---|
| 130213 (2013) | 125 → 127.17 | 0.64 → 0.28 bp |
| 151112 Run02 (2012) | 125 → 128.54 | — |
| 050311 (2011) | 150 → 152.97, 175 → 176.20, 125 → 124.09 | 0.91 → 0.33 bp |
| 090511 Run02 (2011) | 150 → 153.95, 175 → 176.46, 100 → 100.99 | 1.21 → 0.42 bp |
| 090611 (2011) | none | 0.25 bp |
| 220513 (2013, early pattern) | none | 0.48 bp |

In 130213, sample sizes between 100 and 180 bp move by up to 2.2 bp. The two
odd 2011 runs turned out to have the 150 bp band about 3–4 bp long, rather
than 125 short.

`size_files(..., band_correct=False)` gives the uncorrected sizes.

## The ladder engine, hardened (engine version 8)

The goal was ladder recognition that is solid for any kit and any user, not
only for this lab's ET550-R plates.

**Synthetic benchmark** (`tools/fragment_sizing_qc/benchmark_detection.py`).
The benchmark covers 6 plates of 12 wells for each of the 19 bundled kits,
plus 6 plates with no ladder. The plates vary:

- 4- and 5-channel instruments, with the ladder in any channel;
- capillary speed per well, curvature, and runs that stop before the kit's
  last bands;
- fading long bands, a dropped band, and 4–15% dye bleed;
- pull-up from the sample, and sparse, allele-pair or busy (45 peaks)
  sample channels.

| | First run (4 plates per kit) | Final (6 plates per kit) |
|---|---|---|
| Kit and channel right | 54 of 76 plates | **114 of 114** |
| No-ladder plates named "none" | 4 of 4 | 6 of 6 |
| "Kit uncertain" on a right answer | 13 | 0 |
| Time per 12-well plate | 45–70 s before the speed-up | 2.5–14 s |

In the first run, every wrong answer was a nested kit (ET550-R for ET900-R,
ILS 500 for ILS 600, SS400 vs MapMarker 400, MapMarker 1000 vs 1500).

What fixed it:

- **Speed.** The alignment step now runs in plain Python and gives identical
  results (checked on 20,000 random cases); it was 7× slower before. Kits
  with too few band-height peaks are skipped. Kits with identical tables are
  fitted once. Once one combination is clean in 2 wells, later wells only
  try the combinations that have fitted.
- **Nested kits.** ET550-R sits inside ET900-R, ILS 500 inside ILS 600,
  SS400 inside SS600, and MapMarker 1000 inside 1500. Tall peaks after the
  last matched band now count as unexplained. Among kits that explain the
  channel equally, the engine leaves out fits more than 3× looser than the
  tightest, then prefers the most bands matched (within one band), then
  the fewest kit bands. A kit with the same lengths over the bands seen is
  not reported as a doubt.
- **Runs that stop early.** A kit is judged on the bands the run reached,
  if that is at least 60% of the kit. The alignment no longer pays for
  bands past the end of the trace. Without this, an evenly spaced kit
  (GeneFlo 1000) slid by six bands, and ILS 600 was bent onto it.
- **Dyes.** A LIZ kit is only tried in channel 5 of a five-dye instrument.
  Between identical tables, the dye decides.
- **Weak plates.** When the leading answer has fewer than 6 clean test
  wells, detection reads the rest of the plate before deciding. This also
  tells the ladder's channel from its bleed on weak plates.
- **One engine.** A run's *ladder profile* is worked out once from all its
  wells: kit, channel, band template and band corrections
  (`find_run_ladder`, `RunLadder`). It is cached in
  `~/.cache/limoncello-scorer/ladders/`. The GUI's sizing now goes through
  the same `size_files` as `scorer.py size`. Its dialog offers "Automatic"
  for the kit and for the channel, and reports each run's profile.
- **All kits for all users.** "Automatic" tries every bundled kit and every
  ladder in the user's own library. The MegaBACE-only list survives as
  `MEGABACE_KITS`.

**The real runs.** This is the 160 runs that sized, compared with the
earlier engine (`tools/fragment_sizing_qc/compare_runs.py`, output in
`v8_wells.csv`):

| Measure | Result |
|---|---|
| Runs with the same kit, channel and clean wells | 147 |
| Runs that changed | 13 |
| Clean cell ID wells | 4,229 → **4,330** (486 of them rescued) |
| Leave-one-out sizing error, median | 0.30 bp |
| Leave-one-out sizing error, 90th percentile | 0.65 bp |
| Wells outside cell ID runs passed with a named ladder | **0** |
| Runs with band corrections | 54 |

The error was 0.61 and 0.95 bp before the band corrections.

ET550-R is found in 80 runs, 3 of them in channel 3. 76 runs report no size
standard.

What changed, run by run:

| Run | What happened |
|---|---|
| 220213 buffer test | ILS 600 with 1 clean well → ET550-R with 59 |
| Cell_id_test_av_ILS600 | ILS 500 → **ILS 600** (9 clean wells), as its name says |
| 050213 | 0 → 43 clean wells |
| 070411, 23012012, 151112 Run01, 220413_CWOT_PCR | → none: at most 2 clean wells on the whole plate |
| 251012 Run01, 280411, 060912_GFØ | Same kit; about 5 fewer clean wells each, because fits are now stricter |
| 21122011 | ILS 600 "kit uncertain", 18 wells; an earlier pass said ET550-R in channel 3 |
| 050313 | ILS 500 vs ILS 600 vs ET550-R; still unresolved |

21122011 and 050313 are weak plates where kits that share lengths fit about
equally. Both say so in their notes.

**Known weakness.** 170611cellid is a short run, about 3,970 scans, so the
ladder reaches only about 375 bp. ET550-R fits some of its wells exactly,
but on others its alignment fails, and ILS 500 fits instead. The run is
named ILS 500 and is most likely ET550-R. Short runs on kits that share
lengths remain the hardest case.

## Polymer test runs: ET900-R behind a primer front (engine version 10, 2026-12-04)

Thirteen polymer test runs (`Polymer test/` on the NVMe disk, Nov 2026,
plus `031226_Test_polymerRun02` on the Kingston stick) carry an ET900-R in
channel 1 of H01 and H12 only. Before this change, version 9 recognised a
ladder in none of them. There were five causes:

| Cause | Fix |
|---|---|
| The primer/dye front reaches 10 000–66 000 and the bands 150–1 000. The ladder peak thresholds are fractions of the tallest peak, so the bands fell below them. | `detect_peaks(front_guard=True)` on ladder channels. When the tallest peak is more than 10× the 10th tallest, the thresholds scale from 10× that peak. `ladder_candidates` also drops peaks over 4× a typical band. |
| A quadratic cannot follow 60–900 bp on this polymer. The right assignment scattered 7.7 bp about it, so a one-band-shifted one won. | The global curve in the aligner is a cubic once it has 12 or more anchors (`CUBIC_MIN_ANCHORS`). On 26/11 H01 the error went from 2.3 bp with 36 anchors to 0.7 bp with all 37. |
| Peaks skipped inside the matched span cost nothing. "Past the end of the run" also excused any number of bands, so an alignment matching every other band, or cramming the kit onto the last few peaks, scored best. | Each skipped band-height peak inside the span costs ½ band. The run-stopped-early excuse no longer applies when under 60 % of the kit is reached (the same `MIN_KIT_REACHED` that `ladder_fit_ok` uses). |
| The aligner only seeds its band-by-band walk at the two ends. Both ends are spoilt here: a front over 60–125 bp, and missed or merged bands at the long end. | Landmark seeds start the walk anywhere four peaks repeat the kit's uneven steps (ET900-R 300/310, 600/610). The walk also steps over one missing band (`EXTEND_REACH`). |
| A test plate has the ladder in two wells, and detection asked for 3 clean wells. | A fit of 30+ bands, tight (≤ 0.10 band spacing) and with ≤ 10 % unexplained peaks names the kit from one well. If another kit fits nearly as well there, the run is "kit uncertain" with that rival named. Detection also tries the selected wells first. |

The kit choice also changed: a kit clean in under 75 % of the wells of the
best-explaining kit drops out before the most-bands tie-break. Without this,
ET900-R read a Geneflo 1000 train as 75–600 bp, with 310 and 610 missing,
in half the wells, and won on band count.

### Results

**Kit automatic.**
- ET900-R found: Run03, Run09, 26/11 #1_8 Run08 and 03/12 Run02.
- "Kit uncertain": Run07 (ET900-R) and Run08 (Beckman 600, rival named).
- No kit claimed: the other 7, whose ladders are damaged by the front.
- No run gets a wrong kit silently.

**ET900-R named in the settings.** All 13 runs size in channel 1.
- 0.7–1.9 bp: both wells of Run03, 04, 05, 08, 09 and 11, 26/11 H01, and 03/12 H01 (36 bands, 0.87 bp).
- Poor and flagged by the well's "poor ladder fit" warning: Run06, 19/11 Run01 and 24/11 (6–13 bp), and Run07 H01 and 26/11 H12 (16–18 bp).
- 03/12 H12 has no ladder.

The new 03/12 polymer gives the cleanest ladder of the set. Every band from
60 to 875 bp is resolved, and 300/310 and 600/610 are separated.

**Benchmark.** `benchmark_detection.py`, 3 plates per kit: every kit right
on all plates, and no ladder claimed on the no-ladder plates. One Geneflo
1000 plate is "kit uncertain" (rivals ET900-R, MapMarker 1000) and is still
named correctly. Plates take 1.5–2× as long (landmark seeds). A plate whose
ladder sits in two wells is searched to the end, about 5 minutes for 96
wells.

**GUI.** Ladder bands are labelled with their length in bold 7.5 pt. A band
the curve through the others puts more than 1.5 bp off is orange
(`LADDER_FLAG_BP`), and a band left out of the curve is grey.

## Open points

- **Polymer runs with a damaged short end.** In Run05, 06, 10 and 11, and
  the 19/11 and 24/11 runs, the front distorts 60–150 bp. Plate-template
  rescue cannot help with only two ladder wells.

- **Lot-level confirmation.** Lab records of when the ET550-R lot changed in
  2012 would confirm the cause.
- **Real data from other kits.** Every non-ET550-R result above is
  synthetic. LIZ, Beckman and MapMarker runs from other labs would test the
  engine on real ladders.
- **170611cellid** (see *Known weakness* above).
