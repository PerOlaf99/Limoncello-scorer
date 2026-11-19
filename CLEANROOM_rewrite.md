# Clean-room provenance log: Cimarron 3.12 clone, rewrite (signal + calling chain)

Modules: `cimarron_basecaller/cimarron_signal.py`, `cimarron_basecaller/cimarron_calling.py`,
`cimarron_basecaller/cimarron_clone.py` (entry points `call`, `call_rsd`);
tests `tests/test_cimarron_signal.py`, `tests/test_cimarron_calling.py`,
`tests/test_cimarron_clone.py`. Phase 1 (span heuristics, empty-capillary rule)
is logged in `CLEANROOM.md`.

The implementer of this rewrite never saw the patent EP0944739A1 or any
source code printed in it. Everything here was written from two functional
specifications (prose, tables, maths) and from black-box measurements of
Cimarron's outputs.

## Sources consulted

| Source | Use |
|---|---|
| `cleanroom/specs/SPEC_signal.md` | Design of the signal stage (span, baseline, separation table and run estimate, cepstral deconvolution, block delays, flattening). |
| `cleanroom/specs/SPEC_calling.md` | Design of the calling stage (windows, band detection, expected curves, fuzzy omission, gap splitter, N rule, qualities, stitching with fallback, end rule, good-sequence limits). |
| `cleanroom/data/m13/{rsd,esd}` | Raw traces and Cimarron 3.12 results. Development on the 48 EVEN-column wells only; the 48 odd wells were evaluated once at the end. |
| `cleanroom/data/mb4000/{rsd,esd}` | Final look only (different instrument, GRYPHON2); no tuning. |
| `cleanroom/tools/esd_read.py`, `evaluate.py`, `e2e.py`, `oracle.py` | Read only; `esd_read.py` copied to the scratch folder, `e2e.py` adapted there to call `cimarron_clone.call_rsd`. |
| This repository (`main`) and the phase-1 branch `worktree-agent-a77afb0535a44d93c` (merged) | `rsd_io.read_rsd`; phase-1 empty-capillary rule `has_signal`; the clone's interface. |
| General literature | Homomorphic (cepstral) deconvolution and liftering; Mamdani-style fuzzy inference with centroid defuzzification; least-squares polynomial fits. |
| Session 2 (2026-11-19, PC "per"): `/run/media/per/NVMe Disk/limoncello-data/cimarron_cleanroom/data/{m13,mb4000}/{rsd,esd}` | Clean copies of the same plates; the only data used in session 2. m13 EVEN columns only (odd wells never scored or opened for development); mb4000 not used. |
| Session 2: `.../cimarron_cleanroom/work_rewrite2/` (outside git) | Rebuilt tools, written from the bytes of the .esd files and this log only (the original `esd_read.py`/`evaluate.py`/`e2e.py` are not on this PC): `esd_read.py` (.esd tag reader), `score.py` (alignment scorer), `e2e.py` (end-to-end runner, modes e2e / cspan / own), plus diagnostic scripts listed below. |
| Session 2: general literature | Needleman-Wunsch global alignment; cross-spectral coherence; percentile (rank) filters as robust floor estimates. |

Not consulted: the patent in any form, the branches/worktrees named as
forbidden, `cleanroom/work_signal/`, `cleanroom/work_calling/`, any other
scratchpad folder, any binary, disassembly or decompilation. No forbidden
material was encountered. (One development command that would have read the
odd wells' quality values was blocked before it ran; it was rerun on even
wells only.)

Scratch scripts (not part of the repo) live in `cleanroom/work_rewrite/`:
`common.py`, `sig_eval.py`, `flat_test*.py`, `call_eval.py`, `cache.py`,
`classify.py`, `feat_cmp.py`, `sp_bias.py`, `spec_ratio.py`, `xtalk.py`,
`delay_pred.py`, `e2e.py`.

Session 2 (2026-11-19) followed the same rules: no patent, no forbidden
branch/worktree or folder (`/home/per/CE/`, the Windows/SIDS drives,
`/home/per/Dokumenter/`) was opened; from `main` only `rsd_io.read_rsd` was
used; development on m13 even wells only. No forbidden material was
encountered. Note for the operator: `CLEANROOM.md` (phase 1, merged here)
records that phase 1 read a web summary of patent EP0944739A1; session 2 did
not use the ideas listed there (mobility-shift search, zones, spline
up-sampling) for any change. Session-2 scratch scripts (in
`work_rewrite2/`): `esd_read.py`, `score.py`, `e2e.py`, `exp.py` (variant
runner), `simtest.py` (shape fidelity), `sigcache.py`, `sigvariant.py`,
`oracle.py`, `hybrid.py`, `sens.py`, `stages.py`, `xfer.py`, `widths.py`,
`dips.py`, `offsets.py`, `xtalk.py`, `xprofile.py`, `profile.py`,
`jitter.py`, `gainvar.py`, `gainplot.py`, `feats.py`, `mism.py`,
`locallag.py`, `absdelay.py`, `bestW.py`, `wfine.py`, plot helpers.

### Session 2: rebuilt scorer and its calibration
- .esd layout (read from the bytes): file start .. first tag = `END-START TRACE PROCESSING` records of int32 Current + 4 float32 (instrument channel order); then tag records `0x05 <len> KEY\0` + value, value type byte = element type in the high nibble (0x0 string, 0x9 float32, 0xB int32) and width of the byte-length field in the low nibble (1 or 2 bytes); `SEQUENCE`, `PEAK POSITIONS`, `QUALITY SCORES`, `START/END GOOD SEQUENCE`, `START/END TRACE PROCESSING`, `CHANNELn/BASE` used.
- Scorer: global Needleman-Wunsch over letters, match +1, mismatch -1, linear gap -2, N a letter like the others, positions not used in the alignment. agreement = identical pairs / Cimarron's base count; extra = our bases opposite a gap / Cimarron's count; pos<=1 = identical pairs within 1 scan / identical pairs. Error table: missing = Cimarron bases not reproduced (gap or mismatch), extra, mismatch; read fraction = Cimarron base index / count.
- Calibration (branch code unchanged): end to end m13 even 0.9529 / 0.0298 / 0.531 (log: 0.9530 / 0.0312 / 0.533); calling on Cimarron's own trace 0.9829 / 0.0148 / 0.982 (log: 0.9824 / 0.0150 / 0.982). Gap -1 instead gives 0.9568 / 0.0337 (e2e) and 0.9836 / 0.0155 (own); mismatch 0 or gap -3 move the other way; a position-constrained alignment (|dpos| <= 2..8) gives 0.75..0.95. The log's category totals (missing 1968 = n - same, extra 1307, mismatch 1076; our total length 42309 = same + mismatch + extra) confirm the definitions; the remaining 0.0014 in extra is the alignment's tie-breaking (not recoverable without the original tool). All session-2 numbers use this scorer.

## Design decisions (one line each: source or measurement)

### Signal stage (`cimarron_signal.py`)
- Frame: output row i = raw row start_tp - 1 + i, end_tp - start_tp rows — SPEC_signal §1.
- Span (start/end rules) — SPEC_signal §2 (same onset rule as phase 1).
- Baseline: moving mean 101 of moving min 101, span only, edges repeated — SPEC_signal §3.
- **Session 2 deviation: the floor is the moving 10th percentile (101) instead of the moving minimum** (`BASELINE_PERCENTILE`). Measured on m13 even, Cimarron's span: shape fidelity to the stored trace (per 200-row window and channel with a peak > 0.3, max over lags +-8 of the correlation, mean) read 0.1-0.3 / 0.3-0.5 / 0.5-0.7 / 0.9-1.0: min 0.982 / 0.984 / 0.987 / 0.942; p5 0.987 / 0.992 / 0.992 / 0.947; p10 0.987 / 0.992 / 0.992 / 0.948; p20 0.987 / 0.991 / 0.991 / 0.947; p30 0.985 / 0.989 / 0.989 / 0.945. End to end (own span) min 0.9529 / 0.0298; p1 0.9541 / 0.0268; p2 0.9550 / 0.0290; p3 0.9540 / 0.0262; p5 0.9540 / 0.0285; p8 0.9538 / 0.0287; p10 0.9537 / 0.0273; p20 0.9523 / 0.0293 (p10 chosen by fidelity; the e2e differences between p1..p10 are at the noise level). Cimarron's span: 0.9553 / 0.0323 -> 0.9562 / 0.0285. Pre-smoothing before the minimum (Gaussian 1/2/4) was worse (0.9502 / 0.0281, 0.9492 / 0.0320, 0.9492 / 0.0311).
- Separation applied as M @ x (rows = outputs); PLAYER1 table — SPEC_signal §4.
- **Deviation: the separation matrix is estimated from the run for known instruments too** (table only as seed; `ESTIMATE_KNOWN`). Measured end to end, m13 even, Cimarron's span: run estimate 0.9403 / extra 0.0199 vs PLAYER1 table 0.9314 / 0.0226 vs each well's own Cimarron matrix (read from its .esd) 0.9338 / 0.0213; read-middle errors drop from ~250 to ~30.
- Per-segment estimation of the matrix: tried, worse at the read end (0.927); not used.
- Deconvolution: 2048-row segments, step 1900, end-aligned last one, ownership by overlap midpoints, cepstral lifter 12..22, Gaussian low-pass with width W — SPEC_signal §5.2-5.3.
- W = 1210.8 / spacing, clipped to [40, 400] — SPEC_signal §5.4.
- **Deviation: the spacing-estimation pass uses W = 170 instead of 135.** Measured: with 135 the band-count spacing is 7 % / -3 % / 5 % / 23 % too long in segments 0 / 1 / 2 / last (merged bands late in the read), so the last segment is too blurred; with 170 the bias is +2 % / -5 % / -3 % / +6 %. End to end (Cimarron's span) 0.9421 / 0.0182 -> 0.9555 / 0.0336.
- Block delays and PLAYER1 delay table — SPEC_signal §6.
- Flattened output: lambda = Gaussian(100) of the 15-row running max of the envelope, 0.60 * internal / lambda, channel gains/offsets, clip — SPEC_signal §7.
- **Session 2 deviation: PLAYER1 A offset 0.1127 -> 0.0127.** Measured (with the percentile baseline): exact-zero share of the flattened channels T G C A, Cimarron's stored trace 0.258 / 0.312 / 0.357 / 0.225, ours 0.000 / 0.511 / 0.000 / 0.688 (T and C never reach zero because the negative offsets act after the inner clip; the offsets that would match Cimarron's zero shares are -0.038 / -0.001 / -0.043 / -0.066). End to end (own span), A offset lowered by 0.06 / 0.08 / 0.10 / 0.12 / 0.14: 0.9563 / 0.0270, 0.9576 / 0.0280, 0.9572 / 0.0256, 0.9573 / 0.0281, 0.9563 / 0.0281 (the first, second, fourth and fifth with the inner clip moved after the offsets, which alone is flat: 0.9540 / 0.0291); before 0.9537 / 0.0273. Moving T/C (+-0.02) or G (+-0.02) on top: flat (0.9565..0.9575). The same A change with the minimum baseline (session 1 state, Cimarron's span) was not helpful (0.9552 / 0.0373 vs 0.9553 / 0.0323): the two changes go together. Matching all four zero shares (-0.038 / -0.001 / -0.043 / -0.066): 0.9542 / 0.0264.
- Outputs `internal`, `trace` (flattened), `divisor` (lambda), `gain`, `offset`, `separated`, `estimated` — SPEC_signal §8 / task.
- `unflatten` inverts `flatten` exactly where neither clip was active (test found the negative-offset case: a clipped inner value still gives flattened = -offset > 0).
- Footer metadata and dye order parsed from the .rsd footer's tag records (same tag layout as the .esd, observed in the files).

### Settling the flattening model (the two specs disagree)
Target: Cimarron's stored trace in the .esd. Measurements on m13 even, with our
internal trace and Cimarron's span:
- Per-peak amplitude: log(stored peak / our internal peak, local max within +-4 rows), de-meaned per well, regressed on log divisor. 257-tap box mean of the envelope (zero outside the trace, /129): residual variance 0.0441, free slope -1.08 (-1.00 in the read middle). Smoothed running maximum: 0.0478, slope -0.93 (-0.81 middle). Box with repeated edges: 0.0490. -> Cimarron's flattening divisor is the calling spec's 257-tap box mean of the envelope.
- Stored-envelope invariants: CV of the 257-scan mean 0.026 vs CV of the smoothed running max 0.036 (box mean is the flatter, i.e. normalised, quantity).
- The fixed-iteration inversion (SPEC_calling §3.3) is stable on Cimarron's trace but localises on our running-max flattened trace (inverted envelope 6x the mean in one region; agreement 0.58): only a trace whose 257-scan envelope mean is constant inverts sensibly — again the box model.
- Whole-trace correlation with the stored trace, per-channel gain/offset fitted: running max 0.801, box 257 0.783 (box 129: 0.793). With our imperfect internal trace the running max reproduces the stored trace better, because the box mean depends on our (too broad) peak shapes.
- Decision: the model of what Cimarron does is the 257-tap box mean (documented); the emitted `flattened` trace keeps SPEC_signal §7's running-max divisor because it matches the stored trace better (acceptance metric), and the calling stage is fed the unflattened trace, so no estimate of the flattening is needed in the chain.

### Integration
- **The caller is fed `caller_trace` = flattened * lambda / 0.60**: the exact inverse of the lambda division, keeping the channel gains, the offsets that suppress small cross-talk bumps (A offset 0.11) and the clipping. Measured: internal (clipped) 0.9403 / 0.0199, caller_trace 0.9421 / 0.0182; our flattened trace through the §3.3 inversion 0.58. Cross-talk at band peaks (other/dominant channel) in our internal trace is 2-4x Cimarron's in the G and A channels; Cimarron's stored trace has those bumps suppressed and the calling rules were fitted on it.
- Amplitude trend is not critical: internal / box-flattened-then-inverted / oracle trend from the stored trace all within 0.930-0.932.
- Scale: the caller multiplies its input by 0.5 / mean envelope — SPEC_calling §2.

### Calling stage (`cimarron_calling.py`)
- All rules, breakpoints and constants as SPEC_calling §4-15; fuzzy centroids on a fine grid (trapezoid rule).
- **Spec inconsistency: quality centroid domain.** §13.3 says "centroid ... over the domain 0...1" but gives rule 9 alone = 99.0 and rule 8 alone = 87.167, which are the centroids of the untruncated triangles; with the domain 0..1 rule 9 alone gives 95.8. Using the triangles' full extent (-0.1..1.105): exact-quality agreement on Cimarron's own trace 0.043 -> 0.782 (spec: 0.789).
- Band rebuild ("make touching"): ties move the left band's right boundary; width = r - l (raw list) and r - l + 1 after a rebuild — §7.
- Gap splitter for the first pair: r_prevgap uses the first band's (median) gap as 0 — §11.1 ambiguity, read as "0 for the first band".
- GC richness uses the up-to-5 bands before band j and their left gaps — §11.1 ambiguity.
- An inserted band that lands on an existing peak position is dropped; positions are forced strictly increasing after stitching (needed for the interface).
- Stitching with the no-match fallback — §4.2 (required); never discards the rest of the read.
- On Cimarron's own trace (flattened=True): m13 even agreement 0.9824 / extra 0.0150 / pos<=1 0.982 / quality exact 0.782 — the spec's §16 reference (0.9823 / 0.0149 / 0.982 / 0.789) is reproduced. Good-sequence limits from Cimarron's qualities: 47/48 even wells exact.

### Clone (`cimarron_clone.py`)
- `call(trace, base_order)` keeps the evaluator interface; the columns are put into the PLAYER1 dye order (TGCA) and processed without metadata (separation is estimated anyway, PLAYER1 delays/gains as dye-chemistry default — SPEC_signal §9).
- N is returned as "N" (Cimarron's sequence contains N); the phase-1 test that forbade letters outside base_order was relaxed accordingly, and the phase-1 test pinning the old GOLDEN-based internals was removed with those internals.
- Empty capillaries return no calls — phase 1 (`CLEANROOM.md`).
- `call_rsd(path)` reads the .rsd, its machine id and channel order.

### Tried and not adopted (m13 even, end to end)
- Larger W constant everywhere (1390/1600/1900) or only in the last segment, W from Cimarron's true spacing (oracle), segment-0/1 widths pinned to 142/112, re-estimating the spacing for more passes, Gaussian pre-smoothing before deconvolution: all move along one trade-off line (agreement - extra ~ 0.92): sharper = fewer merged bands but more artefact peaks/inserts. Mechanism seen: a calling window spanning a sharp and a blurred signal segment fits one expected width, so the blurred bands look "wide" and get split.
- Calling parameters on our trace (omission tiny thresholds, sub-gap offset 0.5/0.7): flat (+-0.001).
- Oracle per-block per-channel delays from Cimarron's trace: agreement +0.005 (relative part) and pos<=1 0.53 -> 0.95 (common part); oracle per-block channel gains: +0.002. So the remaining agreement gap is trace shape late in the read, and the position gap is the per-well common delay.

### Session 2: tried and not adopted (m13 even; "old" = session-1 constants, "cspan" = Cimarron's span, otherwise our own span with the adopted changes)
- Separation estimate from all / 75 % / 50 % (purest) of each colour cluster: 0.9555 / 0.0317, 0.9555 / 0.0314, 0.9553 / 0.0320 (cspan, old); PLAYER1 table instead of the estimate: 0.9545 / 0.0298 (cspan, old), 0.9568 / 0.0269 (current); shape fidelity unchanged. Flat.
- One cepstral normalisation shared by the four channels (mean log magnitude / log mean power / log max power): 0.9309 / 0.0327, 0.9297 / 0.0304, 0.9296 / 0.0297 (cspan, old; mostly letter errors). Cimarron normalises per channel.
- Baseline removed after deconvolution instead (moving min 101 / 201, 20th percentile): 0.9211 / 0.0426, 0.9132 / 0.0422, 0.9457 / 0.0381 (cspan, old).
- Lifter bands 8-18 / 16-26 / 12-12 / 6-22: 0.9546 / 0.0310, 0.9528 / 0.0290, 0.9541 / 0.0313, 0.9543 / 0.0317 (old); fidelity unchanged (10-20, 14-24, 12-17, 12-27 within 0.0003). Keeping 10 / 20 / 30 % of the spectral envelope (partial lifter): 0.9448 / 0.0180, 0.9324 / 0.0105, 0.9162 / 0.0070; with W x1.1 / x1.25 to compensate: 0.9523 / 0.0271, 0.9531 / 0.0317 (old). All on the trade-off line.
- Minimum-baseline windows 51 / 201: 0.9519 / 0.0319, 0.9519 / 0.0290 (old). Percentile-baseline windows 61 / 151 / 201 / (101 then mean 201): fidelity within +-0.002 of 101.
- First-pass width 135 (spec) / 150: 0.9396 / 0.0148, 0.9449 / 0.0194 (old); with the percentile baseline 155 / 185: 0.9480 / 0.0202, 0.9567 / 0.0355. On the line.
- Last segment on the 1900 grid (padded) instead of end-aligned: 0.9553 / 0.0405 (cspan, old), fidelity at the read end 0.942 -> 0.932.
- Low-pass width varying linearly along the read between segment centres (outputs at neighbouring widths interpolated per row): 0.9521 / 0.0274 (old), 0.9562 / 0.0244 (current); with linear extrapolation past the last centre 0.9551 / 0.0343 (old). On the line.
- Per-segment width factors that maximise shape fidelity, per well (oracle): 0.9504 / 0.0231 (cspan, old); as a fixed schedule 1.03 / 0.95 / 0.95 / 0.94: 0.9524 / 0.0200, 1 / 0.95 / 0.95 / 1: 0.9580 / 0.0280 (current). On the line: matching W more closely does not help the calls.
- Extending the end segments (reflect / zeros / repeat, 256 rows) before the FFT: fidelity flat or worse at both ends.
- Short-window (21 / 31 / 41) baseline blended in over the last 300-500 rows (the end-of-run blob): fidelity 0.7-0.9 +0.003, last 3 % worse; e2e 0.9521 / 0.0280, 0.9510 / 0.0287 (vs 0.9537 / 0.0273).
- Inner clip moved after the offsets (no positive T/C floor): 0.9528 / 0.0304 (old), 0.9540 / 0.0291 (with percentile baseline); with the A change 0.9571 / 0.0263 vs 0.9572 / 0.0256 without. Flat.
- Gate on the caller input (zero below 3 / 6 / 10 % of the local envelope): 0.9571 / 0.0264, 0.9576 / 0.0278, 0.9576 / 0.0276. Flat.
- Complex-cepstrum deconvolution (lifter applied to the unwrapped phase too): phase unwrapping on these spectra is unstable (0.6552 / 0.3646); not pursued.
- Criteria for per-block relative channel delays on our own trace (sum of squared envelope, minus pairwise overlap, envelope sum, dominance ratio; shifts -2..2): they reproduce Cimarron's per-block relative lags (G, C, A vs T) in 47-61 % / 47-66 % / 38-55 % of blocks, the fixed table in 67 / 68 / 54 %. Not usable.

### Session 2: diagnostics (oracles; not predictors)
- Shape fidelity metric (`simtest.py`): per 200-row window and channel with Cimarron peak > 0.3, max over lags +-8 of the correlation of our clipped internal trace with the stored trace, mean by read region. Sensitive to the baseline and to W (+-4 %), insensitive to the lifter and separation.
- Cimarron's stored trace times our flattening divisor through our caller: 0.9837 / 0.0187 — the caller and scaling are fine.
- Per-block least-squares oracles fitting our trace to Cimarron's (1024 / 256 / 512 rows): colour map 0.9634 / 0.9637 / 0.9649, per-channel FIR 0.9564, FIR on all channels 0.9668 (cspan, old): the difference is not a local linear filter or mix.
- Calling sensitivity on Cimarron's own trace: one channel shifted 1 row (T / A) 0.9765 / 0.9725; A x0.8 0.9773; Gaussian blur 0.7 0.9700 / 0.0106; sharpening 0.9833 / 0.0264; noise 2 % of the envelope 0.9815. Each small trace difference costs 0.5-1 %.
- Hybrids (current code, Cimarron's span; ours lag-aligned and gain-matched per delay block): ours 0.9621 / 0.0273; Cimarron's trace with our values below 15 % of the local envelope 0.9808 / 0.0265; our values above 15 % with Cimarron's small values 0.9644 / 0.0276; one channel of ours at a time T / G / C / A 0.9755 / 0.9780 / 0.9741 / 0.9741. So the agreement gap lives in the peaks (all four channels about equally), the extra gap in the low-level structure.
- Relative-delay oracle (current code, cspan): 0.9602 / 0.0301 -> 0.9658 / 0.0337.
- Late mismatches are mostly indel misalignments: in 440 of 650 the Cimarron letter is the letter of one of our neighbours. Extras are not from the gap splitter (123 inserted extras vs 104 on Cimarron's trace); in the read middle 134 / 193 extras sit as a shoulder or ripple on a same-letter neighbour (e.g. the GG at ~4500 in many wells: a ripple on a flat top in our trace, one smooth top in Cimarron's).
- Common delay (step 2): Cimarron's absolute delays = the PLAYER1 relative table + a per-well common D (relative to the table -4..+8 rows; per-channel medians equal within a well; roughly constant from block 1 on, drifting by 1-2; blocks 0-2 lie closer to 0, like an accumulating per-block estimate). Spearman of D with START TRACE / SEQUENCE -0.34 / -0.38, our onset -0.24, spacing -0.04, W0 / W1 +0.16 / -0.16, mean electrophoresis current -0.44, pre-run levels |rho| <= 0.15, amplitude -0.07. No predictor found.
- Start (step 3): where Cimarron's START is not 2001, it is our z>8/20 onset + 8..10 (we use onset - 9); 23/48 even wells have START = 2001 and no onset threshold separates them (a z>4/5 crossing before 2001 explains 14 of 23, with 7 counterexamples). Oracle potential with the old constants: Cimarron's start alone 0.9542 / 0.0306, Cimarron's end alone 0.9556 / 0.0253 (vs 0.9537 / 0.0273). The end has three modes (blob peak + 33, blob peak - 96, n - 248 or ~9200) that the signal level before the blob does not separate.

## Results

| | m13 even (development) | m13 odd (held out, evaluated once) | mb4000 (look only) |
|---|---|---|---|
| End to end (raw .rsd -> clone), agreement / extra / pos<=1 | 0.9530 / 0.0312 / 0.533 | 0.9466 / 0.0337 / 0.549 | 0.7440 / 0.9173 / 0.292 |
| Calling on Cimarron's own trace (§3.3 inversion), agreement / extra / pos<=1 / quality exact | 0.9824 / 0.0150 / 0.982 / 0.782 | 0.9825 / 0.0185 / 0.979 / 0.768 | — |
| Signal: corr with the stored trace, Cimarron's span, T G C A, not aligned | 0.801 0.816 0.796 0.782 | 0.814 0.824 0.800 0.779 | — |
| same, best whole-trace lag within +-5 | 0.923 0.940 0.919 0.904 | 0.931 0.946 0.924 0.909 | — |
| **Session 2** (rebuilt scorer, see above): session-1 code re-scored, end to end | 0.9529 / 0.0298 / 0.531 | not evaluated | 0.9359 / 0.7275 / 0.219 (even columns, 186 wells with both files) |
| Session 2: + percentile baseline | 0.9537 / 0.0273 / 0.533 | not evaluated | — |
| Session 2: + A offset 0.0127 (current) | 0.9572 / 0.0256 / 0.534 | not evaluated | 0.9373 / 0.7165 / 0.218 (same wells; look only, not tuned) |
| Session 2 current, Cimarron's span | 0.9602 / 0.0301 / 0.537 | — | — |
| Session 2: calling on Cimarron's own trace (unchanged code) | 0.9829 / 0.0148 / 0.982 | — | — |
| Session 2 current: signal corr, Cimarron's span, not aligned / best lag +-5 (T G C A) | 0.808 0.818 0.808 0.803 / 0.930 0.943 0.932 0.928 (session-1 code: 0.801 0.816 0.796 0.782 / 0.926 0.943 0.923 0.909) | — | — |

Session 2 errors, m13 even, current code (missing / extra / mismatch; missing
includes mismatches): first 10 %: 229 / 169 / 75; 10-70 %: 79 / 191 / 27;
last 30 %: 1484 / 713 / 825 (session-1 code with the same scorer: 231 / 208 / 99;
92 / 283 / 38; 1650 / 759 / 1001).

(With SPEC_signal's exact configuration the signal correlations reproduced the spec's 0.806 0.822 0.806 0.790 / 0.924 0.939 0.924 0.904; the two deviations above trade ~0.005 correlation for +0.014 calling agreement.)

Remaining errors, m13 even, by read fraction (missing / extra / mismatch):
first 10 %: 238 / 211 / 104; 10-70 %: 22 / 203 / 12; last 30 %: 1708 / 893 / 960
(N where Cimarron calls a base 212, the reverse 138). The last 30 % — spacing
falls to ~6 scans and our trace stays less resolved than Cimarron's — holds
~75 % of all errors, spread evenly over the last ~800 scans (not an end-blob
edge effect). Odd: the start is worse (missing 482 in the first 10 %), as the
start rule is (median start error 104 vs 38 scans on even, as in SPEC_signal §2).

mb4000 is another instrument (GRYPHON2): the run-estimated separation and
PLAYER1 delays/gains are used; Cimarron decimates many of its broad-peak
wells (phase 1), which this clone does not emulate, so it calls 2-4 bases per
Cimarron base there (extra 0.92).
