# Cimarron-like base caller: handoff (2026-11-19, session 2)

A pure-Python caller that reproduces Cimarron 3.12's base calls from raw
MegaBACE `.rsd` traces, so Limoncello can offer "Cimarron-like" calls without
Wine or the vendor DLL. The work is on branch `cimarron-work` (local, branched
from `origin/cimarron-clean-rewrite`; not pushed, **not merged into main**).

## Clean-room rules (keep them)
- **Black box only.** The targets are the DLL's outputs (`.esd`) on the operator's own plates.
- **Never open, read or port:**
  - `/home/per/CE/`, `/run/media/per/78B0C7DE1FA7081C/`, `/run/media/per/Windows/`, `/run/media/per/SIDS/`, `/home/per/Dokumenter/` (decompile, a port of it, patent-derived code);
  - the Ghidra decompile, `DLL_FUNCTION_MAP.md`, `CIMARRON_MASTER.md`, CE's `cimarrontv.py`;
  - the source printed in patent EP0944739A1 (do not read the patent at all).
- **Never check out or read** the phase-2 branches `worktree-agent-af94c3e4a66233f34` (signal) and `worktree-agent-abe6c3d36f0335285` (calling); only `cimarron-clean-rewrite`, `cimarron-work` and `main`.
- From `main` use only file readers (`rsd_io.read_rsd`).
- Hold-out: develop on the 48 **even**-column m13 wells only. The odd wells have not been scored in session 2; the operator decides when to run the one-time held-out evaluation. MB4000: look only.
- `CLEANROOM_rewrite.md` is the provenance log; append every decision and every rejected idea with its numbers. Note: `CLEANROOM.md` (phase 1) records that phase 1 read a web summary of the patent; session 2 did not use those ideas.

## Code
- `cimarron_basecaller/cimarron_signal.py`: raw trace → processed trace (span, baseline, separation estimated from the run, cepstral deconvolution, block delays, flattening).
- `cimarron_basecaller/cimarron_calling.py`: processed trace → sequence, positions, qualities, good-sequence limits.
- `cimarron_basecaller/cimarron_clone.py`: entry points `call(...)` and `call_rsd(path)`.
- Tests: `tests/test_cimarron_{signal,calling,clone}.py` (set `CIMARRON_CLEANROOM_DATA` to the data folder below to run the real-trace tests).

## Session 2 changes (m13 even, end to end, rebuilt scorer)
| Step | Agreement | Extra | Position ≤ 1 scan |
|---|---|---|---|
| Session-1 code (calibration) | 0.9529 | 0.0298 | 0.531 |
| Baseline floor = moving 10th percentile instead of moving minimum | 0.9537 | 0.0273 | 0.533 |
| PLAYER1 A flattening offset 0.1127 → 0.0127 (current) | **0.9572** | **0.0256** | 0.534 |
| Current code with Cimarron's span (oracle) | 0.9602 | 0.0301 | 0.537 |
| Calling on Cimarron's own trace (ceiling of the calling stage) | 0.9829 | 0.0148 | 0.982 |

The rebuilt scorer reproduces the session-1 log within 0.0014 (log: 0.9530 / 0.0312 / 0.533 and 0.9824 / 0.0150 / 0.982). MB4000 even columns (look only, not tuned): 0.9359 / 0.7275 → 0.9373 / 0.7165.

## What session 2 learned
- A **shape-fidelity metric** against Cimarron's stored trace (`simtest.py`) is a sensitive, low-noise guide for signal-stage changes: it found the baseline bias (read middle 0.984 → 0.992) and pins W to ±4 %.
- Matching W more closely (per segment, even per-well oracle) does **not** help the calls; it stays on the agreement − extra ≈ 0.92–0.93 line. Smoothly varying W along the read, lifter changes, spectral-envelope retention, edge padding: all on the line.
- The calling stage is very sensitive: on Cimarron's own trace a 1-row shift of one channel costs 0.6–1 %, a Gaussian blur of 0.7 rows 1.3 %.
- Hybrid traces: our **peaks** (values above 15 % of the envelope; all four channels about equally) carry the agreement gap; our **low-level structure** (below 15 %) carries most of the extra gap.
- Late mismatches are mostly indel misalignments; extras are not gap-splitter inserts but real envelope maxima — in the read middle mostly shoulders/ripples on same-letter neighbours (e.g. the GG near scan 4500 in many wells).
- Per-well common delay: Cimarron's delays = PLAYER1 relative table + a per-well constant (−4..+8 rows vs the table), drifting by 1–2 rows over the first blocks. Nothing in the raw data predicted it (best |Spearman| 0.44, electrophoresis current).
- Start: half the even wells have START = 2001; the others are our onset + 8..10. Even Cimarron's exact start does not improve agreement; Cimarron's exact end would give +0.002.

## Next steps, in order
1. **Peak-level differences** (the agreement gap): find what makes neighbouring peak heights differ by ~16 % (log sd) between our trace and Cimarron's even where shapes correlate at 0.99 — about half of it is a smooth per-channel gain course along the read. Candidates: the per-channel cepstral normalisation per segment (segment content), the end-of-run blob inside the last segment (wells whose span contains the blob have lower late fidelity, 0.94–0.96 vs 0.97–0.98).
2. **Low-level structure** (the extra gap): ripples on flat tops of homopolymer peaks, cross-talk bumps (the C bump inside poly-A).
3. **Common delay**: the per-block drift pattern suggests an accumulating per-block estimate; a predictor would need that estimator.
4. **End rule** (+0.002 potential): three end modes not yet separable.
5. MB4000 (only after MB1000 ≥ 99 %), then GUI wiring after review.

## Data and tools on this PC (not in git)
- Data (the only data used): `/run/media/per/NVMe Disk/limoncello-data/cimarron_cleanroom/data/{m13,mb4000}/{rsd,esd}`.
- Session-2 tools and caches: `/run/media/per/NVMe Disk/limoncello-data/cimarron_cleanroom/work_rewrite2/`:
  - `esd_read.py` (.esd reader), `score.py` (alignment scorer), `e2e.py` (`--mode e2e|cspan|own`, `--plate`, `--wells`; refuses odd m13 wells; `ORIG=1` runs the session-1 constants);
  - `exp.py` (variant runner with monkeypatches), `simtest.py` (shape fidelity), `sigcache.py` / `sigvariant.py` (signal caches), `hybrid.py`, `sens.py`, `oracle.py`, plus the diagnostic scripts listed in `CLEANROOM_rewrite.md`.
- Session-1 tools/specs (`/home/tv/limoncello_work/cleanroom/` on the other PC) are not on this PC.
