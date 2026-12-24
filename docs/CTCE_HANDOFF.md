# CTCE handoff (2026-11-19, work PC)

## 2026-12-23 (home): manual, folders reopen at start, MeltScope simulated CE — where to pick up

Branch **`ctce-engine-optics`**, pushed (`5238606`, `b34a289`). Full suite:
687 passed, 63 skipped. Per's two OY rs1695 T9 CSVs are still untracked on
the home PC only.

### Done in Limoncello
- **Manual** (`user_manual.py`): new section **MeltScope (melting
  profiles)** — what it is (Per's Variant Melting Profile tool, repo
  Melt-with-MAMA), what it does, what Limoncello uses it for (Assay alleles
  → Predict, Melting… in the CTCE review), what to trust (order yes, spacing
  no; A↔T SNPs cannot be ordered), install and where it is looked for. Also
  added items that were missing: View ▸ Plate overlay (aligned on
  standard)…, Photo behind the empty view, Channels, the menu paths of Zoom
  forward / Full screen / Text size / Baseline correction, the four
  Dye-overlap correction choices, Help menu, Melting… and ⊕ Add… buttons.
  Every one of the 157 menu items is now in the manual (the rest are single
  values of submenus whose range is given).
- **Data folders reopen at start** (`restore_session`, `_save_session` in
  `sequence_analyzer.py`): folders, opened runs (✓), hidden files and the
  well on screen are saved in `library/prefs.json` ("session") on every
  change, so a crash or power cut loses nothing. Missing folders (disk not
  mounted) are named in the status line and kept for the next start; Clear
  folders forgets them; File ▸ Reopen last folders at start (on by default)
  turns it off; `--folder` wins. Only `main()` restores, so tests never
  touch the real session. Picked peaks are NOT autosaved (decided against
  for now). Tests: `tests/test_session_restore.py`.

### Flaky test
`tests/test_one_result_set.py::test_plate_map_docks_with_ctrl_p_and_shows_genotypes`
failed twice and passed once on the home PC (also on the old commit): the
simulated Ctrl+P seems to depend on window focus. Not a program bug as far
as seen; check Ctrl+P by hand once.

### MeltScope (see its own `docs/HANDOFF.md`)
- Home PC now has `~/MeltScope-MAMA` with a `.venv` (made with `venv
  --without-pip`, packages installed with the Limoncello venv's pip: the
  home PC lacks python3-venv). `tests/test_meltscope_link.py` and
  `tests/test_assay_alleles.py` pass against it.
- MeltScope commits are all pushed. The home PC has its own MeltScope
  deploy key (`~/.ssh/id_ed25519_meltscope`, alias `github-meltscope`), so
  it can push MeltScope; Limoncello keeps `id_ed25519_limoncello`.

### OY rs1695 T9 measured for MeltScope (read only, nothing changed)
- Peak shape and satellites of the T9 sample peaks went into MeltScope's
  simulated CE (see its handoff). Every peak, heteroduplexes too, has a
  Taq stutter / +A shoulder (~15 %, ~6 scans behind) and a far satellite
  (~13-15 %, ~20-23 scans behind).
- In the 42 het wells the main peaks give mass-action shares
  (0.24/0.26/0.25/0.25). Homozygotes: other homoduplex 1-3 %, hets ~1 % of
  the main peak.
- **Check:** library `frac` for the het wells is median 0.43, while the
  homoduplex heights give 0.50 (sqrt(H2)/(sqrt(H1)+sqrt(H2))). Maybe only a
  different definition of frac; worth a look.
- MeltScope on rs1695 with Per's primers predicts G/G, A/A, G·T, A·C
  (A/A = Homo2), as T9 shows.
- MeltScope's simulated CE run model is now fitted on BRAF 2005 and the
  T9 rs1695 times together (T9 het medians in scans: 2299.5 / 2391.5 /
  2587.5 / 2683; model within 0.16 min). Project file
  `~/rs1695_GSTP1_CTCE.json` on the home PC.

- MeltScope later on 12-23: three-allele simulated CE, the window now
  follows the pair drawn in the chart, single-strand peak symmetric; open
  question on BRAF V600E's A·A / T·T heteroduplexes (see MeltScope
  handoff); injection (normal/double) and a
  labelled-primer peak added (primer at 0.81 × T0, from the 2012 theory
  paper); run model refitted with the 2007 BRCA1 temperature series,
  checked on 24 fragments, and a cycling-range control (see MeltScope
  handoff). 12-24: mismatch values tested on the 2007 27-fragment data —
  kras-fit stays (MeltScope `docs/hetfit_2007/`); the archive refit is worse.
  Whole-domain melting measure tried: worse; a ±7–15-base window slightly
  better, not adopted. Simulated CE got a Heteroduplex gap × control
  (BRCA1 preset ×2.4: least stable heteroduplex leaves the main peak first,
  as measured) and peak labels that no longer cover peaks (MeltScope
  `e0f63f2`). The simulation now says it is an approximation, with the
  papers behind it (window, chart, manual).

### Disk clean-up on the home PC (2026-12-23, with Per's OK)
Deleted: `~/.local/lib/python3.12` (TensorFlow etc. for the old CNN
basecaller; Python 3.12 no longer installed), `~/.cache/pip`,
`~/electropherogram/wineprefix` (Wine for the Cimarron DLL comparison),
`~/limoncello_work/cleanroom` (basecaller re-implementation scratch).
Kept: `~/limoncello_work/ctce`, `ctce_flat_links`. 26 GB free after.

### Still open
Unchanged from 2026-12-22 below: the two decisions waiting for Per
(2001-02 mismatch refit as MeltScope default; V600E strand data), GUI step 3
(answer key ✓/✗, session undo), the wells to look at by hand (T6 A01/E06,
T4 E05, T10 D06, T8 D07, homs T4 B12, T8 C07/H06, T3 G01, `ai` on T1/T2),
MeltScope `dbsnp.resolve` hg19 allele and audit leftovers.


## 2026-12-22 (evening): heteroduplex model, MeltScope 0.4.1 — where to pick up

Nothing changed in Limoncello this round (branch `ctce-engine-optics` is
pushed and clean apart from Per's local CSVs). The work was in MeltScope
(github PerOlaf99/Melt-with-MAMA, `main`, commits `a65fe41`, `e6eb8d1`) and in
the heteroduplex study; its own handoff is `docs/HANDOFF.md` in that repo.

- **MeltScope 0.4.1:** Heteroduplexes tick box (1-2 pairs), optional
  SantaLucia NN mismatch values, 3' clamp now attached as PCR makes it
  (reverse complement; Tm of 3'-clamped fragments shift slightly — the
  `varmelt.peaks` output Limoncello reads did not change for 5' clamps, and
  rs1695 still gives G/G, A/A, G·T, A·C), BRAF exon 15 CTCE example.
- **To do on this side:** pull MeltScope at home (`~/MeltScope-MAMA`,
  `git pull`); Limoncello finds it there. Rerun
  `tests/test_meltscope_link.py` and `tests/test_assay_alleles.py` once.
- **Heteroduplex study** (NVMe: `limoncello-data/ctce/heteroduplex_model/`;
  REPORT.md sections 1-8, REPORT_kras2001.md = 9, braf2005/REPORT.md):
  melting predicts the peak ORDER (27/27 fragments 2007, 12/12 KRAS 2001-02
  by strand labels, BRAF homoduplex order 4/4) but not the spacing; use the
  layout 0/0.27/0.82/1 (BRAF has a much smaller homoduplex gap, 0.02-0.14).
  So in Limoncello: name bands by predicted order, never by predicted
  distance; `layout_note` ranges stay as they are.
- **Decisions waiting for Per:** (1) make the 2001-02 archive refit the
  MeltScope default mismatch values (GT 3.86, AC 5.64, GA 2.84, CT 7.81,
  GG 3.80, CC 8.16 kcal/mol; better on 2007 and rs1695, 0/0.27/0.75/1 vs
  plates 0/0.25/0.77; changes Tm values Limoncello reads); (2) A↔T SNPs
  (BRAF V600E, A·A/T·T) cannot be ordered — Per's V600E runs with a known
  strand assignment would give the first data.
- Other open items unchanged: GUI step 3 (answer key ✓/✗, session undo),
  hg19 allele choice in MeltScope `dbsnp.resolve`, MeltScope audit leftovers
  (inPCR bounds, web Na+, Tm scales, MAMA Δarea).

## 2026-12-22 (home, later): assay alleles, layout check, old text exports

- **Auto genotyping ▸ Assay alleles (bases of Homo1 / Homo2)…**
  (`assay_alleles.py`, `library/assays.json`): bases per assay (the rs number
  in the run name, or a name set per run); typed in, or predicted by
  MeltScope (`python -m varmelt.peaks --json`, run headless with its own venv;
  needs network for --rsid). New genotyping-table column `bases` (1/2 -> G/A),
  also written by Save genotyping table. rs1695 with Per's 2006 primers
  predicts Homo1 = G/G, Homo2 = A/A, Hetero1 G·T, Hetero2 A·C.
- **Plate note warns when a 4-band standard's spacing is unlike a CTCE
  standard** (`layout_note`: Homo2 outside 0.08-0.50 or Hetero1 outside
  0.55-0.95 of the span; typical 0/0.27/0.82/1). No OY plate triggers it; no
  call changes. A layout-seeded standard search was NOT built: every SNP plate
  in the library is found by the plate vote, so there is nothing to test it on.
- **`load_text_trace` fix:** a MegaBACE text export's Run Info header lines
  with a stray number (Plate name : 241001, Run Voltage : 7.75) were read as
  scans before scan 0 (+~19 scan shift). Only rows of the common data width
  count now.
- **2001-02 archive** (`KINGSTON/From G3 Mac`): TNF-β pooling paper raw data
  (4 pools of 1000; manual AcqKnowledge areas give 36.9 % G vs 37 % from 385
  genotypes; heights give 41-45 %), IL-4 and CTLA-4 pools, KRAS exon 1 (279
  electropherograms with peak scans; HD1 = G·N mismatch for all 12 mutants),
  MegaBACE .TXT exports and BIOPAC AcqKnowledge 3.x trace files. Study with
  parsers and clean CSVs: `limoncello-data/ctce/archive_2001_02_G3Mac/` on the NVMe
  disk (see `limoncello-data/ctce/README_ctce_studies.md`).

## 2026-12-22 (home): MeltScope link

- **Auto genotyping ▸ Open MeltScope (melting profiles)…** and a **Melting…**
  button in CTCE review (`meltscope_link.py`). MeltScope (Per's `varmelt`,
  PySide6) is started as its own process, never imported: from the
  `"meltscope"` prefs entry, else a `meltscope` command, else
  `~/MeltScope-MAMA/.venv`; asks for the folder once if not found. varmelt is
  not pip-installed in its venv, so it runs with cwd/PYTHONPATH = its source
  folder. Output goes to `library/melt/meltscope.log`, shown if it exits at
  once. A fragment's project is `library/melt/<fragment>.varmelt.json`.
- Live MeltScope = github PerOlaf99/Melt-with-MAMA (`~/MeltScope-MAMA`);
  PerOlaf99/Melt is older and has nothing MAMA lacks.
- Heteroduplex model study (2003 KRAS, 2006 sieving, 2007 BMC Genet 8:54
  27-fragment data, digitised): melting calculations predict the ORDER and
  identity of the four peaks (27/27 het order) but not their spacing across
  fragments; the median pattern 0 / 0.27 / 0.82 / 1 (hom1 → het2) is as good
  as any model. rs1695 with the 42-nt clamp: Homo1 = G/G. Study (not in the repo):
  `limoncello-data/ctce/heteroduplex_model/REPORT.md` on the NVMe disk.

## 2026-12-22 (home): SNP engine, false `ai` / new-allele flags on OY hets

Per checked OY rs1695 T3 Run02 F06, G06, H08 and T6: all clear 1/2
heterozygotes (four bands of about equal height), but flagged `ai` or
"possible new allele". Calls were right; the flags were not.

1. **Standard placement follows a het's own four bands** (`_sample_aligned`,
   `SA_*` constants). In some capillaries the heteroduplexes run much closer
   to Homo2 than the plate's spacing (F06 ~125, H08 ~109 scans vs 151), so
   `place_standard` took a band's satellite (~18 scans behind) or the
   sample's bleed into the standard channel instead. After the plate offset
   is known, a well whose sample shows exactly four strong peaks takes the
   standard band beside each, when all four sample-to-standard offsets agree
   within 6 scans and each gap is within e^±0.5 of the plate's. Not used on
   merged-het plates, templates or marked wells.
2. **New-allele flag in a 1/2 het needs a peak ≥ 0.7 x its weaker
   homoduplex** (`HET_EXTRA_REL`). Hets leave 10-40% peaks scattered 40-180
   scans after Homo2 (never seen in homs on T6), and an individual carries no
   third allele beside a 1/2.

Check over all 12 OY plates (1,152 wells, scratch script runs
`genotype_plate` per run and diffs): **0 calls changed**; 10 false `ai` /
new-allele flags cleared by (1) plus 29 het band positions corrected (mostly
Het2 off its satellite), 47 new-allele flags cleared by (2). T6 A05 `ai`
(Per: correct) stays. Left to look at: T6 A01 (near-empty sample, extra peak
at 2383), T6 E06, T4 E05, T10 D06, T8 D07, homs T4 B12, T8 C07/H06, T3 G01,
and the `ai` flags on the merged-het plates T1/T2 (fix 1 not applied there).
An earlier, broader try (drop any band that is another's satellite) moved
94 wells with doubtful call changes and was reverted.

Saved library results change only when a plate is genotyped again (Ctrl+G).

## 2026-12-21 (home): GUI step 3 started

Branch **`ctce-engine-optics`**. Zoom back / forward (Backspace,
Shift+Backspace, mouse back / forward buttons) and a right-click menu on
the graphs (pick / remove while picking, zoom, copy the point, reset the
graph's alignment, save). Right-click no longer resets the view.
**Review queue** (Auto genotyping ▸ Review queue…, Ctrl+R): J / K,
1 / 2 / H / N, Enter accept, U undo, filters To check / No-call / Flagged /
New allele / ...; accepted wells are saved as "reviewed".
**Fixed:** the genotyping table's rows were hidden behind their scroll
frame (`_scrolled`); check on the real screen.
Details in `docs/GUI_REVIEW.md` ("Step 3, first part"); tests
`tests/test_zoom_history.py`, `tests/test_review_queue.py`. Full suite:
673 passed, 65 skipped. The drag-rule experiment below is untouched.

**MeltScope in the GUI (explored, nothing built):** a subagent read both
Melt repos. `varmelt/reference.py` is pure Python (no Qt) and
`varmelt.cli.analyze_sequence_pair` runs headless, but MeltScope's own GUI
is Qt (launch it, never embed). varmelt has no mismatch parameters, so
heteroduplex places cannot be predicted; a single site's change classes
are separable (GC→AT vs AT→GC), the exact base is not. No fragment with
both a .varmelt.json and CTCE runs was found at home. Suggested first
step, if Per wants it: a "Melting…" button next to Fragment… in the CTCE
review (melt map of the fragment's WT + "Open in MeltScope"), varmelt
optional; first test: rs1695 (A>G) predicted homoduplex order against the
SNP engine's calls on the OY plate. Needs the fragment sequences/primers.

## 2026-12-20 (home): where to pick up

Branch **`ctce-engine-optics`**. Code state = `777a2f0` (below) plus an
experiment script; nothing in the GUI changed since.

**Peak areas the way a hand drag makes them** (Per asked for alternatives
to the 2nd-derivative start/end; B01 is the test, Per's drag = 1.93 %).
Per's B01 drag spans on Ch2, raw trace, no baseline correction:
HOM1 2144-2196 (266,670, includes the +A satellite at 2174), HOM2
2236-2251 (4,348), HET1 2453-2463 (758), HET2 2539-2554 (1,068). (His CSV
exports are in the home checkout only, not committed; the spans are in
the script.)

B01 MF by rule:

| rule | B01 |
|---|---|
| engine (gen-2) | 6.3 % |
| valley to valley | 3.1 % |
| 2nd derivative (`777a2f0`, in the GUI) | 1.7 % |
| FWHM, Gaussian area | 4.1 % |
| width at 10 % / 5 % of height, flat baseline | 5.0 / 4.8 % |
| same, sloped (valley-line) baseline | 2.9 / 3.1 % |
| sweep 50 % -> 5 %, sloped baseline | converges by ~20 % |
| **drag rule** (`tools/genotyping_qc/drag_rule.py`) | **1.6 %** |

A flat baseline inflates small peaks sitting on a neighbour's tail; use the
sloped one. **Drag rule**: from the apex walk down while the trace falls
>= 1 noise/scan, on the trailing side walk over a +A satellite 8-30 scans
behind (< 60 % of the apex), stop the trailing flank when back at the
lift-off level + 1 noise. It matches the B01 drag (spans within a few
scans) but **stops at a notch on split tops**:

    A01 key=het   engine 49.2 %  2nd-deriv 49.0 %  drag-rule  4.0 %
    E03 key=hom1  engine 17.4 %  2nd-deriv 13.3 %  drag-rule  1.2 %
    G03 key=hom1  engine 18.7 %  2nd-deriv  7.6 %  drag-rule  0.9 %

Next: let the walk pass dips that stay above ~50 % of the peak height,
re-check B01 (~1.9 %) and A01/E03/G03; then plate-wide; then, if it holds,
offer it as a Picking option next to the 2nd-derivative rule. Ask Per for
drag spans on A01 and E03 as more targets.

Also still open: CTCE review reads B01 "homozygous mutant 98 %" because
the wild type on this plate is S2; Swap wild type works in pattern mode
only.

## 2026-12-18 night (home): B01 low MF, text size

Branch **`ctce-engine-optics`**, on top of `c485e19` (work, 15:48).

**OY rs1695 T9 B01** (Per: a severe allelic imbalance close to a
homozygote; the key says hom1). Three things were wrong:
- **No MF on a sample pick.** The pick table's MF came only from labelled
  peaks, i.e. the four standard bands on Ch3 (their own ~0.49). A main pick
  on another channel now gets `PeakPicker.sample_mass_action`: the sample
  duplexes at the marked bands + the dye offset the pick implies (B01: -11),
  each counted only if a peak stands 3x noise within 4 scans, measured
  between its own start/end. B01 reads 1.7 % (Per's drag: ~1.8 %), A01 49 %,
  clean homozygotes 1.5-2.5 % (bleed at the empty positions), E03 13 %.
- **2nd-derivative start/end.** The bar was 3x the trace-wide d2 noise (11
  on B01 Ch2, against 8,700 at the apex), so baseline ripple was taken for
  the lift-off (2143). Now max(3x noise, 2 % of the peak's own curvature,
  `ONSET_CURV`): 2149-2164. 5 % cut E03's tail short (end 2454 of ~2468).
- **CTCE review hid the small duplexes.** gen-2 found them (HOM2 84 sigma,
  HET1 27 sigma) but `MIN_SHARE` (3 % of the well) dropped them. Once a
  heteroduplex stands clear (`share_floor`), species under the floor are
  shown (peak list, `minor=True`) and named in a note with the fraction
  including them. The call still goes by the floor: letting them count
  turned C06, C10, D10, G12 wrong (73/96 vs 76/96). Calls unchanged, 76/96.
- **Roles from the mark names** (`_roles_from_marks`): with HOM/HET names on
  the marks, gen-2 takes the band kinds from them; it had called HET2 (S4) a
  homoduplex on this plate. 33 fractions moved (A01 57 % -> 51 %).
- Tests: `tests/test_b01_low_mf.py` (data tests skip without the run).

Still open: the wild type on this plate is S2 (dominates most wells), so B01
reads "homozygous mutant 98 %" in CTCE review; Swap wild type works in
pattern mode only.

**Text size** (`ed98647`): View > Text size, Ctrl+= / Ctrl+- / Ctrl+0,
9-18 pt, never below 9; `textsize.py`. `test_one_result_set::
test_plate_map_docks_with_ctrl_p_and_shows_genotypes` fails at home with and
without it (flaky; passed once).

## 2026-12-18 evening: continuing from home

Branch **`ctce-engine-optics`**, everything pushed. Full suite: 705 passed,
5 skipped (`xvfb-run -a .venv/bin/python -m pytest -q -p no:cacheprovider`).

**At home, to start:**
```bash
git clone https://github.com/PerOlaf99/Limoncello-scorer.git   # or, in an old clone:
cd Limoncello-scorer && git fetch && git checkout ctce-engine-optics && git pull
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt   # + sudo apt install python3-tk
.venv/bin/python sequence_analyzer.py
```
- `library/` (your marks and verdicts) is not in git: copy it from the work
  PC (`~/Limoncello-scorer/library/`) to the same place at home, or the runs
  open unmarked (MIT149 P1F14 then reads "Check: ... not marked").
- The data is on the NVMe disk at work. For MIT149 at home take at least
  `MIT/070619_MIT149_P1F14_STDRun01` (and for the repeat-run project
  `MIT/030419_MIT149_P1F14_96spots_LCMRun01`,
  `2019-2023/280519_181119/290519_MIT149_P1F14_STDRun01`).
- The tests that need the disks skip without them (OY disk, NVMe paths).

**Done this evening (`b6e7dc7` and the menu commit after it):**
- Ready for testers: unmarked-plate check, "Quick start: CTCE review (for
  testers)" in the manual (see below).
- Mark peaks as standard asks **no length** any more (no engine read it).
- **The standard comes from the standard channel** (Auto genotyping ▸ Channel
  roles), not the channel of the last click: a sample peak picked last no
  longer becomes the standard. With no picks on that channel, the last
  click's channel as before (`PeakPicker._std_col`, `_gen_std_col`).
- **One "Mark peaks as standard…"** (the "with roles (H/X)" entry is gone):
  the role dialog always shows, filled in with the run's roles or an
  ordinary standard's (`default_roles`: H H X X; H X X for three); Enter
  accepts; an unchanged ordinary standard keeps its usual names.
- **Menus:** "Mark picked peaks as ladder bands…" moved to Fragment
  analysis; Page forward / backward dropped from Manual genotyping (View
  and PgDn/PgUp have them); "Tag duplex species for MF (hand picks)…" moved
  to the bottom.
- **Dead code removed (~510 lines):** `GenotypingEditor` / `GenotypingDialog`
  (old standalone picking window, with its length field) and nine uncalled
  functions (`is_likely_trace_file`, `discover_rsd`, `_single_area`,
  `species_bounds`, `ctce_gen2._snap`, `fragment_sizing._peak_areas`,
  `nearest_reference`, `scorer.peak_height`); `genotyping.py` no longer
  imports tkinter or matplotlib.

**Proposed, not done (Per's choice):**
- Auto genotyping menu: group into "SNP genotyping (nuclear)", "Mutations /
  mtDNA (CTCE)" and "Older tools" sub-menus (nothing deleted).
- Move `ctce_benchmark.py`, `ctce_marks_benchmark.py`,
  `ctce_consensus_prototype.py` (paths to the work disk) to `tools/`.
- Twelve functions used only by tests (`species_areas`, `plate_alleles`,
  `co_migration_window`, ...): left in.

## 2026-12-18: where to pick up (standard marks everywhere; multi-allele standards)

Branch **`ctce-engine-optics`** (code commit `9b7f758`, plus the tester
check below). Full suite then: 702 passed, 5 skipped.
SNP benchmark unchanged: 1,079/1,138 calls (94.8 %), 963/1,111 placements
(`python tools/genotyping_qc/benchmark_snp.py --placement`, needs the OY disk
78B0C7DE1FA7081C).

### Done: the operator's standard marks guide every engine
`std_marks.py` reads the marks from the mark library for all engines:
- **SNP engine** (`33236c7`): with marks, the standard's channel, spacing and
  gap spread come from them, not the plate vote, so standards with unequal
  bands (pool, mutant sample, three or more variants) work. Plate-vote mode
  flags "possible new allele" without changing the call. "Standard
  misplaced?" no-call. ESD rings only on what was measured.
- **Pattern mode** (`69e5b97`): marked wells keep their bands; the marks set
  the gaps, each gap's tolerance and the dye offset. MIT149 P1F14: bands in 95
  wells (was 78, all wrong).
- **Pool review** (`d9f4507`, `std_marks.anchors`: one band, any name).
- **Fragment sizing** (`6d5f6ab`, `std_marks.ladder_bands`: marks named by a
  length in bp; Manual genotyping ▸ Mark peaks as ladder bands…).
- **Gen-2 ruler** (`4f4c88c`, `std_marks.ruler_bands`): the ruler is laid at
  the marks. The ruler-or-pattern choice is still made without marks (a
  marked ruler misreads MIT149's compressed columns 11-12). Gen-1 uses no
  standard. All 8 marked runs gave identical results before and after.
- **Outlier marks** (`b764716`, `std_marks.outliers`): a marked well whose
  spacing is over 2x off the other marked wells' is left out, with a note.
  MIT149 B06 is flagged: its 4-peak marks name 2859 HET1, but it is HOM3.

### Done: multi-allele standards (`1d62962`, `b764716`)
MIT149 P1F14's standard was made from tumour DNA with three variants: three
homoduplexes, four heteroduplexes (F10 shows nine peaks).
- **Marking**: Mark peaks as standard takes up to 9 peaks and asks the role
  of each (H/X) when more than four are picked; Mark peaks as standard, with
  roles (H/X)… asks for any number (three alleles on four peaks = H H H X).
  Named HOM1..n, HET1..m; `std_marks.pattern_bands` reads them, `bands_of`
  refuses them so 4-band readers never misread them.
- **Fit** (`ctce_pattern.fit_multi`): the four tallest bands from the standard
  alone, the weak ones placed one by one from the marks (`SNAP_REL` 0.45).
- **Alleles**: heteroduplexes assigned to allele pairs by mass action
  (`_assign_hets`); each allele = its homoduplex + half its heteroduplexes; an
  allele counts with a heteroduplex of its own (>= 3 %) or a homoduplex
  >= 25 % of the well (mtDNA homoplasmy has no heteroduplex).
- **No wild type assumed** (Per): bands named by elution; the plate's
  reference is the homoduplex biggest in most wells; each well's fraction is
  everything but it, 0-100 %. Swap wild type moves to the next homoduplex;
  kept per band count (`wt7` in `library/ctce_plates.json`). Four-band
  standards keep S1 as wild type (hand-scored plates; T231's mutant
  dominates most wells, so "most common" would flip them).
- Tested on a synthetic 3-allele plate and on MIT149 with my provisional
  7-band marks (in memory only): 79 WT, 7 mutant, 9 no product, 1 no call.

### Done: the review window (`b764716`, `7e66c2f`)
- Drag across a peak marks the top of the span (`_plot_release`).
- Clicked peaks of a variant the standard lacks count in "Mutant fraction
  from your peaks". Which one is the variant's homoduplex is decided by mass
  action, hets^2 ~ 4 x reference homo x variant homo
  (`_variant_by_mass_action`), not by position: Per says B06's dominant peak
  behind HOM3 is a new HOM4. Right-click ▸ other variant: homoduplex /
  heteroduplex overrides; a named homoduplex makes the rest its hets.
- Second line, `mass_action_fraction`: hets / (2 x reference homo), for a
  variant whose homoduplex is not seen.
- B06 with S2 as reference: 74.6 % from all peaks, 84.6 % by mass action.
  Per's 80-90 % was by eye, a sanity check, not a target: compare the two
  methods against his reviewed wells once there are many.

### Done: the variant list per fragment (`423d43b`; Fragment… button)
- `ctce_variants.py`: `library/ctce_variants.json`, {fragment: variants},
  fragment = P#F# in the run name, or named with Fragment… in the review
  (`set_fragment`, the file's "runs" table); each variant: id (after the standard's
  alleles), ruler (the standard's roles), hom_r, het_r (places on the
  standard's ruler, 0 first band, 1 last), source, seen wells.
- Review right-click: new variant / V4 homo / V4 het / keep found variants;
  `peaks_from_scans` takes fixed "V4:homo".
- `ctce_pattern.well_results`: listed variants measured at their places in
  every well (`_variant_peaks`), counted with their heteroduplexes (all
  listed ones >= 3 %) or a homoduplex >= 25 %; their peaks count as product.
  `V.discover` proposes recurring variants (>= 3 wells, a homo and a het,
  clear of the bands by 0.04, mass-action fit within 3x): proposals only.
- Three-allele mode: the four tallest come from the 4-band marks in other
  wells too (`strong_marks`); heteroduplex pairs from the standard first
  (`_assign_hets`); an allele counts only with both bands of a pair.
- MIT149 now (Per's 7 roles on B06 + row A): 74 WT, 15 mutant, 6 no product,
  1 no call. Simulated naming of C03's variant (homo 2809, hets 2990/3067,
  standard scale) puts it in C03 37.6 %, C12 74 %, H12 42 %; C11 41 % lacks
  one het (not counted). Per should check those wells.
- Marking: once a run has a well with roles, more wells with the same number
  of picked peaks take them without asking.

### Done: detection floors from the plate
- `HOM_COUNTS` renamed `HOM_ALONE` (0.25 = homo share p^2, p >= 50 %; not a
  homoplasmy threshold): with the het rule (each het p(1-p)) every fraction
  is covered.
- `band_floors`: per band, the quietest half of the wells' shares, median +
  4 x spread, >= 0.5 %; used for a standard of more alleles and for listed
  variants (4-band plates keep 3 %). A pair confirms an allele only beside
  the reference or an allele already confirmed (HOM1 x HOM2 hets in a
  reference spot are no evidence). Synthetic: 5 % beside 40 % seen in 22 of
  24 wells, no WT called mutant.
- MIT149 now (Per's 7 roles on row A + B06): 81 WT, 7 mutant (A06, B06,
  C05, E04, F05, F10, G10), 7 no product, 1 no call; A01, A11 WT as Per.
- The dilution curves (`*mt_nucl_#19_20*`) are not mutant-fraction
  dilutions: they dilute input DNA for Per's mtDNA copy-number assay (an
  mtDNA SNP against a nuclear variant at 19 or 20 copies); the ratio should
  hold until the nuclear copies run out (qPCR fails this). Not calibration
  data for the floor; a possible project of its own.

### Done: CTCE review, Add / edit peaks (`441eeba`)
- Button "+ Add / edit peaks" (key A): correction mode starts from the
  well's peaks as they stand (the operator's earlier correction, else the
  engine's), names kept (`_current_peaks`: species index, "V4:homo", -2/-3);
  add, right-click rename/remove, Enter saves as corrected. Wrong (W) still
  starts empty. Tried on MIT149 F10 in a real window under xvfb.
- Cosmetic: a peak left to the engine can be worded differently after
  editing ("novel @0.40" vs "novel S3+0.78": ruler place vs distance from a
  band); the same peak.

### Done: CTCE review, Remove peaks (`9b7f758`)
- Button "- Remove peaks" (key R): starts like Add / edit, each left click
  removes the nearest peak within `REMOVE_REACH` (15 scans); Backspace puts
  the last removed back (`_removed`); in correction mode A / R switch
  between adding and removing (`set_removing`).

### Done: ready for other users to test (2026-12-18)
Checked as a new user would meet it:
- a fresh clone of the branch (no `library/`, tracked `models/` only) passes
  the whole suite; nothing the GUI needs points at Per's disks (only
  prototypes and `docs/` scripts do);
- runtime needs numpy, scipy, matplotlib, pillow (+ python3-tk);
  scikit-learn only for `ctce_retrain.py` (manual says so);
- **found:** MIT149 P1F14 with no marks reads 78 of 78 spots mutant (the
  seven-band standard fitted as four, gaps 190/96/262) with nothing said.
  Now an unmarked pattern-mode plate with > 60 % of its called wells mutant
  (`MOSTLY_MUTANT`) gets "Check: ... the standard is not marked ..." in the
  plate note (`pm.marked`). None of the 8 marked runs is flagged (the 3D
  testis and 2009 STD plates are mostly mutant for real); calls unchanged.
- manual: new section "Quick start: CTCE review (for testers)" (install,
  mark the standard, review keys Enter / A / R / W / B / U, Save table, what
  to send back: the table + `library/<run>.json` + a line on what was
  wrong, known limits); troubleshooting entries for the review; the S1
  wild-type rule said to be for four-band standards; Add / edit and Remove
  under the key table.
Limits a tester should know (in the manual): MegaBACE 1000 CTCE runs only
(sample Ch2, IS Ch3/Ch4); a standard of more than four bands must be
marked; floors are rough on plates of few wells.

### Next: reproducibility and peak movement on MIT149 (Per's idea)
The same LCM spots of MIT149 were run three times for P1F14:

| Run | Folder (NVMe Disk) | Cycling | Standard |
|---|---|---|---|
| `030419_MIT149_P1F14_96spots_LCMRun01` | `MIT/` | (51-48 °C) x 20 | none |
| `290519_MIT149_P1F14_STDRun01` | `2019-2023/280519_181119/` | (52-49 °C) x 20 | standard 1 |
| `070619_MIT149_P1F14_STDRun01` | `MIT/` | (52-49 °C) x 20 | standard 2 (the three-allele one marked today) |

(Temperatures and which standard is which are Per's word; the run logs do
not record them.) P1F16 and P1F17 have the same sets (`030419_*_LCM`, and
`280519_MIT149_P1F16_STD`, `290518_MIT149_P1F17_STD` (sic, 2018 in the
name), `070619_MIT149_P1F16_STD`, `310519_MIT149_P1F17_STD`).
What they can give:
- reproducibility: each spot's call and mutant fraction across the runs
  (same DNA, same well);
- peak movement: how far each duplex (and each variant of the list) moves
  with the cycling temperature (51-48 vs 52-49) and with the standard --
  the places on the standard's ruler should hold between the two STD runs
  if the ruler is right, and the variant list's places should carry over;
- a test of the variant list per fragment: variants named on 070619
  should be found on 290519 without naming them again.
The run without a standard needs gen-1 (no ruler) or its peaks matched to
the STD runs well by well.

### Waiting on Per
- Hand the branch to a first tester (a colleague with MegaBACE CTCE runs) with
  the manual's "Quick start: CTCE review (for testers)".
- Review MIT149 and the 3D testis plates: the reviewed wells are the training
  and test set for peak detection. (MIT149's seven roles are marked, on B06,
  with row A's four-band marks; done in the role dialog on screen.)

### Open, in order
1. (Settled) B06 is now "mutant" 58.9 %: listed variants count as product.
2. Pattern mode: MIT149 H12 is misfitted; E11 finds no bands; B11/B12 are
   "no product" (low-product edge wells; Per calls them 2).
3. 3D testis study: if most spots on a plate are mutant-dominant, "most
   common" picks the wrong reference; a study-wide reference may be needed.
4. Two engines overlap for CTCE plates: the SNP engine (nuclear SNPs) and the
   review's pattern mode (mtDNA, mutant fraction). Consider a hint.
5. `tests/test_view_controls.py::test_more_selected_than_graphs_is_said_not_hidden`
   failed twice this afternoon (the list box kept 2 of 4 selected under
   xvfb), then passed: flaky, not investigated.
6. From 2026-12-17: a second reviewed Lavage fragment, the gen-2 no-product
   floor, the 5 tumour mutants lost to the pair rule.

## 2026-12-17: where to pick up (from home)

Branch **`ctce-engine-optics`**, everything pushed (last commit `1e82d80`):
`git fetch && git switch ctce-engine-optics && git pull`.
Full suite: 668 passed (`xvfb-run -a .venv/bin/python -m pytest -q`).

**What needs the work PC.** The run data are on the NVMe disk there, and the
review verdicts are in `library/`, which is not in git (it is in
`.gitignore`, and the repository is public: keep it that way). At home
without the disk you can read code and docs, run the tests, and work on
anything that uses the test data in `tests/`. To review or benchmark runs
from home, copy the run folders and `library/` to a USB disk first, or
reach the work PC remotely (see the end of this section).

### Done today
- **Gen-2 (internal standard)**: a run named STD with the green laser on is
  looked at for a standard (`fb6793e`); pattern mode refuses a plate whose
  sample does not run on its standard (`adc51a2`, co-elution under 42 %).
- **Run-start check** `run_restart.py` (`20cadf5`): a run continued after a
  SCSI drop-out (no new injection) elutes early; flagged on the optics card.
- **Bad current** `current_qc.py` (`2b8dc78`): each capillary against the
  plate's median current, so the CTCE cycling cancels; dead, dropping or
  spiking capillaries get a dark bar on the map and a warning.
- **Pool review** `pool_review.py` (`34c2a77`): Auto genotyping ▸ CTCE pool
  review, for Paulo's Rev3L 2011 pools (two temperatures, run1/run2).
  Plates hold **two primer sets, rows A-D and rows E-H**, so each half is its
  own plate (median, neighbours, dye offset).
- **Scorer's calls in the CTCE review** `reference_calls.py` (`b05f4ed`):
  load an answer key CSV; the info panel shows the scorer's call and the
  sample's duplicate, a black corner marks a disagreement, **D** jumps to the
  next one. Choosing a folder of runs opens them all (`8bf02fb`).
- **Gen-1 rules from the Lavage key and Per's review** (`334acf7`, `a78d0fc`,
  `1e82d80`):
  - no product: main peak under 300 counts, or under 10 % of the run median
    taken over the wells with product (failed and half-empty plates);
  - **low product**: main peak under 5,000 counts, never called mutant (the
    old scoring's cut-off; poor PCR gives duplex-like artefacts);
  - **no mutant without a heteroduplex pair** (a second peak alone is not a
    variant); becomes wild type with a warning;
  - clicks snap to the nearest peak top, not the highest point in reach;
  - naming clicked peaks: a group near the wild type = homoduplexes, a group
    clearly further away = heteroduplexes (heteroduplex yield depends on the
    PCR, so mass action decides only within that).

### Lavage (Christian's 2015 study): state
- 28 runs `*_Lavage_P#F#[_PlateN]Run01` in
  `NVMe Disk/MagaBace2_Paulo/Data_24_03_15/`; key
  `NVMe Disk/limoncello-data/answer_keys/arstad_lavage_scoring.csv`.
- **No internal standard** (blue laser only): gen-1 scores them.
- Gen-1 vs the key now: Christian's no-PCR wells caught 297 of 697 (was 124);
  his WT called mutant 89 (was 157); mutants found 79 of 87, low-fraction 52
  of 87.
- About 290 wells are WT in the key only because the paper is blank: they
  have no signal (P1F13 pl2, P1F16 pl2, P1F7, P1F10, P2F5 pl2, P9F19).
  Ask whether they were empty and mark them so in the key.
- **Per reviewed P2F6 plates 1 and 2** (188 wells: 20 mutant, 168 WT; in the
  work PC's `library/`). Against those, WT called mutant went from 69 at
  review time to 13 with today's rules.
- Per's rules for P2F6: the stretch 120-200 scans after the wild type is the
  fragment's own noise, repeated across the plate, not heteroduplexes; a
  homoduplex-like shoulder behind the wild type is common (worse with weak
  PCR) and is not a variant without heteroduplexes.
- Retraining on the P2F6 verdicts alone (`ctce_retrain.py`) helps little,
  and it is one fragment: **review a second fragment with real mutants**
  (P2F2 plate 1 or P1F13 plate 1) before installing a retrained model.

### Rev3L 2011 pools (Paulo): state
- Runs in `NVMe Disk/Backup MegaBACE/MB2_ALL_DATA_240215/Old Data/Pools/`.
- The primer order list's names follow the melt-sorted order but each well's
  sequence is fragment k (k = well position). Run temperatures follow the
  sequences (urea in the gel lowers melting by about 21 °C).
- Which fragment is on which plate cannot be recovered without Paulo's notes;
  pool p1 = "primers 82 and 29" (run comment). Per is asking Paulo.
- Per's verdicts so far (not yet in the library): 28:D07, 30:E03, 6:F11,
  6:G03, 2:D11, 2:E05, 2:E06 variant; 2:C01, 2:C03 candidate; 28:F11, 6:F03,
  6:F09 not.

### Next, in order
1. Review a second Lavage fragment in the CTCE review (key loaded, **D**),
   then run `python3 ctce_retrain.py` and compare.
2. Gen-2 still uses the old relative no-product rule; give it the same floor.
3. The 5 mutants of the 96 tumours that the heteroduplex-pair rule now drops
   (its pair search missed their heteroduplexes): look at them.
4. Rev3L: if Paulo's notes turn up, map fragments to plate halves.

### Working from home
- Claude Code cannot be reached on the work PC from outside by itself. If
  the PC is left on and logged in with Claude Code running, Remote Control
  (`/remote-control` in the session) lets you continue that session from
  claude.ai or the Claude app; the work then runs on the work PC, with its
  disks. The analyzer's windows need a screen on that PC, so for the GUI use
  a remote desktop, or copy the data home.
- Any other remote access (SSH, VPN, remote desktop) is a question for IT
  first; do not open ports on a research network on your own.

State of the CTCE species work (`ctce.py`, CTCE window in `sequence_analyzer.py`).
Everything is on `main`.

## 2026-12-10: GUI modernisation (where to pick up)

**Start here at home: `docs/GUI_REVIEW.md`.** It has the three reviewers'
full reports, screenshots in `docs/gui_review/`, the status table and the
step-2 to-do list. Step 2 is started on branch **`gui-step2-wip`**:
`git fetch && git switch gui-step2-wip`. It is not tested and not merged;
`main` has step 1 only.

Three review agents went through the GUI (layout, controls, features). The
screenshots stayed on the work PC (scratchpad). Their verdict:
- the core is good and stays: the plot mouse handling, the list beside the
  stacked traces, the plate map and the standard-aligned overlay;
- it looked old because of the styling and controls around that core, and
  because the newer engine work is reachable from scripts only;
- stay with Tkinter: a move to Qt means rewriting about 7,800 lines for one
  user.

**Step 1 is done** (`e3628e5`, tests in `tests/test_gui_basics.py`):
- confirmations before Clear folders, Clear picks in all wells and Forget
  learned standard;
- shortcuts: Ctrl+O/S/Shift+S/E/P/Q, F5, F10 and Alt+letter for the menus,
  shown in the menus and in Help ▸ Keyboard shortcuts;
- toolbars wrap onto a second row on narrow windows (`_wrap_toolbar`);
- slimmer look:
  - a small lime tag in the menu row instead of the tall banner;
  - a white sample list with a lime selection;
  - the empty view says what to do next; the photo is optional
    (View ▸ Photo behind the empty view);
- tour interval in seconds everywhere; plot text 8/7 pt; the figure uses the
  screen's dpi.

Not done in step 1:
- **the modern theme `sv-ttk`.** Installing it was not allowed from the agent.
  To try it, run `.venv/bin/pip install sv-ttk`; then add it as an opt-in
  View option, not the default, because some widgets are still classic Tk.
- **a test that already failed before step 1:**
  `tests/test_view_controls.py::test_more_selected_than_graphs_is_said_not_hidden`
  fails on the old code too ("showing 2 of 4" vs "2 of 6 files"). Look at it.
- **the Graphs spinbox can jump** (1 → 12 seen by a reviewer); not reproduced
  yet.

Run the GUI tests headless so no windows open:
`xvfb-run -a -s "-screen 0 1920x1080x24" .venv/bin/python -m pytest -q`
(deselect the two flaky drag tests in `test_view_controls.py`).

Next steps, in order:
2. **One result set.** Today Auto genotyping (`genotyping.auto_genotype`) and
   View ▸ Plate overlay (`snp_genotyping.genotype_plate`) are separate engines:
   the overlay's calls never reach the table, plate map or export.
   - Add a "Genotype plate" command with an assay picker (template REV3L_672 or
     REV3L_668, channels, dye matrix) feeding the table, plate map, overlay and
     export; manual edits sit on top.
   - Show calls as "2/4": `scorer.CALLS` cannot hold alleles 3 and 4 yet.
   - Keep an edit history: the engine call, Per's edit, the time, a note, and
     "revert".
   - Dock the plate map in the left sidebar, with flag and edited-well marks.
3. **Review.**
   - A review queue (no-call, flagged, disagrees with the key), with J/K for
     next/previous and number keys to set a call.
   - Answer-key comparison in the GUI (✓/✗ column, agreement %).
   - A right-click menu on peaks (pick, remove, mark as IS, align) to replace
     "hold R + click".
   - Undo/redo for everything, plus zoom Back/Forward.
4. **Scale.**
   - A project file with autosave.
   - Long jobs in a background thread with a progress bar and Cancel, and
     toasts or the status bar instead of the 63 message boxes.
   - Batch runs over many folders.
   - A one-button HTML/PDF plate report.

Later ideas:
- a review queue ranked by how likely Per is to change a call, learned from
  his corrections; it ranks, never accepts on its own;
- shareable interactive HTML reports.

## 2026-12-10: where to pick up (REV3L)

State: `d5f694b` and later. #672 98.5%, #668 96.5% (0 false 4s), held-out 93.5%;
Per's IS marks 50/56 within 3 scans. Details: `docs/GENOTYPING_ENGINE.md`
("Placement fix", "The heteroduplex rule").

Not in the repo:
- answer keys and Per's re-check are on the NVMe disk,
  `limoncello-data/answer_keys/` (`rev3l_genotypes.csv`,
  `rev3l_recheck_20261208.csv`, `..._ch2_peaks.csv`);
- the raw runs are on the same disk, under `Backup MegaBACE/.../DataVr/`;
- the QC agent's role file `.claude/agents/genotyping-qc.md` is local only
  (`.claude/` is gitignored).

Benchmarks: `PYTHONPATH=. .venv/bin/python tools/genotyping_qc/benchmark_rev3l.py`
(about 10 min) and `tools/genotyping_qc/benchmark_snp.py` (OY, 94.8%). Both need the disk.

Next, in order:
1. Find out why 090309 Run01 B10 and F12 (Per: 2/4) are called 2, now that
   their standards are placed right.
2. Raise `HET_MIN_SIGMA` (20 gave 0 false 4s in-sample) and narrow the 1/4
   windows. Judge on the held-out plates only (050309 Run04, 130309 Run07).
3. Re-run the QC agent on the placement fix.
4. Ask Per:
   - where the September 2011 #668 runs are;
   - whether he can mark 2–3 wells on an unused #668 plate;
   - about the recurring ssDNA in wells G04/F03/C04/D04 (a PCR-setup issue?).

## 2026-12-07: mutant-fraction engines scored; REV3L genotyping

**MF harness** (`tools/genotyping_qc/mf_harness.py`, 96 plates, tumour + testis
keys; medians over plates, rerun from scratch, identical to 4 Dec):

| Engine | rho | MAE pp | bias | AUC |
|---|---|---|---|---|
| species (baseline) | 0.18 | 13.6 | +4.0 | 0.65 |
| alleles | 0.39 | 17.2 | +11.0 | 0.86 |
| snp_frac2 | 0.39 | 16.0 | +1.7 | 0.79 |
| **snp_mass** | **0.50** | **12.3** | +2.3 | 0.85 |
| wt_rest | 0.39 | 23.2 | +17.4 | 0.82 |

- `snp_mass` works on Testis5 (rho 0.71–0.73, MAE 7–8) and Liver13 (0.72), and is
  middling on N170.
- It fails on P1F1 T170/L170: about 20 pp high, with no correlation. Suspect the
  standard placement there; the P1F1 template in `ctce_standard` isn't used by
  any harness engine yet.
- LN231/T231 read 36–56 pp low because WT runs with Homo2 there. Applying
  `WT_BAND` removes the bias (MAE 12.3 overall), but LN231 still has no
  correlation. T231 P2F6 reads about 38 low and is not in `WT_BAND`: ask Per
  which band WT runs with.

**REV3L** (Per's SNP project, 2009–2011, 157 runs): hand calls on scans
2202/2203 → `answer_keys/rev3l_genotypes.csv`. Only six runs carry a standard
(100309 Run02–06 and 110309 Run05, primers #672/#673). The template-placed
engine agrees with Per on 98.5% of wells; see `docs/GENOTYPING_ENGINE.md`.
Per's design rule for this and for mtDNA work alike: find the standard, then
read every sample homoduplex by its distance to it, like sizing against a
ladder, so new alleles or mutants show up as new positions. Later the same day, Per marked the standard on 090309 Run01 (#668/669). The
2009 #668 plates do carry it on Ch3, whatever their comments say. That gave
template REV3L_668, with allele 4 on its ladder at 0.62 of the span: genotypes
agree on 94.8% of wells over ten plates, and 41/49 of Per's allele-4 wells
match. Open:
- the false allele-4 calls in G04/F03/C04/D04 were ssDNA (Per's GUI re-check
  of 19 wells). They are now caught by the heteroduplex rule: a new allele needs
  its het's heteroduplexes. On #668, false 4s fell from 12 to 2 and genotypes
  are 95.7%. A third QC pass reproduced this but found no gain on the two
  held-out #668 plates, three wells made worse by faint heteroduplexes, and a
  5×-noise floor too weak for small allele-4 peaks. Next: fix the misplaced
  standards (090309 Run01 B10, F12 and nine more marked wells), block allele 4
  where the placement doesn't fit, raise `HET_MIN_SIGMA` and narrow the 1/4
  windows, judged on held-out plates only;
- placement fix (2026-12-08): the sample anchor now has an 11-scan lag and,
  in wells with clear product, every IS band with a strong sample peak counts.
  Per's marks: 45 → 50/56 within 3 scans. A homozygous new allele is a no-call
  ("standard misplaced?"). Genotypes are now #672 98.5% and #668 96.5% (0
  false 4s); held-out plates are 93.5%, and no well got worse. Still open:
  raise `HET_MIN_SIGMA`, narrow the 1/4 windows, and find out why 090309 Run01
  B10/F12 are called 2, not 2/4, now that they are placed right;
- 2026-12-08: a QC agent's double check confirmed the counts. A product rescue
  (≥150× noise) gave back 46 wells; held-out plates are 92.5%, but only 68.8%
  of Per-called wells get a call there (weak product);
- the September 2011 plates (most allele-4 calls) are missing from the disks;
- `tests/test_view_controls.py::test_shift_drag_slides_one_graph` is flaky
  (fails on unchanged code too, perhaps with other Limoncello windows open);
- the 151 runs without a standard need their own route;
- flagged wells to check with Per (row D notes, the two Brett II sheets, the
  "4" tallies on 060309).

## 2026-12-04: the 3D LCM key's layout, checked against the data

Paulo's LCM work (Excel folder): each 96-well plate is one tissue section
(one layer of the 3D block). The key `tumor_3d_scoring.csv` takes the wells
from the workbooks. The check is `tools/answer_keys/check_lcm_layout.py`,
and its output is `answer_keys/tumor_3d_layout_check.csv`.

**Exact check.** The coordinate files (`T170_MF.csv`, `N170_P1F1.csv`,
`13_P1F15.csv` …; x, y, z, MF, no wells) hold the workbook values under one
layout only. Every other layout matches no value at all.
- **A01** = x 1350, y 2070. **H12** = x 90, y 90. x steps down the rows
  (A→H) and y down the columns (01→12), 180 µm apart.
- **z = −(S − 1) × 12 µm.** Plate 1 = section S1 = z 0, S6 = −60, S16 = −180.
- All spots match for T170, N170 and Liver13.

The coordinate files hold some sections the workbooks don't, and they
disagree with the workbooks on others:
- LN231 P5F6: S21, S31 and S36 exist only in the CSV, and other sections
  match only in part (55–92 of 96).
- T231: the CSV layers S1, S2 and S4 don't match the workbook.

These were **not** added to the key: it isn't known which version is final.

**From the traces.** Each run is aligned on its STD, and trace height is
rank-correlated with the key's mutant % for the named layout and the 7
other layouts, against random shuffles of the wells. Of 90 runs:

| Verdict | Runs |
|---|---|
| Named layout confirmed | 45 |
| Inconclusive (too little MF contrast for this test) | 23 |
| Another layout fits better | 11 |
| No STD found | 6 |
| Too few scored wells | 5 |

The 11 to check:
- **N170 S41:** all three `_re_021215` runs. One copy is best rotated
  180°, another column-major. The strongest case.
- **N170 S21:** `_re_021215` Run01 only; Run02 confirms the named layout.
- **L170 S61:** columns reversed fits better.
- **T231 P2F6 S7:** both runs, weakly.
- **T231 P5F6 S1:** the 240915 run, weakly.
- **LN231 P2F6 S41 and LN231 P5F6 S46:** both already flagged as
  copy-paste suspects in the key.
- **LN231 P5F6 S56** and **Liver13 S31**, weakly.

The re-run plates (`_re_`) are over-represented. They may have been loaded
turned, or the re-run may hold a different set of spots.

## 2026-11-23: answer keys in place, and the plan for a general engine

**Data** (NVMe disk, `limoncello-data/`; the rules are in `answer_keys/LEGEND_DECISIONS.md`):
- **Catalogue rebuilt:** 7,770 runs, now including `from_mybook` (348) and `from_sids` (69), which were skipped before.
  - Script: `tools/answer_keys/merge_catalog.py`.
  - The content fingerprint reads only the first 64 KB, so it can't tell a renamed copy from the original. For example, `120618_#1_P7F9_STD#2_Arstad Run02` (MyBook) is `120618_#2…`'s data under a new name. **The sample is #2.**
- **Rulings on the paper sheets (operator):**
  - red "0.0" = WT;
  - "Dårlig PCR" = no PCR, the block is not scored;
  - "OBS template" = the call is kept;
  - a strike-out = re-evaluation (crossed out with nothing instead = WT).
- **Lavage 2015 + Christian's Excel** (`add_lavage_excel.py`):
  - The paper is the primary record; an empty Excel cell = not entered.
  - Excel code 3 "neg" = no PCR product.
  - The key now carries a sample ID per well.
  - **P1F5:** Excel put plate 2's failed PCR under plate 1, and the runs confirm the paper.
- **Expert quantitative keys: fractions from peak heights picked by hand** (the operator and Paulo, every electropherogram):
  - `testis5_3d_p2f1/p2f2_scoring.csv`, ~3,100 spots (M1 = WT, M2… = mutants, up to 3 per spot);
  - `tumor_3d_scoring.csv`, ~4,900 spots: T170 breast tumour + N170 node + L170 liver met (P1F1), T231 bladder + LN231 node
    (= M231/Met231; P2F6, P5F6), Liver13 (P1F15). Excel "Fractions" = the WT share.
  - Builders: `tools/answer_keys/build_testis_3d.py`, `build_tumor_3d.py`.
  - LN231 P2F6 S41/S46 and P5F6 S46 share ~30 identical values, probably copy-paste; they are flagged.
  - The workbooks space slices evenly; sections are 12 µm apart (`z_by_section`).

**Height vs area (operator):** a correctly drawn area = the molecules that passed the detector, and is more accurate than height.
Plan:
1. The engine measures **both** on the same peaks.
2. Check its *height* fraction against the hand heights. This tests the peak picking.
3. Then measure area vs height, to get a correction per fragment.

**Design for the general engine** (agreed direction; no end-to-end ML):
1. **Signal:** baseline, sample channel, alignment on the STD (or on each well's own main peak; without a STD, peaks drift by up to 300 scans between capillaries).
2. **Product present?** Main-peak height and cleanliness against the plate.
3. **WT shape from the plate itself:** the median of its most ordinary wells. This works when every sample carries a *different* mutation (mutation scans), which a fixed list of peak positions cannot handle. Fall back to a library WT shape when most wells are mutant (LCM tumour plates).
4. **Extra peaks beyond the WT shape:**
   - 2–3 sharp peaks after the main peak = mutant;
   - heteroduplexes only = low MF;
   - stutter and the +A shoulder must not count.
5. **Fit and quantify:** areas and heights → p.
6. **Call:** WT / LOW / MUT / no PCR, from a small classifier on those numbers, trained on the paper keys. Validate leaving out a whole study at a time.
7. **GUI:** a review queue sorted by confidence; corrections feed the library and the training set.
8. **First:** a harness that scores the engine against every answer key.

**Prototype** `ctce_consensus_prototype.py` (steps 2–4 only; Lavage plates, against the paper key):
- **No PCR vs WT** by main-peak height: AUC 0.83–0.99 on 8 of 9 plates.
- **MUT/LOW vs WT:** AUC 0.57–0.96 (P1F13 p1 0.96, P2F2 p2 0.87, P2F6 p2 0.80).
- **Why it misses:** messy no-PCR wells crowd out the mutants, so the product test must come first. Stutter-aware extra-peak scoring is the main thing left.
- **P1F13 plate 2 is inverted** (the paper's no-PCR wells have *taller* product than WT, AUC 0.008), so a plate mix-up is suspected. Check it in the GUI.
- **The 090215 P2F1/P2F2 Lavage runs** may not be the runs that were scored: the sheets are dated 19.03.15.

**Latest (work PC, 2026-11-19 evening): towards one general engine.** The operator's requirements:
- The engine must work for any fragment.
- It reports a **directional variant-2 fraction from 0 to 1**. LCM wells (~30 cells) span the whole heteroplasmy range, and SNP plates are hom1/het/hom2.
- A lone homoduplex gives 0 or 1.
- Runs with the internal standard (STD) need no marks.

Findings:
- **Today's species search is #19_20-specific.** On rs1695 T9 it found 48 of the 306 species the standard marks. It assumes:
  - Homo1 is the largest peak;
  - the heteroduplexes lie 1.5–4 Homo1→Homo2 distances after Homo1;
  - a band around the primer peak.
- **The block measurement carries over.** Placed by the standard, it gives MF within 0.04 (mean) of `tests/data/rs1695_measured.csv`.
- **A general fit works.** It learns the plate pattern as spacing ratios between the four species, fits it per well on prominent clusters, snaps to real candidates and checks chemistry (the larger homoduplex is never much smaller than a heteroduplex).
  - On T9 it gives MF mean |diff| 0.012, with 96 % of wells within 0.05.
  - On T5 the plate-learned pattern matched T9's, and MF came within 0.05 in 81 % of wells.
  - T2 did badly in that test, but its pattern (≈1.088 / 1.108) was probably right: the operator's marks at 55 °C give heteroduplexes at 1.076 / 1.086, against 1.134 / 1.174 on T9 at 54 °C, so the spacing moves a lot with temperature. The failure came from wrong simulated "marks", which put Hetero1 and Hetero2 at the same place.
  - **Agreed design:** the operator clicks Homo1 → Homo2 → Hetero1 → Hetero2 on ~6 wells per fragment and temperature (heterozygous wells on SNP plates). Learn the pattern from those, fit every well.
  - Scripts: `NVMe Disk/limoncello-data/ctce/scripts_20261119/` (`gfit.py`, `rs_IS.py`, `rs_fitscore.py`).
- **Standard (STD) detection, scored against the operator's GUI clicks** (197 wells, 8 plates): 155 exact (≤ 3 scans), against 38 for the old single-channel search.
  - **Rule:** exclude the sample's own channel (the strongest; heterozygous samples also make four peaks), search every other channel (no dye matrix is applied, so the standard bleeds and the operator marked whichever channel showed it best), skip clipped copies, take the strongest clean quartet.
  - **Still wrong:**
    - IL10, where the heteroduplex bands are 5–7 scans apart and the 9-point smoothing in `genotyping._is_candidates` merges them;
    - a weak heteroduplex band, which pulls in a later stray peak (CYBA N1).
  - **Needs the operator's OK:** the fix goes into `genotyping.py`, which the genotyping auto-caller shares.
  - **Fragments:** `oy_standard_survey.csv` ranks them; rs1695, ABCC2, CYBA and GSTM1 have the cleanest standards.
- **Answer key:** only the operator's clicks in Limoncello's Genotyping tool.
  - Here: `~/Dokumenter/IS.csv`, `RS1695_T9_IS_Peaks.csv`, `CYBA_N1_A01_C04_IS_Peaks.csv`.
  - At home: `library/*.json`, including a 96-well rs1695 plate. `library/` is gitignored, so bring it over.
  - **Not usable:** `~/CE/90_genotyping_tools/is_peaks_*.csv`, an older tool that writes the same positions in every well.
- **Two-temperature test:** T1 is not usable (no standard at 56 °C, smeared traces). Use `OY_rs1695gradient_150910` (57 °C / 59 °C).
- **LCM failed PCRs** (primer and primer-dimer only) need a rule. On `080419_MIT97_P1F14_96spots_LCM` the peak positions show no clean gap between the primer region and the product, so ask the operator to mark a few failed and a few amplified wells first.
- **More answer keys:**
  - `excel_peaks/C276_C528/` (Excel: nine named slots per well, with positions, heights and areas); the raw runs aren't on the disk yet.
  - `Chris_96` (279 runs): real tumour mutations scored by eye, no standard.
- **New in the program (uncommitted, tests pass):** `analyzer_core.temperature_cycling` — a cycled run makes the current ripple — shown as "Temperature cycling" in Run info.
- **Data:** see `NVMe Disk/limoncello-data/README_DATA.md` (catalogue, by-kind index, 110 GB of verified duplicates removed).

**Earlier (home, 2026-11-18 night):** open item 1 below was done at home, committed in `eb1ff7a`.
- **First thing at work:** pull, then run the benchmark with `--plate "021123_mt_nucl_#19_20"`.
- **Check 021123's colder Homo1** (the operator's drag at Run01 A01 is 2307–2375).
- **Check the "temperatures disagree" flag:** see which wells it fires on, and whether those are the ones the operator had in mind.
- **Home PC files:**
  - The scratch scripts (plots, diagnostics) were saved to `/home/tv/limoncello_work/ctce/` before a restart.
  - `/home/tv/limoncello_work/ctce_flat_links/` holds symlinks to the run folders, usable as `--data`.

## Where it stands
The engine matches the hand drags on 16 marked runs: on average the engine
minus drags difference is +0.000, and the mean absolute difference is 0.012.
The marked runs cover:
- **Plates:** 010823 and 021123 #19_20.
- **Wells:** A01, A02, A03, A05 and A06.
- **Runs:** both runs of each plate.

| Plate | Expectation | Result |
|---|---|---|
| 021123 #19_20 (96 replicates; col 12 = 20 µl PCR) | one fraction everywhere | 92/96 wells, median 0.129, robust CV 0.21 (was 0.34) |
| 010823 #19_20 dilution curve (cols 1–12, rows = replicates) | flat across the dilution | 92/96 wells, column medians 0.093–0.125, median 0.109 |

Reproduce with:
```bash
python3 ctce_marks_benchmark.py --data "<folder with the run folders>" \
    --marks "docs/ctce_marks/More_measure_#19_20.csv" \
    --plate "021123_mt_nucl_#19_20" --plate "010823_mt_nucl_#19_20_dil_curve"
```
- `docs/ctce_marks/` holds a snapshot of the drags. The live file is
  `More_measure_#19_20.csv` in the repo root, and it is not committed.
- On this machine the data is in `/run/media/per/NVMe Disk/CTCE data/`, with 25 run folders:
  - #19_20: 010823, 021123, 031123 T5 LCM, 040723, 110523 PFU and 130323;
  - the OY rs1695 runs.
- At home the plates are under `/media/tv/Bilder og Data/tv/Nedlastinger/mtDNA …`
  (see the old notes). 021123 may not be there.

## Naming (from the operator)
- **Species:** primer peak, Homo1, Homo2, Hetero1, Hetero2 (formerly Hom2/Hom3/Het4/Het5).
- **"Hetero1+2":** the two heteroduplexes merged into one block. It counts once.

## Rules now in the engine
- **Block:** a species is its main peak plus its whole Taq +A stutter cluster.
  - The stutter cluster is about 15–22 scans after the main peak, is often a doublet, and can be as tall as the main peak.
  - `_back` takes the *tallest* peak near the stutter offset, not the first bump.
  - It then follows the stutter's tail through its own sub-peaks down to a real valley (below 20 % of the stutter peak).
- **Baseline:** every block has its own straight line, split at the valley, as dragged.
  - Heteroduplexes that have begun to merge (valley above 20 % of the smaller peak, `MERGED_VALLEY`, was 50 %) are **one area under one line**, split at the valley only for display (operator, 2026-11-19: each heteroduplex counts half towards the homoduplexes, so the split does not matter).
    - Robust CV: 021123 0.23 → 0.21, 010823 0.25 → 0.23, 040723 0.22 → 0.20.
    - The drags were made as two areas, so the engine now sits a little above them: mean |diff| 0.0116 → 0.0156, mean +0.005.
- **Heteroduplex candidates:**
  - They are grouped into doublets (gap ≤ 12 scans).
  - A run of 3+ peaks over 18+ scans is both heteroduplexes, split in the middle.
  - A cluster counts as stutter only if it lies one stutter offset after another cluster *and* is < 60 % of its height.
  - The two heteroduplexes are the pair with the most equal areas.
- **Presence (`present_species`):** Homo2 and each heteroduplex need ≥ 25 × noise and FWHM ≤ max(4 × Homo1's, 20 scans), so broad bumps are not species.
- **Fraction (`minor_fraction_named`):** p = (Homo2 + ΣHet/2) / total, from whatever is present.
  - **Homo2 absent** (low p, ~p²): p rests on the heteroduplexes.
  - **Few heteroduplexes** (dilute wells; the PCR is still running at the end, so there is little re-annealing): p rests on Homo2 / (Homo1 + Homo2).
  - **A lone narrow heteroduplex:** it stands in for its partner.
  - **A lone wide one** (≥ Homo1's block): it is "Hetero1+2".
  - **Neither Homo2 nor a heteroduplex:** **below detection, no number** (the operator's wish: no forced numbers).
- **Temperature:** measured at the temperature that resolves the species best.
  - Replicate runs there are averaged.
  - Averaging the other temperature in made it worse (robust CV 0.19 → 0.34): the heteroduplexes merge or shift at 56 °C.

## Open items, roughly in order
1. ~~**Homo1 at the colder temperature**~~ (worked on 2026-11-18 at home, on 040723 at 54/55 °C and 130323 at 53/54/55 °C; 021123 was not available there). Peaks move over one another as the temperature changes, which caused four kinds of error:
   - **Homo1 called static.** Between close temperatures Homo1 barely moves, so the runs paired it with itself and marked it "static". The engine then took a small peak before it (040723 A03: MF 0.202 → 0.146).
     - Fix: a static-marked candidate at least `HOMO1_OVER_STATIC` (3×) taller than the best other one is still Homo1.
   - **Homo2 lost to a small bump on its rise.** The footprint runs from 10 scans before a peak to 30 after, so a small bump on the rise of Homo2 borrowed its area (H01: a 234-high bump beat a 7433-high Homo2).
     - Fix: a Homo2 candidate with a peak more than twice as tall in its footprint is skipped. Outliers moved toward the plate value (F12 0.004 → 0.095, G12 0.005 → 0.123); 040723 column 12 went from 0.075 to 0.128.
   - **Wrong heteroduplex stutter offset.** The heteroduplex stutter offset is now taken from Homo2, not Homo1 (Homo1 +24 vs heteroduplexes +13–16 on 040723).
   - **Wrong cluster main peak.** A cluster's main peak is its first *big* peak, not a small bump before it. 040723 A01 is now 2527 / 2671 / 2818 / 2865, as the operator marked.
   - **New check: "temperatures disagree".** Every well is also measured at the plate's other temperatures, where they resolve the same species, each ≥ 1 % of the total. A well whose MF *relative to that temperature's plate median* moves by more than `TEMPS_DISAGREE` (×1.3) is flagged, naming the species whose share moved most. On 040723 4 of 29 checked wells are flagged; one is A01, at its Hetero2 (the extra bump the operator found hard to leave out). On 130323, at 53–54 °C a broad peak sits under Homo2. The MFs are stored in `WellResult.mf_by_temperature`.
   - **Benchmark at home** (010823 drags + plates):
     - drags: mean |diff| 0.0054 → 0.0045;
     - 010823: 95/96 wells, robust CV 0.28 → 0.25;
     - 040723: robust CV 0.25 → 0.22.
   - **Still to check at work:** whether 021123's colder Homo1 (operator's drag 2307–2375, 68 scans wide) is now right, and whether the flag fires on the wells the operator had in mind.
2. **Heteroduplex pairing** (fixed 2026-11-19 at work).
   - **The shape:** each heteroduplex is a doublet, its main peak plus its +A stutter 8–16 scans on. The gap inside a doublet overlaps the gap between the two doublets (11–16 scans), so the old "≤ 12 scans is one doublet" rule failed:
     - 021123 Run01 A05 paired Hetero1 with its own stutter;
     - 021123 Run02 A01 lost Hetero2.
   - **Pairing fix:** peaks are now paired in order (`HET_DOUBLET_SPAN` = 18), which matches every operator mark.
   - **Width fix:** `_fwhm` now stops at a valley, so a merged peak is no longer taken for a broad bump.
   - **021123 robust CV:** 0.21 → **0.15**, 95/96 wells.
   - **010823:** 0.23 → 0.26. Columns 2–3 rose to about 0.137 now that both heteroduplexes are found; the dilute columns 7–9 stay at about 0.08–0.09 (item 6).
   - **040723:** 0.20 → 0.21.
   - **Block ends:** the operator ends heteroduplex drags at the knee where the steep fall meets the slow tail. The engine goes on to the floor.
     - Knee ends were tried (fall < 2–7 % of the peak per scan). They made every plate less even (010823 0.26 → 0.27–0.34), so the full extent stays.
     - Because of this the engine reads above the drags (mean +0.008, mean |diff| 0.0175).
   - **Colder Homo1** (021123 Run01 A01) is no longer too large: the block is 2311–2354 with 318.7 k, against the drag's 2307–2375 with 360.6 k.
   - **"Temperatures disagree"** on 021123 (before the pairing fix) fired on:
     - B01 (Hetero1);
     - C02 and C06 (Homo2 at 56 °C).
     - Ask the operator whether these are the wells meant.
2b. **Baseline correction** (2026-11-19, operator's wish for an objective area):
   - **The tick box:** "Baseline" in the view bar (also View → Baseline correction, with View → Baseline window…).
     - It takes the slow background off every trace shown, using `analyzer_core.background_baseline`, the same morphological opening as the engine's `hump_baseline`, 101 scans by default.
     - Drags measure the corrected trace and are measured again when the box is toggled.
     - The CSV records it in its `baseline_correction` column.
   - **Engine:** measuring on hump-corrected traces made no difference: robust CV within ±0.01 at windows 101/201/301. The block lines already follow the background, so the engine is unchanged.
   - **Next:** the operator re-drags 021123 A01–A05 with the box ticked, then the benchmark is rerun against those drags.
3. **021123 Run01 A03:** the heteroduplexes are ~40 % above the drags (17–20 k vs 12.5 k), which gives p 0.138 vs 0.121. The pairing is right; the difference is the block-end convention (item 2): the engine ends at 2751 against the drag's 2735, and its line runs lower. Decide with the operator which convention is right.
4. **021123 Run02 A03 / A05:** the operator placed 3 marks. Their Run02 A05 Homo1 of 39 631 looks like another peak. Ask before using them.
5. **Use the temperature shift between the two runs to *identify* species** (operator's hint), for example to confirm Homo2 in wells where it is weak. Do not use it for quantifying.
   - **Caveat:** on 010823 both runs say 55 °C in the files (Temperature 55, comment "CTCE (55-52)").
6. **Set the detection threshold** (`SPECIES_HET_MIN` = 25 × noise) on the dilute columns (010823 cols 7–12) once there are drags there. 010823 A05: the operator marked a Hetero1 doublet at 2745–2769 whose peaks (232 and 182) are below the 265 threshold, so the engine finds only Hetero2.
7. **The CTCE window** (`sequence_analyzer.py`):
   - show the new names, "below detection" and "Hetero1+2" in the table and the graph labels;
   - show the primer peak label.
8. **rs1695 runs with the internal standard** (OY_rs1695_T1…T10 in "CTCE data") still need testing. These are 4-dye genotyping plates (ET-ROX, FAM, NED, HEX).
9. **Other plates to try:**
   - 040723 dilution (54/55 °C);
   - 110523 PFU (Pfu adds no A, so it is a stutter-free control);
   - 031123 T5 LCM (real samples).

## Tests
- `tests/test_ctce.py`: 17 tests (+ Homo1 marked static by the other temperature, a bump on Homo2's rise, merging heteroduplexes as one area, doublets paired in order, width stopping at a valley).
  - The synthetic species test now expects the drag convention for overlapping heteroduplexes (the sum reads low).
- The full suite passes.

## 2026-12-11: GUI step 2 done on branch `gui-step2-wip`

Step 2 ("one result set") is written and tested on the home PC; see
`docs/GUI_REVIEW.md`, "Step 2". Genotype plate (Ctrl+G) now feeds the table
(new genotype column), the plate map (docked in the sidebar, Ctrl+P, "2/4"
in purple), the overlay and Save. Corrections keep the engine's answer and a
history, and can be reverted. Tests: `tests/test_one_result_set.py`.

Later the same day a second review (three agents: code health, menus /
layout / fonts, features / files / shortcuts) was done and its first three
groups fixed on the same branch; `docs/GUI_REVIEW.md`, "Second review",
lists what was fixed and what is still open. In short:
- both genotyping commands keep corrections (`_adopt_results`); Save writes
  what the table shows; the overlay keeps its zoom after an edit;
- quitting with unsaved picks asks; Ctrl+S is safe with Caps Lock; sizing
  saves after it runs; one save dialog (`_ask_save`) suggests
  run_what_date and remembers folders;
- sidebar panes with dividers, scrollbars on every list and table, a
  settings dialog whose buttons stay in view.

Before merging to `main`:
1. run Genotype plate on 090309Run01 with template REV3L_668 on the work PC
   (the data disk is not at home) and check that the table, the map and the
   overlay agree;
2. run the full suite there too: the 55 tests that need the disk (e.g.
   `tests/test_auto_genotype_ui.py`, whose column test now expects ispeaks
   at `#13`) were skipped at home;
3. look at the window once: the new sidebar panes and table scrollbars.

A third batch the same day fixed the remaining "does not do what it says"
items (Space / Home while typing, Esc in every dialog, Show hidden, Wrap
rows tick, overlay wheel zoom, naming), added menu items for engine features
(Library contents, QC report, Sized peaks table, installed parts in About,
dye-overlap crosstalk), calls from hand-picked peaks, and faster paging;
see `docs/GUI_REVIEW.md`, "Third batch".

Next, from the open list in `docs/GUI_REVIEW.md`: text size / theme, then
Ctrl+F / Ctrl+C / F2 and Open recent, then the menu tree.

## 2026-12-13: where to pick up at work (branch `gui-step2-wip`)

**Start:** `git fetch && git switch gui-step2-wip && git pull`. Everything
from home is pushed; nothing is merged to `main` yet.

Done at home since 2026-12-11 (details in `docs/GUI_REVIEW.md`, "Fourth
batch"): nature photo back on the empty view, Colors box shows whole names,
Smooth ▾ option next to Baseline, Add data folder no longer freezes the
window (and Quit closes it), each opened run and its files share a pale
colour in the left lists. Full suite at home: 544 passed, 55 skipped (the
skipped ones need the data disk).

**To do at work, in this order:**
1. `~/.venvs/limoncello/bin/python -m pytest -q` with the data disk mounted:
   the 55 skipped tests must pass too (e.g. `tests/test_auto_genotype_ui.py`
   expects ispeaks at column `#13`).
2. Open 090309Run01, Genotype plate (Ctrl+G) with REV3L_668: table, docked
   plate map (Ctrl+P) and overlay must agree; edit one call, revert it, Save
   genotyping table (Ctrl+S) and check the CSV.
3. Look at the window once on the work screen: sidebar panes, run colours
   with several runs open, Colors box, Smooth ▾ on a noisy trace, Add data
   folder (zenity) then Quit while it is open.
4. If all is well, merge: `git switch main && git merge --no-ff gui-step2-wip
   && git push`.

**Questions still open from home:**
- MB4000 "only 9,500 scans": every demo .rsd has 9,965 scans and all are
  drawn (checked A01 in raw, processed and esd views). If it still looks
  cut on a real well, note the well, the view and the scan boxes; Home resets
  a kept zoom.
- Is the window still too white? Offered: a soft grey or pale lemon
  background instead of pure white.

**Next work after the merge** (open list in `docs/GUI_REVIEW.md`): text
size / theme (View ▸ Text size, 9 pt floor), then Ctrl+F / Ctrl+C / F2 and
Open recent with remembered Data folders, then the menu tree.
