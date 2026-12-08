# SNP genotyping engine (`snp_genotyping.py`)

Started 2026-11-27. The engine calls SNP genotypes from CTCE runs that have a
four-peak internal standard (STD), with no marks.

## What a well looks like

The standard is the SNP fragment as a heterozygote, run in its own dye. It
shows four bands, always in this order:

    Homo1 → Homo2 → (long gap) → Hetero1 → Hetero2

The two heteroduplexes can run so close together (5–12 scans on ABCC2 and
IL10) that they merge into one band.

The sample is the same fragment in another dye. It runs 6–15 scans ahead of
the standard. The calls are:

- **hom1:** a band at Homo1 only.
- **hom2:** a band at Homo2 only.
- **het:** both homoduplexes, at any ratio (allelic imbalance is flagged
  `ai`). When the heteroduplexes resolve, their band(s) are present too.

## How the engine works (per plate)

1. **Channels.**
   - The sample is the plate's strongest dye.
   - The standard is looked for first in the channel least like the sample,
     by the plate's median correlation with the sample channel. This matters
     because the sample bleeds strongly into Channel 1, and in a het that
     bleed copy has four bands too.
2. **Spacing, by plate vote.**
   - Each well proposes ordered band sets from its 14 strongest
     standard-channel peaks. The spacing most wells reproduce wins.
   - A proposal only counts if:
     - Homo1→Homo2 is 45–200 scans;
     - Homo2→Hetero1 is 120–330 scans and at least 1.3 × the first gap
       (Per's marks: 49–140 and 135–291 over six genes);
     - its weakest band is at least 30% of its strongest (one fragment, one
       amount);
     - no band except Hetero2 is a satellite, i.e. has a peak over twice its
       height within 30 scans before it;
     - the sample has a peak beside Homo1 or Homo2 that is at least half the
       biggest sample peak in the standard's stretch.
   - The four-band pattern wins over the three-band (merged) one when it has
     60% of the wells and either 75% of the vote strength, or it explains the
     three-band pattern as "Hetero1 skipped".
   - A four-band proposal whose fourth band is just the satellite every band
     has is rejected.
3. **Validation.**
   - A candidate standard is kept only if the sample sits beside it, not on
     top of it. The plate's sample offset must be at least 3 scans; an offset
     of about 0 means a dye front or bleed-through.
   - A plate whose PCR failed has no product to anchor on. The standard is
     then looked for without the anchor, and the plate note says so.
4. **Placement in each well.**
   - Spacing varies between capillaries (on T9, Homo1→Homo2 runs 57–100
     scans), so every (H1, H2, Het) set is scored:
     - by its weakest and mean band height;
     - minus a soft penalty for each gap's log-ratio to the plate's;
     - plus bonuses when the sample sits beside a homoduplex, and when the
       partner heteroduplex is where the plate puts it.
   - The partner is searched on both sides, because the band placed as
     Hetero1 may really be Hetero2.
5. **Sample.**
   - The standard's crosstalk is subtracted from the sample channel. The
     bleed fraction is the smallest sample/standard ratio at the standard's
     band scans.
   - The plate's sample offset is learned.
   - Peak heights are read at Homo1, Homo2 and the heteroduplex band(s), in
     units of the noise.
6. **Call** (`call_well`):

   | Condition | Call |
   |---|---|
   | stronger homoduplex below 40× noise | no-call ("no product") |
   | minor/major homoduplex ≥ 0.40, **or** ≥ 0.05 with the heteroduplex band ≥ 0.20 × the major | het (`ai` flag if minor/major < 0.33) |
   | otherwise | hom1 or hom2, by the stronger homoduplex |

   Each row also has `frac2`, the Homo2 share of the homoduplexes. It runs
   from 0 to 1 and is directional, as the LCM work needs.

## Alignment on the standard

`align_plate(arrays, rows, method)` resamples every well onto the plate's
reference axis, using the standard bands the engine placed in each well. The
reference is the plate's median position of each band. `align_map` gives a
single well's mapping. The methods are:

- **piecewise** (default): exact through every band, straight lines between
  them, and the affine slope beyond them.
- **affine**: a shift plus a stretch, fitted to the bands.
- **scale**: Per's 2005 CEQ 8000 normalisation (`KINGSTON/Report.pdf`,
  "Calculations"): each time divided by the sum of the four standard peak
  times, so one factor per well.

The check uses things the alignment doesn't fit: how tightly the sample's
main peak lines up across the hom1 and hom2 wells, and how well three bands
predict the fourth. Means over the 12 scored plates:

| Method | Sample peak spread (MAD, scans) | 4th band from 3 (median error, scans) |
|---|---|---|
| none | 84.9 | – |
| shift (Homo1 only) | 5.4 | – |
| scale (2005) | 9.5 | 10.4 |
| affine | 5.8 | 7.0 |
| **piecewise** | **2.3** | **6.6** |

A single scale assumes migration time starts at zero. On the MegaBACE plates
the capillary-to-capillary drift is mostly an offset plus a stretch, so even
a plain shift beats it. Piecewise wins.

`tools/genotyping_qc/overlay_plate.py RUN OUT.png` draws a plate before and
after alignment, coloured by call. On T9 the 96 wells go from an 800-scan
spread to one stack per species.

## Answer keys

Two files in `limoncello-data/answer_keys/`:

- **`snp_genotypes.csv`** (Per's hand calls, 12 plates, 1,138 wells).
  - Built by `tools/genotyping_qc/build_snp_key.py` from three sources:
    - `~/Dokumenter/Genotype_*.ods` (ABCC2 N11, CYBA N2 at 59 and 60 °C, rs1695 N1);
    - the old GUI's `Genotyping.xlsx` (rs1695 T1 and T5, IL10 N2, ABCC2 N1,
      CYBA N1 Run01/Run02, GSTA1 N1; code 4 = het);
    - the T9 plate key.
  - The run names were matched to folders. "Run1" is Run01; ABCC2 N11 is the
    010910 run.
- **`snp_std_marks.json`** (Per's standard marks, 17 runs, 1,111 wells).
  - From `~/Dokumenter/IS.csv` and the mark library on
    `78B0C7DE1FA7081C/electropherogram/library/`. The library marks name the
    species.
  - Three marks mean Per saw the heteroduplexes as merged.
  - The `result` calls stored in that library were made by the engine, not
    by Per, so they are not used as a key.

## Results

Run with `python tools/genotyping_qc/benchmark_snp.py --placement`. The raw
runs are read from `/run/media/per/78B0C7DE1FA7081C/OY`.

| Engine | Calls agree with Per | Standard placed as marked |
|---|---|---|
| `genotyping.auto_genotype`, no marks | 238/1,138 = 21% | – |
| old plate model seeded by a plate vote | 644/1,138 = 57% | – |
| **`snp_genotyping`** | **1,079/1,138 = 94.8%** | **963/1,111 = 86.7%** |

The call thresholds were chosen with each plate left out in turn, and came out
the same for 10 of the 12 plates. That leave-one-plate-out score is 94.3%.

Calls per plate:

| Plate | Agree |
|---|---|
| rs1695 T5 | 96/96 |
| IL10 N2 | 95/96 |
| ABCC2 N1 | 94/96 |
| CYBA N1 Run01 | 87/89 |
| CYBA N1 Run02 | 88/91 |
| rs1695 T9 | 92/96 |
| GSTA1 N1 | 90/94 |
| rs1695 N1 | 91/96 |
| ABCC2 N11 | 88/96 |
| CYBA N2 59 °C | 87/96 |
| rs1695 T1 | 87/96 |
| CYBA N2 60 °C | 83/96 |

Most of the disagreements left are of four kinds:

- **Very low AI hets** (rs1695 N1 D03 and E06, T9 G09 and G10): the minor
  homoduplex is 1–3% of the major, which is at the noise.
- **Wells Per left uncalled** because the standard was missing or the run
  bad ("no STD", "0"). The engine doesn't check the standard's own strength
  yet.
- **rs1695 T1:** a weak plate, smeared at 56 °C.
- **CYBA homozygotes with a large stray band at the heteroduplex position.**

## Open

- **Failed-PCR plate, fixed (2026-11-27).** ABCC2 N2 160910 had 16 false
  calls: in those wells the standard was placed on the primer front, where
  the sample's own primer peaks sit. Now any well whose Homo1 lands more
  than 450 scans from the plate's median Homo1 is placed again within that
  window (`POSITION_WINDOW`; Per's marks show real standards up to ~490
  scans off, the fronts ~800). The plate now has 1 call left (E09, a large
  sample peak right at Homo2, possibly a well that worked), and the standard
  is placed as marked in 84 of 93 wells (was 75). A stricter per-well test
  (product beside the standard, not on it) was tried and dropped: it also
  no-called 47 of rs1695 T1's hand-called wells, where the standard is weak
  at 56 °C.
- **Per-well standard check, done (2026-11-27).** Each well's standard
  strength is measured relative to the plate's typical standard (`std_rel`
  in every row).
  - Under 5%: no-call, "no internal standard in this well". That's Per's
    "no STD". All 38 wells it no-calls on the 12 plates are wells Per left
    uncalled.
  - Under 22%: the call stands but is flagged `weak-std`. 8 of the 19
    flagged wells disagree with Per, against 5% elsewhere, so the flag
    points at wells worth a look.
  - A stricter cut-off would cost as much as it gains: Per calls wells with
    a weak standard when the product is clear (ABCC2 N11 A01 and B01, with
    standards at 7% of the plate's).
  - Calls agree on 1,079/1,138 = 94.8%.
- **Areas next to heights.** Per's rule is that a correctly drawn area is
  the better measure.
- **Dye-overlap matrix.** `genotype_plate(..., matrix="peaks")` removes the
  plate's own dye overlap first (`spectral.matrix_from_peaks`).
  - **Channel choice (2026-11-27).** Every channel but the sample's is voted
    on, and the strongest vote that passes the checks wins. The checks are
    that enough wells agree and that the sample sits beside the standard
    (offset ≥ 3 scans, so not a bleed copy or a front). The old rule, "the
    channel least like the sample first", picked an empty channel on the
    CYBA plates once the bleed was removed.
  - **On raw traces** (the default) this gives 93.8% (was 94.3%). On CYBA it
    now reads the standard's copy in Channel 1, where the standard's dye
    reads at about 43%.
  - **On corrected traces** it gives 92.7% (was 79–81%), and it finds the
    standard on its own channel, Ch3, on every plate.
  - **Still worse with the matrix:** rs1695 T1 (71/96 against 83/96), and
    standard placement on several ABCC2 plates (72% overall against 86%).
    So raw traces stay the default.
- **GUI:** an "Automatic" mode in Auto genotyping that uses this engine.
- **More keys:** the old GUI's `genotypes_OY_*.csv` cover about 10 genes but
  are not usable as a key (same positions in every well). More of Per's hand
  sheets would widen the test.

## Template-placed assays: REV3L #672/#673 (2026-12-07)

**The assay.** REV3L SNP genotyping (2009–2011) has 157 runs, and six of them
carry an internal standard: 100309 Run02–06 (lymphoma) and 110309 Run05 (normal
blood), all with primers #672/#673. The standard is NED on Ch3 and the sample
is FAM on Ch2. Per's hand calls are on scans 2202 and 2203 (`~/Nedlastinger`).
They are transcribed into `answer_keys/rev3l_genotypes.csv`: 74 plates and
7,104 wells, with `rev3l_pages.csv` listing every page. In Per's notation:

- 1, 2, 3 or 4 alone is a homozygote for that allele.
- A pair such as "1/2", "12" or "2/4" is a heterozygote.
- "—" is not called and "÷" is no PCR.

**Why the vote failed.** The standard's long gap is no longer than the first
(about 215/210/95 scans), which `G2_MIN_RATIO` (1.3) rejects. Homo1→Homo2 is
also above 200 scans. Once those limits were loosened, the primer region's humps
on Ch3 fitted the same spacing, and the vote took them. On the four runs with
sheets the vote then agreed with Per in 5–94% of wells.

**Template.** `genotype_plate(..., template="REV3L_672")` places the standard
from `ctce_standard.TEMPLATES["REV3L_672"]`:

- **Band shares** 0.413 / 0.406 / 0.181 of a span of about 521 scans, from
  Per's marks on 100309 Run03 (9 wells) and Run04 (19 wells).
- **Homo1 window** 2500–3300 scans. This holds for the 2009 run settings only,
  and it is what keeps the search out of the primer region. The sample's last
  major peak, the product support and the agreement between wells were each
  tried as a rule, and none of them separated the regions on a plate without
  product.
- **`refine`** moves a band onto a clearly taller peak within 25 scans (at
  least 1.3× taller). The shape fit can otherwise prefer a small shoulder.
  Placements within 3 scans of the marks went from 18/28 to 23/28.

**Product check.** On template assays the stronger homoduplex must be at least
2× the standard's band height (`PRODUCT_OVER_STD`). Without it, the standard's
crosstalk into Ch2 on a plate with no product (110309 Run05) reads as a het at
both bands: 43 hets before the check, 5 after. It is not applied to the voted OY
plates, whose strong standard would drop good wells (94.8% → 84.3%).

A homoduplex of at least 150× noise counts as product whatever the standard's
height (`PRODUCT_SURE_SIGMA`, added 2026-12-08). The QC agent found that the 2×
rule threw out wells with plenty of product on plates with a strong standard.
On 110309 Run05 the tallest crosstalk "product" is 106× noise, so that plate
stays as it was. Over 18 REV3L plates the rescue gave back 47 wells: 41 agree
with Per, 5 differ, and Per left 1 uncalled. That is 89%, below the usual 94%.
- **Margin:** 106 against 150 is only 1.4×, with one negative plate.
- **Template:** that safety holds only with the right template. Run with
  REV3L_668, 110309 Run05 gets 28 calls whatever the threshold.
- **No natural cut:** agreement is flat from 110× to ∞; the threshold trades
  coverage against that risk. Lowering the 2× itself did not help: at 1×, the held-out
plates fell from 93.0% to 91.3% and Run05 gained false calls.

**Alleles beyond Homo2.** Per numbers the alleles in migration order: 1 =
Homo1, 2 = Homo2, 3 = the next homoduplex, 4 the one after that. That
numbering belongs to the *assay*, not the plate. Allele 4 is the second
homoduplex past Homo2 even on a plate without allele 3, so a plate cannot name
it from its own peaks.

`_extra_alleles` finds sample homoduplexes between Homo2 and the
heteroduplexes, leaving out Homo2's +A stutter. Each one's position is its
distance from Homo1 as a share of the well's own standard span, read like a
size off a ladder. Measured in the plate's typical Homo1→Homo2 gap, Per's
allele-4 wells on 090309 Run01 spread over 0.74–1.06. Measured in each well's
own span, they sit at 0.62–0.65, because Homo1→Homo2 varies a lot between
capillaries (shares 0.22–0.38) while the span holds.

- **Known alleles** come from the template's `alleles`, as (name, position)
  pairs. An extra within `ALLELE_TOL` (0.06) of one is that allele.
- **An extra matching none** is flagged as "homoduplex at … matches no known
  allele" and left out of the genotype.
- **A template without alleles** (REV3L_672) falls back to grouping the plate's
  extras and numbering them 3, 4, … in order.
- **The genotype** is the two tallest of the alleles present, each at least
  `EXTRA_REL` (0.25) of the tallest. Every row gets a `genotype` in Per's
  notation: "2", "1/2", "2/4".

**#668/#669 (REV3L_668).** On most of these plates (2009) the run comment
doesn't mention a standard, but the NED standard is on Ch3 all the same.

- **Template:** from Per's marks on 090309 Run01 (28 wells, 2026-12-07): shares
  0.325 / 0.488 / 0.188, span 512 (455–542), Homo1 2725–2937, window 2400–3300.
- **Allele 4 at 0.62:** over the ten 2009 plates, the engine's extra
  homoduplex in Per's 2/4 and 1/4 wells sits at 0.55–0.65 of the span.

  | Allele 4 | Per's 4-wells matched | False 4s | Genotypes agree |
  |---|---|---|---|
  | 0.64 ± 0.04 | 31/49 | 8 | 94.0% |
  | 0.60 ± 0.06 | 41/49 | 13 | 94.6% |
  | **0.62 ± 0.06** | **41/49** | **11** | **94.8%** |
  | 0.62 ± 0.08 | 43/49 | 14 | 94.8% |

  Two parameters were set on these same ten plates, and only 090309 Run01
  supplied the marks.
- **False 4s were mostly single-stranded DNA.** 14 of the 30 extra peaks near
  the allele-4 position, in wells Per didn't call 4, fell in four wells, G04,
  F03, C04 and D04, across several runs whatever the sample. Per looked at 19
  wells in the GUI (2026-12-08; `answer_keys/rev3l_recheck_20261208.csv`).
  - He called the recurring peaks ssDNA. They sit at 0.60–0.64 of the span,
    right on allele 4, and **show no heteroduplexes**.
  - That re-check agrees with his 2009 sheets on 18 of 19 wells. On the 19th,
    090309 Run01 D11, the sheet's "2" was a writing error; it is 1/2, with all
    four peaks lining up with the IS. The key is corrected.
- **ssDNA shape.** On OY_rs1695_T3_160910 Run02 A11 (Per's example), ssDNA is
  broad (FWHM 9–11 scans) and almost symmetric. The homoduplexes are needles
  (2.5–3 scans) with a steep front and a tail. In the 2009 REV3L runs,
  though, the ssDNA peaks are about as narrow as Homo2. A width rule
  (2.5× Homo2) was tried and dropped: it removed a real 1/4 (090309 Run02 F07).
- **The heteroduplex rule** (`Template.het_pairs`, `_extra_alleles`). A new
  allele joins a het only when that het's two heteroduplexes are in the
  trace. Positions are shares of the span, in the IS frame:

  | Het | Per's marks, 6 wells | Spread over his 53 allele-4 wells | Template window |
  |---|---|---|---|
  | 2/4 | 1.05–1.07 and 1.30–1.36 | 1.04–1.08 and 1.24–1.42 | 1.02–1.10, 1.21–1.45 |
  | 1/4 | 1.48 and 1.83 | 1.43–1.60 and 1.75–1.92 | 1.41–1.63, 1.72–1.96 |

  - **What counts as a heteroduplex:** a peak of at least `HET_MIN_SIGMA` (5)
    × noise and `HET_REL` (0.06) × the new allele's homoduplex. The two must
    be within `HET_BALANCE` (3×) of each other, or one alone must reach
    `HET_SINGLE_REL` (0.5) ×.
  - **Pairing:** the pair must include an allele the well shows (a hom2 can
    become 2/4, not 1/4).
  - **A clear 1/2** keeps the usual two-tallest choice.
  - **Without its heteroduplexes**, the peak is flagged "peak at allele 4's
    place without its heteroduplexes (single-stranded DNA?)" and left out.
  - **Effect on the ten #668 tuning plates:**
    - false 4s fall from 12 to 2;
    - Per's 4s go from 45 matched to 43 (060309 Run01 A01 and 090309 Run02
      H02 have heteroduplexes at only 0.05–0.07× the allele-4 peak);
    - genotypes go from 94.7% to 95.7%;
    - 17/19 of Per's re-check wells agree, and the other two are the
      misplaced standards on 090309 Run01 B10 and F12.
  - **Caveat:** the windows come from the same plates.
  - **Independent QC review** (2026-12-08, third pass): counts reproduced
    (810/846, allele 4 43/53 with 2 false, re-check 17/19; #672 and the OY
    benchmark unchanged). Its findings:
    - **No gain held out.** On 050309 Run04 and 130309 Run07 the rule changes
      nothing (126/138 either way); the whole 9-well gain is on the ten
      tuning plates.
    - **Three wells got worse:** 060309 Run01 A01 (Per 2/4 → 2) and 090309
      Run02 H02 (Per 1/4 → 1) have faint real heteroduplexes (0.05–0.07×);
      050309 Run04 B03 (Per 1 → 1/4, held out) has a weak allele-4 peak whose
      window bumps pass.
    - **No clean height cut.** Real heteroduplexes go down to 0.05× the
      allele-4 peak, and some ssDNA wells have bumps at 0.05–0.10×, so
      `HET_REL` (0.06) has no margin.
    - **The 5× noise floor is the loophole** for weak allele-4 peaks.
      `HET_MIN_SIGMA` = 20 gave 812/846 with 0 false 4s, but on the same
      plates: a hint, not a fix.
    - **The 1/4 windows rest on 13 wells**; narrowing them by 0.01–0.02 is as
      good or better. The 2/4 windows held when re-derived from half the plates.
    - **A misplaced standard still yields odd 4s** (130309 Run07 F08 called hom
      4). Allele 4 should be blocked where the placement doesn't fit. Done:
      see "Placement fix" below.
    - Dropping the width rule brought back three false calls on the no-product
      plate 110309 Run05: the state before the width rule, not a new fault.
- **F02 on 090309 Run01** ("2/3?", the only allele 3 in the key) was left
  unmarked by Per: its product peaks are not where he expects them.
- **The September 2011 plates** (T1–T10, OY1–14, N1–N10) hold most of Per's
  allele-4 calls, but their runs are on none of the mounted disks.

**Placement fix** (2026-12-08; `ctce_standard.place_plate`, `Template.anchor_lag`).
The QC agent found 11 of Per's 56 marked wells with a band more than 3 scans
off (100309 Run03 D11; Run04 F02, F03, D11, B01, B02; 090309 Run01 A11, A12,
B10, F12, G04). Two causes:
- **The sample anchor had no lag.** The old bonus rewarded an IS band at the
  same scan as the sample's tallest peak, but on Per's marks the IS band runs
  8–16 scans (mostly 9–13) *after* the sample's homoduplex. So it pulled Homo2
  onto the small Ch3 peak just before the real one. The REV3L templates now
  carry `anchor_lag=11`; the mtDNA templates keep 0 and are unchanged.
- **Only the tallest sample peak counted.** A het sample mirrors all four IS
  bands (100309 Run04 D11: sample 2937/3160/3381/3489, IS 2950/3171/3395/3503).
  Now the tallest product peak earns `ANCHOR_BONUS` (4) at Homo1 or Homo2 as
  before. Each other band with a strong sample peak (≥ 0.2× the tallest,
  ≥ 40× noise) at the lag earns `ANCHOR_EACH` (2). The tallest is never
  matched to a heteroduplex band.
- **Guards, after a first try put the standard on junk:**
  - On the no-product plate 110309 Run05, Ch2 holds strong primer and ssDNA
    peaks (a recurring pair near 2560/2790), and they gave about 25 false
    calls.
  - So the other peaks count only from the plate's round-1 Homo1 median
    − 2 sd onward (`ANCHOR_SD`).
  - They also count only in wells whose product reaches 0.75× the primer
    region's tallest peak (`ANCHOR_PRODUCT`). Marked wells are mostly ≥ 0.5;
    the no-product plate is ≤ 0.5.
  - At 0.5, 110309 Run05 gained 5 false calls; at 1.0, 100309 Run06 G08 lost
    its call; 0.75 has neither.
- **Placement:** 45 → 50 of 56 marked wells within 3 scans. Still off:
  - 090309 Run01 A11: Per's Het1–Het2 gap there is 151 scans, against 82–125
    elsewhere;
  - G04: 8 scans, a shoulder;
  - 100309 Run03 D11 and Run04 E03: near-ties between two Homo1 candidates;
  - Run04 B01: 14 scans;
  - Run04 F03: Per's Homo2 at 0.33 of the span, the template's at 0.41.
- **A homozygous new allele is a no-call.** If the only allele left is a new
  one (no Homo1/Homo2 homoduplex of note), the reason reads "standard
  misplaced?". On the disk plates Per has one hom 4, 060309 Run04 A10, written
  "4?" with "much ssDNA". This removes 130309 Run07 F08.

**Result** (`tools/genotyping_qc/benchmark_rev3l.py`; genotypes in Per's
notation, over the wells both called; with the product rescue, the
heteroduplex rule and the placement fix; D11 corrected in the key):

| Template | Plates | Genotypes agree | Engine no-call |
|---|---|---|---|
| REV3L_672 | 100309 Run03–06 | 333/338 = 98.5% | 19 |
| REV3L_668 | 050309 Run05–06, 060309 Run01–04, 090309 Run01–04 | 826/856 = 96.5% | 24 |

For #668, allele 4 matches in 43/54 of Per's allele-4 wells, with 0 false 4s.

| Stage | #672 | #668 | #668 allele 4 |
|---|---|---|---|
| Before the product rescue | 320/327 | 772/814 | 41/49, 11 false |
| After the heteroduplex rule | 321/328 = 97.9%, 29 no-calls | 810/846 = 95.7%, 34 no-calls | 43/53, 2 false |

Old against new, well by well, over all 18 plates:
- 36 wells now agree with Per that did not before (28 tuning, 7 held-out);
- none got worse;
- six wells changed but are still wrong. 090309 Run01 B10 and F12 are now
  placed right, but come out "2" against Per's 2/4;
- the no-product plate 110309 Run05 is unchanged.

**Plates outside the tuning** (050309 Run04, 130309 Run07, 120309 Run02, 120309
Run08): genotypes agree on 230/246 = 93.5% (was 223/241 = 92.5%).
- Of the 324 wells Per called there, 75.9% get a call and 71.0% a matching
  call (was 74.4% / 68.8%).
- The rest have weak product (under 40× noise, or under 2× the standard and
  150× noise).
- These plates were not used to set the anchor values, but 110309 Run05 and
  120309 Run02/08 were looked at while choosing `ANCHOR_PRODUCT`.
- An independent QC agent (`.claude/agents/genotyping-qc.md`, local)
  reproduced the counts. Refitting the allele-4 centre while holding each plate
  out gives 94.5%.
- Per scored 120309 Run08 twice (sheets 2203 p43 and p45), and the two sheets
  agree on 95% of the wells both call: about the ceiling.
- The other REV3L primer pairs with runs on disk (#638, #670, #678, #686, #688,
  #690, #694) carry no standard: Ch3 shows only crosstalk copies of Ch2, and the
  engine reports "no internal standard found".

The REV3L_672 total was 321/326 (98.5%) on calls. As genotypes it is 320/327:
one false allele 4 on Run06 now counts. Run03 and Run04 supplied the
REV3L_672 marks, and 090309 Run01 the REV3L_668 marks. The OY benchmark is unchanged: 94.8% of calls and 86.7% of
placements.
