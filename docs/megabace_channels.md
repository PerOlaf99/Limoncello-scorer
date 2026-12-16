# MegaBACE channels, dyes and filters

Work in **physical channels** (Ch1–Ch4, one PMT each), never in base letters.
The base a channel stands for depends on the chemistry, so a base letter says
nothing stable about where a signal is. With DYEnamic ET terminators Ch2 is
"G", with ET primers it is "C", and on genotyping and CTCE runs it is no base
at all.

Our samples are always **FAM-labelled and read on Ch2** (520DF20). FAM's
emission is broad, so it shows up in every channel. How much depends on:
- the beamsplitters and filters, which the user can change;
- the PMT voltages.

Measure the bleed per run (the engine does); don't assume it.

Code: `megabace_channels.py` holds these tables and reads each run's own
optics from its `.rsd` footer (`run_optics`). `ctce_engine` reads the sample
straight from physical Ch2.

## Dye and filter per channel

From the MegaBACE 500 and 1000 Planning Guide (tables 3-1 to 3-5) and the
MegaBACE 4000 User's Guide (appendix D).

| Chemistry | Ch1 | Ch2 | Ch3 | Ch4 | Beamsplitters |
|---|---|---|---|---|---|
| DYEnamic ET terminators | T: ET-R6G, 555DF20 | G: ET-R110, 520DF20 | C: ET-ROX, 610LP | A: ET-TAMRA, 585DF20 | A 540DRLP, B 595DRLP, C 570DRXR |
| ET primers | A: ET-R6G, 555DF20 | C: ET-R110, 520DF20 | T: ET-ROX, 610LP | G: ET-TAMRA, 585DF20 | as above |
| SNuPe | A: R6G | G: R110 | C: ROX | T: TAMRA | as above |
| Genotyping filter set 2 | ET-ROX, 610DF20 | FAM, 520DF20 | NED or TAMRA, 580DF20 | HEX or VIC, 555DF20 | A 540DRLP, B 570DRLP |
| Genotyping filter set 1 | ET-ROX, 610DF20 | FAM, 520DF20 | HEX, 565DF20 | TET, 545DF20 | A 540DRLP, B 555DRLP |

The display colours stay fixed per base (A green, C blue, T red, G black) even
though the base on each channel changes.

## Lasers (MegaBACE 1000)

- **Lasers:** a 488 nm argon-ion (blue) laser. Dual-laser instruments also
  have a 532 nm solid-state (green) laser.
- **Blue mode:** all four dyes are excited at 488 nm. This is sequencing
  mode: the ET dyes take their energy from a FAM-type donor.
- **Green And Blue mode:** the blue line excites dyes 1–2 (Ch1, Ch2) on the
  forward scan, and the green line excites dyes 3–4 (Ch3, Ch4) on the return
  scan.
- **Green mode:** all four dyes are excited at 532 nm.

## Assay roles in our genotyping and CTCE runs

| Channel | Role |
|---|---|
| Ch1 | ET-ROX size ladder (energy transfer: FAM donor, ROX acceptor, so the blue laser excites it) |
| Ch2 | FAM-labelled sample |
| Ch3 / Ch4 | internal standard, if any: TAMRA (580DF20, Ch3) or ATTO532 (mostly 555DF20, Ch4), green laser |

## What the run file records

Each `.rsd` footer records the following, and `run_optics` returns them:
- the application;
- the chemistry name;
- the laser mode;
- the beamsplitters;
- for each channel, its dye, its base (sequencing only) and its filter.

The loader orders its internal A,C,G,T array by the base order. That order
is declared by sequencing runs; for genotyping runs it comes from the user's
setting. So read signals with `analyzer_core.physical_channel` (or
`ctce_engine.physical_channels`), never by base column.

## FAM bleed by filter setting (survey of the NVMe disk, 2026-12-16)

`docs/optics_survey.py` reads every run's optics and measures the FAM
sample's bleed into the other channels. For 24 wells per run, it takes
each other channel's baseline-corrected height divided by Ch2's, at the
main Ch2 peak. Saturated peaks and peaks under 2000 counts are skipped.

The table gives median ratios. Copies of the same run in several folders are
counted more than once.

| Setting (laser; beamsplitters; filters Ch1–Ch4) | Runs (measured) | Ch1 | Ch3 | Ch4 |
|---|---|---|---|---|
| ET Terminators, Blue; 540DRLP/595DRLP; 555DF20, 520DF20, 610LP, 585DF20 | 5201 (3917) | 0.14 | 0.08 | 0.11 |
| ET Primers, Blue; same optics | 11 (5) | 0.15 | 0.09 | 0.44 |
| GT DyeSet2 (ET-ROX, FAM, NED, HEX), Green And Blue; 540DRLP/570DRLP; 610DF20, 520DF20, 580DF20, 555DF20 | 2591 (2002) | 0.17 | 0.011 | 0.018 |
| GT DyeSet1 (ET-ROX, FAM, HEX, TET), Green And Blue; 540DRLP/555DRLP; 610DF20, 520DF20, 565DF20, 545DF20 | 53 (34) | 0.036 | 0.006 | 0.029 |
| No optics in the file | 18 (9) | 0.17 | 0.04 | 0.04 |

What the table shows:
- **Blue-laser sequencing optics:** FAM shows clearly in every channel, at
  8–15 % (44 % in Ch4 on the few ET-primer runs). An internal standard in
  Ch3/Ch4 then overlaps the sample's bleed.
- **Green And Blue genotyping optics (dye set 2):** Ch3/Ch4 are read on the
  green pass, so FAM is only about 1–2 % there. A TAMRA or ATTO532 standard
  is therefore clean, while Ch1 still takes about 17 % of FAM. In dye set 1
  all bleed is low (Ch1 4 %).
- **Variation:** the spread between runs with the same optics is wide, which
  reflects PMT voltage, saturation and real dyes in the other channels. That
  is why the engine measures the ratio per run.

## The optics card: what the data says a run really did

The physical filters and beamsplitters are changed by hand and were never
recorded. The run file states only what the run settings assumed, and a
green laser can be left off or switched on partway through. So every run
gets an optics card worked out from its own traces (`optics_card.py`):

| Field | How it is measured |
|---|---|
| Laser use | FAM reaches Ch3/Ch4 only on the green pass. <0.1 % on a Green And Blue run = green laser off; Ch3+Ch4 background jumping from dark (≤ 15 counts) to normal at one scan in every capillary, staying up, while Ch2's background does not step = switched on mid-run (optics then measured after that scan); a step together with Ch2 is material eluting, not a laser |
| Filter group | nearest cluster of runs on FAM's PMT-independent ratios Ch3/Ch1 (PMT 1) and Ch4/Ch2 (PMT 2); `models/optics_groups.json`, built by `docs/optics_groups.py`. Unnamed until the operator names one |
| Internal standard | Ch3 or Ch4, and by its colour: Ch3 with little Ch4 = ROX?, Ch3 with ~0.4 in Ch4 = TAMRA?, Ch4 with 0.1–0.45 in Ch3 = ATTO532? (guesses until a single-dye calibration plate gives references) |
| Ladder | a Ch1 dye putting 10–60 % into Ch2 = an ET (FAM-donor) dye: ET-ROX |
| Bleed matrix | lower envelope of each dye's ratios (`optics_fingerprint.py`) |

The operator's confirmations override the measurement and are stored with
the card under the library (`optics/<run>.json`). Naming a filter group names
it for every run in it. You can open the card from the review window
("Optics card…"), from Comments ▸ Optics card…, and at the end of Run info.

**Known groups (2026-12-16)**
- **Group 1:** GT DyeSet2 filters scanned with the blue laser only. These are
  the polymer tests, as Per confirmed.
- **The green-off group:** 98 runs set to Green And Blue where the green
  laser was left off.

**Green laser switched on mid-run (2026-12-16 scan of all Green And Blue runs).**
Ten runs, each confirmed by eye on plots of raw Ch3/Ch4:
- **Paulo's plates:** T231_S7_P9F14_STD_091215 (scan ~2102),
  Met231_S66_P9F14_STD_091215 Run01 (~2118), M231_S16_P2F6_STD_221015 (~316),
  Liver13_S16_P1F15_100915 (~1420), recut92_T429_NP19_060214 (~647),
  New_preamps_OPT_plate4_111013 (~3756);
- **other runs:** 250913_SSL_trap_assay_#2, 100908 Run03, 040412 Run01,
  100512ATKMBII Run02.
