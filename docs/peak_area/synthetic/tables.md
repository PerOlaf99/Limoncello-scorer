# Synthetic benchmark tables (seed 20261214, 150 replicates per scenario x condition)

Errors in %. Peak error = area/true-1 for peaks with true height >= 5 noise sigma. MF = minor fraction (pair: minor/(sum); ctce4: mass-action p). MF rel = |MF_est/MF_true - 1|. fail = NaN/<=0 area (or wrong peak picked).

## 1. Overall (equal weight per scenario)

| method | clean: MF rel med | clean: peak MdAE | dirty: MF rel med | dirty: MF rel p90 | dirty: peak MdAE | dirty: minor MdAE | fail % (all) | ms/peak |
|---|---|---|---|---|---|---|---|---|
| P1-ALS | A7 joint EMG shared | 3.9 | 1.0 | 5.3 | 62.1 | 1.5 | 5.2 | 0.0 | 11.10 |
| P1-SNIP | A7 joint EMG shared | 3.9 | 1.0 | 5.5 | 53.1 | 1.8 | 5.2 | 0.0 | 11.18 |
| P1-B0 | A7 joint EMG shared | 3.9 | 0.9 | 5.6 | 52.8 | 1.6 | 5.7 | 0.0 | 11.56 |
| P1-B0c | A7 joint EMG shared | 4.0 | 0.9 | 5.6 | 51.4 | 1.6 | 5.8 | 0.0 | 11.06 |
| P1-DS+arPLS | A7 joint EMG shared | 4.0 | 0.9 | 5.9 | 65.1 | 1.7 | 5.4 | 0.0 | 10.10 |
| P1-arPLS | A7 joint EMG shared | 4.1 | 0.9 | 5.8 | 52.7 | 1.7 | 5.6 | 0.0 | 10.60 |
| P1-RB | A7 joint EMG shared | 4.0 | 1.1 | 6.0 | 60.5 | 2.0 | 5.6 | 0.0 | 10.91 |
| P0 | A7 joint EMG shared (lin bg) | 3.9 | 0.9 | 6.1 | 70.6 | 1.8 | 5.7 | 0.0 | 12.56 |
| P2-arPLS+G7 | A7 joint EMG shared | 4.2 | 1.2 | 7.0 | 86.9 | 2.3 | 6.2 | 0.0 | 21.80 |
| P2-arPLS+SG7 | A7 joint EMG shared | 4.7 | 1.3 | 6.9 | 86.0 | 2.2 | 6.4 | 0.0 | 14.08 |
| P1-arPLS | A6 joint EMG | 3.9 | 1.2 | 8.1 | 71.1 | 2.5 | 6.9 | 0.0 | 13.59 |
| P1-B0 | A6 joint EMG | 3.9 | 1.1 | 8.5 | 75.8 | 2.4 | 7.2 | 0.0 | 14.33 |
| P2-arPLS+G15 | A7 joint EMG shared | 10.9 | 3.6 | 15.0 | 222.5 | 4.1 | 12.1 | 0.0 | 38.48 |
| P1-arPLS | W3 2.5 hw | A1 | 11.9 | 3.4 | 16.5 | 89.1 | 4.2 | 14.9 | 0.0 | 0.09 |
| P1-B0 | W3 2.5 hw | A1 | 12.8 | 4.0 | 18.9 | 120.9 | 6.2 | 16.2 | 0.0 | 0.09 |
| P1-arPLS | W0 repo 2nd-deriv | A1 | 16.2 | 4.4 | 20.4 | 164.2 | 5.4 | 18.1 | 0.0 | 0.80 |
| P1-arPLS | W2 5% | A1 | 13.4 | 4.7 | 24.4 | 211.8 | 5.0 | 23.8 | 0.0 | 0.09 |
| P2-arPLS+SG15 | A7 joint EMG shared | 17.4 | 6.2 | 23.3 | 300.7 | 8.4 | 20.1 | 0.0 | 36.80 |
| P1-B0 | W0 repo 2nd-deriv | A1 | 18.2 | 5.1 | 23.9 | 220.7 | 7.3 | 21.6 | 0.0 | 0.81 |
| P1-B0 | W2 5% | A1 | 15.7 | 5.3 | 31.1 | 247.1 | 7.8 | 23.3 | 0.0 | 0.10 |
| P1-arPLS | A4 single Gauss fit | 30.6 | 12.3 | 34.1 | 219.6 | 13.7 | 41.2 | 0.1 | 4.21 |
| P1-B0 | A4 single Gauss fit | 31.5 | 12.5 | 36.3 | 249.4 | 14.7 | 43.1 | 0.1 | 4.14 |
| P2-arPLS+G15 | W1 repo valley | line | A0 | 36.4 | 13.8 | 37.5 | 93.9 | 13.0 | 81.7 | 23.3 | 0.60 |
| P1-arPLS | W1 repo valley | A2 drop | 17.9 | 4.0 | 60.3 | 495.1 | 4.8 | 68.0 | 13.5 | 0.57 |
| P2-arPLS+SG15 | W1 repo valley | line | A0 | 39.9 | 15.0 | 39.9 | 157.5 | 13.4 | 73.8 | 16.5 | 0.60 |
| P1-B0 | W1 repo valley | A2 drop | 19.8 | 5.5 | 63.7 | 501.7 | 9.8 | 74.7 | 13.6 | 0.57 |
| P2-arPLS+G7 | W1 repo valley | line | A0 | 41.0 | 14.8 | 43.2 | 191.3 | 13.3 | 72.4 | 17.2 | 0.61 |
| P1-B0c | W2 2% | A1 | 53.4 | 4.8 | 31.5 | 211.9 | 5.2 | 39.2 | 0.0 | 0.12 |
| P2-arPLS+SG7 | W1 repo valley | line | A0 | 35.8 | 14.4 | 49.4 | 313.7 | 13.6 | 76.3 | 14.8 | 0.57 |
| P1-B0 | W4 d1 | A1 | 57.5 | 5.9 | 32.1 | 245.9 | 8.2 | 43.2 | 0.0 | 0.78 |
| P1-SNIP | W2 2% | A1 | 54.1 | 5.0 | 37.6 | 277.5 | 8.4 | 38.7 | 0.0 | 0.12 |
| P1-arPLS | W2 2% | A1 | 53.2 | 4.7 | 40.5 | 253.4 | 5.3 | 41.5 | 0.0 | 0.12 |
| P1-arPLS | W4 d1 | A1 | 55.9 | 4.7 | 38.1 | 231.5 | 5.4 | 42.2 | 0.0 | 0.78 |
| P1-RB | W2 2% | A1 | 54.4 | 5.2 | 41.0 | 251.1 | 7.1 | 40.8 | 0.0 | 0.12 |
| P1-DS+arPLS | W2 2% | A1 | 53.9 | 4.9 | 42.0 | 265.1 | 5.7 | 43.0 | 0.0 | 0.12 |
| P1-arPLS | W2 1% | A1 | 55.5 | 4.7 | 41.0 | 255.9 | 5.4 | 41.9 | 0.0 | 0.10 |
| P1-ALS | W2 2% | A1 | 53.1 | 4.9 | 43.4 | 263.1 | 7.5 | 41.3 | 0.0 | 0.12 |
| P1-B0 | A6 joint Gauss | 36.8 | 8.0 | 60.1 | 368.6 | 8.0 | 52.0 | 0.0 | 8.62 |
| P0 | W0 repo 2nd-deriv | B4 line | A0 | 37.3 | 15.5 | 61.4 | 475.1 | 17.4 | 78.4 | 13.6 | 0.55 |
| P1-arPLS | W2 2% | A0 clipped | 56.8 | 4.9 | 43.9 | 268.9 | 5.6 | 46.9 | 0.0 | 0.09 |
| P1-B0 | W2 2% | A1 | 55.7 | 5.7 | 47.4 | 272.9 | 8.8 | 43.9 | 0.0 | 0.12 |
| P1-arPLS | A6 joint Gauss | 38.1 | 7.9 | 67.6 | 352.0 | 8.1 | 60.0 | 0.0 | 8.71 |
| P1-B0 | W2 1% | A1 | 58.0 | 6.1 | 48.4 | 276.1 | 9.5 | 44.4 | 0.0 | 0.11 |
| P1-arPLS | A5 single EMG fit | 52.9 | 11.9 | 55.2 | 356.6 | 14.1 | 85.2 | 0.1 | 12.41 |
| P1-arPLS | A3 tangent skim | 61.9 | 4.0 | 49.3 | 162.0 | 4.7 | 24.9 | 7.9 | 0.12 |
| P1-B0 | W2 2% | A0 clipped | 60.6 | 6.1 | 52.0 | 295.3 | 9.4 | 51.6 | 0.0 | 0.09 |
| P1-B0 | A5 single EMG fit | 54.1 | 12.0 | 59.0 | 414.5 | 15.0 | 85.8 | 0.1 | 13.13 |
| P0 | W3 2.5 hw | B4 line | A0 | 58.7 | 23.0 | 56.3 | 87.0 | 23.2 | 55.1 | 8.6 | 0.14 |
| P0 | W2 2% | B4 line | A0 | 57.5 | 24.3 | 57.6 | 91.1 | 25.1 | 53.5 | 9.6 | 0.16 |
| P1-B0 | A3 tangent skim | 62.7 | 5.5 | 52.9 | 186.8 | 8.7 | 28.0 | 7.8 | 0.12 |
| P0 | W1 repo valley | B4 line | A0  [CURRENT] | 38.7 | 15.0 | 77.3 | 483.3 | 15.0 | 86.4 | 13.6 | 0.55 |
| P1-arPLS | W1 repo valley | line | A0 | 38.6 | 15.0 | 77.4 | 502.8 | 15.1 | 88.1 | 13.5 | 0.58 |
| P1-B0 | W1 repo valley | line | A0 | 38.7 | 15.0 | 77.3 | 477.8 | 14.8 | 86.7 | 13.6 | 0.58 |
| P0 | W4 d1 | B4 line | A0 | 59.5 | 25.1 | 58.4 | 87.1 | 25.4 | 54.0 | 10.0 | 0.79 |
| P2-arPLS+SG15 | W2 2% | A1 | 56.5 | 6.1 | 63.7 | 240.0 | 6.3 | 63.6 | 0.1 | 0.15 |
| P2-arPLS+SG7 | W2 2% | A1 | 54.1 | 4.9 | 66.9 | 250.6 | 5.4 | 65.3 | 0.0 | 0.11 |
| P1-DS+arPLS | W1 repo valley | line | A0 | 39.8 | 15.1 | 87.2 | 485.1 | 15.3 | 91.6 | 13.6 | 0.61 |
| P2-arPLS+G15 | W2 2% | A1 | 62.7 | 6.0 | 73.0 | 282.8 | 6.2 | 71.5 | 0.0 | 0.23 |
| P2-arPLS+G7 | W2 2% | A1 | 63.6 | 5.3 | 73.0 | 267.9 | 5.7 | 66.6 | 0.0 | 0.17 |
| P0 | W1 repo valley | repo Gauss fit (A4) | 81.7 | 7.1 | 100.2 | 1020.7 | 8.1 | 81.0 | 24.4 | 0.97 |

## 2. Best 5 methods per scenario (ranked on MF error, or area error for single peaks), plus the current default

### single_sym / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-ALS | A7 joint EMG shared | - | - | - | -0.0 | 0.1 | 1.1 | - | 0.0 |
| 2 | P0 | A7 joint EMG shared (lin bg) | - | - | - | 0.0 | 0.1 | 1.2 | - | 0.0 |
| 3 | P1-B0 | A6 joint Gauss | - | - | - | -0.0 | 0.1 | 1.2 | - | 0.0 |
| 4 | P1-B0 | A7 joint EMG shared | - | - | - | 0.0 | 0.1 | 1.2 | - | 0.0 |
| 5 | P1-B0 | A6 joint EMG | - | - | - | 0.0 | 0.1 | 1.2 | - | 0.0 |
| 43 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | - | - | - | 0.2 | 0.3 | 8.1 | - | 0.0 |

### single_sym / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-RB | A7 joint EMG shared | - | - | - | -0.1 | 0.5 | 5.4 | - | 0.0 |
| 2 | P1-B0 | A6 joint Gauss | - | - | - | 0.0 | 0.4 | 5.8 | - | 0.0 |
| 3 | P1-SNIP | A7 joint EMG shared | - | - | - | 0.0 | 0.5 | 6.3 | - | 0.0 |
| 4 | P1-B0 | A7 joint EMG shared | - | - | - | 0.1 | 0.4 | 6.5 | - | 0.0 |
| 5 | P1-ALS | A7 joint EMG shared | - | - | - | 0.0 | 0.5 | 6.5 | - | 0.0 |
| 44 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | - | - | - | 3.0 | 3.0 | 33.5 | - | 0.0 |

### single_tail / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P0 | A7 joint EMG shared (lin bg) | - | - | - | 0.0 | 0.1 | 1.5 | - | 0.0 |
| 2 | P1-B0 | A6 joint EMG | - | - | - | -0.0 | 0.1 | 1.7 | - | 0.0 |
| 3 | P1-B0 | A7 joint EMG shared | - | - | - | -0.0 | 0.1 | 1.7 | - | 0.0 |
| 4 | P1-arPLS | A6 joint EMG | - | - | - | 0.0 | 0.1 | 1.7 | - | 0.0 |
| 5 | P1-arPLS | A7 joint EMG shared | - | - | - | 0.0 | 0.1 | 1.7 | - | 0.0 |
| 53 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | - | - | - | -0.7 | 3.0 | 10.6 | - | 0.0 |

### single_tail / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-SNIP | A7 joint EMG shared | - | - | - | -0.1 | 0.6 | 6.1 | - | 0.0 |
| 2 | P1-B0 | A6 joint EMG | - | - | - | 0.0 | 0.6 | 6.2 | - | 0.0 |
| 3 | P1-B0 | A7 joint EMG shared | - | - | - | -0.0 | 0.6 | 6.2 | - | 0.0 |
| 4 | P1-ALS | A7 joint EMG shared | - | - | - | -0.0 | 0.6 | 6.4 | - | 0.0 |
| 5 | P0 | A7 joint EMG shared (lin bg) | - | - | - | 0.2 | 0.8 | 6.7 | - | 0.0 |
| 41 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | - | - | - | 0.0 | 3.7 | 19.5 | - | 0.0 |

### doublet_Rs0.5 / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-SNIP | A7 joint EMG shared | 9.3 | 28.5 | 0.6 | -0.0 | 3.2 | 19.2 | 9.5 | 0.0 |
| 2 | P1-B0 | A7 joint EMG shared | 9.1 | 30.8 | 0.6 | -0.0 | 3.0 | 23.7 | 9.4 | 0.0 |
| 3 | P1-ALS | A7 joint EMG shared | 9.5 | 29.9 | 0.4 | -0.1 | 3.3 | 22.7 | 9.9 | 0.0 |
| 4 | P0 | A7 joint EMG shared (lin bg) | 9.2 | 31.2 | 0.9 | 0.0 | 3.0 | 25.0 | 9.3 | 0.0 |
| 5 | P1-RB | A7 joint EMG shared | 9.3 | 31.6 | 0.0 | -0.2 | 3.3 | 24.8 | 9.5 | 0.0 |
| 41 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 5.4 | 20.2 | 5.4 | 18.5 | 18.5 | 80.0 | 105.5 | 47.8 |

### doublet_Rs0.5 / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-SNIP | A7 joint EMG shared | 11.5 | 162.3 | 3.9 | -0.4 | 4.5 | 32.9 | 8.9 | 0.0 |
| 2 | P1-B0c | A7 joint EMG shared | 11.1 | 166.4 | 4.5 | -0.2 | 4.7 | 29.8 | 9.3 | 0.0 |
| 3 | P1-B0 | A7 joint EMG shared | 11.3 | 166.1 | 5.3 | -0.3 | 5.0 | 32.3 | 9.2 | 0.0 |
| 4 | P1-arPLS | A7 joint EMG shared | 11.9 | 167.5 | 6.4 | -0.2 | 4.7 | 39.3 | 9.3 | 0.0 |
| 5 | P1-arPLS | W0 repo 2nd-deriv | A1 | 20.6 | 138.4 | 3.6 | -0.4 | 8.1 | 53.5 | 19.0 | 0.0 |
| 58 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 253.4 | 1958.9 | 253.4 | 21.9 | 21.9 | 95.3 | 234.4 | 40.7 |

### doublet_Rs0.75 / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-B0c | A7 joint EMG shared | 3.7 | 10.0 | -0.2 | -0.0 | 1.3 | 6.4 | 3.7 | 0.0 |
| 2 | P0 | A7 joint EMG shared (lin bg) | 3.7 | 10.3 | -0.1 | 0.0 | 1.3 | 6.3 | 3.5 | 0.0 |
| 3 | P1-arPLS | A7 joint EMG shared | 3.7 | 10.3 | -0.2 | 0.0 | 1.3 | 6.4 | 3.6 | 0.0 |
| 4 | P1-ALS | A7 joint EMG shared | 3.7 | 10.5 | -0.5 | -0.1 | 1.3 | 6.6 | 3.6 | 0.0 |
| 5 | P2-arPLS+G7 | A7 joint EMG shared | 3.4 | 11.9 | -0.7 | 0.1 | 1.4 | 8.3 | 3.5 | 0.0 |
| 57 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 98.7 | 291.5 | 96.6 | 4.3 | 27.6 | 360.4 | 158.1 | 23.5 |

### doublet_Rs0.75 / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-ALS | A7 joint EMG shared | 4.4 | 20.3 | 0.6 | -0.2 | 1.8 | 8.5 | 4.0 | 0.0 |
| 2 | P1-B0 | A7 joint EMG shared | 4.7 | 23.4 | 0.7 | -0.1 | 1.9 | 8.5 | 4.1 | 0.0 |
| 3 | P1-B0c | A7 joint EMG shared | 4.7 | 23.6 | 0.3 | -0.1 | 1.9 | 9.6 | 4.4 | 0.0 |
| 4 | P1-DS+arPLS | A7 joint EMG shared | 4.4 | 25.1 | 0.7 | -0.1 | 1.8 | 9.7 | 4.0 | 0.0 |
| 5 | P1-SNIP | A7 joint EMG shared | 4.8 | 24.1 | -0.1 | -0.3 | 1.8 | 9.5 | 4.4 | 0.0 |
| 56 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 116.8 | 402.9 | 116.8 | 5.2 | 29.1 | 309.9 | 199.6 | 18.5 |

### doublet_Rs1.0 / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-B0 | A6 joint EMG | 0.4 | 6.8 | -0.0 | -0.0 | 0.2 | 2.4 | 0.4 | 0.0 |
| 2 | P1-arPLS | A6 joint EMG | 0.4 | 6.9 | 0.0 | 0.0 | 0.2 | 2.6 | 0.4 | 0.0 |
| 3 | P0 | A7 joint EMG shared (lin bg) | 2.4 | 5.5 | -0.1 | -0.0 | 0.9 | 4.1 | 2.5 | 0.0 |
| 4 | P2-arPLS+SG7 | A7 joint EMG shared | 2.3 | 6.1 | -0.6 | 0.2 | 1.0 | 4.5 | 2.4 | 0.0 |
| 5 | P1-arPLS | A7 joint EMG shared | 2.5 | 5.7 | -0.1 | -0.0 | 0.8 | 4.1 | 2.7 | 0.0 |
| 57 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 44.7 | 583.8 | -22.8 | -14.4 | 21.8 | 503.5 | 53.9 | 8.8 |

### doublet_Rs1.0 / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-RB | A7 joint EMG shared | 3.8 | 19.3 | -1.1 | -0.7 | 1.6 | 8.4 | 3.5 | 0.0 |
| 2 | P1-ALS | A7 joint EMG shared | 3.3 | 21.6 | 0.3 | -0.2 | 1.1 | 6.0 | 3.0 | 0.0 |
| 3 | P1-B0c | A7 joint EMG shared | 3.3 | 21.7 | 0.0 | -0.1 | 1.2 | 6.1 | 2.9 | 0.0 |
| 4 | P1-B0 | A7 joint EMG shared | 3.2 | 22.1 | 0.1 | -0.1 | 1.1 | 6.2 | 2.9 | 0.0 |
| 5 | P1-DS+arPLS | A7 joint EMG shared | 3.5 | 21.7 | 0.1 | -0.1 | 1.2 | 6.4 | 2.8 | 0.0 |
| 57 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 37.1 | 710.0 | -13.8 | -16.3 | 19.7 | 64.1 | 42.8 | 5.2 |

### doublet_Rs1.5 / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-arPLS | A6 joint EMG | 0.4 | 3.9 | 0.0 | 0.0 | 0.1 | 1.8 | 0.3 | 0.0 |
| 2 | P1-B0 | A6 joint EMG | 0.4 | 4.6 | 0.0 | -0.0 | 0.1 | 1.9 | 0.3 | 0.0 |
| 3 | P1-arPLS | W3 2.5 hw | A1 | 0.5 | 4.6 | 0.0 | -0.5 | 0.7 | 2.3 | 0.9 | 0.0 |
| 4 | P2-arPLS+SG7 | W2 2% | A1 | 0.5 | 4.9 | -0.0 | -0.4 | 0.5 | 2.1 | 0.8 | 0.0 |
| 5 | P1-arPLS | W2 2% | A1 | 0.6 | 4.7 | -0.0 | -0.4 | 0.5 | 2.1 | 0.8 | 0.0 |
| 53 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 3.4 | 14.7 | -2.9 | -2.2 | 2.4 | 8.6 | 5.3 | 8.8 |

### doublet_Rs1.5 / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-B0 | A6 joint Gauss | 2.0 | 35.6 | 0.1 | -0.2 | 0.8 | 6.7 | 1.4 | 0.0 |
| 2 | P1-arPLS | A7 joint EMG shared | 2.9 | 35.3 | 1.1 | 0.1 | 1.3 | 8.4 | 3.0 | 0.0 |
| 3 | P1-ALS | A7 joint EMG shared | 2.9 | 36.3 | 0.6 | -0.1 | 1.1 | 6.9 | 2.8 | 0.0 |
| 4 | P1-B0c | A7 joint EMG shared | 3.1 | 36.4 | 0.9 | 0.1 | 1.2 | 7.3 | 3.0 | 0.0 |
| 5 | P1-B0 | A7 joint EMG shared | 3.0 | 38.3 | 0.9 | 0.1 | 1.1 | 7.1 | 3.0 | 0.0 |
| 40 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 5.1 | 56.4 | -1.0 | -1.1 | 3.1 | 13.6 | 5.6 | 4.1 |

### rider / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-arPLS | A6 joint EMG | 1.1 | 5.7 | -0.4 | 0.0 | 0.1 | 3.5 | 1.1 | 0.0 |
| 2 | P1-B0 | A6 joint EMG | 1.2 | 6.1 | -0.6 | -0.0 | 0.2 | 4.1 | 1.2 | 0.0 |
| 3 | P1-SNIP | A7 joint EMG shared | 7.7 | 15.7 | 7.5 | 0.0 | 0.6 | 13.7 | 7.8 | 0.0 |
| 4 | P1-RB | A7 joint EMG shared | 7.8 | 15.7 | 7.6 | -0.0 | 0.5 | 13.6 | 7.9 | 0.0 |
| 5 | P1-ALS | A7 joint EMG shared | 7.9 | 17.0 | 7.5 | -0.1 | 0.6 | 14.1 | 8.0 | 0.0 |
| 27 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 70.3 | 91.8 | -70.3 | -10.3 | 10.3 | 81.8 | 73.6 | 31.3 |

### rider / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-SNIP | A7 joint EMG shared | 8.9 | 26.3 | 5.8 | -0.1 | 1.4 | 15.8 | 8.3 | 0.0 |
| 2 | P1-B0 | A6 joint EMG | 5.3 | 41.7 | -0.7 | -0.0 | 0.6 | 12.6 | 4.7 | 0.0 |
| 3 | P1-ALS | A7 joint EMG shared | 10.1 | 24.8 | 8.3 | 0.1 | 0.7 | 17.1 | 10.3 | 0.0 |
| 4 | P1-RB | A7 joint EMG shared | 10.9 | 25.1 | 4.7 | -0.1 | 0.9 | 18.1 | 10.2 | 0.0 |
| 5 | P1-arPLS | A6 joint EMG | 5.0 | 49.5 | 0.3 | 0.1 | 0.7 | 13.0 | 3.9 | 0.0 |
| 27 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 65.5 | 96.5 | -53.8 | -9.1 | 9.5 | 78.7 | 67.6 | 28.6 |

### shoulder / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P2-arPLS+G7 | A7 joint EMG shared | 0.2 | 3.8 | -0.0 | 0.0 | 0.2 | 3.6 | 0.3 | 0.0 |
| 2 | P0 | A7 joint EMG shared (lin bg) | 0.2 | 3.9 | -0.0 | -0.0 | 0.2 | 2.7 | 0.3 | 0.0 |
| 3 | P2-arPLS+SG7 | A7 joint EMG shared | 0.3 | 3.7 | -0.0 | 0.2 | 0.4 | 2.5 | 0.5 | 0.0 |
| 4 | P1-B0 | A7 joint EMG shared | 0.2 | 4.2 | -0.1 | -0.0 | 0.2 | 2.8 | 0.3 | 0.0 |
| 5 | P1-B0c | A7 joint EMG shared | 0.2 | 5.0 | -0.1 | -0.0 | 0.2 | 3.4 | 0.4 | 0.0 |
| 45 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 13.5 | 60.3 | -3.5 | -11.6 | 11.9 | 56.6 | 19.2 | 0.0 |

### shoulder / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P2-arPLS+G7 | A7 joint EMG shared | 1.3 | 16.2 | -0.0 | 0.2 | 1.1 | 9.1 | 1.7 | 0.0 |
| 2 | P2-arPLS+SG7 | A7 joint EMG shared | 1.5 | 19.4 | -0.0 | 0.5 | 1.2 | 10.4 | 1.8 | 0.0 |
| 3 | P1-DS+arPLS | A7 joint EMG shared | 1.7 | 19.1 | -0.1 | 0.0 | 1.4 | 11.1 | 1.7 | 0.0 |
| 4 | P1-ALS | A7 joint EMG shared | 2.1 | 18.6 | -0.3 | -0.2 | 1.2 | 11.3 | 2.1 | 0.0 |
| 5 | P0 | A7 joint EMG shared (lin bg) | 2.2 | 18.3 | -0.1 | 0.1 | 1.6 | 11.1 | 2.3 | 0.0 |
| 50 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 21.0 | 58.5 | -8.5 | -15.3 | 17.2 | 59.7 | 28.2 | 0.0 |

### ctce4 / clean

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-B0c | A7 joint EMG shared | 0.9 | 7.7 | 0.3 | -0.0 | 1.9 | 11.3 | 4.0 | 0.0 |
| 2 | P1-B0 | A7 joint EMG shared | 0.9 | 9.1 | 0.3 | -0.0 | 1.9 | 11.2 | 3.9 | 0.0 |
| 3 | P1-arPLS | A7 joint EMG shared | 0.9 | 9.1 | 0.3 | -0.0 | 1.9 | 11.7 | 3.8 | 0.0 |
| 4 | P1-SNIP | A7 joint EMG shared | 0.9 | 9.5 | -0.2 | -0.2 | 2.0 | 10.5 | 3.6 | 0.0 |
| 5 | P1-ALS | A7 joint EMG shared | 1.0 | 9.4 | 0.2 | -0.1 | 1.9 | 12.0 | 3.7 | 0.0 |
| 55 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 35.0 | 83.7 | 1.8 | -0.4 | 39.4 | 104.7 | 27.7 | 13.4 |

### ctce4 / dirty

| # | method | MF rel med | MF rel p90 | MF bias | peak bias | peak MdAE | peak p90 | minor MdAE | fail % |
|---|---|---|---|---|---|---|---|---|---|
| 1 | P1-DS+arPLS | A7 joint EMG shared | 3.3 | 55.9 | 1.3 | 0.0 | 2.4 | 18.1 | 4.0 | 0.0 |
| 2 | P1-arPLS | A7 joint EMG shared | 2.9 | 61.1 | 1.3 | 0.2 | 2.4 | 15.7 | 4.3 | 0.0 |
| 3 | P1-B0c | A7 joint EMG shared | 3.0 | 65.0 | 0.2 | -0.1 | 2.5 | 17.2 | 6.9 | 0.0 |
| 4 | P1-B0c | W2 2% | A1 | 7.7 | 46.7 | 0.4 | -0.8 | 4.8 | 31.5 | 10.0 | 0.0 |
| 5 | P1-arPLS | W2 5% | A1 | 8.0 | 47.9 | 0.5 | -0.8 | 4.9 | 40.9 | 7.9 | 0.0 |
| 44 | P0 | W1 repo valley | B4 line | A0  [CURRENT] | 42.2 | 100.0 | 7.8 | -0.1 | 27.8 | 103.2 | 26.8 | 14.3 |


## 3. Median |MF rel err| % (single peaks: median |area err| %) -- clean

| method | single_sym | single_tail | doublet_Rs0.5 | doublet_Rs0.75 | doublet_Rs1.0 | doublet_Rs1.5 | rider | shoulder | ctce4 |
|---|---|---|---|---|---|---|---|---|---|
| P0 | W1 repo valley | B4 line | A0  [CURRENT] | 0.3 | 3.0 | 5.4 (96F) | 98.7 (49F) | 44.7 (18F) | 3.4 (19F) | 70.3 (63F) | 13.5 | 35.0 |
| P0 | W0 repo 2nd-deriv | B4 line | A0 | 0.4 | 6.3 | 5.2 (96F) | 96.8 (49F) | 42.7 (18F) | 5.1 (19F) | 62.3 (63F) | 16.0 | 33.2 |
| P0 | W1 repo valley | repo Gauss fit (A4) | 0.1 | 8.5 | 1.1 (96F) | 151.5 (76F) | 216.9 (69F) | 0.7 (21F) | 108.0 (93F) | 9.5 (36F) | 83.9 |
| P0 | W2 2% | B4 line | A0 | 3.0 | 4.4 | 100.0 | 92.0 | 44.9 | 3.4 | 100.0 | 15.1 | 47.1 |
| P1-B0 | W2 2% | A1 | 0.5 | 0.9 | 18.5 | 22.5 | 5.8 | 3.3 | 324.6 | 4.6 | 10.7 |
| P1-arPLS | W2 2% | A1 | 0.4 | 0.9 | 19.7 | 23.0 | 6.2 | 0.6 | 318.6 | 2.8 | 1.5 |
| P1-arPLS | W3 2.5 hw | A1 | 0.3 | 2.4 | 20.3 | 24.1 | 6.2 | 0.5 | 25.4 | 5.3 | 1.7 |
| P1-arPLS | W4 d1 | A1 | 0.1 | 0.2 | 20.3 | 23.1 | 6.6 | 0.8 | 335.0 | 2.9 | 2.4 |
| P1-arPLS | A3 tangent skim | 0.4 | 0.9 | 101.1 | 88.3 | 51.7 | 5.1 | 171.3 | 11.4 | 4.3 |
| P1-arPLS | A5 single EMG fit | 0.1 | 0.1 | 176.7 | 61.5 | 16.5 | 1.9 | 77.0 | 11.6 | 25.4 |
| P1-arPLS | A6 joint Gauss | 0.1 | 0.5 | 38.0 | 12.7 | 4.3 | 0.7 | 203.5 | 1.7 | 6.0 |
| P1-arPLS | A6 joint EMG | 0.1 | 0.1 | 21.6 | 2.0 | 0.4 | 0.4 | 1.1 | 1.0 | 0.7 |
| P1-arPLS | A7 joint EMG shared | 0.1 | 0.1 | 9.6 | 3.7 | 2.5 | 2.0 | 9.5 | 0.3 | 0.9 |
| P2-arPLS+SG7 | W2 2% | A1 | 0.3 | 0.9 | 21.6 | 23.6 | 6.2 | 0.5 | 322.6 | 2.2 | 1.7 |
| P2-arPLS+SG7 | A7 joint EMG shared | 0.5 | 0.2 | 12.0 | 4.2 | 2.3 | 1.9 | 11.0 | 0.3 | 1.0 |

## 3. Median |MF rel err| % (single peaks: median |area err| %) -- dirty

| method | single_sym | single_tail | doublet_Rs0.5 | doublet_Rs0.75 | doublet_Rs1.0 | doublet_Rs1.5 | rider | shoulder | ctce4 |
|---|---|---|---|---|---|---|---|---|---|
| P0 | W1 repo valley | B4 line | A0  [CURRENT] | 3.0 | 3.7 | 253.4 (85F) | 116.8 (35F) | 37.1 (11F) | 5.1 (10F) | 65.5 (59F) | 21.0 | 42.2 |
| P0 | W0 repo 2nd-deriv | B4 line | A0 | 2.8 | 9.7 | 144.6 (85F) | 107.8 (35F) | 34.1 (11F) | 10.2 (10F) | 61.9 (59F) | 24.5 | 46.9 |
| P0 | W1 repo valley | repo Gauss fit (A4) | 0.7 | 9.2 | 253.4 (86F) | 170.8 (69F) | 51.1 (56F) | 2.1 (15F) | 108.6 (77F) | 15.7 (35F) | 100.0 |
| P0 | W2 2% | B4 line | A0 | 4.4 | 4.9 | 100.0 | 85.6 | 34.8 | 9.2 | 99.1 | 20.0 | 54.6 |
| P1-B0 | W2 2% | A1 | 6.1 | 4.1 | 25.1 | 26.5 | 7.7 | 10.6 | 225.6 | 12.3 | 24.0 |
| P1-arPLS | W2 2% | A1 | 0.8 | 1.4 | 21.4 | 23.9 | 7.2 | 3.9 | 208.9 | 9.5 | 9.1 |
| P1-arPLS | W3 2.5 hw | A1 | 0.8 | 2.9 | 20.1 | 26.7 | 6.7 | 3.7 | 40.7 | 9.8 | 8.0 |
| P1-arPLS | W4 d1 | A1 | 1.0 | 1.7 | 21.3 | 27.1 | 7.5 | 4.0 | 179.8 | 11.3 | 15.7 |
| P1-arPLS | A3 tangent skim | 0.8 | 1.4 | 100.8 | 81.3 | 37.7 | 6.3 | 95.7 | 14.1 | 9.5 |
| P1-arPLS | A5 single EMG fit | 0.9 | 0.8 | 146.4 | 55.8 | 20.8 | 5.2 | 96.2 | 22.2 | 39.5 |
| P1-arPLS | A6 joint Gauss | 0.6 | 1.4 | 40.4 | 18.2 | 6.4 | 2.4 | 385.3 | 5.2 | 15.3 |
| P1-arPLS | A6 joint EMG | 0.7 | 0.6 | 29.2 | 9.6 | 2.6 | 1.7 | 5.0 | 3.8 | 4.9 |
| P1-arPLS | A7 joint EMG shared | 0.6 | 0.7 | 11.9 | 4.4 | 3.5 | 2.9 | 12.7 | 2.2 | 2.9 |
| P2-arPLS+SG7 | W2 2% | A1 | 1.0 | 1.3 | 19.3 | 22.5 | 7.4 | 4.6 | 399.7 | 7.5 | 7.7 |
| P2-arPLS+SG7 | A7 joint EMG shared | 1.2 | 1.1 | 15.0 | 5.5 | 3.6 | 3.6 | 14.8 | 1.5 | 4.5 |

## 4. Baseline study (dirty traces): median |error| % of the SMALLER peak / of MF; per-peak bias

| baseline | integrator | single_sym bias | rider minor MdAE | rider MF rel | ctce4 MF rel | doublet_Rs1.0 MF rel | small-peak (<20 sigma) MdAE | all-peak bias |
|---|---|---|---|---|---|---|---|---|
| B0 | W2 2% | A1 | 6.1 | 210.9 | 225.6 | 24.0 | 7.7 | 41.7 | 4.0 |
| B0 | A7 joint EMG shared | 0.1 | 11.8 | 11.6 | 3.2 | 3.2 | 7.7 | -0.0 |
| B0c | W2 2% | A1 | 0.5 | 209.8 | 146.6 | 7.7 | 7.4 | 14.4 | -0.4 |
| B0c | A7 joint EMG shared | 0.1 | 11.7 | 11.5 | 3.0 | 3.3 | 8.1 | -0.0 |
| ALS | W2 2% | A1 | 4.6 | 202.4 | 203.7 | 23.1 | 7.8 | 32.6 | 1.8 |
| ALS | A7 joint EMG shared | 0.0 | 10.3 | 10.1 | 3.2 | 3.3 | 7.5 | -0.1 |
| arPLS | W2 2% | A1 | 0.2 | 227.9 | 208.9 | 9.1 | 7.2 | 11.3 | 0.1 |
| arPLS | A7 joint EMG shared | 0.1 | 12.6 | 12.7 | 2.9 | 3.5 | 8.0 | 0.1 |
| SNIP | W2 2% | A1 | 7.3 | 173.5 | 148.6 | 32.4 | 6.6 | 28.7 | 3.6 |
| SNIP | A7 joint EMG shared | 0.0 | 8.3 | 8.9 | 3.8 | 3.9 | 7.7 | -0.3 |
| RB | W2 2% | A1 | 4.3 | 208.1 | 193.9 | 20.1 | 5.8 | 27.5 | 2.1 |
| RB | A7 joint EMG shared | -0.1 | 10.2 | 10.9 | 3.7 | 3.8 | 9.2 | -0.5 |

### 4b. W2 2% | A1, median |peak err| % by drift type (dirty, all scenarios)

| baseline | linear | curved | step |
|---|---|---|---|
| raw-line(B4) | 24.3 | 22.5 | 26.2 |
| B0 | 7.7 | 9.8 | 9.4 |
| B0c | 3.8 | 4.3 | 4.3 |
| ALS | 5.8 | 9.1 | 7.4 |
| arPLS | 3.4 | 4.7 | 4.7 |
| SNIP | 7.1 | 8.9 | 8.6 |
| RB | 6.0 | 6.8 | 6.8 |

## 5. Smoothing (after arPLS): median |MF rel err| % and per-peak bias, dirty traces

| prep | W2 2%: MF rel (avg over scen) | W2 2%: peak bias | W2: doublet_Rs0.75 MF rel | valley: MF rel | A7: MF rel | A7: peak bias |
|---|---|---|---|---|---|---|
| arPLS | 40.5 | 0.1 | 23.9 | 77.4 | 5.8 | 0.1 |
| arPLS+SG7 | 66.9 | 0.4 | 22.5 | 49.4 | 6.9 | 0.6 |
| arPLS+SG15 | 63.7 | 1.2 | 21.5 | 39.9 | 23.3 | 3.4 |
| arPLS+G7 | 73.0 | 0.4 | 27.3 | 43.2 | 7.0 | 0.4 |
| arPLS+G15 | 73.0 | 1.2 | 20.0 | 37.5 | 15.0 | 1.2 |

## 6. Boundary sensitivity: median (p90) |area change| % when both bounds move 2 scans out / in (fit: window +-2)

| method | clean | dirty | dirty, minor peak only |
|---|---|---|---|
| P1-B0 | W2 2% | A1 | 5.95 (33.4) | 6.30 (33.9) | 10.07 (50.7) |
| P1-arPLS | W2 2% | A1 | 5.65 (35.5) | 5.90 (34.2) | 9.26 (52.0) |
| P1-arPLS | W3 2.5 hw | A1 | 4.69 (37.8) | 5.17 (35.6) | 9.96 (53.7) |
| P1-arPLS | W4 d1 | A1 | 5.53 (35.4) | 5.72 (37.4) | 10.58 (52.2) |
| P1-arPLS | A7 joint EMG shared | 0.03 (0.5) | 0.10 (1.3) | 0.18 (1.6) |
| P0 | W1 repo valley | B4 line | A0  [CURRENT] | 3.27 (24.4) | 5.80 (36.8) | 12.73 (55.0) |
| P0 | W2 2% | B4 line | A0 | 13.33 (53.0) | 16.77 (67.4) | 22.84 (78.7) |