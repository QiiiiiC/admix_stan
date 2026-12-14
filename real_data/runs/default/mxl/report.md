# mxl: YRI, CEU, CHB, MXL

Haploid samples {'YRI': 216, 'CEU': 198, 'CHB': 206, 'MXL': 128}; analysed genome 3456 cM; 13389 IBD segments in bins 2.0-25.0 cM; 318636 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 2.9 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -3783.4 | -2972.8 | 0 |
| 1 | 138 | -1586.9 | -776.4 | 0 |
| 2 | 2373 | -810.5 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `((((CHB,[YRI]1),[MXL]1),[YRI]2),(CEU,[MXL]2))` | 2 | -810.5 | +0.0 | 0.993 | 252785227 | 29.2 |
| 2 | `(((CHB,[MXL]1),([CEU]1,[MXL]2)),(YRI,[CEU]2))` | 2 | -815.4 | -4.9 | 0.00735 | 5927641459 | 18.3 |
| 3 | `(((CHB,[MXL]1),(YRI,[CEU]1)),([CEU]2,[MXL]2))` | 2 | -837.7 | -27.1 | 1.65e-12 | 1501568750 | 9.9 |
| 4 | `(((CEU,[MXL]1),[YRI]1),((CHB,[YRI]2),[MXL]2))` | 2 | -841.3 | -30.8 | 4.16e-14 | 126349296 | 32.4 |
| 5 | `(((CEU,[MXL]1),([CHB]1,[MXL]2)),(YRI,[CHB]2))` | 2 | -865.0 | -54.5 | 2.11e-24 | 56122033138 | 33.1 |
| 6 | `(((CHB,[YRI]1),(MXL,[CEU]1)),([CEU]2,[YRI]2))` | 2 | -883.1 | -72.6 | 2.97e-32 | 669175678 | 260.9 |
| 7 | `(((CEU,[MXL]1),(YRI,[CHB]1)),([CHB]2,[MXL]2))` | 2 | -899.0 | -88.5 | 3.7e-39 | 762157651 | 33.6 |
| 8 | `(((YRI,[CHB]1),([CHB]2,[MXL]1)),(CEU,[MXL]2))` | 2 | -899.2 | -88.6 | 3.14e-39 | 1479689024 | 38.7 |
| 9 | `(((CEU,[[MXL]1]1),(CHB,[[MXL]1]2)),(YRI,[MXL]2))` | 2 | -931.9 | -121.3 | 2e-53 | 139892053 | 15.9 |
| 10 | `(((YRI,[CEU]1),([CEU]2,[MXL]1)),(CHB,[MXL]2))` | 2 | -938.3 | -127.8 | 3.24e-56 | 57197505 | 18.9 |
| 11 | `(((CEU,[MXL]1),(CHB,[[MXL]2]1)),(YRI,[[MXL]2]2))` | 2 | -961.8 | -151.3 | 1.95e-66 | 50598293 | 28.8 |
| 12 | `((((CEU,[MXL]1),[YRI]1),[MXL]2),(CHB,[YRI]2))` | 2 | -971.3 | -160.8 | 1.47e-70 | 16876599752 | 15.1 |
| 13 | `(((CEU,[[MXL]1]1),(CHB,[MXL]2)),(YRI,[[MXL]1]2))` | 2 | -982.3 | -171.8 | 2.4e-75 | 69842099 | 17.4 |
| 14 | `((((MXL,[CEU]1),[CHB]1),[CEU]2),(YRI,[CHB]2))` | 2 | -994.4 | -183.9 | 1.37e-80 | 27363909650 | 452.2 |
| 15 | `(((CHB,[YRI]1),([CEU]1,[YRI]2)),(MXL,[CEU]2))` | 2 | -1011.4 | -200.9 | 5.62e-88 | 14562991482 | 392.7 |
| 1166 | `(((CEU,MXL),CHB),YRI)` | 0 | -3783.4 | -2972.8 | 0 | 19289756178 | 35075.7 |
| 124 | `(((MXL,[CEU]1),(YRI,[CEU]2)),CHB)` | 1 | -1586.9 | -776.4 | 0 | 26612778376 | 564.1 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((CEU,MXL),CHB),YRI)`

ELBO -3783.4 (-2972.8).

| | | posterior mean (SD) |
|---|---|---|
| merge | MXL + CEU -> CEUMXL | 176 (3) gen |
| merge | CEUMXL + CHB -> CEUCHBMXL | 338 (2) gen |
| merge | CEUCHBMXL + YRI -> root | 364 (3) gen |
| Ne | YRI | 211,559 (5,100) |
| Ne | CEU | 276,801 (9,362) |
| Ne | CHB | 2,768,655 (199,145) |
| Ne | MXL | 186,690 (6,250) |
| Ne | CEUMXL | 5,750 (670) |
| Ne | CEUCHBMXL | 118 (18) |
| Ne | root | 487 (45) |

## Best graph with 1 admixture: `(((MXL,[CEU]1),(YRI,[CEU]2)),CHB)`

ELBO -1586.9 (-776.4).

| | | posterior mean (SD) |
|---|---|---|
| admixture | CEU <- CEU1, CEU2 | 140 (3) gen |
| merge | YRI + CEU1 -> YRICEU | 216 (1) gen |
| merge | CEU2 + MXL -> CEUMXL | 167 (1) gen |
| merge | YRICEU + CEUMXL -> YRICEUMXL | 388 (3) gen |
| merge | CHB + YRICEUMXL -> root | 392 (3) gen |
| fraction | CEU: share from CEU1 | 0.058 (0.002) |
| Ne | YRI | 479,999 (21,717) |
| Ne | CEU | 599,460 (42,275) |
| Ne | CHB | 2,081,710 (128,341) |
| Ne | MXL | 177,345 (6,098) |
| Ne | CEU1 | 5 (0) |
| Ne | CEU2 | 31,362 (23,437) |
| Ne | YRICEU | 711 (21) |
| Ne | CEUMXL | 9,820 (372) |
| Ne | YRICEUMXL | 47 (9) |
| Ne | root | 38 (5) |

## Best graph with 2 admixtures: `((((CHB,[YRI]1),[MXL]1),[YRI]2),(CEU,[MXL]2))`

ELBO -810.5 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | YRI <- YRI1, YRI2 | 166 (4) gen |
| merge | YRI2 + CHB -> YRICHB | 291 (2) gen |
| admixture | MXL <- MXL1, MXL2 | 134 (3) gen |
| merge | CEU + MXL1 -> CEUMXL | 137 (3) gen |
| merge | MXL2 + YRICHB -> YRICHBMXL | 305 (2) gen |
| merge | YRI1 + YRICHBMXL -> YRICHBMXL_5 | 322 (2) gen |
| merge | YRICHBMXL_5 + CEUMXL -> root | 338 (1) gen |
| fraction | YRI: share from YRI1 | 0.894 (0.007) |
| fraction | MXL: share from MXL1 | 0.267 (0.007) |
| Ne | YRI | 709,269 (35,662) |
| Ne | CEU | 538,619 (19,690) |
| Ne | CHB | 6,344,259 (733,900) |
| Ne | MXL | 212,888 (6,410) |
| Ne | YRI1 | 186,625 (186,603) |
| Ne | YRI2 | 6 (1) |
| Ne | YRICHB | 163 (11) |
| Ne | MXL1 | 7,384 (516) |
| Ne | MXL2 | 8,483 (607) |
| Ne | CEUMXL | 7,521 (586) |
| Ne | YRICHBMXL | 483 (43) |
| Ne | YRICHBMXL_5 | 805 (65) |
| Ne | root | 1,005 (113) |

