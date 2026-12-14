# mxl_ibs: YRI, IBS, CHB, MXL

Haploid samples {'YRI': 216, 'IBS': 214, 'CHB': 206, 'MXL': 128}; analysed genome 3456 cM; 14203 IBD segments in bins 2.0-25.0 cM; 319314 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 2.7 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -3570.6 | -2753.4 | 0 |
| 1 | 138 | -2157.2 | -1339.9 | 0 |
| 2 | 2373 | -817.2 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `(((CHB,[[MXL]1]1),(YRI,[[MXL]1]2)),(IBS,[MXL]2))` | 2 | -817.2 | +0.0 | 1 | 3546292 | 11.8 |
| 2 | `(((([MXL]1,[YRI]1),CHB),[YRI]2),(IBS,[MXL]2))` | 2 | -903.0 | -85.8 | 5.53e-38 | 3163555 | 18.0 |
| 3 | `(((([IBS]1,[YRI]1),CHB),[YRI]2),(MXL,[IBS]2))` | 2 | -1070.3 | -253.1 | 1.22e-110 | 3613149211 | 176.7 |
| 4 | `(((CHB,[[MXL]1]1),(YRI,[MXL]2)),(IBS,[[MXL]1]2))` | 2 | -1085.9 | -268.6 | 2.19e-117 | 3196673 | 341.6 |
| 5 | `((((MXL,[IBS]1),([IBS]2,[YRI]1)),[YRI]2),CHB)` | 2 | -1184.9 | -367.7 | 2.09e-160 | 19478343468 | 213.5 |
| 6 | `((((CHB,[YRI]1),[MXL]1),[YRI]2),(IBS,[MXL]2))` | 2 | -1187.5 | -370.3 | 1.59e-161 | 564337780 | 484.2 |
| 7 | `(((MXL,[IBS]1),[YRI]1),(([IBS]2,[YRI]2),CHB))` | 2 | -1237.8 | -420.5 | 2.33e-183 | 235718667 | 437.3 |
| 8 | `((((([IBS]1,[MXL]1),YRI),[IBS]2),[MXL]2),CHB)` | 2 | -1255.4 | -438.2 | 5.12e-191 | 2132111 | 19.6 |
| 9 | `(((IBS,[MXL]1),[YRI]1),(([MXL]2,[YRI]2),CHB))` | 2 | -1296.7 | -479.4 | 6.11e-209 | 33365401 | 1198.5 |
| 10 | `((((MXL,[IBS]1),[YRI]1),([IBS]2,[YRI]2)),CHB)` | 2 | -1333.9 | -516.7 | 4.1e-225 | 9348298449 | 424.3 |
| 11 | `(((((IBS,[MXL]1),[YRI]1),[MXL]2),[YRI]2),CHB)` | 2 | -1365.5 | -548.3 | 7.75e-239 | 35250004968 | 239.7 |
| 12 | `(((YRI,[CHB]1),([CHB]2,[MXL]1)),(IBS,[MXL]2))` | 2 | -1370.2 | -553.0 | 7.04e-241 | 20428262997 | 1779.1 |
| 13 | `(((((IBS,[MXL]1),[YRI]1),[YRI]2),[MXL]2),CHB)` | 2 | -1461.6 | -644.3 | 1.48e-280 | 44859923561 | 1157.1 |
| 14 | `((((YRI,[(IBS,[MXL]1)]1),[(IBS,[MXL]1)]2),[MXL]2),CHB)` | 2 | -1498.1 | -680.9 | 2.04e-296 | 13193990 | 1377.7 |
| 15 | `(((CHB,[[MXL]1]1),(IBS,[MXL]2)),(YRI,[[MXL]1]2))` | 2 | -1499.5 | -682.3 | 4.92e-297 | 54103618 | 7317.7 |
| 756 | `(((IBS,MXL),CHB),YRI)` | 0 | -3570.6 | -2753.4 | 0 | 21118604912 | 37265.2 |
| 211 | `(((IBS,MXL),[CHB]1),(YRI,[CHB]2))` | 1 | -2157.2 | -1339.9 | 0 | 112022715 | 18063.0 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((IBS,MXL),CHB),YRI)`

ELBO -3570.6 (-2753.4).

| | | posterior mean (SD) |
|---|---|---|
| merge | MXL + IBS -> IBSMXL | 82 (1) gen |
| merge | IBSMXL + CHB -> IBSCHBMXL | 338 (2) gen |
| merge | IBSCHBMXL + YRI -> root | 365 (3) gen |
| Ne | YRI | 211,535 (5,680) |
| Ne | IBS | 399,399 (17,078) |
| Ne | CHB | 2,762,386 (198,735) |
| Ne | MXL | 187,160 (7,531) |
| Ne | IBSMXL | 82,963 (3,890) |
| Ne | IBSCHBMXL | 122 (13) |
| Ne | root | 450 (56) |

## Best graph with 1 admixture: `(((IBS,MXL),[CHB]1),(YRI,[CHB]2))`

ELBO -2157.2 (-1339.9).

| | | posterior mean (SD) |
|---|---|---|
| merge | IBS + MXL -> IBSMXL | 84 (2) gen |
| admixture | CHB <- CHB1, CHB2 | 136 (9) gen |
| merge | YRI + CHB1 -> YRICHB | 239 (2) gen |
| merge | CHB2 + IBSMXL -> IBSCHBMXL | 204 (6) gen |
| merge | YRICHB + IBSCHBMXL -> root | 287 (3) gen |
| fraction | CHB: share from CHB1 | 0.002 (0.001) |
| Ne | YRI | 535,714 (24,351) |
| Ne | IBS | 400,400 (15,648) |
| Ne | CHB | 15,476,665 (3,637,145) |
| Ne | MXL | 187,483 (6,433) |
| Ne | IBSMXL | 76,585 (4,291) |
| Ne | CHB1 | 0 (0) |
| Ne | CHB2 | 68,445 (26,803) |
| Ne | YRICHB | 212 (17) |
| Ne | IBSCHBMXL | 42,651 (8,704) |
| Ne | root | 10,418 (1,125) |

## Best graph with 2 admixtures: `(((CHB,[[MXL]1]1),(YRI,[[MXL]1]2)),(IBS,[MXL]2))`

ELBO -817.2 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | MXL <- MXL1, MXL2 | 15 (2) gen |
| merge | IBS + MXL1 -> IBSMXL | 68 (2) gen |
| admixture | MXL2 <- MXL21, MXL22 | 188 (2) gen |
| merge | MXL21 + YRI -> YRIMXL | 206 (1) gen |
| merge | MXL22 + CHB -> CHBMXL | 251 (2) gen |
| merge | YRIMXL + CHBMXL -> YRICHBMXL | 394 (4) gen |
| merge | YRICHBMXL + IBSMXL -> root | 399 (3) gen |
| fraction | MXL: share from MXL1 | 0.605 (0.002) |
| fraction | MXL2: share from MXL21 | 0.111 (0.002) |
| Ne | YRI | 547,439 (15,564) |
| Ne | IBS | 609,921 (27,381) |
| Ne | CHB | 7,556,471 (875,369) |
| Ne | MXL | 100,750 (15,422) |
| Ne | MXL1 | 301,503 (30,596) |
| Ne | MXL2 | 79,985 (7,199) |
| Ne | IBSMXL | 81,077 (3,248) |
| Ne | MXL21 | 927 (22) |
| Ne | MXL22 | 235 (13) |
| Ne | YRIMXL | 866 (20) |
| Ne | CHBMXL | 1,290 (43) |
| Ne | YRICHBMXL | 99 (13) |
| Ne | root | 112 (12) |

