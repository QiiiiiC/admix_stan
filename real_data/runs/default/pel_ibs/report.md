# pel_ibs: YRI, IBS, CHB, PEL

Haploid samples {'YRI': 216, 'IBS': 214, 'CHB': 206, 'PEL': 170}; analysed genome 3456 cM; 19227 IBD segments in bins 2.0-25.0 cM; 314782 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 2.9 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -5865.9 | -4922.8 | 0 |
| 1 | 138 | -2644.5 | -1701.3 | 0 |
| 2 | 2373 | -943.2 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `(((CHB,[[PEL]1]1),(YRI,[[PEL]1]2)),(IBS,[PEL]2))` | 2 | -943.2 | +0.0 | 1 | 6693178 | 25.9 |
| 2 | `(((([PEL]1,[YRI]1),CHB),[YRI]2),(IBS,[PEL]2))` | 2 | -1057.6 | -114.4 | 2.01e-50 | 952917 | 32.1 |
| 3 | `(((CHB,[[PEL]1]1),(YRI,[PEL]2)),(IBS,[[PEL]1]2))` | 2 | -1094.4 | -151.2 | 2.14e-66 | 12398048 | 57.2 |
| 4 | `((((CHB,[YRI]1),[PEL]1),[YRI]2),(IBS,[PEL]2))` | 2 | -1280.1 | -337.0 | 4.57e-147 | 14985997601 | 34.1 |
| 5 | `(((CHB,[PEL]1),(YRI,[IBS]1)),([IBS]2,[PEL]2))` | 2 | -1319.5 | -376.4 | 3.5e-164 | 39869755225 | 23.9 |
| 6 | `(((YRI,[CHB]1),([CHB]2,[PEL]1)),(IBS,[PEL]2))` | 2 | -1365.5 | -422.3 | 3.87e-184 | 6374329213 | 41.4 |
| 7 | `(((IBS,[PEL]1),[YRI]1),(([PEL]2,[YRI]2),CHB))` | 2 | -1374.7 | -431.5 | 3.96e-188 | 4326484202 | 43.5 |
| 8 | `(((YRI,[IBS]1),([IBS]2,[PEL]1)),(CHB,[PEL]2))` | 2 | -1380.1 | -436.9 | 1.81e-190 | 199045559168 | 73.7 |
| 9 | `(((CHB,[[PEL]1]1),(IBS,[[PEL]1]2)),(YRI,[PEL]2))` | 2 | -1402.0 | -458.8 | 5.6e-200 | 1000051182405 | 38.2 |
| 10 | `(((IBS,[[PEL]1]1),(YRI,[[PEL]1]2)),(CHB,[PEL]2))` | 2 | -1436.7 | -493.6 | 4.41e-215 | 393209062065 | 32.8 |
| 11 | `(((IBS,[[PEL]1]1),(YRI,[PEL]2)),(CHB,[[PEL]1]2))` | 2 | -1437.8 | -494.6 | 1.59e-215 | 372070610145 | 38.0 |
| 12 | `(((CHB,[PEL]1),(IBS,[[PEL]2]1)),(YRI,[[PEL]2]2))` | 2 | -1439.1 | -495.9 | 4.11e-216 | 1000036719834 | 44.1 |
| 13 | `(((CHB,[PEL]1),(YRI,[[PEL]2]1)),(IBS,[[PEL]2]2))` | 2 | -1451.0 | -507.8 | 2.85e-221 | 93558212159 | 38.3 |
| 14 | `(((IBS,[PEL]1),(YRI,[[PEL]2]1)),(CHB,[[PEL]2]2))` | 2 | -1456.3 | -513.1 | 1.46e-223 | 393192811792 | 40.8 |
| 15 | `(((CHB,[YRI]1),[PEL]1),((IBS,[PEL]2),[YRI]2))` | 2 | -1470.4 | -527.2 | 1.05e-229 | 79747031859 | 72.3 |
| 1572 | `(((IBS,PEL),CHB),YRI)` | 0 | -5865.9 | -4922.8 | 0 | 2020599399 | 100565.9 |
| 224 | `(((IBS,[PEL]1),CHB),(YRI,[PEL]2))` | 1 | -2644.5 | -1701.3 | 0 | 264004173 | 30138.6 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((IBS,PEL),CHB),YRI)`

ELBO -5865.9 (-4922.8).

| | | posterior mean (SD) |
|---|---|---|
| merge | PEL + IBS -> IBSPEL | 139 (2) gen |
| merge | IBSPEL + CHB -> IBSCHBPEL | 156 (2) gen |
| merge | IBSCHBPEL + YRI -> root | 226 (6) gen |
| Ne | YRI | 212,495 (4,723) |
| Ne | IBS | 342,016 (11,357) |
| Ne | CHB | 3,137,483 (246,977) |
| Ne | PEL | 95,176 (2,515) |
| Ne | IBSPEL | 8,984 (981) |
| Ne | IBSCHBPEL | 106,293 (9,579) |
| Ne | root | 84,724 (18,245) |

## Best graph with 1 admixture: `(((IBS,[PEL]1),CHB),(YRI,[PEL]2))`

ELBO -2644.5 (-1701.3).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PEL <- PEL1, PEL2 | 122 (2) gen |
| merge | YRI + PEL1 -> YRIPEL | 212 (2) gen |
| merge | PEL2 + IBS -> IBSPEL | 129 (2) gen |
| merge | IBSPEL + CHB -> IBSCHBPEL | 137 (2) gen |
| merge | IBSCHBPEL + YRIPEL -> root | 364 (10) gen |
| fraction | PEL: share from PEL1 | 0.014 (0.002) |
| Ne | YRI | 555,679 (23,311) |
| Ne | IBS | 302,055 (8,690) |
| Ne | CHB | 3,091,866 (266,011) |
| Ne | PEL | 436,299 (22,512) |
| Ne | PEL1 | 0 (0) |
| Ne | PEL2 | 1,096 (145) |
| Ne | YRIPEL | 636 (55) |
| Ne | IBSPEL | 9,010 (838) |
| Ne | IBSCHBPEL | 195,288 (14,386) |
| Ne | root | 7,684 (2,907) |

## Best graph with 2 admixtures: `(((CHB,[[PEL]1]1),(YRI,[[PEL]1]2)),(IBS,[PEL]2))`

ELBO -943.2 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PEL <- PEL1, PEL2 | 71 (2) gen |
| merge | IBS + PEL1 -> IBSPEL | 78 (2) gen |
| admixture | PEL2 <- PEL21, PEL22 | 179 (2) gen |
| merge | PEL21 + YRI -> YRIPEL | 204 (1) gen |
| merge | PEL22 + CHB -> CHBPEL | 247 (1) gen |
| merge | YRIPEL + CHBPEL -> YRICHBPEL | 407 (4) gen |
| merge | YRICHBPEL + IBSPEL -> root | 410 (4) gen |
| fraction | PEL: share from PEL1 | 0.428 (0.003) |
| fraction | PEL2: share from PEL21 | 0.061 (0.002) |
| Ne | YRI | 544,216 (22,233) |
| Ne | IBS | 481,548 (17,647) |
| Ne | CHB | 7,945,356 (794,642) |
| Ne | PEL | 385,511 (22,920) |
| Ne | PEL1 | 74,777 (3,990) |
| Ne | PEL2 | 21,496 (3,082) |
| Ne | IBSPEL | 72,364 (3,842) |
| Ne | PEL21 | 1,692 (1,158) |
| Ne | PEL22 | 231 (12) |
| Ne | YRIPEL | 912 (23) |
| Ne | CHBPEL | 1,418 (44) |
| Ne | YRICHBPEL | 64 (8) |
| Ne | root | 73 (9) |

