# pur: YRI, CEU, CHB, PUR

Haploid samples {'YRI': 216, 'CEU': 198, 'CHB': 206, 'PUR': 208}; analysed genome 3456 cM; 47702 IBD segments in bins 2.0-25.0 cM; 323172 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 3.4 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -6037.0 | -4667.5 | 0 |
| 1 | 138 | -2537.5 | -1167.9 | 0 |
| 2 | 2373 | -1369.5 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `(((CEU,[[PUR]1]1),(CHB,[[PUR]1]2)),(YRI,[PUR]2))` | 2 | -1369.5 | +0.0 | 1 | 345377636 | 15.0 |
| 2 | `(((CEU,[PUR]1),(CHB,[[PUR]2]1)),(YRI,[[PUR]2]2))` | 2 | -1378.8 | -9.3 | 9.56e-05 | 422528922 | 28.1 |
| 3 | `(((CEU,[[PUR]1]1),(CHB,[PUR]2)),(YRI,[[PUR]1]2))` | 2 | -1390.7 | -21.1 | 6.71e-10 | 910078288 | 24.1 |
| 4 | `((((CEU,[[PUR]1]1),[PUR]2),(YRI,[[PUR]1]2)),CHB)` | 2 | -1403.1 | -33.5 | 2.71e-15 | 1000042945816 | 52.3 |
| 5 | `((((CEU,[[PUR]1]1),[[PUR]1]2),(YRI,[PUR]2)),CHB)` | 2 | -1412.3 | -42.8 | 2.7e-19 | 1000042934034 | 43.3 |
| 6 | `(((CHB,[[PUR]1]1),(YRI,[[PUR]1]2)),(CEU,[PUR]2))` | 2 | -1456.6 | -87.1 | 1.51e-38 | 1000005293384 | 12.2 |
| 7 | `(((CHB,[PUR]1),(YRI,[[PUR]2]1)),(CEU,[[PUR]2]2))` | 2 | -1460.0 | -90.5 | 5.11e-40 | 1000004649525 | 12.7 |
| 8 | `(((CHB,[[PUR]1]1),(YRI,[PUR]2)),(CEU,[[PUR]1]2))` | 2 | -1461.1 | -91.5 | 1.83e-40 | 1000004993142 | 14.6 |
| 9 | `(((CEU,[[PUR]1]1),(YRI,[[PUR]1]2)),(CHB,[PUR]2))` | 2 | -1495.1 | -125.5 | 3e-55 | 999443586366 | 12.2 |
| 10 | `(((CEU,[PUR]1),(YRI,[[PUR]2]1)),(CHB,[[PUR]2]2))` | 2 | -1497.4 | -127.9 | 2.97e-56 | 999983485579 | 16.9 |
| 11 | `(((CEU,[[PUR]1]1),(YRI,[PUR]2)),(CHB,[[PUR]1]2))` | 2 | -1509.4 | -139.9 | 1.76e-61 | 1000020734836 | 12.9 |
| 12 | `((((CEU,[PUR]1),[[PUR]2]1),(YRI,[[PUR]2]2)),CHB)` | 2 | -1584.8 | -215.3 | 3.28e-94 | 1000040809231 | 46.6 |
| 13 | `(((CHB,[CEU]1),([CEU]2,[PUR]1)),(YRI,[PUR]2))` | 2 | -1780.2 | -410.6 | 4.7e-179 | 194046825 | 4083.2 |
| 14 | `(((CHB,[CEU]1),(YRI,[PUR]1)),([CEU]2,[PUR]2))` | 2 | -1952.0 | -582.4 | 1.12e-253 | 1000008901501 | 3953.6 |
| 15 | `(((CEU,[PUR]1),([PUR]2,[YRI]1)),(CHB,[YRI]2))` | 2 | -1990.2 | -620.7 | 2.79e-270 | 1000079223596 | 2611.5 |
| 1268 | `(((CEU,PUR),YRI),CHB)` | 0 | -6037.0 | -4667.5 | 0 | 965131335278 | 105161.1 |
| 66 | `(((CEU,[PUR]1),(YRI,[PUR]2)),CHB)` | 1 | -2537.5 | -1167.9 | 0 | 1000050739976 | 4960.9 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((CEU,PUR),YRI),CHB)`

ELBO -6037.0 (-4667.5).

| | | posterior mean (SD) |
|---|---|---|
| merge | PUR + CEU -> CEUPUR | 39 (0) gen |
| merge | YRI + CEUPUR -> YRICEUPUR | 207 (5) gen |
| merge | YRICEUPUR + CHB -> root | 230 (5) gen |
| Ne | YRI | 229,634 (4,844) |
| Ne | CEU | 200,175 (7,495) |
| Ne | CHB | 2,170,049 (133,092) |
| Ne | PUR | 12,704 (213) |
| Ne | CEUPUR | 341,985 (8,610) |
| Ne | YRICEUPUR | 9,014 (2,041) |
| Ne | root | 22,574 (3,913) |

## Best graph with 1 admixture: `(((CEU,[PUR]1),(YRI,[PUR]2)),CHB)`

ELBO -2537.5 (-1167.9).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PUR <- PUR1, PUR2 | 32 (0) gen |
| merge | PUR1 + YRI -> YRIPUR | 209 (1) gen |
| merge | PUR2 + CEU -> CEUPUR | 164 (2) gen |
| merge | YRIPUR + CEUPUR -> YRICEUPUR | 407 (3) gen |
| merge | YRICEUPUR + CHB -> root | 409 (3) gen |
| fraction | PUR: share from PUR1 | 0.142 (0.003) |
| Ne | YRI | 485,746 (18,050) |
| Ne | CEU | 318,695 (9,996) |
| Ne | CHB | 1,995,930 (100,455) |
| Ne | PUR | 10,254 (226) |
| Ne | PUR1 | 40,694 (35,664) |
| Ne | PUR2 | 384,830 (146,184) |
| Ne | YRIPUR | 880 (23) |
| Ne | CEUPUR | 5,796 (288) |
| Ne | YRICEUPUR | 23 (1) |
| Ne | root | 21 (1) |

## Best graph with 2 admixtures: `(((CEU,[[PUR]1]1),(CHB,[[PUR]1]2)),(YRI,[PUR]2))`

ELBO -1369.5 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PUR <- PUR1, PUR2 | 32 (0) gen |
| merge | YRI + PUR1 -> YRIPUR | 145 (4) gen |
| admixture | PUR2 <- PUR21, PUR22 | 170 (1) gen |
| merge | PUR21 + CEU -> CEUPUR | 179 (1) gen |
| merge | PUR22 + CHB -> CHBPUR | 253 (3) gen |
| merge | CEUPUR + CHBPUR -> CEUCHBPUR | 360 (3) gen |
| merge | CEUCHBPUR + YRIPUR -> root | 387 (3) gen |
| fraction | PUR: share from PUR1 | 0.149 (0.001) |
| fraction | PUR2: share from PUR21 | 0.887 (0.001) |
| Ne | YRI | 570,653 (16,419) |
| Ne | CEU | 345,674 (9,715) |
| Ne | CHB | 8,454,516 (1,012,724) |
| Ne | PUR | 10,315 (145) |
| Ne | PUR1 | 103,897 (95,119) |
| Ne | PUR2 | 789,420 (257,712) |
| Ne | YRIPUR | 8,078 (1,036) |
| Ne | PUR21 | 2,669 (418) |
| Ne | PUR22 | 520 (85) |
| Ne | CEUPUR | 3,031 (62) |
| Ne | CHBPUR | 1,020 (45) |
| Ne | CEUCHBPUR | 146 (14) |
| Ne | root | 4,131 (1,060) |

