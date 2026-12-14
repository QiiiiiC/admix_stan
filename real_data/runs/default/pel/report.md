# pel: YRI, CEU, CHB, PEL

Haploid samples {'YRI': 216, 'CEU': 198, 'CHB': 206, 'PEL': 170}; analysed genome 3456 cM; 18672 IBD segments in bins 2.0-25.0 cM; 313798 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 3.2 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -5723.0 | -4944.9 | 0 |
| 1 | 138 | -2526.9 | -1748.8 | 0 |
| 2 | 2373 | -778.1 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `(((CHB,[PEL]1),([CEU]1,[PEL]2)),(YRI,[CEU]2))` | 2 | -778.1 | +0.0 | 1 | 301138 | 26.6 |
| 2 | `((((CHB,[YRI]1),[PEL]1),[YRI]2),(CEU,[PEL]2))` | 2 | -812.3 | -34.1 | 1.49e-15 | 23225 | 56.7 |
| 3 | `(((CEU,[PEL]1),[YRI]1),((CHB,[YRI]2),[PEL]2))` | 2 | -822.9 | -44.8 | 3.4e-20 | 22101 | 71.1 |
| 4 | `(((CEU,[YRI]1),[PEL]1),((CHB,[PEL]2),[YRI]2))` | 2 | -824.2 | -46.1 | 9.4e-21 | 105216 | 14.3 |
| 5 | `(((CHB,[PEL]1),(YRI,[CEU]1)),([CEU]2,[PEL]2))` | 2 | -828.3 | -50.2 | 1.57e-22 | 139284 | 14.2 |
| 6 | `(((YRI,[CEU]1),([CEU]2,[PEL]1)),(CHB,[PEL]2))` | 2 | -843.3 | -65.2 | 4.88e-29 | 94746 | 17.9 |
| 7 | `(((CEU,[PEL]1),([CHB]1,[PEL]2)),(YRI,[CHB]2))` | 2 | -872.6 | -94.5 | 9.38e-42 | 11764 | 111.1 |
| 8 | `(((YRI,[CHB]1),([CHB]2,[PEL]1)),(CEU,[PEL]2))` | 2 | -910.3 | -132.2 | 3.8e-58 | 11402 | 114.4 |
| 9 | `(((CEU,[PEL]1),(YRI,[CHB]1)),([CHB]2,[PEL]2))` | 2 | -914.0 | -135.9 | 9.98e-60 | 10956 | 122.2 |
| 10 | `((((CEU,[YRI]1),[PEL]1),[YRI]2),(CHB,[PEL]2))` | 2 | -991.0 | -212.9 | 3.43e-93 | 3985946 | 49.1 |
| 11 | `(((PEL,[CEU]1),[CHB]1),((YRI,[CHB]2),[CEU]2))` | 2 | -1008.1 | -230.0 | 1.31e-100 | 6785 | 152.7 |
| 12 | `(((CEU,[[PEL]1]1),(CHB,[[PEL]1]2)),(YRI,[PEL]2))` | 2 | -1023.3 | -245.2 | 3.39e-107 | 154909559 | 34.4 |
| 13 | `((((PEL,[CEU]1),[CHB]1),[CEU]2),(YRI,[CHB]2))` | 2 | -1023.8 | -245.6 | 2.07e-107 | 11048 | 261.7 |
| 14 | `(((CEU,[PEL]1),(CHB,[[PEL]2]1)),(YRI,[[PEL]2]2))` | 2 | -1040.5 | -262.4 | 1.1e-114 | 106999973 | 33.5 |
| 15 | `(((CEU,[[PEL]1]1),(CHB,[PEL]2)),(YRI,[[PEL]1]2))` | 2 | -1056.1 | -278.0 | 1.8e-121 | 188382950 | 32.4 |
| 2082 | `(((CEU,PEL),CHB),YRI)` | 0 | -5723.0 | -4944.9 | 0 | 1463045 | 36736.5 |
| 337 | `(((CEU,[PEL]1),(CHB,[PEL]2)),YRI)` | 1 | -2526.9 | -1748.8 | 0 | 3860877 | 1342.2 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((CEU,PEL),CHB),YRI)`

ELBO -5723.0 (-4944.9).

| | | posterior mean (SD) |
|---|---|---|
| merge | PEL + CEU -> CEUPEL | 206 (2) gen |
| merge | CEUPEL + CHB -> CEUCHBPEL | 319 (2) gen |
| merge | CEUCHBPEL + YRI -> root | 360 (4) gen |
| Ne | YRI | 209,704 (6,057) |
| Ne | CEU | 249,550 (6,152) |
| Ne | CHB | 3,412,260 (232,933) |
| Ne | PEL | 91,518 (1,493) |
| Ne | CEUPEL | 2,757 (200) |
| Ne | CEUCHBPEL | 193 (24) |
| Ne | root | 684 (132) |

## Best graph with 1 admixture: `(((CEU,[PEL]1),(CHB,[PEL]2)),YRI)`

ELBO -2526.9 (-1748.8).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PEL <- PEL1, PEL2 | 161 (1) gen |
| merge | PEL1 + CEU -> CEUPEL | 186 (1) gen |
| merge | PEL2 + CHB -> CHBPEL | 259 (2) gen |
| merge | CEUPEL + CHBPEL -> CEUCHBPEL | 367 (2) gen |
| merge | CEUCHBPEL + YRI -> root | 385 (2) gen |
| fraction | PEL: share from PEL1 | 0.434 (0.006) |
| Ne | YRI | 212,501 (4,324) |
| Ne | CEU | 308,365 (9,826) |
| Ne | CHB | 6,831,499 (901,498) |
| Ne | PEL | 288,846 (12,145) |
| Ne | PEL1 | 6,598 (1,156) |
| Ne | PEL2 | 400 (16) |
| Ne | CEUPEL | 2,939 (84) |
| Ne | CHBPEL | 1,043 (41) |
| Ne | CEUCHBPEL | 79 (5) |
| Ne | root | 258 (24) |

## Best graph with 2 admixtures: `(((CHB,[PEL]1),([CEU]1,[PEL]2)),(YRI,[CEU]2))`

ELBO -778.1 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | CEU <- CEU1, CEU2 | 117 (5) gen |
| merge | YRI + CEU1 -> YRICEU | 222 (2) gen |
| admixture | PEL <- PEL1, PEL2 | 150 (1) gen |
| merge | CEU2 + PEL1 -> CEUPEL | 205 (2) gen |
| merge | PEL2 + CHB -> CHBPEL | 285 (2) gen |
| merge | CHBPEL + CEUPEL -> CEUCHBPEL | 303 (2) gen |
| merge | YRICEU + CEUCHBPEL -> root | 316 (3) gen |
| fraction | CEU: share from CEU1 | 0.001 (0.000) |
| fraction | PEL: share from PEL1 | 0.580 (0.004) |
| Ne | YRI | 544,491 (23,745) |
| Ne | CEU | 604,244 (29,221) |
| Ne | CHB | 7,877,504 (1,170,585) |
| Ne | PEL | 306,717 (13,477) |
| Ne | CEU1 | 0 (0) |
| Ne | CEU2 | 16,328 (2,664) |
| Ne | YRICEU | 443 (25) |
| Ne | PEL1 | 39,255 (31,849) |
| Ne | PEL2 | 313 (11) |
| Ne | CEUPEL | 3,396 (173) |
| Ne | CHBPEL | 171 (20) |
| Ne | CEUCHBPEL | 768 (120) |
| Ne | root | 4,123 (549) |

