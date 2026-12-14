# pur_ibs: YRI, IBS, CHB, PUR

Haploid samples {'YRI': 216, 'IBS': 214, 'CHB': 206, 'PUR': 208}; analysed genome 3456 cM; 49289 IBD segments in bins 2.0-25.0 cM; 323375 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 0 in at least one; median 3.2 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -4763.8 | -3548.3 | 0 |
| 1 | 138 | -2532.2 | -1316.7 | 0 |
| 2 | 2373 | -1215.5 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `(((CHB,[[PUR]1]1),(YRI,[[PUR]1]2)),(IBS,[PUR]2))` | 2 | -1215.5 | +0.0 | 1 | 1000020590173 | 75.9 |
| 2 | `(((CHB,[[PUR]1]1),(YRI,[PUR]2)),(IBS,[[PUR]1]2))` | 2 | -1259.0 | -43.5 | 1.28e-19 | 1000018152295 | 94.7 |
| 3 | `(((CHB,[PUR]1),(YRI,[[PUR]2]1)),(IBS,[[PUR]2]2))` | 2 | -1266.8 | -51.3 | 5.02e-23 | 1000017770207 | 85.4 |
| 4 | `(((CHB,[PUR]1),(IBS,[[PUR]2]1)),(YRI,[[PUR]2]2))` | 2 | -1820.7 | -605.2 | 1.46e-263 | 119245118 | 8039.3 |
| 5 | `(((CHB,[(IBS,[PUR]1)]1),[(IBS,[PUR]1)]2),(YRI,[PUR]2))` | 2 | -1883.1 | -667.7 | 1.09e-290 | 476654852 | 5801.8 |
| 6 | `((((IBS,[PUR]1),[CHB]1),[CHB]2),(YRI,[PUR]2))` | 2 | -1900.7 | -685.2 | 2.54e-298 | 177487533 | 5784.7 |
| 7 | `(((IBS,[PUR]1),[CHB]1),((YRI,[PUR]2),[CHB]2))` | 2 | -1925.8 | -710.3 | 3.19e-309 | 68099141 | 5922.8 |
| 8 | `(((YRI,[PUR]1),[(IBS,[PUR]2)]1),(CHB,[(IBS,[PUR]2)]2))` | 2 | -1926.6 | -711.2 | 1.42e-309 | 412154350451 | 5740.6 |
| 9 | `(((CHB,[[PUR]1]1),(IBS,[PUR]2)),(YRI,[[PUR]1]2))` | 2 | -1971.0 | -755.5 | 0 | 136551832 | 7824.3 |
| 10 | `(((CHB,[IBS]1),([IBS]2,[PUR]1)),(YRI,[PUR]2))` | 2 | -1983.7 | -768.2 | 0 | 82008504 | 10446.2 |
| 11 | `(((CHB,[[PUR]1]1),(IBS,[[PUR]1]2)),(YRI,[PUR]2))` | 2 | -1987.9 | -772.4 | 0 | 121667685 | 7962.6 |
| 12 | `(((IBS,[[PUR]1]1),(YRI,[[PUR]1]2)),(CHB,[PUR]2))` | 2 | -1994.3 | -778.8 | 0 | 998862861696 | 7886.5 |
| 13 | `(((IBS,[[PUR]1]1),(YRI,[PUR]2)),(CHB,[[PUR]1]2))` | 2 | -2007.6 | -792.1 | 0 | 994781182310 | 8001.5 |
| 14 | `((((IBS,[[PUR]1]1),[PUR]2),(YRI,[[PUR]1]2)),CHB)` | 2 | -2009.2 | -793.7 | 0 | 1000025954872 | 5905.8 |
| 15 | `(((CHB,[YRI]1),(IBS,[PUR]1)),([PUR]2,[YRI]2))` | 2 | -2009.4 | -793.9 | 0 | 121936983 | 9354.4 |
| 887 | `(((IBS,PUR),YRI),CHB)` | 0 | -4763.8 | -3548.3 | 0 | 653984338319 | 99758.8 |
| 89 | `(((IBS,[PUR]1),(YRI,[PUR]2)),CHB)` | 1 | -2532.2 | -1316.7 | 0 | 1000087951591 | 9711.5 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `(((IBS,PUR),YRI),CHB)`

ELBO -4763.8 (-3548.3).

| | | posterior mean (SD) |
|---|---|---|
| merge | PUR + IBS -> IBSPUR | 35 (0) gen |
| merge | YRI + IBSPUR -> YRIIBSPUR | 196 (5) gen |
| merge | YRIIBSPUR + CHB -> root | 220 (5) gen |
| Ne | YRI | 225,622 (5,739) |
| Ne | IBS | 444,351 (36,214) |
| Ne | CHB | 2,150,863 (127,991) |
| Ne | PUR | 11,659 (197) |
| Ne | IBSPUR | 244,995 (3,620) |
| Ne | YRIIBSPUR | 19,886 (4,335) |
| Ne | root | 31,094 (4,289) |

## Best graph with 1 admixture: `(((IBS,[PUR]1),(YRI,[PUR]2)),CHB)`

ELBO -2532.2 (-1316.7).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PUR <- PUR1, PUR2 | 31 (0) gen |
| merge | PUR1 + YRI -> YRIPUR | 205 (1) gen |
| merge | PUR2 + IBS -> IBSPUR | 66 (1) gen |
| merge | YRIPUR + IBSPUR -> YRIIBSPUR | 406 (4) gen |
| merge | YRIIBSPUR + CHB -> root | 409 (3) gen |
| fraction | PUR: share from PUR1 | 0.094 (0.003) |
| Ne | YRI | 537,043 (20,598) |
| Ne | IBS | 488,891 (19,700) |
| Ne | CHB | 2,017,251 (91,515) |
| Ne | PUR | 10,314 (226) |
| Ne | PUR1 | 12,683 (8,198) |
| Ne | PUR2 | 333,094 (138,850) |
| Ne | YRIPUR | 896 (31) |
| Ne | IBSPUR | 102,990 (3,683) |
| Ne | YRIIBSPUR | 28 (7) |
| Ne | root | 20 (5) |

## Best graph with 2 admixtures: `(((CHB,[[PUR]1]1),(YRI,[[PUR]1]2)),(IBS,[PUR]2))`

ELBO -1215.5 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | PUR <- PUR1, PUR2 | 11 (0) gen |
| merge | IBS + PUR1 -> IBSPUR | 62 (1) gen |
| admixture | PUR2 <- PUR21, PUR22 | 18 (0) gen |
| merge | PUR21 + YRI -> YRIPUR | 210 (1) gen |
| merge | PUR22 + CHB -> CHBPUR | 248 (2) gen |
| merge | YRIPUR + CHBPUR -> YRICHBPUR | 388 (5) gen |
| merge | YRICHBPUR + IBSPUR -> root | 394 (4) gen |
| fraction | PUR: share from PUR1 | 0.772 (0.001) |
| fraction | PUR2: share from PUR21 | 0.578 (0.003) |
| Ne | YRI | 496,664 (16,445) |
| Ne | IBS | 567,122 (18,569) |
| Ne | CHB | 8,331,836 (1,163,783) |
| Ne | PUR | 874,968 (437,457) |
| Ne | PUR1 | 8,013,785 (4,460,504) |
| Ne | PUR2 | 168 (10) |
| Ne | IBSPUR | 100,667 (3,514) |
| Ne | PUR21 | 18,188 (4,633) |
| Ne | PUR22 | 803 (28) |
| Ne | YRIPUR | 838 (29) |
| Ne | CHBPUR | 1,270 (64) |
| Ne | YRICHBPUR | 117 (14) |
| Ne | root | 129 (22) |

