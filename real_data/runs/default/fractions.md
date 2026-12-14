# Admixture fractions and their uncertainty

Best graph of each dataset (two admixtures).  Posterior mean and SD: the 1000 draws of the Pathfinder path with the best ELBO.  Jackknife SE: the graph refitted with each chromosome left out in turn.  A fraction is the share of an admixed lineage from the named source; an ancestry share is the share of the admixed population from the source lineage that is sister to the named population.

## mxl_ibs: `(((CHB,[[MXL]1]1),(YRI,[[MXL]1]2)),(IBS,[MXL]2))`

ELBO of the refit -817.2 (stored -817.2).

| | | posterior mean | posterior SD | jackknife SE | range over the 22 fits |
|---|---|---:|---:|---:|---:|
| fraction | MXL: share from MXL1 | 0.6046 | 0.0022 | 0.0032 | 0.603 to 0.606 |
| fraction | MXL2: share from MXL21 | 0.1115 | 0.0019 | 0.0040 | 0.109 to 0.113 |
| ancestry | YRI | 0.0441 | 0.0008 | 0.0015 | 0.043 to 0.045 |
| ancestry | IBS | 0.6046 | 0.0022 | 0.0032 | 0.603 to 0.606 |
| ancestry | CHB | 0.3513 | 0.0020 | 0.0035 | 0.349 to 0.353 |

## pel_ibs: `(((CHB,[[PEL]1]1),(YRI,[[PEL]1]2)),(IBS,[PEL]2))`

ELBO of the refit -943.2 (stored -943.2).

| | | posterior mean | posterior SD | jackknife SE | range over the 22 fits |
|---|---|---:|---:|---:|---:|
| fraction | PEL: share from PEL1 | 0.4275 | 0.0030 | 0.0047 | 0.426 to 0.429 |
| fraction | PEL2: share from PEL21 | 0.0611 | 0.0020 | 0.0022 | 0.060 to 0.062 |
| ancestry | YRI | 0.0350 | 0.0012 | 0.0013 | 0.034 to 0.035 |
| ancestry | IBS | 0.4275 | 0.0030 | 0.0047 | 0.426 to 0.429 |
| ancestry | CHB | 0.5375 | 0.0027 | 0.0045 | 0.536 to 0.539 |

## pur_ibs: `(((CHB,[[PUR]1]1),(YRI,[[PUR]1]2)),(IBS,[PUR]2))`

ELBO of the refit -1215.5 (stored -1215.5).

| | | posterior mean | posterior SD | jackknife SE | range over the 22 fits |
|---|---|---:|---:|---:|---:|
| fraction | PUR: share from PUR1 | 0.7723 | 0.0015 | 0.0029 | 0.771 to 0.773 |
| fraction | PUR2: share from PUR21 | 0.5785 | 0.0028 | 0.0073 | 0.575 to 0.582 |
| ancestry | YRI | 0.1317 | 0.0010 | 0.0021 | 0.131 to 0.133 |
| ancestry | IBS | 0.7723 | 0.0015 | 0.0029 | 0.771 to 0.773 |
| ancestry | CHB | 0.0960 | 0.0010 | 0.0022 | 0.095 to 0.097 |

# Graphs selected by the stepwise searches

Posterior mean (SD) of every fraction, from the stored best path.

## mxl_ibs, greedy: 5 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| IBS | IBS1 | 0.0555 | 0.0060 |
| YRI | YRI1 | 0.9873 | 0.0014 |
| MXL | MXL1 | 0.3553 | 0.0086 |
| YRIMXL | YRIMXL1 | 0.3025 | 0.0231 |
| YRICHBMXL | YRICHBMXL1 | 0.9466 | 0.0071 |

## mxl_ibs, greedy_from_best: 6 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| IBS | IBS1 | 0.7811 | 0.0120 |
| IBS2 | IBS21 | 0.5262 | 0.0253 |
| CHB | CHB1 | 0.9916 | 0.0017 |
| MXL | MXL1 | 0.6403 | 0.0400 |
| MXL1 | MXL11 | 0.6180 | 0.0167 |
| CHBMXL | CHBMXL1 | 0.0617 | 0.0067 |

## pel_ibs, greedy: 5 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| PEL | PEL1 | 0.7986 | 0.0070 |
| PEL1 | PEL11 | 0.0131 | 0.0016 |
| PEL12 | PEL121 | 0.3330 | 0.0110 |
| IBSPEL | IBSPEL1 | 0.8265 | 0.0189 |
| IBSCHBPEL | IBSCHBPEL1 | 0.9810 | 0.0021 |

## pel_ibs, greedy_from_best: 5 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| PEL | PEL1 | 0.1692 | 0.0025 |
| CHB | CHB1 | 0.9837 | 0.0010 |
| CHBPEL | CHBPEL1 | 0.0138 | 0.0010 |
| IBS | IBS1 | 0.8532 | 0.0028 |
| IBS1 | IBS11 | 0.2790 | 0.0036 |

## pur_ibs, greedy: 5 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| PUR | PUR1 | 0.7780 | 0.0038 |
| PUR1 | PUR11 | 0.1239 | 0.0018 |
| YRI | YRI1 | 0.9936 | 0.0020 |
| IBS | IBS1 | 0.9005 | 0.0137 |
| IBSPUR_6 | IBSPUR_61 | 0.1480 | 0.0138 |

## pur_ibs, greedy_from_best: 5 admixtures

| admixed lineage | source | mean | SD |
|---|---|---:|---:|
| PUR | PUR1 | 0.9452 | 0.0021 |
| IBS | IBS1 | 0.8208 | 0.0287 |
| IBSPUR | IBSPUR1 | 0.6981 | 0.0069 |
| IBSPUR2 | IBSPUR21 | 0.3409 | 0.0127 |
| IBS1 | IBS11 | 0.8950 | 0.0110 |

