# asw_mxl: YRI, CEU, ASW, MXL

Haploid samples {'YRI': 216, 'CEU': 198, 'ASW': 122, 'MXL': 128}; analysed genome 3456 cM; 17210 IBD segments in bins 2.0-25.0 cM; 322144 SNPs in 713 jackknife blocks.

Space: 2526 graphs with at most 2 admixtures, no bubble, no ghost source (15 with 0, 138 with 1, 2373 with 2).  Model mixed_Nsmooth_poisson, Pathfinder 3 starts x 1 path, score = best-path ELBO.  0 graphs failed in every start, 1 in at least one; median 2.5 s per graph.  Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).

## Number of admixtures

| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |
|---:|---:|---:|---:|---:|
| 0 | 15 | -4307.8 | -3121.1 | 0 |
| 1 | 138 | -1911.2 | -724.5 | 3.85e-314 |
| 2 | 2373 | -1186.7 | +0.0 | 1 |

## Best graphs

| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | `((((CEU,[MXL]1),[ASW]1),[MXL]2),(YRI,[ASW]2))` | 2 | -1186.7 | +0.0 | 1 | 101518425679 | 44.4 |
| 2 | `(((CEU,[[ASW]1]1),(MXL,[[ASW]1]2)),(YRI,[ASW]2))` | 2 | -1239.1 | -52.4 | 1.73e-23 | 953168760029 | 13.1 |
| 3 | `(((([ASW]1,[CEU]1),MXL),[CEU]2),(YRI,[ASW]2))` | 2 | -1244.6 | -57.9 | 7.49e-26 | 10352611931 | 26.2 |
| 4 | `(((CEU,[ASW]1),(MXL,[[ASW]2]1)),(YRI,[[ASW]2]2))` | 2 | -1252.2 | -65.5 | 3.6e-29 | 732408000345 | 11.8 |
| 5 | `(((CEU,[[ASW]1]1),(MXL,[ASW]2)),(YRI,[[ASW]1]2))` | 2 | -1256.5 | -69.8 | 4.79e-31 | 805688256053 | 9.4 |
| 6 | `(((YRI,[ASW]1),[CEU]1),(([ASW]2,[CEU]2),MXL))` | 2 | -1269.8 | -83.1 | 8.2e-37 | 21189919155 | 39.4 |
| 7 | `((((CEU,[YRI]1),[ASW]1),MXL),([ASW]2,[YRI]2))` | 2 | -1486.5 | -299.8 | 6.49e-131 | 4439663 | 1450.4 |
| 8 | `(((([ASW]1,[CEU]1),[CEU]2),MXL),(YRI,[ASW]2))` | 2 | -1540.7 | -353.9 | 1.96e-154 | 33710520580 | 1578.9 |
| 9 | `(((([ASW]1,[MXL]1),CEU),[MXL]2),(YRI,[ASW]2))` | 2 | -1547.7 | -361.0 | 1.68e-157 | 314666071231 | 2934.6 |
| 10 | `((((CEU,[ASW]1),MXL),[[ASW]2]1),(YRI,[[ASW]2]2))` | 2 | -1548.0 | -361.3 | 1.22e-157 | 48217588501 | 1502.7 |
| 11 | `((((CEU,[[ASW]1]1),MXL),[ASW]2),(YRI,[[ASW]1]2))` | 2 | -1550.4 | -363.7 | 1.09e-158 | 59774088325 | 1504.5 |
| 12 | `(((CEU,[ASW]1),[MXL]1),((YRI,[MXL]2),[ASW]2))` | 2 | -1550.5 | -363.8 | 1.03e-158 | 17485721 | 3204.0 |
| 13 | `((((CEU,[[ASW]1]1),MXL),[[ASW]1]2),(YRI,[ASW]2))` | 2 | -1552.1 | -365.4 | 2.02e-159 | 42862959817 | 1526.9 |
| 14 | `(((YRI,[ASW]1),[(CEU,[ASW]2)]1),(MXL,[(CEU,[ASW]2)]2))` | 2 | -1553.5 | -366.8 | 5.01e-160 | 26634889196 | 3172.6 |
| 15 | `((((CEU,[ASW]1),[MXL]1),[MXL]2),(YRI,[ASW]2))` | 2 | -1560.0 | -373.2 | 7.96e-163 | 581143795627 | 3146.5 |
| 617 | `((ASW,YRI),(CEU,MXL))` | 0 | -4307.8 | -3121.1 | 0 | 16222969 | 88902.7 |
| 37 | `(((CEU,[ASW]1),MXL),(YRI,[ASW]2))` | 1 | -1911.2 | -724.5 | 3.85e-314 | 829333170993 | 3703.2 |

χ² IBD is the Pearson statistic over 200 bin-by-pair counts; χ² SNP is Hotelling's T² on the 6 entries of W.

## Best graph with 0 admixtures: `((ASW,YRI),(CEU,MXL))`

ELBO -4307.8 (-3121.1).

| | | posterior mean (SD) |
|---|---|---|
| merge | YRI + ASW -> YRIASW | 142 (3) gen |
| merge | CEU + MXL -> CEUMXL | 157 (3) gen |
| merge | YRIASW + CEUMXL -> root | 172 (2) gen |
| Ne | YRI | 427,646 (19,416) |
| Ne | CEU | 275,314 (10,865) |
| Ne | ASW | 170,820 (7,031) |
| Ne | MXL | 186,361 (7,162) |
| Ne | YRIASW | 8,769 (1,218) |
| Ne | CEUMXL | 4,811 (970) |
| Ne | root | 52,729 (4,731) |

## Best graph with 1 admixture: `(((CEU,[ASW]1),MXL),(YRI,[ASW]2))`

ELBO -1911.2 (-724.5).

| | | posterior mean (SD) |
|---|---|---|
| admixture | ASW <- ASW1, ASW2 | 15 (1) gen |
| merge | CEU + ASW1 -> CEUASW | 202 (2) gen |
| merge | CEUASW + MXL -> CEUASWMXL | 233 (1) gen |
| merge | ASW2 + YRI -> YRIASW | 138 (3) gen |
| merge | YRIASW + CEUASWMXL -> root | 423 (5) gen |
| fraction | ASW: share from ASW1 | 0.224 (0.002) |
| Ne | YRI | 534,205 (20,962) |
| Ne | CEU | 428,235 (15,790) |
| Ne | ASW | 27,358 (1,746) |
| Ne | MXL | 172,477 (5,256) |
| Ne | ASW1 | 126,092 (68,895) |
| Ne | ASW2 | 776,056 (201,571) |
| Ne | CEUASW | 874 (97) |
| Ne | CEUASWMXL | 996 (41) |
| Ne | YRIASW | 10,631 (1,163) |
| Ne | root | 31 (9) |

## Best graph with 2 admixtures: `((((CEU,[MXL]1),[ASW]1),[MXL]2),(YRI,[ASW]2))`

ELBO -1186.7 (+0.0).

| | | posterior mean (SD) |
|---|---|---|
| admixture | ASW <- ASW1, ASW2 | 14 (1) gen |
| merge | ASW2 + YRI -> YRIASW | 136 (2) gen |
| admixture | MXL <- MXL1, MXL2 | 180 (1) gen |
| merge | MXL2 + CEU -> CEUMXL | 190 (1) gen |
| merge | CEUMXL + ASW1 -> CEUASWMXL | 198 (1) gen |
| merge | CEUASWMXL + MXL1 -> CEUASWMXL_5 | 271 (2) gen |
| merge | YRIASW + CEUASWMXL_5 -> root | 391 (5) gen |
| fraction | ASW: share from ASW1 | 0.264 (0.001) |
| fraction | MXL: share from MXL1 | 0.844 (0.008) |
| Ne | YRI | 561,631 (20,699) |
| Ne | CEU | 530,653 (22,240) |
| Ne | ASW | 25,480 (1,891) |
| Ne | MXL | 205,540 (6,322) |
| Ne | ASW1 | 93,752 (31,005) |
| Ne | ASW2 | 662,070 (160,372) |
| Ne | YRIASW | 10,812 (897) |
| Ne | MXL1 | 2,895 (119) |
| Ne | MXL2 | 410 (41) |
| Ne | CEUMXL | 405 (46) |
| Ne | CEUASWMXL | 3,230 (143) |
| Ne | CEUASWMXL_5 | 634 (31) |
| Ne | root | 135 (29) |

