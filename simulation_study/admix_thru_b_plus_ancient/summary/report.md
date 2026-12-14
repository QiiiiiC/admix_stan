# Recent loop + ancient admixture (Nfixed): IBD-only vs SNP-only vs Mixed

Truth: loop on a 20→60→100 gen (α = 0.5), ancient admixture on c at 500 gen (70%/30%), merges 700/900/1000, haploid Ne 10,000 everywhere.  100 subsamples per genome length, blocks of 25 cM drawn without replacement from a pool of 100; subsamples overlap, so shares are sensitivities to genome selection, not independent-replicate rates.

ΔELBO = ELBO(T_true) − ELBO(alternative), each from three pooled Pathfinder starts on normalised models. 'wins' = share of subsamples with ΔELBO > 0; 'both' = share in which T_true beats both alternatives. SNP-only is fitted once per subsample and repeated under both IBD sources.

Fits: 12000 attempted, 12000 ok, 834 pass the ESS/Pareto-k screen.

## IBD source: true

| cM | model | median Δ recent | wins recent | median Δ ancient | wins ancient | both | n |
|---:|---|---:|---:|---:|---:|---:|---:|
| 50 | IBD-only | +1.5 | 66% | -1.0 | 14% | 3% | 100 |
| 50 | SNP-only | -4.2 | 0% | +1.9 | 88% | 0% | 100 |
| 50 | Mixed | +3.9 | 86% | +4.2 | 99% | 85% | 100 |
| 100 | IBD-only | +7.3 | 91% | -1.1 | 15% | 14% | 100 |
| 100 | SNP-only | -4.7 | 0% | +11.9 | 100% | 0% | 100 |
| 100 | Mixed | +10.9 | 100% | +13.7 | 100% | 100% | 100 |
| 150 | IBD-only | +14.1 | 100% | -0.8 | 20% | 20% | 100 |
| 150 | SNP-only | -5.0 | 0% | +22.4 | 100% | 0% | 100 |
| 150 | Mixed | +17.4 | 100% | +22.8 | 100% | 100% | 100 |
| 200 | IBD-only | +21.0 | 100% | -0.9 | 12% | 12% | 100 |
| 200 | SNP-only | -5.0 | 6% | +31.7 | 100% | 6% | 100 |
| 200 | Mixed | +27.4 | 100% | +31.3 | 100% | 100% | 100 |
| 300 | IBD-only | +33.0 | 100% | -1.0 | 9% | 9% | 100 |
| 300 | SNP-only | -5.6 | 2% | +51.3 | 100% | 2% | 100 |
| 300 | Mixed | +41.9 | 100% | +49.3 | 100% | 100% | 100 |
| 500 | IBD-only | +60.2 | 100% | -1.1 | 4% | 4% | 100 |
| 500 | SNP-only | -5.5 | 10% | +90.2 | 100% | 10% | 100 |
| 500 | Mixed | +71.5 | 100% | +86.7 | 100% | 100% | 100 |
| 750 | IBD-only | +96.7 | 100% | -1.0 | 3% | 3% | 100 |
| 750 | SNP-only | -4.3 | 9% | +142.5 | 100% | 9% | 100 |
| 750 | Mixed | +114.0 | 100% | +134.9 | 100% | 100% | 100 |
| 1000 | IBD-only | +131.9 | 100% | -1.3 | 0% | 0% | 100 |
| 1000 | SNP-only | -3.5 | 17% | +192.5 | 100% | 17% | 100 |
| 1000 | Mixed | +156.4 | 100% | +180.9 | 100% | 100% | 100 |

## IBD source: hapibd

| cM | model | median Δ recent | wins recent | median Δ ancient | wins ancient | both | n |
|---:|---|---:|---:|---:|---:|---:|---:|
| 50 | IBD-only | +2.4 | 67% | -1.5 | 3% | 0% | 100 |
| 50 | SNP-only | -4.2 | 0% | +1.9 | 88% | 0% | 100 |
| 50 | Mixed | +4.5 | 84% | +2.6 | 91% | 75% | 100 |
| 100 | IBD-only | +9.1 | 93% | -1.8 | 6% | 6% | 100 |
| 100 | SNP-only | -4.7 | 0% | +11.9 | 100% | 0% | 100 |
| 100 | Mixed | +12.0 | 98% | +12.3 | 100% | 98% | 100 |
| 150 | IBD-only | +12.2 | 98% | -2.2 | 8% | 8% | 100 |
| 150 | SNP-only | -5.0 | 0% | +22.4 | 100% | 0% | 100 |
| 150 | Mixed | +16.3 | 99% | +22.2 | 100% | 99% | 100 |
| 200 | IBD-only | +23.2 | 100% | -1.8 | 8% | 8% | 100 |
| 200 | SNP-only | -5.0 | 6% | +31.7 | 100% | 6% | 100 |
| 200 | Mixed | +27.5 | 100% | +30.2 | 100% | 100% | 100 |
| 300 | IBD-only | +33.5 | 100% | -1.7 | 10% | 10% | 100 |
| 300 | SNP-only | -5.6 | 2% | +51.3 | 100% | 2% | 100 |
| 300 | Mixed | +39.5 | 100% | +47.9 | 100% | 100% | 100 |
| 500 | IBD-only | +60.6 | 100% | -2.0 | 9% | 9% | 100 |
| 500 | SNP-only | -5.5 | 10% | +90.2 | 100% | 10% | 100 |
| 500 | Mixed | +68.6 | 100% | +85.9 | 100% | 100% | 100 |
| 750 | IBD-only | +93.7 | 100% | -1.9 | 8% | 8% | 100 |
| 750 | SNP-only | -4.3 | 9% | +142.5 | 100% | 9% | 100 |
| 750 | Mixed | +105.9 | 100% | +132.4 | 100% | 100% | 100 |
| 1000 | IBD-only | +129.6 | 100% | -1.6 | 16% | 16% | 100 |
| 1000 | SNP-only | -3.5 | 17% | +192.5 | 100% | 17% | 100 |
| 1000 | Mixed | +145.1 | 100% | +178.0 | 100% | 100% | 100 |

Figures: `figures/win_rate_*`, `figures/delbo_*`, `figures/parameters_*` (one per IBD source).
Tables: `contrasts.csv` (per subsample), `fits.csv`, `parameter_estimates.csv`.
