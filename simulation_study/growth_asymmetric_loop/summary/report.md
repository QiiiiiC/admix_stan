# Growth + asymmetric-Ne b-loop: shared vs separate Ne

Overlapping 30-of-50 block subsamples; no independent-replicate error bars. Evidence is compared only
within a model variant and IBD source (graph scores average over event orders). Under `growth` every
candidate is misspecified in Ne, so times and sizes are descriptive, not recovery targets.

## Topology selection (ELBO ranking, search including the explicit-loop graph)

Ranked by ELBO averaged over event orders. The importance-sampling logZ is recorded but not used to rank:
pooled ESS is O(1–20) of 12,000 draws and Pareto k > 1 on essentially every fit, so it is one draw's weight.

| Scenario | IBD | Model | Complete | Reliable | Backbone correct | Explicit loop wins | Median rank of g15 | Median rank of g22 |
|---|---|---|---:|---:|---:|---:|---:|---:|
| growth | true | poisson_shared | 10 | 0 | 100% | 0% | 1 | 2 |
| growth | true | poisson_separate | 10 | 0 | 100% | 0% | 1 | 2 |
| growth | hapibd | poisson_shared | 10 | 0 | 100% | 0% | 1 | 2 |
| growth | hapibd | poisson_separate | 10 | 0 | 100% | 0% | 1 | 4 |
| constant | true | poisson_shared | 10 | 0 | 100% | 0% | 1 | 2 |
| constant | true | poisson_separate | 10 | 0 | 100% | 0% | 1 | 2 |
| constant | hapibd | poisson_shared | 10 | 0 | 100% | 0% | 1 | 2 |
| constant | hapibd | poisson_separate | 10 | 0 | 100% | 0% | 1 | 2 |

## Does a separate Ne help?  Paired on identical data

dELBO = separate − shared for the same graph on the same subsample; positive favours separate. Constants
are normalised so the extra parameters are paid for. 'Rescue' = separate picks a correct backbone where
shared did not; 'loss' the reverse. (dlogZ is in paired_ne_comparison.csv, subject to the caveat above.)

| Scenario | IBD | n | mean dELBO backbone | share > 0 | mean dELBO explicit | share > 0 | rescue | loss |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| growth | true | 10 | -18.3 | 0% | -22.8 | 0% | 0 | 0 |
| growth | hapibd | 10 | -17.2 | 0% | -24.0 | 0% | 0 | 0 |
| constant | true | 10 | -16.2 | 0% | -23.8 | 0% | 0 | 0 |
| constant | hapibd | 10 | -18.2 | 0% | -23.0 | 0% | 0 | 0 |

## Branch sizes on the omitted-loop backbone (graph 15), median fitted vs truth

Truth columns are the true effective trajectory: size at the young end, old end, its harmonic mean
(accumulated drift ⇔ duration / harmonic) and arithmetic mean. For b the truth is the composite of the
leaf, the loop (1 / Σ p_k²/N_k) and anc_b. Fitted = median of posterior means across subsamples, at the
best-ELBO event order of g15 on each subsample (the same fits the figures use).

### growth

| branch | young | old | harmonic | arithmetic | true shared | true sep IBD | true sep SNP | hapibd shared | hapibd sep IBD | hapibd sep SNP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a | 150,000 | 15,000 | 38,376 | 58,630 | 42,520 | 42,556 | 19,503 | 40,910 | 40,884 | 20,105 |
| b | 60,000 | 15,000 | 20,776 | 23,320 | 18,732 | 19,704 | 17,825 | 18,681 | 18,991 | 17,968 |
| c | 15,000 | 15,000 | 15,000 | 15,000 | 15,859 | 15,824 | 14,245 | 16,292 | 16,102 | 13,648 |
| b.1 | 15,000 | 15,000 | 15,000 | 15,000 | 12,984 | 13,606 | 18,623 | 14,270 | 14,476 | 19,156 |
| b.2 | 5,000 | 5,000 | 5,000 | 5,000 | 11,316 | 13,890 | 15,860 | 11,247 | 15,279 | 15,246 |
| left | 15,000 | 15,000 | 15,000 | 15,000 | 12,031 | 12,425 | 18,567 | 13,277 | 13,752 | 19,028 |
| right | 15,000 | 15,000 | 15,000 | 15,000 | 11,099 | 12,780 | 15,335 | 10,860 | 13,745 | 14,911 |
| root | 15,000 | 15,000 | 15,000 | 15,000 | 12,970 | 13,800 | 16,107 | 12,984 | 14,436 | 15,921 |

### constant

| branch | young | old | harmonic | arithmetic | true shared | true sep IBD | true sep SNP | hapibd shared | hapibd sep IBD | hapibd sep SNP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a | 15,000 | 15,000 | 15,000 | 15,000 | 13,832 | 13,898 | 15,491 | 14,180 | 13,994 | 16,227 |
| b | 15,000 | 15,000 | 18,462 | 19,500 | 15,561 | 15,273 | 15,263 | 16,116 | 15,866 | 15,589 |
| c | 15,000 | 15,000 | 15,000 | 15,000 | 15,564 | 15,468 | 13,906 | 16,066 | 15,941 | 12,538 |
| b.1 | 15,000 | 15,000 | 15,000 | 15,000 | 15,380 | 14,860 | 15,296 | 16,232 | 15,845 | 15,970 |
| b.2 | 15,000 | 15,000 | 15,000 | 15,000 | 16,436 | 16,025 | 15,170 | 16,422 | 15,975 | 15,038 |
| left | 15,000 | 15,000 | 15,000 | 15,000 | 14,340 | 14,140 | 15,322 | 16,112 | 15,851 | 15,933 |
| right | 15,000 | 15,000 | 15,000 | 15,000 | 15,399 | 15,307 | 14,310 | 15,640 | 16,009 | 13,992 |
| root | 15,000 | 15,000 | 15,000 | 15,000 | 14,950 | 14,757 | 14,846 | 15,524 | 15,743 | 14,910 |

## Residual tilt on the backbone (Pearson residual per cM), median across subsamples

| Scenario | IBD | Model | a–a | a–b | a–c | b–b | b–c | c–c |
|---|---|---|---:|---:|---:|---:|---:|---:|
| growth | true | poisson_shared | -0.029 | -0.017 | +0.008 | -0.002 | -0.003 | -0.029 |
| growth | true | poisson_separate | -0.027 | -0.005 | +0.004 | -0.019 | +0.005 | -0.029 |
| growth | hapibd | poisson_shared | -0.030 | -0.014 | +0.007 | -0.006 | -0.001 | -0.023 |
| growth | hapibd | poisson_separate | -0.028 | -0.002 | +0.003 | -0.020 | +0.007 | -0.021 |
| constant | true | poisson_shared | -0.001 | -0.012 | +0.003 | +0.010 | +0.002 | +0.019 |
| constant | true | poisson_separate | +0.001 | -0.013 | +0.004 | +0.008 | +0.002 | +0.018 |
| constant | hapibd | poisson_shared | +0.002 | -0.013 | +0.002 | +0.010 | +0.003 | +0.018 |
| constant | hapibd | poisson_separate | +0.006 | -0.011 | +0.003 | +0.005 | +0.001 | +0.016 |

Figures: `figures/` — topology_recovery, evidence_benefit, spectrum_fit_*, ne_trajectory_*, ne_ibd_vs_snp_*,
residual_tilt_*, component_likelihood_*, parameters_backbone_*, topology_generating_*.
