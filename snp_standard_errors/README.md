# SNP covariance standard errors: block jackknife vs TreeMix

Ŵ is the thesis estimator (chapter 3, eq. observed-covariance; `methods/snp.py`): the
mean over SNPs of each SNP's centred product scaled by its own heterozygosity, minus
C diag(1/n) C.  Its standard error enters the SNP likelihood.  This folder compares how
that SE is estimated against the true sampling SD.

| method | blocks | SE |
|---|---|---|
| ours (pipeline) | consecutive 5 cM | delete-one-block jackknife |
| jackknife, other lengths | 0.5–25 cM | same |
| TreeMix | k consecutive SNPs (`-k`), k = 100–10,000 | SD of the block estimates / sqrt(B) |
| TreeMix formula, 5 cM | consecutive 5 cM | same as TreeMix |

All methods use the same per-SNP terms, so only the SE differs.  The truth is the SD of
Ŵ across independent genomes of the same length.

Data: 1,200 independent 25 cM blocks of the four-leaf growth design (same demography,
samples, rates and SNP filters; new seeds), so 300 independent genomes of 100 cM, 120 of
250 cM, 60 of 500 cM and 30 of 1000 cM.  About 720 SNPs per cM pass the filters.

    python -B simulate.py --blocks 1200 --workers 8    # ~25 min; per-SNP terms only, no trees kept
    python -B compare.py run && python -B compare.py report

Results: `runs/report.md`, `runs/figures/se_by_block_length.png`,
`runs/figures/se_entries_and_coverage.png`.
