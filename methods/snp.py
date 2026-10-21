"""SNP allele-frequency covariance (TreeMix-style), with a block jackknife covariance.

Per genome block we keep additive sums over SNP sub-blocks, so any subsample of
blocks can be aggregated without touching genotypes again:

  numer[k] = sum_snps outer(f - fbar, f - fbar) / (fbar (1 - fbar))     (L x L)
  denom[k] = number of SNPs

Each SNP is scaled by its own heterozygosity fbar (1 - fbar), so W = sum numer /
sum denom is the average of the per-SNP scaled products (as TreeMix -scale),
minus the finite-sample correction C diag(1/n_i) C, where C is the L x L
centering matrix.  Its uncertainty is a delete-one-sub-block jackknife over every
sub-block of the chosen blocks.

W is double-centred (every row sums to zero), so its diagonal is minus the sum of
the row's off-diagonal entries: the L(L-1)/2 entries i < j (`off_diagonal`) carry
all of it.  The SNP likelihood is a multivariate t on those entries built from their full
jackknife covariance and the number of jackknife blocks (blocks.aggregate's w_blocks); the
per-entry SE is kept for residual plots.

Caches written before this scaling (ratio of sums, denom = sum fbar (1 - fbar))
lack the key "snp_scaling"; is_current() tells them apart so they are recomputed.
"""
from __future__ import annotations

import numpy as np

SCALING = "per_snp"


def is_current(values):
    """True if cached SNP summaries were computed with the current scaling."""
    return "snp_numer" in values and str(values.get("snp_scaling")) == SCALING


def snp_summaries(ts, pops, block_cm, sub_block_cm, recombination_rate, min_maf=0.05,
                  min_mutation_time=None):
    """Per-sub-block numer/denom/site counts for one simulated block.

    Biallelic sites only.  min_mutation_time: keep only sites carrying a single
    mutation on a node at least this old (ascertain SNPs that predate the
    graph's root, as in an outgroup-ascertained panel); None keeps every site.
    The MAF filter is on the mean frequency across populations.
    """
    pop_id = {p.metadata["name"]: p.id for p in ts.populations()}
    column = {int(u): j for j, u in enumerate(ts.samples())}
    indices = [[column[int(u)] for u in ts.samples(population=pop_id[p])] for p in pops]
    L = len(pops)
    n = round(block_cm / sub_block_cm)
    numer = np.zeros((n, L, L)); denom = np.zeros(n); sites = np.zeros(n, np.int64)
    for var in ts.variants():
        if len(var.alleles) != 2 or np.any(var.genotypes < 0):
            continue
        if min_mutation_time is not None and (len(var.site.mutations) != 1 or
                ts.node(var.site.mutations[0].node).time < min_mutation_time):
            continue
        freq = np.asarray([np.mean(var.genotypes[ix]) for ix in indices])
        mean = freq.mean()
        if not min_maf < mean < 1 - min_maf:
            continue
        k = min(n - 1, int(var.site.position * 100 * recombination_rate / sub_block_cm))
        dev = freq - mean
        numer[k] += np.outer(dev, dev) / (mean * (1 - mean))
        denom[k] += 1
        sites[k] += 1
    return dict(snp_numer=numer, snp_denom=denom, snp_sites=sites, snp_scaling=np.asarray(SCALING))


def off_diagonal(m):
    """Entries i < j of the trailing L x L axes, row by row (Stan's order)."""
    m = np.asarray(m)
    i, j = np.triu_indices(m.shape[-1], 1)
    return m[..., i, j]


def snp_covariance(numer, denom, n_haploid):
    """(W, SE, covariance of off_diagonal(W)) from stacked sub-block sums.

    n_haploid: haploid sample size per population.  The covariance needs more
    sub-blocks than off-diagonal entries to be invertible.
    """
    n_haploid = np.asarray(n_haploid, float)
    L = len(n_haploid)
    numer = np.asarray(numer).reshape(-1, L, L)
    denom = np.asarray(denom).reshape(-1)
    if len(denom) < 2 or np.sum(denom) <= 0 or np.any(denom.sum() - denom <= 0):
        raise ValueError("Not enough SNP-bearing blocks to estimate uncertainty")
    center = np.eye(L) - np.ones((L, L)) / L
    correction = center @ np.diag(1 / n_haploid) @ center
    w = numer.sum(axis=0) / denom.sum() - correction
    leave = (numer.sum(axis=0) - numer) / (denom.sum() - denom)[:, None, None] - correction
    g = len(denom)
    se = np.sqrt((g - 1) / g * np.sum((leave - leave.mean(axis=0))**2, axis=0))
    if g <= L * (L - 1) // 2:
        raise ValueError(f"{g} SNP sub-blocks cannot estimate the covariance of {L * (L - 1) // 2} entries")
    dev = off_diagonal(leave) - off_diagonal(leave).mean(axis=0)
    cov = (g - 1) / g * dev.T @ dev
    return w, np.maximum(se, 1e-8), (cov + cov.T) / 2
