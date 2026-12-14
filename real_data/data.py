"""Observed data of one dataset (a choice of leaf populations), in the form the simulation
studies' `blocks.aggregate` returns, so everything downstream is the same code.

IBD: segment counts per length bin and population pair summed over chromosomes; `cm` is the
analysed genome (chromosome arms minus the coverage mask).

SNP: the pruned markers inside the arms whose mean frequency across the leaves has MAF >=
min_maf (the filter the simulations use), summed into sub-blocks of `snp_se_block_cm` along each
chromosome; `methods.snp.snp_covariance` then gives W, its jackknife covariance and the number of
blocks.  `leave_out` drops chromosomes (for a chromosome jackknife of a fitted quantity).
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORK = HERE / "work"
sys.path.insert(0, str(ROOT))
from methods import snp as snp_methods


def config():
    return json.loads((HERE / "config.json").read_text())


def snp_markers(c, leaves, leave_out=()):
    """The markers a dataset uses: pruned, inside the arms, mean frequency across the leaves with
    MAF >= min_maf.  Returns (index into snp_freq.npz, chromosome, cM, frequencies, mean)."""
    with np.load(WORK / "ibd_summary.npz") as z:
        arms = z["arms_cm"]
    with np.load(WORK / "snp_freq.npz") as z:
        pops = [str(p) for p in z["populations"]]
        chrom, pos, freq = z["chrom"], z["cm"], z["freq"][:, [pops.index(p) for p in leaves]].astype(float)
    inside = np.zeros(len(pos), bool)
    for k, _, lo, hi in arms:
        inside |= (chrom == k) & (pos >= lo) & (pos <= hi)
    mean = freq.mean(axis=1)
    keep = inside & (mean > c["min_maf"]) & (mean < 1 - c["min_maf"]) & ~np.isin(chrom, leave_out)
    return np.flatnonzero(keep), chrom[keep], pos[keep], freq[keep], mean[keep]


def observations(c, leaves, leave_out=()):
    """(obs, bin edges, haploid sample sizes) for the leaf populations `leaves`."""
    with np.load(WORK / "ibd_summary.npz") as z:
        idx = [[str(p) for p in z["populations"]].index(p) for p in leaves]
        chroms = [k for k in range(22) if k + 1 not in leave_out]
        count = z["count"][chroms].sum(axis=0)[:, idx][:, :, idx]
        cm = float(z["cm_chrom"][chroms].sum())
        n_haploid = z["n_haploid"][idx]
        edges = z["edges"]
    chrom, pos, freq, mean = snp_markers(c, leaves, leave_out)[1:]
    _, block = np.unique(chrom * 10000 + np.floor(pos / c["snp_se_block_cm"]).astype(int), return_inverse=True)
    dev = freq - mean[:, None]
    L = len(leaves)
    numer = np.zeros((block.max() + 1, L, L))
    np.add.at(numer, block, dev[:, :, None] * dev[:, None, :] / (mean * (1 - mean))[:, None, None])
    denom = np.bincount(block).astype(float)
    w, se, cov = snp_methods.snp_covariance(numer, denom, n_haploid)
    obs = dict(ibd_count=count, cm=cm, w_hat=w, w_se=se, w_cov=cov, w_blocks=len(denom), n_snps=len(mean))
    return obs, edges, [int(n) for n in n_haploid]


def ibd_dispersion(c, leaves):
    """How far the IBD counts of a dataset are from Poisson: phi = Var(count) / mean.
    Returns (phi, phi per length bin, phi per cell [bin, pair], counts per cell, pairs).

    The counts of a cell (length bin x population pair) over the genome blocks of
    `03_summaries.py` (about 50 cM, exposure e_b) would be Poisson with means m e_b / E if
    segments were independent, and then the Pearson statistic
    sum_b (m_b - m e_b / E)^2 / (m e_b / E) has mean B - 1.  Its ratio to B - 1 is the cell's
    dispersion.  phi pools the cells with weights proportional to their counts, which is how
    they enter the information of the Poisson term; 1 / phi is the power that makes that term
    claim the information the counts carry (quasi-likelihood; with Cov = phi diag(mean) it is
    exactly p / tr(H^-1 J)).  The per-bin value pools the pairs of one length bin; a bin with
    no segments gets 1."""
    with np.load(WORK / "ibd_summary.npz") as z:
        idx = [[str(p) for p in z["populations"]].index(p) for p in leaves]
        y = z["count_block"][:, :, idx][:, :, :, idx].astype(float)        # block, bin, i, j
        e = z["cm_block"]
    i, j = np.triu_indices(len(leaves))
    y = y[:, :, i, j]                                                      # block, bin, pair
    total = y.sum(axis=0)
    mu = total[None] * (e / e.sum())[:, None, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        cell = np.where(total > 0, ((y - mu) ** 2 / mu).sum(axis=0) / (len(e) - 1), np.nan)
    pooled = lambda c, t: float(np.nansum(c * t) / t[~np.isnan(c)].sum()) if (t[~np.isnan(c)].sum() > 0) else 1.0
    return (pooled(cell, total), np.array([pooled(cell[b], total[b]) for b in range(total.shape[0])]), cell, total,
            list(zip(i.tolist(), j.tolist())))
