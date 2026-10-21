#!/usr/bin/env python3
"""Independent genome blocks for the SNP standard-error comparison.

The four-leaf growth design (simulation_study/four_leaf_b_admixture_growth_ne): same
demography, sample sizes, rates and SNP filters, new seeds.  Each 25 cM block keeps,
for every SNP that passes the filters, its position (cM) and its scaled centred
product (the summand of the thesis's eq. observed-covariance),

    X_s = C f_s (C f_s)^T / (fbar_s (1 - fbar_s)),

stored as the L(L+1)/2 upper-triangle entries.  Tree sequences are not kept.

    python -B simulate.py --blocks 1200 --workers 10
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
STUDY = ROOT / "simulation_study" / "four_leaf_b_admixture_growth_ne"
OUT = HERE / "runs" / "blocks"
SEED_TAG = 7001                     # separates these seeds from the study's own blocks


def per_snp(ts, pops, min_maf, min_mutation_time, recombination_rate):
    """Positions (cM) and upper-triangle X_s of every SNP passing the study's filters."""
    pop_id = {p.metadata["name"]: p.id for p in ts.populations()}
    column = {int(u): j for j, u in enumerate(ts.samples())}
    indices = [np.array([column[int(u)] for u in ts.samples(population=pop_id[p])]) for p in pops]
    L = len(pops)
    iu = np.triu_indices(L)
    pos, values = [], []
    for var in ts.variants():
        if len(var.alleles) != 2 or np.any(var.genotypes < 0):
            continue
        if min_mutation_time is not None and (len(var.site.mutations) != 1 or
                                              ts.node(var.site.mutations[0].node).time < min_mutation_time):
            continue
        freq = np.array([var.genotypes[ix].mean() for ix in indices])
        mean = freq.mean()
        if not min_maf < mean < 1 - min_maf:
            continue
        dev = freq - mean
        values.append(np.outer(dev, dev)[iu] / (mean * (1 - mean)))
        pos.append(var.site.position * 100 * recombination_rate)
    return np.asarray(pos), np.asarray(values, np.float64).reshape(-1, len(iu[0]))


def one(i):
    dest = OUT / f"block_{i:04d}.npz"
    if dest.exists():
        return 0.0
    sys.path.insert(0, str(STUDY)); sys.path.insert(0, str(ROOT))
    import study as s
    from methods.simulate import simulate_block, block_seed
    c = s.load_config()
    t0 = time.monotonic()
    ts = simulate_block(s.msprime_demography(c), {p: c["diploid_samples"] for p in s.POPS}, c["block_cm"],
                        c["recombination_rate"], c["mutation_rate"], block_seed(c["seed"], SEED_TAG, i),
                        c["ancestry_model"])
    pos, x = per_snp(ts, s.POPS, c["snp_min_maf"], c["times"]["root"] if c["snp_ancestral_only"] else None,
                     c["recombination_rate"])
    tmp = dest.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, position_cm=pos, x=x, n_haploid=np.asarray(s.n_haploid(c)), pops=np.asarray(s.POPS),
                        block_cm=c["block_cm"])
    tmp.replace(dest)
    return time.monotonic() - t0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--blocks", type=int, default=1200)
    p.add_argument("--workers", type=int, default=10)
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    with ProcessPoolExecutor(a.workers) as pool:
        for k, sec in enumerate(pool.map(one, range(a.blocks), chunksize=1), 1):
            if k % 50 == 0:
                print(f"{k}/{a.blocks} blocks, {time.monotonic() - t0:.0f} s", flush=True)
    print(f"done: {a.blocks} blocks in {time.monotonic() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
