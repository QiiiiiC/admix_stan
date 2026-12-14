#!/usr/bin/env python3
"""Step 3: summaries every dataset (a choice of leaf populations) is built from.

    python -B 03_summaries.py ibd     # work/ibd_summary.npz
    python -B 03_summaries.py snp     # work/snp_freq.npz   (LD pruning with plink, then frequencies)

IBD.  The analysed genome is HapNe's chromosome arms (Fournier et al. 2023), which leave out
centromeres, telomeres and acrocentric short arms.  A segment is kept only if it lies inside one
arm.  Loci whose coverage by within-population segments exceeds `ibd_mask_coverage_fold` x the
genome-wide median are masked as in IBDNe (Browning & Browning 2015), and every segment
overlapping a masked locus is dropped.  Masking is done after calling: removing markers before
calling lets hap-IBD extend segments straight through the gap.  Segment lengths are recomputed
from the genetic map.  Output: counts per chromosome, length bin and population pair, for all
extracted populations, and the analysed length in cM (arms minus mask).  The same counts are also
stored per block of about `BLOCK_CM` (each arm cut into equal blocks, a segment counted in the
block of its midpoint): their spread across blocks measures how far the counts are from Poisson
(`data.ibd_dispersion`).

SNP.  Markers are LD-pruned on all extracted samples together (plink --indep-pairwise, r2 and
window from the config); per-population allele frequencies of the pruned markers are stored with
their genetic position, so a dataset's covariance is computed without touching genotypes again.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORK = HERE / "work"
PLINK = "/opt/miniconda3/envs/genetics_env/bin/plink"
WINDOW_CM = 0.5        # resolution of the coverage mask
BLOCK_CM = 50.0        # target length of the blocks for the dispersion of the counts


def config():
    return json.loads((HERE / "config.json").read_text())


def genetic_map(c, chrom):
    """(bp, cM) of the map of one chromosome."""
    m = np.loadtxt(ROOT / c["genetic_map"].format(chrom=chrom), usecols=(3, 2))
    return m[:, 0], m[:, 1]


def arms(c):
    """chrom -> [(from_bp, to_bp)]."""
    out = {}
    for line in (ROOT / c["arms"]).read_text().splitlines()[1:]:
        chrom, lo, hi = line.split()[:3]
        out.setdefault(int(chrom), []).append((int(lo), int(hi)))
    return out


def populations(c):
    """Population order, sample -> population index, haploid sample sizes."""
    pops = c["populations"]
    sample = {}
    for line in (WORK / "sample_pop.txt").read_text().splitlines():
        s, p = line.split()
        sample[s] = pops.index(p)
    n = np.bincount(list(sample.values()), minlength=len(pops)) * 2
    return pops, sample, n


# ---------------------------------------------------------------------------
def read_segments(c, chrom, sample):
    """Segments of one chromosome as arrays: population pair (i <= j), start and end in bp."""
    rows = []
    for kind in ("ibd", "hbd"):
        with gzip.open(WORK / "ibd" / f"chr{chrom}.merged.{kind}.gz", "rt") as handle:
            for line in handle:
                x = line.split()
                i, j = sorted((sample[x[0]], sample[x[2]]))
                rows.append((i, j, int(x[5]), int(x[6])))
    return np.asarray(rows, dtype=np.int64).reshape(-1, 4)


def ibd(c):
    pops, sample, n_haploid = populations(c)
    P = len(pops)
    edges = np.asarray(c["bin_edges_cm"], float)
    arm_list = arms(c)
    kept, windows, arm_rows = [], [], []
    for chrom in range(1, 23):
        bp, cm = genetic_map(c, chrom)
        seg = read_segments(c, chrom, sample)
        lo = np.interp(seg[:, 2], bp, cm); hi = np.interp(seg[:, 3], bp, cm)
        for a, (a_lo, a_hi) in enumerate(arm_list[chrom]):
            c_lo, c_hi = np.interp([a_lo, a_hi], bp, cm)
            inside = (seg[:, 2] >= a_lo) & (seg[:, 3] <= a_hi)
            grid = np.arange(c_lo, c_hi, WINDOW_CM)
            # within-population coverage of each window (segments overlapping it)
            w = inside & (seg[:, 0] == seg[:, 1])
            first = np.clip(np.floor((lo[w] - c_lo) / WINDOW_CM).astype(int), 0, len(grid) - 1)
            last = np.clip(np.floor((hi[w] - c_lo) / WINDOW_CM).astype(int), 0, len(grid) - 1)
            cover = np.cumsum(np.bincount(first, minlength=len(grid) + 1)
                              - np.bincount(last + 1, minlength=len(grid) + 2)[:len(grid) + 1])[:len(grid)]
            windows.append(np.column_stack([np.full(len(grid), chrom), np.full(len(grid), a), grid,
                                            np.minimum(grid + WINDOW_CM, c_hi), cover]))
            arm_rows.append((chrom, a, c_lo, c_hi))
            kept.append(np.column_stack([np.full(inside.sum(), chrom), np.full(inside.sum(), a),
                                         seg[inside, 0], seg[inside, 1], lo[inside], hi[inside]]))
        print(f"chr{chrom}: {len(seg)} segments, {sum(len(k) for k in kept[-len(arm_list[chrom]):])} inside arms",
              flush=True)
    windows = np.concatenate(windows); seg = np.concatenate(kept)
    limit = c["ibd_mask_coverage_fold"] * np.median(windows[:, 4])
    masked = windows[windows[:, 4] > limit]
    drop = np.zeros(len(seg), bool)
    for chrom, a, w_lo, w_hi, _ in masked:
        drop |= (seg[:, 0] == chrom) & (seg[:, 1] == a) & (seg[:, 4] < w_hi) & (seg[:, 5] > w_lo)
    seg = seg[~drop]
    length = seg[:, 5] - seg[:, 4]
    b = np.searchsorted(edges, length, side="left") - 1
    ok = (b >= 0) & (b < len(edges) - 1)
    count = np.zeros((22, len(edges) - 1, P, P), np.int64)
    np.add.at(count, (seg[ok, 0].astype(int) - 1, b[ok], seg[ok, 2].astype(int), seg[ok, 3].astype(int)), 1)
    i, j = np.triu_indices(P, 1)
    count[..., j, i] = count[..., i, j]
    arm_rows = np.asarray(arm_rows)
    # the same counts per block: every arm in equal blocks of about BLOCK_CM, segments by midpoint
    pieces = np.maximum(1, np.round((arm_rows[:, 3] - arm_rows[:, 2]) / BLOCK_CM)).astype(int)
    first_block = np.concatenate([[0], np.cumsum(pieces)])
    arm_of = {(int(k), int(a)): r for r, (k, a, _, _) in enumerate(arm_rows)}
    r = np.array([arm_of[int(k), int(a)] for k, a in seg[:, :2]])
    width = (arm_rows[:, 3] - arm_rows[:, 2]) / pieces
    piece = np.minimum(pieces[r] - 1, np.floor((0.5 * (seg[:, 4] + seg[:, 5]) - arm_rows[r, 2]) / width[r]).astype(int))
    count_block = np.zeros((first_block[-1], len(edges) - 1, P, P), np.int64)
    np.add.at(count_block, ((first_block[r] + piece)[ok], b[ok], seg[ok, 2].astype(int), seg[ok, 3].astype(int)), 1)
    count_block[..., j, i] = count_block[..., i, j]
    cm_block = np.repeat(width, pieces)
    for chrom, a, w_lo, w_hi, _ in masked:                      # exposure: block length minus its masked part
        q = arm_of[int(chrom), int(a)]
        lo_b = arm_rows[q, 2] + width[q] * np.arange(pieces[q])
        cm_block[first_block[q]:first_block[q + 1]] -= np.clip(np.minimum(w_hi, lo_b + width[q]) - np.maximum(w_lo, lo_b), 0, None)
    assert count_block.sum() == count.sum() and abs(cm_block.sum() - (np.sum(arm_rows[:, 3] - arm_rows[:, 2]) - np.sum(masked[:, 3] - masked[:, 2]))) < 1e-6
    cm_chrom = np.asarray([np.sum((arm_rows[:, 3] - arm_rows[:, 2])[arm_rows[:, 0] == k])
                           - np.sum((masked[:, 3] - masked[:, 2])[masked[:, 0] == k]) for k in range(1, 23)])
    np.savez_compressed(WORK / "ibd_summary.npz", count=count, cm_chrom=cm_chrom, edges=edges,
                        populations=np.asarray(pops), n_haploid=n_haploid, arms_cm=arm_rows, masked=masked,
                        coverage_median=np.median(windows[:, 4]), count_block=count_block, cm_block=cm_block)
    print(f"median within-population coverage {np.median(windows[:, 4]):.0f}; masked {len(masked)} windows "
          f"({np.sum(masked[:, 3] - masked[:, 2]):.1f} cM), dropped {drop.sum()} segments")
    print(f"analysed genome {cm_chrom.sum():.1f} cM; {ok.sum()} segments in bins {edges[0]}-{edges[-1]} cM")


# ---------------------------------------------------------------------------
def snp(c):
    pops, sample, n_haploid = populations(c)
    folder = WORK / "snp"; folder.mkdir(exist_ok=True)
    order = [s for s in (WORK / "samples.txt").read_text().split()]
    (folder / "clusters.txt").write_text("".join(f"{s} {s} {pops[sample[s]]}\n" for s in order))
    r2, window = c["prune"]["r2"], c["prune"]["window_sites"]
    chrom_all, bp_all, cm_all, freq_all = [], [], [], []
    for chrom in range(1, 23):
        stem = folder / f"chr{chrom}"
        if not Path(f"{stem}.frq.strat").exists():
            run = lambda *args: subprocess.run([PLINK, *args], check=True, stdout=subprocess.DEVNULL)
            run("--vcf", str(WORK / "vcf" / f"chr{chrom}.vcf.gz"), "--double-id", "--set-missing-var-ids", "@:#:$1:$2",
                "--make-bed", "--out", str(stem))
            run("--bfile", str(stem), "--indep-pairwise", str(window), str(max(1, window // 10)), str(r2),
                "--out", str(stem))
            run("--bfile", str(stem), "--extract", f"{stem}.prune.in", "--within", str(folder / "clusters.txt"),
                "--freq", "--out", str(stem))
            for suffix in ("bed", "bim", "fam", "prune.out", "nosex"):
                Path(f"{stem}.{suffix}").unlink(missing_ok=True)
        ids, freq = [], []
        with open(f"{stem}.frq.strat") as handle:
            header = handle.readline().split()
            col = {k: header.index(k) for k in ("SNP", "CLST", "MAF")}
            block = {}
            for line in handle:
                x = line.split()
                block[x[col["CLST"]]] = float(x[col["MAF"]])
                if len(block) == len(pops):
                    ids.append(x[col["SNP"]]); freq.append([block[p] for p in pops]); block = {}
        position = np.asarray([int(s.split(":")[1]) for s in ids])
        bp, cm = genetic_map(c, chrom)
        chrom_all.append(np.full(len(ids), chrom)); bp_all.append(position)
        cm_all.append(np.interp(position, bp, cm)); freq_all.append(np.asarray(freq, np.float32))
        print(f"chr{chrom}: {len(ids)} pruned SNPs", flush=True)
    np.savez_compressed(WORK / "snp_freq.npz", chrom=np.concatenate(chrom_all), bp=np.concatenate(bp_all),
                        cm=np.concatenate(cm_all), freq=np.concatenate(freq_all), populations=np.asarray(pops),
                        n_haploid=n_haploid)
    print(f"{sum(len(x) for x in bp_all)} pruned SNPs")


if __name__ == "__main__":
    {"ibd": ibd, "snp": snp}[sys.argv[1]](config())
