#!/usr/bin/env python3
"""Step 5: how the reference populations relate, without a graph.

    python -B 05_similarity.py [POP ...]     # default YRI IBS CHB -> runs/default/similarity/

Three model-free views of the same question (which two populations are closest?):
  FST   Hudson's estimator between each pair, on the markers `data.snp_markers` gives for these
        populations, with a jackknife SE over chromosomes;
  IBD   segments (2-25 cM, after the mask) per haplotype pair, within and between populations;
  PCA   plink --pca on the genotypes of `04_admixture.py prepare` (work/admixture/all.bed),
        restricted to these populations.
Writes similarity.json and pca.png.  The SNP likelihood of the graph model cannot answer this
question for the root: the double-centred covariance is a function of the f2 distances, which do
not depend on where the root is.
"""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

import numpy as np

import data as real

HERE = Path(__file__).resolve().parent
PLINK = "/opt/miniconda3/envs/genetics_env/bin/plink"
COLOUR = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
MARKER = ["o", "s", "^", "D", "v", "P"]


def main():
    pops = sys.argv[1:] or ["YRI", "IBS", "CHB"]
    c = real.config()
    out = HERE / "runs" / "default" / "similarity"; out.mkdir(parents=True, exist_ok=True)
    with np.load(real.WORK / "ibd_summary.npz") as z:
        names = [str(p) for p in z["populations"]]
        n = {p: int(z["n_haploid"][names.index(p)]) for p in pops}
        count = z["count"].sum(axis=(0, 1)); cm = float(z["cm_chrom"].sum()); edges = z["edges"]
    _, chrom, _, freq, _ = real.snp_markers(c, pops)
    size = np.array([n[p] for p in pops], float)
    het = freq * (1 - freq) / (size - 1)
    result = dict(populations=pops, n_haploid=n, n_snps=len(chrom), genome_cm=cm, ibd_bins_cm=[float(edges[0]), float(edges[-1])],
                  pairs=[])
    for i in range(len(pops)):
        for j in range(i, len(pops)):
            a, b = names.index(pops[i]), names.index(pops[j])
            pairs = n[pops[i]] * n[pops[j]] if i != j else n[pops[i]] * (n[pops[i]] - 1) / 2
            row = dict(a=pops[i], b=pops[j], ibd_segments=int(count[a, b]), ibd_per_pair=float(count[a, b] / pairs))
            if i != j:
                num = (freq[:, i] - freq[:, j]) ** 2 - het[:, i] - het[:, j]
                den = freq[:, i] * (1 - freq[:, j]) + freq[:, j] * (1 - freq[:, i])
                jk = np.array([num[chrom != k].sum() / den[chrom != k].sum() for k in np.unique(chrom)])
                row.update(fst=float(num.sum() / den.sum()),
                           fst_se=float(np.sqrt((len(jk) - 1) / len(jk) * ((jk - jk.mean()) ** 2).sum())))
            result["pairs"].append(row)
    # PCA of the individuals
    label = dict(line.split() for line in (real.WORK / "sample_pop.txt").read_text().splitlines())
    fam = [line.split()[:2] for line in (real.WORK / "admixture" / "all.fam").read_text().splitlines()]
    keep = [(f, s) for f, s in fam if label.get(s) in pops]
    (out / "keep.txt").write_text("".join(f"{f} {s}\n" for f, s in keep))
    subprocess.run([PLINK, "--bfile", str(real.WORK / "admixture" / "all"), "--keep", str(out / "keep.txt"),
                    "--maf", str(c["min_maf"]), "--pca", "10", "--out", str(out / "pca")], check=True, capture_output=True)
    vec = np.array([line.split()[2:] for line in (out / "pca.eigenvec").read_text().splitlines()], float)
    ids = [line.split()[1] for line in (out / "pca.eigenvec").read_text().splitlines()]
    val = np.loadtxt(out / "pca.eigenval")
    who = np.array([label[s] for s in ids])
    centre = {p: vec[who == p, :2].mean(axis=0) for p in pops}
    result["pca"] = dict(individuals=len(ids), eigenvalues=val.tolist(), share_of_first_ten=(val / val.sum()).tolist(),
                         centroid={p: centre[p].tolist() for p in pops},
                         centroid_distance={f"{a}-{b}": float(np.linalg.norm((centre[a] - centre[b]) * np.sqrt(val[:2])))
                                            for i, a in enumerate(pops) for b in pops[i + 1:]})
    (out / "similarity.json").write_text(json.dumps(result, indent=1))
    for f in ("keep.txt", "pca.log", "pca.nosex"):
        (out / f).unlink(missing_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    for k, p in enumerate(pops):
        ax.scatter(vec[who == p, 0], vec[who == p, 1], s=16, color=COLOUR[k], marker=MARKER[k], alpha=0.75,
                   linewidths=0, label=f"{p} ({(who == p).sum()})")
    ax.set_xlabel(f"PC1 ({100 * val[0] / val.sum():.0f}% of the first ten)")
    ax.set_ylabel(f"PC2 ({100 * val[1] / val.sum():.0f}%)")
    ax.legend(frameon=False, fontsize=9)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "pca.png", dpi=200); plt.close(fig)
    print(json.dumps({k: v for k, v in result.items() if k != "pca"}, indent=1))
    print(json.dumps(result["pca"]["centroid_distance"]), [round(x, 3) for x in result["pca"]["share_of_first_ten"][:3]])


if __name__ == "__main__":
    main()
