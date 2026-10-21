#!/usr/bin/env python3
"""Standard errors of the SNP covariance: block jackknife (ours) against TreeMix's
block standard error, both against the true sampling SD.

Ŵ is the thesis's estimator (chapter 3, eq. observed-covariance): the mean over SNPs
of X_s = C f_s (C f_s)^T / (fbar_s (1 - fbar_s)), minus C diag(1/n) C.  Every method
below uses those same per-SNP terms; only the standard error differs.

  jackknife, b cM   delete-one-block jackknife over consecutive blocks of b cM
                    (the pipeline: b = 5; methods/snp.py)
  TreeMix, k SNPs   blocks of k consecutive SNPs; the estimate of each block; their
                    mean, and the standard error of that mean, sd / sqrt(B)
  TreeMix, 5 cM     TreeMix's formula on 5 cM blocks (separates formula from blocks)
  truth             the SD of Ŵ across independent genomes of the same length

    python -B simulate.py --blocks 1200     # independent 25 cM blocks (per-SNP terms)
    python -B compare.py run                # standard errors per genome length
    python -B compare.py report             # runs/report.md and runs/figures/
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BLOCKS = HERE / "runs" / "blocks"
OUT = HERE / "runs"
BLOCK_CM = 25.0
GENOME_CM = [100, 250, 500, 1000]
JACKKNIFE_CM = [0.5, 1.0, 2.5, 5.0, 12.5, 25.0]
TREEMIX_K = [100, 500, 1000, 5000, 10000]
PIPELINE = "jackknife, 5 cM"


def load(n):
    """Per block: positions (cM) and per-SNP terms (S x 10), and the correction."""
    out = []
    for i in range(n):
        with np.load(BLOCKS / f"block_{i:04d}.npz") as d:
            out.append((d["position_cm"].astype(np.float64), d["x"].astype(np.float64)))
            nh = d["n_haploid"]
    L = len(nh)
    C = np.eye(L) - 1.0 / L
    corr = (C @ np.diag(1.0 / nh) @ C)[np.triu_indices(L)]
    return out, corr, L


def jackknife(pos, x, width, corr):
    """Pooled Ŵ and the delete-one jackknife SE over consecutive blocks of `width` cM."""
    idx = np.floor(pos / width).astype(int)
    keys, inv = np.unique(idx, return_inverse=True)
    numer = np.zeros((len(keys), x.shape[1])); np.add.at(numer, inv, x)
    count = np.bincount(inv).astype(float)
    w = numer.sum(0) / count.sum() - corr
    leave = (numer.sum(0) - numer) / (count.sum() - count)[:, None] - corr
    B = len(keys)
    se = np.sqrt((B - 1) / B * ((leave - leave.mean(0)) ** 2).sum(0))
    return w, se


def treemix_snps(x, k, corr):
    """TreeMix: blocks of k consecutive SNPs (the incomplete last block dropped); mean
    of the block estimates and the standard error of that mean."""
    B = len(x) // k
    est = x[:B * k].reshape(B, k, -1).mean(1) - corr
    return est.mean(0), est.std(0, ddof=1) / np.sqrt(B)


def treemix_cm(pos, x, width, corr):
    idx = np.floor(pos / width).astype(int)
    keys, inv = np.unique(idx, return_inverse=True)
    numer = np.zeros((len(keys), x.shape[1])); np.add.at(numer, inv, x)
    est = numer / np.bincount(inv)[:, None] - corr
    return est.mean(0), est.std(0, ddof=1) / np.sqrt(len(keys))


def run():
    n = len(list(BLOCKS.glob("block_*.npz")))
    blocks, corr, L = load(n)
    density = np.mean([len(p) for p, _ in blocks]) / BLOCK_CM
    results = {"n_blocks": n, "snps_per_cm": density, "entries": [f"{i},{j}" for i, j in zip(*np.triu_indices(L))],
               "genomes": {}}
    for G in GENOME_CM:
        nb = round(G / BLOCK_CM)
        R = n // nb
        rows = {"W": [], "W_treemix": {}}
        se = {f"jackknife, {w:g} cM": [] for w in JACKKNIFE_CM}
        se.update({f"TreeMix, {k} SNPs": [] for k in TREEMIX_K}); se["TreeMix, 5 cM"] = []
        for r in range(R):
            chosen = blocks[r * nb:(r + 1) * nb]                  # disjoint: replicates are independent
            pos = np.concatenate([p + BLOCK_CM * j for j, (p, _) in enumerate(chosen)])
            x = np.concatenate([v for _, v in chosen])
            w = None
            for width in JACKKNIFE_CM:
                w, s = jackknife(pos, x, width, corr)
                se[f"jackknife, {width:g} cM"].append(s)
            rows["W"].append(w)
            for k in TREEMIX_K:
                wt, s = treemix_snps(x, k, corr)
                se[f"TreeMix, {k} SNPs"].append(s)
                rows["W_treemix"].setdefault(k, []).append(wt)
            se["TreeMix, 5 cM"].append(treemix_cm(pos, x, 5.0, corr)[1])
        W = np.array(rows["W"])
        results["genomes"][str(G)] = dict(
            replicates=R, W=W.tolist(), true_sd=W.std(0, ddof=1).tolist(),
            se={m: np.array(v).tolist() for m, v in se.items()},
            treemix_point_difference={str(k): float(np.max(np.abs(np.array(v) - W) / W.std(0, ddof=1)))
                                      for k, v in rows["W_treemix"].items()})
        print(f"{G} cM: {R} independent genomes", flush=True)
    (OUT / "results.json").write_text(json.dumps(results))


# ---------------------------------------------------------------------------
def method_width(m, density):
    """Block length in cM of a method (TreeMix SNP blocks via the mean SNP density)."""
    if m.startswith("jackknife") or m == "TreeMix, 5 cM":
        return float(m.split(", ")[1].split()[0])
    return int(m.split(", ")[1].split()[0]) / density


def bootstrap_ratio_ci(se_mean, W, rng, n=2000):
    """95% interval of mean SE / true SD from resampling replicates (the truth is the
    noisier side: an SD from R replicates)."""
    R = len(W)
    out = []
    for _ in range(n):
        ix = rng.integers(0, R, R)
        out.append(se_mean / W[ix].std(0, ddof=1))
    return np.percentile(out, [2.5, 97.5], axis=0)


def report():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    res = json.loads((OUT / "results.json").read_text())
    dens = res["snps_per_cm"]
    entries = res["entries"]
    fig_dir = OUT / "figures"; fig_dir.mkdir(exist_ok=True)
    INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
    JACK, TM, TM5 = "#2a6fdb", "#e08a1e", "#1a9e77"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True})
    rng = np.random.default_rng(0)
    table = {}
    for G, g in res["genomes"].items():
        W = np.array(g["W"]); sd = np.array(g["true_sd"])
        for m, v in g["se"].items():
            v = np.array(v)
            z = (W - W.mean(0)) / v
            table[(int(G), m)] = dict(ratio=v.mean(0) / sd, ci=bootstrap_ratio_ci(v.mean(0), W, rng),
                                      cv=v.std(0) / v.mean(0), coverage=np.mean(np.abs(z) < 1.96, 0),
                                      width=method_width(m, dens), replicates=g["replicates"])

    # ---- Figure 1: estimated SE / true SD against block length ----
    fig, axes = plt.subplots(1, len(GENOME_CM), figsize=(4.3 * len(GENOME_CM), 4.2), sharey=True)
    for ax, G in zip(axes, GENOME_CM):
        for family, colour, marker, ls in (("jackknife", JACK, "o", "-"), ("TreeMix, k SNPs", TM, "s", "--")):
            ms = [m for (gg, m) in table if gg == G and (m.startswith("jackknife") if family == "jackknife"
                                                          else m.endswith("SNPs"))]
            ms.sort(key=lambda m: table[(G, m)]["width"])
            x = [table[(G, m)]["width"] for m in ms]
            med = [np.median(table[(G, m)]["ratio"]) for m in ms]
            lo = [np.median(table[(G, m)]["ratio"]) - np.min(table[(G, m)]["ratio"]) for m in ms]
            hi = [np.max(table[(G, m)]["ratio"]) - np.median(table[(G, m)]["ratio"]) for m in ms]
            ax.errorbar(x, med, yerr=[lo, hi], color=colour, marker=marker, ms=6, lw=2, ls=ls, capsize=3,
                        label=("jackknife over b cM blocks (ours)" if family == "jackknife"
                               else "TreeMix: blocks of k SNPs, SE of the mean"))
        t5 = table[(G, "TreeMix, 5 cM")]
        ax.errorbar([5.0 * 1.12], [np.median(t5["ratio"])], yerr=[[np.median(t5["ratio"]) - t5["ratio"].min()],
                    [t5["ratio"].max() - np.median(t5["ratio"])]], color=TM5, marker="D", ms=6, capsize=3, lw=2,
                    ls="none", label="TreeMix formula on 5 cM blocks")
        ci = table[(G, PIPELINE)]["ci"]
        ax.axhspan(np.median(ci[0]), np.median(ci[1]), color=GRID, alpha=0.6, lw=0,
                   label="range of truth's own noise (95%)")
        ax.axhline(1, color=INK, lw=1)
        ax.axvline(5, color=MUTED, lw=1, ls=":")
        ax.set_xscale("log"); ax.set_xlabel("block length (cM; SNP blocks at %.0f SNPs per cM)" % dens)
        ax.set_title(f"{G} cM genome ({table[(G, PIPELINE)]['replicates']} independent genomes)", loc="left",
                     fontsize=10)
    axes[0].set_ylabel("estimated SE / true SD\n(median over the 10 entries; bars: min to max)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=4, fontsize=9)
    fig.suptitle("SNP covariance: estimated standard error against the true sampling SD, by block length "
                 "(dotted: the pipeline's 5 cM)", x=0.01, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0.08, 1, 0.94))
    fig.savefig(fig_dir / "se_by_block_length.png", dpi=170, bbox_inches="tight"); plt.close(fig)

    # ---- Figure 2: the three main choices, per entry, with calibration ----
    main = [PIPELINE, "TreeMix, 500 SNPs", "TreeMix, 5000 SNPs"]
    colours = {PIPELINE: JACK, "TreeMix, 500 SNPs": TM, "TreeMix, 5000 SNPs": "#9c5b0f"}
    fig, axes = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True)
    xs = np.arange(len(GENOME_CM))
    for j, m in enumerate(main):
        off = (j - 1) * 0.22
        for i, G in enumerate(GENOME_CM):
            t = table[(G, m)]
            axes[0].scatter(np.full(len(entries), i + off), t["ratio"], color=colours[m], s=18, alpha=0.8,
                            label=m if i == 0 else None, edgecolor="white", linewidth=0.5)
            axes[1].scatter(np.full(len(entries), i + off), t["coverage"], color=colours[m], s=18, alpha=0.8,
                            edgecolor="white", linewidth=0.5)
    axes[0].axhline(1, color=INK, lw=1); axes[1].axhline(0.95, color=INK, lw=1)
    axes[0].set_ylabel("estimated SE / true SD\n(one point per covariance entry)")
    axes[1].set_ylabel("coverage of Ŵ ± 1.96 SE\n(around the mean over genomes)")
    axes[1].set_xticks(xs, [f"{G} cM" for G in GENOME_CM])
    axes[0].legend(frameon=False, fontsize=9, loc="upper right")
    fig.suptitle("Ours (jackknife, 5 cM) against TreeMix (k SNPs per block), per covariance entry",
                 x=0.01, ha="left", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(fig_dir / "se_entries_and_coverage.png", dpi=170, bbox_inches="tight"); plt.close(fig)

    # ---- report ----
    lines = ["# SNP covariance standard errors: block jackknife vs TreeMix", "",
             f"{res['n_blocks']} independent 25 cM blocks of the four-leaf growth design (20 diploids per "
             f"population, SNPs older than the root, MAF > 0.05; {dens:.0f} SNPs per cM).  Ŵ is the thesis "
             "estimator (per-SNP scaled, minus C diag(1/n) C); all methods use the same per-SNP terms.  Truth = SD of "
             "Ŵ across independent genomes of each length (disjoint sets of blocks).", "",
             "Ratio = mean estimated SE / true SD, median (range) over the 10 entries; coverage = share of genomes "
             "whose Ŵ lies within 1.96 SE of the mean Ŵ, median over entries; CV = how much the SE estimate varies "
             "between genomes, median over entries.", ""]
    for G in GENOME_CM:
        lines += [f"## {G} cM ({table[(G, PIPELINE)]['replicates']} genomes; the truth's own 95% range for the "
                  f"ratio is about {np.median(table[(G, PIPELINE)]['ci'][0]):.2f}–"
                  f"{np.median(table[(G, PIPELINE)]['ci'][1]):.2f})", "",
                  "| method | block length (cM) | ratio | coverage | CV of the SE |", "|---|---:|---|---:|---:|"]
        for m in sorted({m for (g, m) in table if g == G}, key=lambda m: (not m.startswith("jack"), table[(G, m)]["width"])):
            t = table[(G, m)]
            lines.append(f"| {m}{' **(pipeline)**' if m == PIPELINE else ''} | {t['width']:.2g} | "
                         f"{np.median(t['ratio']):.2f} ({t['ratio'].min():.2f}–{t['ratio'].max():.2f}) | "
                         f"{np.median(t['coverage']):.2f} | {np.median(t['cv']):.2f} |")
        diff = res["genomes"][str(G)]["treemix_point_difference"]
        lines += ["", "TreeMix's point estimate (mean of block estimates) differs from the pooled Ŵ by at most "
                  + ", ".join(f"{float(v):.2f} SD (k = {k})" for k, v in diff.items()) + ".", ""]
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    {"run": run, "report": report}[sys.argv[1]]()
