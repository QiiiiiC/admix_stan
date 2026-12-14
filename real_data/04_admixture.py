#!/usr/bin/env python3
"""Step 4: ADMIXTURE (Alexander et al. 2009) on the genotypes behind each dataset.

    python -B 04_admixture.py prepare [datasets]   # work/admixture/<dataset>.bed
    python -B 04_admixture.py run [datasets]       # unsupervised K (config) x seeds with CV, and supervised
    python -B 04_admixture.py report [datasets]    # runs/default/admixture/{<dataset>.json, report.md}

A dataset's genotypes are its four populations at exactly the markers its SNP covariance uses
(`data.snp_markers`: LD-pruned, inside the arms, mean-frequency filter).  Unsupervised runs use
every K and seed of the config (with cross-validation if `cv_folds` > 0; one iteration takes
about 20 s here and CV multiplies the time by cv_folds + 1); the run with the highest
log-likelihood of each K is kept.  The supervised run fixes the three reference populations as the K = 3
ancestral populations (every individual of the first three leaves is its own reference), which is
the question the admixture graph answers for the fourth.

A component is named after the reference populations that are mostly made of it ("other" if none is).
"""
from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

import data as real

HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "admixture"
OUT = HERE / "runs" / "default" / "admixture"
PLINK = "/opt/miniconda3/envs/genetics_env/bin/plink"


def plink(*args):
    subprocess.run([PLINK, *map(str, args)], check=True, stdout=subprocess.DEVNULL)


def samples(leaves):
    """[(sample, population)] of a dataset, in the order of the extraction."""
    rows = [line.split() for line in (HERE / "work" / "sample_pop.txt").read_text().splitlines()]
    return [(s, p) for s, p in rows if p in leaves]


def prepare(c, names):
    """One bed of all pruned markers and all needed samples, then one bed per dataset."""
    WORK.mkdir(parents=True, exist_ok=True)
    pops = sorted({p for n in names for p in c["datasets"][n]})
    ids = np.concatenate([np.loadtxt(HERE / "work" / "snp" / f"chr{k}.prune.in", dtype=str) for k in range(1, 23)])
    with np.load(HERE / "work" / "snp_freq.npz") as z:
        assert len(ids) == len(z["bp"]) and all(int(i.split(":")[1]) == b for i, b in zip(ids[::997], z["bp"][::997]))
    (WORK / "keep_all.txt").write_text("".join(f"{s} {s}\n" for s, _ in samples(pops)))
    (WORK / "pruned.txt").write_text("\n".join(ids) + "\n")
    if not (WORK / "all.bed").exists():
        for k in range(1, 23):
            plink("--vcf", HERE / "work" / "vcf" / f"chr{k}.vcf.gz", "--double-id", "--set-missing-var-ids", "@:#:$1:$2",
                  "--keep", WORK / "keep_all.txt", "--extract", WORK / "pruned.txt", "--make-bed", "--out", WORK / f"chr{k}")
            print(f"chr{k}", flush=True)
        (WORK / "merge.txt").write_text("".join(f"{WORK / f'chr{k}'}\n" for k in range(2, 23)))
        plink("--bfile", WORK / "chr1", "--merge-list", WORK / "merge.txt", "--make-bed", "--out", WORK / "all")
        for k in range(1, 23):
            for suffix in ("bed", "bim", "fam", "log", "nosex"):
                (WORK / f"chr{k}.{suffix}").unlink(missing_ok=True)
    for name in names:
        leaves = c["datasets"][name]
        (WORK / f"{name}.keep").write_text("".join(f"{s} {s}\n" for s, _ in samples(leaves)))
        (WORK / f"{name}.extract").write_text("\n".join(ids[real.snp_markers(c, leaves)[0]]) + "\n")
        plink("--bfile", WORK / "all", "--keep", WORK / f"{name}.keep", "--extract", WORK / f"{name}.extract",
              "--make-bed", "--out", WORK / name)
        n_snp = sum(1 for _ in open(WORK / f"{name}.bim")); n_ind = sum(1 for _ in open(WORK / f"{name}.fam"))
        print(f"{name}: {n_ind} individuals, {n_snp} markers", flush=True)


def population_of(name):
    pop = dict(line.split() for line in (HERE / "work" / "sample_pop.txt").read_text().splitlines())
    return [pop[line.split()[1]] for line in (WORK / f"{name}.fam").read_text().splitlines()]


def run(c, names):
    a = c["admixture"]
    for name in names:
        leaves = c["datasets"][name]
        cv = [f"--cv={a['cv_folds']}"] if a["cv_folds"] else []
        jobs = [("supervised", ["--supervised"], 3)]
        jobs += [(f"K{K}_s{seed}", cv + [f"-s{seed}"], K) for K in sorted(a["K"], key=lambda K: K != 3) for seed in a["seeds"]]
        for tag, flags, K in jobs:
            dest = WORK / name / tag; dest.mkdir(parents=True, exist_ok=True)
            if (dest / f"{name}.{K}.Q").exists():
                continue
            if tag == "supervised":      # .pop: the population of a reference individual, "-" for the others
                (dest / f"{name}.pop").write_text("".join(f"{p if p in leaves[:3] else '-'}\n" for p in population_of(name)))
            for suffix in ("bed", "bim", "fam"):
                link = dest / f"{name}.{suffix}"
                if not link.exists():
                    link.symlink_to(WORK / f"{name}.{suffix}")
            with open(dest / "log.txt", "w") as log:
                subprocess.run([a["bin"], *flags, f"-j{a['threads']}", f"{name}.bed", str(K)], cwd=dest, check=True,
                               stdout=log, stderr=subprocess.STDOUT)
            print(f"{name} {tag} done", flush=True)


def _read(name, tag, K):
    dest = WORK / name / tag
    log = (dest / "log.txt").read_text()
    cv = re.search(r"CV error \(K=\d+\): ([\d.]+)", log)
    return dict(Q=np.loadtxt(dest / f"{name}.{K}.Q"), loglik=float(re.findall(r"^Loglikelihood: (\S+)", log, re.M)[-1]),
                cv=float(cv.group(1)) if cv else None)


def report(c, names):
    a = c["admixture"]
    OUT.mkdir(parents=True, exist_ok=True)
    lines = ["# ADMIXTURE on the datasets of the real study", "",
             f"ADMIXTURE 1.3.0 on each dataset's four populations and the markers of its SNP covariance.  Unsupervised: "
             f"K = {a['K']}, {len(a['seeds'])} seed(s) each; the seed with the highest log-likelihood is shown.  Supervised: K = 3 with the three reference populations fixed.  A component is "
             "named after the reference populations that are mostly made of it (\"other\" if none is).  Entries: mean over the individuals of a "
             "population (SD between individuals).", ""]
    for name in names:
        leaves = c["datasets"][name]
        pop = np.array(population_of(name))
        n_snp = sum(1 for _ in open(WORK / f"{name}.bim"))
        result = dict(dataset=name, leaves=leaves, n_individuals={p: int((pop == p).sum()) for p in leaves},
                      n_markers=n_snp, runs={})
        lines += [f"## {name}: {', '.join(leaves)}", "", f"{len(pop)} individuals, {n_snp} markers.", ""]
        tags = []
        for K in a["K"]:
            runs = {seed: _read(name, f"K{K}_s{seed}", K) for seed in a["seeds"]}
            best = max(runs, key=lambda s: runs[s]["loglik"])
            spread = max(r["loglik"] for r in runs.values()) - min(r["loglik"] for r in runs.values())
            tags.append((f"K{K}", K, runs[best], f"unsupervised K = {K}: log-likelihood {runs[best]['loglik']:.0f}"
                         + (f" (range over {len(runs)} seeds {spread:.1f})" if len(runs) > 1 else "")
                         + (f", CV error {runs[best]['cv']:.5f}" if runs[best]["cv"] is not None else "")))
        tags.append(("supervised", 3, _read(name, "supervised", 3), "supervised K = 3"))
        for tag, K, r, title in tags:
            Q = r["Q"]
            mean = np.array([Q[pop == p].mean(axis=0) for p in leaves])
            # a component is named after the reference populations that are mostly made of it
            label = ["+".join(p for i, p in enumerate(leaves[:3]) if mean[i, k] > 0.5) or "other" for k in range(K)]
            order = sorted(range(K), key=lambda k: (leaves.index(label[k].split('+')[0]) if label[k] != 'other' else 9, k))
            result["runs"][tag] = dict(K=K, loglik=r["loglik"], cv=r["cv"], components=[label[k] for k in order],
                                       mean={p: mean[i, order].tolist() for i, p in enumerate(leaves)},
                                       sd={p: Q[pop == p][:, order].std(axis=0, ddof=1).tolist() for p in leaves})
            lines += [f"**{title}**", "", "| population | " + " | ".join(label[k] for k in order) + " |",
                      "|---|" + "---:|" * K]
            for i, p in enumerate(leaves):
                sd = Q[pop == p].std(axis=0, ddof=1)
                lines.append(f"| {p} | " + " | ".join(f"{mean[i, k]:.3f} ({sd[k]:.3f})" for k in order) + " |")
            lines.append("")
        (OUT / f"{name}.json").write_text(json.dumps(result, indent=1))
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    c = real.config()
    {"prepare": prepare, "run": run, "report": report}[sys.argv[1]](c, sys.argv[2:] or list(c["datasets"]))
