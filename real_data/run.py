#!/usr/bin/env python3
"""Brute-force topology selection on 1000 Genomes populations.

    python -B run.py fit    [--datasets mxl pel ...] [--workers 8]   # every graph in the space (resumable)
    python -B run.py refine [--datasets ...] [--top 40] [--starts 12] # refit the best graphs from more starts
    python -B run.py report [--datasets ...]                        # runs/default/<dataset>/report.md, graphs.png
    python -B run.py figure [--datasets ...]                        # runs/default/best_graphs.png (best graph of each)
    python -B run.py greedy [--datasets ...] [--model M] [--max-admix 6] [--start tree|best]  # add admixtures one at a time
    python -B run.py greedy-report [--datasets ...]                 # greedy_elbo.csv, greedy_graphs_*.png
    python -B run.py fractions [--datasets ...]                     # fractions.md: posterior SD and jackknife SE
    python -B run.py groups [--datasets ...]                        # groups.md: are the near-best graphs one history?
    python -B run.py references [--datasets ...]                    # references.md: the reference populations in the selected graphs
    python -B run.py power  [--datasets ...] [--weights scalar|bin] # refit the best graphs with the IBD term to a power
    python -B run.py times  [--datasets ...]                        # NUTS on the best graph: waits and event times

A dataset is four leaf populations (config.json, "datasets").  The space is every graph on
them with at most `max_admix` admixtures, no bubble and no ghost source (methods.graph_search).
Each graph is fitted exactly as in topology_selection/: the config's model on the normalised
copy, Pathfinder from 3 dispersed starts x 1 path; its score is the best-path ELBO.  The
posterior means of the best path are stored with the score.

On real data the starts of one graph can end hundreds of nats apart, so three starts do not
always find a graph's best mode.  `refine` refits the `--top` graphs of each dataset from
`--starts` starts (fits_refined/); a graph's score is then the best ELBO over both stages.

`greedy` is the stepwise search of TreeMix with the ELBO as the score: start from the best
tree, fit every graph that adds one admixture to the current graph, move to the best, and
stop when the ELBO no longer grows.  Each step is scored as above (3 starts, then the `--top`
candidates from `--starts` more).  With the config's model it reuses the enumeration's fits.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import logging
import re
from pathlib import Path
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "topology_selection"))
from methods import fitting, graph_search as gs, stan_data
from methods.graph import Graph
from methods.models import MODELS, normalized_model
import data as real
import graphs

logging.getLogger("cmdstanpy").setLevel(logging.ERROR)
START_TIMEOUT = 300    # seconds; a start normally takes about one, and a rare one never terminates
MEANS = ("cumulative_times", "admixture_fractions", "Ne", "lp_ibd", "lp_snp", "chi2_ibd", "chi2_snp")


def file_of(key):
    return hashlib.sha1(key.encode()).hexdigest()[:16] + ".json"


def space(c, leaves):
    seen, _ = gs.enumerate_space(gs.Space(max_admix=c["max_admix"]), list(leaves))
    return seen


def fit_graph(model, spec, g, leaves, obs, edges, n_haploid, c):
    """Fit one graph.  The graph is renamed first so stored parameters carry readable names."""
    g = gs.readable(g, leaves)
    stan = stan_data.stan_data(g, obs, spec, edges=edges, n_haploid=n_haploid, T_max=c["T_max"])
    starts, best, t0 = [], None, time.monotonic()
    for seed in c["fit_seeds"]:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                fit = model.pathfinder(data=stan, inits=fitting.initial(stan, spec, seed), seed=seed, num_paths=1,
                                       draws=1000, num_single_draws=1000, psis_resample=False, calculate_lp=True,
                                       history_size=fitting.HISTORY_SIZE,
                                       output_dir=tmp, sig_figs=12, show_console=False, timeout=START_TIMEOUT)
                cols = list(fit.column_names)
                arr = np.asarray(fit.draws()).reshape(-1, len(cols))
                lw = arr[:, cols.index("lp__")] - arr[:, cols.index("lp_approx__")]
                ok = np.isfinite(lw)
                elbo = float(lw[ok].mean())
                starts.append(dict(seed=seed, elbo=elbo, logz=float(logsumexp(lw[ok]) - np.log(ok.sum()))))
                if best is None or elbo > best[0]:
                    sv = fit.stan_variables()
                    best = (elbo, {k: np.asarray(sv[k])[ok].mean(axis=0).tolist() for k in MEANS if k in sv},
                            {k: np.asarray(sv[k])[ok].std(axis=0).tolist() for k in MEANS[:3] if k in sv})
            except Exception as ex:
                starts.append(dict(seed=seed, error=str(ex)[-300:]))
    out = dict(key=g.key(), n_admix=g.n_admix(), record=g.record(), events=g.listing(), branches=g.branches(),
               admixtures=g.admixtures(), starts=starts, seconds=time.monotonic() - t0, elbo=None)
    if best is not None:
        out.update(elbo=best[0], mean=best[1], sd=best[2])
    return out


def fit(c, out, names, workers):
    spec = MODELS[c["model"]]
    model = normalized_model(spec, out / "models")
    for name in names:
        leaves = c["datasets"][name]
        dest = out / name / "fits"; dest.mkdir(parents=True, exist_ok=True)
        obs, edges, n_haploid = real.observations(c, leaves)
        (out / name / "observations.json").write_text(json.dumps(
            dict(leaves=leaves, n_haploid=n_haploid, edges=list(edges), cm=obs["cm"], n_snps=obs["n_snps"],
                 w_blocks=obs["w_blocks"], w_hat=obs["w_hat"].tolist(), w_se=obs["w_se"].tolist(),
                 ibd_count=obs["ibd_count"].tolist())))
        todo = [g for k, g in space(c, leaves).items() if not (dest / file_of(k)).exists()]
        t0 = time.monotonic()

        def one(g):
            r = fit_graph(model, spec, g, leaves, obs, edges, n_haploid, c)
            (dest / file_of(r["key"])).write_text(json.dumps(r))
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(one, todo))
        print(f"{name}: {len(todo)} graphs fitted in {time.monotonic() - t0:.0f} s", flush=True)


def refine(c, out, names, workers, top, n_starts):
    spec = MODELS[c["model"]]
    model = normalized_model(spec, out / "models")
    more = dict(c, fit_seeds=list(range(101, 101 + n_starts)))
    for name in names:
        leaves = c["datasets"][name]
        dest = out / name / "fits_refined"; dest.mkdir(parents=True, exist_ok=True)
        obs, edges, n_haploid = real.observations(c, leaves)
        first = {r["key"]: r for r in (json.loads(f.read_text()) for f in (out / name / "fits").glob("*.json"))}
        best = sorted(first, key=lambda k: -(first[k]["elbo"] if first[k]["elbo"] is not None else -np.inf))[:top]
        todo = [Graph.from_record(first[k]["record"]) for k in best if not (dest / file_of(k)).exists()]
        t0 = time.monotonic()

        def one(g):
            r = fit_graph(model, spec, g, leaves, obs, edges, n_haploid, more)
            (dest / file_of(r["key"])).write_text(json.dumps(r))
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(one, todo))
        print(f"{name}: {len(todo)} graphs refined in {time.monotonic() - t0:.0f} s", flush=True)


def _merge(old, r):
    """Two fits of one graph: the one with the higher ELBO, with the starts of both."""
    keep = r if (r["elbo"] or -np.inf) > (old["elbo"] or -np.inf) else old
    return dict(keep, starts=old["starts"] + r["starts"], seconds=old["seconds"] + r["seconds"], refined=True)


def greedy(c, out, names, workers, model_name, top, n_starts, max_admix, start):
    """Stepwise search: from the best tree (`start` "tree") or the best graph of the
    enumeration ("best"), add the admixture that raises the ELBO most, until none raises it
    (or `max_admix`).  Writes <dataset>/greedy[_from_best][_<model>]/greedy.json."""
    spec = MODELS[model_name]
    model = normalized_model(spec, out / "models")
    more = dict(c, fit_seeds=list(range(101, 101 + n_starts)))
    score = lambda r: r["elbo"] if r["elbo"] is not None else -np.inf
    for name in names:
        leaves = c["datasets"][name]
        dest = out / name / ("greedy" + ("_from_best" if start == "best" else "")
                             + ("" if model_name == c["model"] else f"_{model_name}"))
        for stage in ("fits", "fits_refined"):
            (dest / stage).mkdir(parents=True, exist_ok=True)
        obs, edges, n_haploid = real.observations(c, leaves)
        known = load(out, name) if model_name == c["model"] else {}     # the enumeration, same model
        t0 = time.monotonic()

        def cached(stage, g, conf):
            f = dest / stage / file_of(g.key())
            if not f.exists():
                f.write_text(json.dumps(fit_graph(model, spec, g, leaves, obs, edges, n_haploid, conf)))
            return json.loads(f.read_text())

        def first(g):
            return known[g.key()] if g.key() in known else cached("fits", g, c)

        def refined(r):
            return r if r.get("refined") else _merge(r, cached("fits_refined", Graph.from_record(r["record"]), more))

        def additions(r):
            k = r["n_admix"] + 1
            return [g for _, g in gs.neighbours(Graph.from_record(r["record"]), gs.Space(max_admix=k)).values()
                    if g.n_admix() == k]

        steps, current = [], None
        cands = list(gs.enumerate_space(gs.Space(max_admix=0), list(leaves))[0].values())
        if start == "best":
            current = max(known.values(), key=score)
            steps.append(dict(n_admix=current["n_admix"], candidates=len(known), key=current["key"],
                              elbo=score(current), next=None, gain=None, accepted=True))
            print(f"{name} [{model_name}] start: best of the enumeration `{current['key']}` ELBO {score(current):.1f}",
                  flush=True)
            cands = additions(current)
        while True:
            with ThreadPoolExecutor(workers) as pool:
                rows = sorted(pool.map(first, cands), key=score, reverse=True)
                rows = sorted(list(pool.map(refined, rows[:top])) + rows[top:], key=score, reverse=True)
            best = rows[0]
            step = dict(n_admix=best["n_admix"], candidates=len(rows), key=best["key"], elbo=score(best),
                        next=score(rows[1]) if len(rows) > 1 else None,
                        gain=None if current is None else score(best) - score(current), accepted=True)
            exhaustive = [score(r) for r in known.values() if r["n_admix"] == best["n_admix"]]
            if exhaustive:
                step["enumeration_best"] = max(exhaustive)
            steps.append(step)
            print(f"{name} [{model_name}] {step['n_admix']} admixtures: best of {len(rows)} `{best['key']}` "
                  f"ELBO {step['elbo']:.1f}" + ("" if current is None else f" ({step['gain']:+.1f})")
                  + (f", enumeration best {step['enumeration_best']:.1f}" if exhaustive else "")
                  + f"  [{time.monotonic() - t0:.0f} s]", flush=True)
            if current is not None and score(best) <= score(current):
                step["accepted"] = False
                break
            current = best
            if current["n_admix"] >= max_admix:
                break
            cands = additions(current)
            if not cands:
                break
        (dest / "greedy.json").write_text(json.dumps(dict(
            dataset=name, leaves=leaves, model=model_name, start=start, steps=steps,
            selected={k: current[k] for k in ("key", "n_admix", "record", "events", "branches", "admixtures", "elbo",
                                              "mean", "sd")}), indent=1))


# ---------------------------------------------------------------------------
def load(out, name):
    """key -> the fit with the higher ELBO of the two stages; `starts` lists every start."""
    rows = {}
    for stage in ("fits", "fits_refined"):
        for f in (out / name / stage).glob("*.json"):
            r = json.loads(f.read_text())
            old = rows.get(r["key"])
            if old is not None:
                r = _merge(old, r)
            rows[r["key"]] = r
    return rows


def log_prior(rows):
    """Uniform over the number of admixtures, then uniform within it."""
    count = {}
    for r in rows.values():
        count[r["n_admix"]] = count.get(r["n_admix"], 0) + 1
    return {k: -np.log(len(count)) - np.log(count[r["n_admix"]]) for k, r in rows.items()}


def parameters(r):
    """Readable posterior means (SD) of one fitted graph."""
    m, s = r["mean"], r["sd"]
    g = Graph.from_record(r["record"])
    lines = []
    for e, t, sd in zip(r["events"], m["cumulative_times"], s["cumulative_times"]):
        kind, ins, outs = g.events[e]
        what = f"{ins[0]} + {ins[1]} -> {outs[0]}" if kind == "merge" else f"{ins[0]} <- {outs[0]}, {outs[1]}"
        lines.append(f"| {'merge' if kind == 'merge' else 'admixture'} | {what} | {t:,.0f} ({sd:,.0f}) gen |")
    for a, f, sd in zip(r["admixtures"], np.atleast_1d(m.get("admixture_fractions", [])), np.atleast_1d(s.get("admixture_fractions", []))):
        _, ins, outs = g.events[a]
        lines.append(f"| fraction | {ins[0]}: share from {outs[0]} | {f:.3f} ({sd:.3f}) |")
    for b, n, sd in zip(r["branches"], m["Ne"], s["Ne"]):
        lines.append(f"| Ne | {b} | {n:,.0f} ({sd:,.0f}) |")
    return ["| | | posterior mean (SD) |", "|---|---|---|"] + lines


def report(c, out, names):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from summarize import draw_graph, INK
    for name in names:
        rows = load(out, name)
        leaves = c["datasets"][name]
        obs = json.loads((out / name / "observations.json").read_text())
        score = {k: (r["elbo"] if r["elbo"] is not None else -np.inf) for k, r in rows.items()}
        prior = log_prior(rows)
        lp = np.array([score[k] + prior[k] for k in rows])
        post = dict(zip(rows, np.exp(lp - logsumexp(lp))))
        order = sorted(rows, key=lambda k: -score[k])
        top = score[order[0]]
        failed = sum(r["elbo"] is None for r in rows.values())
        partly = sum(any("error" in s for s in r["starts"]) for r in rows.values())
        by_k = {k: [q for q in order if rows[q]["n_admix"] == k] for k in sorted({r["n_admix"] for r in rows.values()})}
        lines = [f"# {name}: {', '.join(leaves)}", "",
                 f"Haploid samples {dict(zip(leaves, obs['n_haploid']))}; analysed genome {obs['cm']:.0f} cM; "
                 f"{int(np.sum(np.triu(np.array(obs['ibd_count']))))} IBD segments in bins {obs['edges'][0]}-{obs['edges'][-1]} cM; "
                 f"{obs['n_snps']} SNPs in {obs['w_blocks']} jackknife blocks.", "",
                 f"Space: {len(rows)} graphs with at most {c['max_admix']} admixtures, no bubble, no ghost source "
                 f"({', '.join(f'{len(v)} with {k}' for k, v in by_k.items())}).  Model {c['model']}, Pathfinder "
                 f"{len(c['fit_seeds'])} starts x 1 path, score = best-path ELBO.  {failed} graphs failed in every start, "
                 f"{partly} in at least one; median {np.median([r['seconds'] for r in rows.values()]):.1f} s per graph.  "
                 "Prior: uniform over the number of admixtures, then uniform within it; posterior = softmax(score + log prior).", "",
                 "## Number of admixtures", "",
                 "| admixtures | graphs | best ELBO | Δ to best overall | posterior mass |", "|---:|---:|---:|---:|---:|"]
        for k, keys in by_k.items():
            lines.append(f"| {k} | {len(keys)} | {score[keys[0]]:.1f} | {score[keys[0]] - top:+.1f} | "
                         f"{sum(post[q] for q in keys):.3g} |")
        lines += ["", "## Best graphs", "", "| rank | graph | admixtures | ELBO | Δ to best | posterior | χ² IBD | χ² SNP |",
                  "|---:|---|---:|---:|---:|---:|---:|---:|"]
        shown = order[:15] + [keys[0] for keys in by_k.values() if keys[0] not in order[:15]]
        for q in shown:
            r = rows[q]
            lines.append(f"| {order.index(q) + 1} | `{q}` | {r['n_admix']} | {score[q]:.1f} | {score[q] - top:+.1f} | "
                         f"{post[q]:.3g} | {r['mean']['chi2_ibd']:.0f} | {r['mean']['chi2_snp']:.1f} |")
        n_ibd = len(obs["edges"]) - 1
        lines += ["", f"χ² IBD is the Pearson statistic over {n_ibd * len(leaves) * (len(leaves) + 1) // 2} bin-by-pair "
                  f"counts; χ² SNP is Hotelling's T² on the {len(leaves) * (len(leaves) - 1) // 2} entries of W.", ""]
        for k, keys in by_k.items():
            lines += [f"## Best graph with {k} admixture{'s' if k != 1 else ''}: `{keys[0]}`", "",
                      f"ELBO {score[keys[0]]:.1f} ({score[keys[0]] - top:+.1f}).", ""] + parameters(rows[keys[0]]) + [""]
        (out / name / "report.md").write_text("\n".join(lines) + "\n")
        gallery = order[:8] + [keys[0] for keys in by_k.values() if keys[0] not in order[:8]]
        fig, axes = plt.subplots(int(np.ceil(len(gallery) / 4)), 4, figsize=(13.6, 3.4 * np.ceil(len(gallery) / 4)),
                                 squeeze=False)
        for ax in axes.ravel():
            ax.axis("off")
        for ax, q in zip(axes.ravel(), gallery):
            draw_graph(Graph.from_record(rows[q]["record"]), ax)
            ax.set_title(f"rank {order.index(q) + 1}: {rows[q]['n_admix']} admixture(s), ELBO {score[q] - top:+.1f}",
                         loc="left", fontsize=9, color=INK)
        fig.suptitle(f"{', '.join(leaves)}: best graphs (ELBO relative to the best).  Dashed: an admixture's two "
                     "source lineages.", x=0.01, ha="left", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(out / name / "graphs.png", dpi=170, bbox_inches="tight"); plt.close(fig)
        print(f"{name}: best `{order[0]}` ({rows[order[0]]['n_admix']} admixtures), "
              f"next {score[order[1]] - top:+.1f}", flush=True)


def _panels(c, out, chosen, titles, path, fs=1.0):
    """One row of fitted graphs (name -> fit), all drawn by `graphs.draw` on one plan."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    how = graphs.plan(chosen, c["datasets"])
    n_events = max(len(r["events"]) for r in chosen.values())
    fig, axes = plt.subplots(1, len(chosen), figsize=(4.4 * len(chosen), 1.7 + 0.42 * n_events), squeeze=False)
    for ax, (name, r) in zip(axes[0], chosen.items()):
        graphs.draw(r, ax, how[name], fs=fs)
        ax.set_title(titles[name], loc="left", fontsize=10, color=graphs.INK)
    fig.tight_layout(w_pad=1.5)
    fig.savefig(path, dpi=200, bbox_inches="tight"); plt.close(fig)
    print(f"wrote {path}")
    return how


def figure(c, out, names):
    """The best graph of every dataset in one figure (the paper's): runs/default/best_graphs.png."""
    chosen, titles = {}, {}
    for name in names:
        rows = load(out, name)
        score = {k: (r["elbo"] if r["elbo"] is not None else -np.inf) for k, r in rows.items()}
        order = sorted(rows, key=lambda k: -score[k])
        chosen[name] = rows[order[0]]
        titles[name] = f"{', '.join(c['datasets'][name])}\nnext graph {score[order[1]] - score[order[0]]:+.0f} nats"
    _panels(c, out, chosen, titles, out / "best_graphs.png", fs=1.15)


def greedy_report(c, out, names):
    """The stepwise searches against the enumeration: runs/default/greedy_elbo.csv (best ELBO
    by number of admixtures: enumeration, greedy from the best tree, greedy from the
    enumeration's best graph) and the graph each search selects, one panel per dataset:
    greedy_graphs_{from_tree,from_best}.png.  The enumeration's graphs are `figure`'s."""
    kinds = ("from_tree", "from_best")
    lines, chosen = ["dataset,admixtures,enumeration,greedy_from_tree,greedy_from_best"], {k: {} for k in kinds}
    for name in names:
        rows = load(out, name)
        cols = [{}, {}, {}]
        for r in rows.values():
            if r["elbo"] is not None:
                cols[0][r["n_admix"]] = max(cols[0].get(r["n_admix"], -np.inf), r["elbo"])
        for col, kind, folder in zip(cols[1:], kinds, ("greedy", "greedy_from_best")):
            j = json.loads((out / name / folder / "greedy.json").read_text())
            col.update({s["n_admix"]: s["elbo"] for s in j["steps"]})
            chosen[kind][name] = j["selected"]
        for k in sorted(set().union(*cols)):
            lines.append(f"{name},{k}," + ",".join(f"{col[k]:.1f}" if k in col else "" for col in cols))
    (out / "greedy_elbo.csv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    for kind in kinds:
        titles = {name: f"{', '.join(c['datasets'][name])}\n{r['n_admix']} admixtures, ELBO {r['elbo']:.0f}"
                  for name, r in chosen[kind].items()}
        _panels(c, out, chosen[kind], titles, out / f"greedy_graphs_{kind}.png")


def _fraction_draws(model, spec, r, obs, edges, n_haploid, c, seeds):
    """Refit the graph of the fit `r` from `seeds`; (ELBO, draws of the fractions) of the best start."""
    stan = stan_data.stan_data(Graph.from_record(r["record"]), obs, spec, edges=edges, n_haploid=n_haploid, T_max=c["T_max"])
    best = None
    for seed in seeds:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                fit = model.pathfinder(data=stan, inits=fitting.initial(stan, spec, seed), seed=seed, num_paths=1,
                                       draws=1000, num_single_draws=1000, psis_resample=False, calculate_lp=True,
                                       history_size=fitting.HISTORY_SIZE,
                                       output_dir=tmp, sig_figs=12, show_console=False, timeout=START_TIMEOUT)
            except Exception:
                continue
            cols = list(fit.column_names)
            arr = np.asarray(fit.draws()).reshape(-1, len(cols))
            lw = arr[:, cols.index("lp__")] - arr[:, cols.index("lp_approx__")]
            ok = np.isfinite(lw)
            if best is None or lw[ok].mean() > best[0]:
                best = (float(lw[ok].mean()), np.asarray(fit.stan_variables()["admixture_fractions"])[ok])
    return best


def fractions(c, out, names, workers):
    """Uncertainty of the admixture fractions of the best graph of each dataset:
    runs/default/fractions.{json,md}.  The graph is refitted from the start that gave its best
    ELBO, and the draws of that path give the posterior mean and SD of every fraction and of the
    ancestry shares of the admixed population (`graphs.ancestry`).  A second error comes from the
    data: the graph is refitted with each chromosome left out in turn (best of that start and the
    config's), and the jackknife over the 22 gives a standard error.  The fractions of the graphs
    the stepwise searches select are listed from their stored posterior means and SDs."""
    spec = MODELS[c["model"]]
    model = normalized_model(spec, out / "models")
    result = {}
    lines = ["# Admixture fractions and their uncertainty", "",
             "Best graph of each dataset (two admixtures).  Posterior mean and SD: the 1000 draws of the Pathfinder path "
             "with the best ELBO.  Jackknife SE: the graph refitted with each chromosome left out in turn.  A fraction "
             "is the share of an admixed lineage from the named source; an ancestry share is the share of the admixed "
             "population from the source lineage that is sister to the named population.", ""]
    for name in names:
        leaves = c["datasets"][name]
        r = max(load(out, name).values(), key=lambda r: r["elbo"] if r["elbo"] is not None else -np.inf)
        seed = max((s for s in r["starts"] if "elbo" in s), key=lambda s: s["elbo"])["seed"]
        elbo, f = _fraction_draws(model, spec, r, *real.observations(c, leaves), c, [seed])
        g = Graph.from_record(r["record"])
        target = leaves[-1]
        share = graphs.ancestry(r, target, f)

        def left_out(chrom):
            return _fraction_draws(model, spec, r, *real.observations(c, leaves, leave_out=(chrom,)), c,
                                   [seed] + list(c["fit_seeds"]))[1].mean(axis=0)
        with ThreadPoolExecutor(workers) as pool:
            jack = np.array(list(pool.map(left_out, range(1, 23))))
        jack_share = graphs.ancestry(r, target, jack)
        se = lambda x: float(np.sqrt((len(x) - 1) / len(x) * np.sum((x - x.mean(axis=0)) ** 2, axis=0)))
        rows = []
        for k, e in enumerate(r["admixtures"]):
            _, ins, outs = g.events[e]
            rows.append(dict(kind="fraction", name=f"{ins[0]}: share from {outs[0]}", mean=float(f[:, k].mean()),
                             sd=float(f[:, k].std(ddof=1)), jackknife_se=se(jack[:, k]),
                             jackknife_range=[float(jack[:, k].min()), float(jack[:, k].max())]))
        for mate in sorted(share, key=lambda m: leaves.index(m) if m in leaves else 9):
            rows.append(dict(kind="ancestry", name=mate, mean=float(share[mate].mean()), sd=float(share[mate].std(ddof=1)),
                             jackknife_se=se(jack_share[mate]),
                             jackknife_range=[float(jack_share[mate].min()), float(jack_share[mate].max())]))
        result[name] = dict(key=r["key"], seed=seed, elbo=elbo, elbo_stored=r["elbo"], rows=rows)
        lines += [f"## {name}: `{r['key']}`", "", f"ELBO of the refit {elbo:.1f} (stored {r['elbo']:.1f}).", "",
                  "| | | posterior mean | posterior SD | jackknife SE | range over the 22 fits |", "|---|---|---:|---:|---:|---:|"]
        lines += [f"| {q['kind']} | {q['name']} | {q['mean']:.4f} | {q['sd']:.4f} | {q['jackknife_se']:.4f} | "
                  f"{q['jackknife_range'][0]:.3f} to {q['jackknife_range'][1]:.3f} |" for q in rows] + [""]
        print(f"{name}: refit ELBO {elbo:.1f} (stored {r['elbo']:.1f})", flush=True)
    lines += ["# Graphs selected by the stepwise searches", "",
              "Posterior mean (SD) of every fraction, from the stored best path.", ""]
    for name in names:
        for folder in ("greedy", "greedy_from_best"):
            r = json.loads((out / name / folder / "greedy.json").read_text())["selected"]
            g = Graph.from_record(r["record"])
            lines += [f"## {name}, {folder}: {r['n_admix']} admixtures", "", "| admixed lineage | source | mean | SD |",
                      "|---|---|---:|---:|"]
            for e, m, sd in zip(r["admixtures"], r["mean"]["admixture_fractions"], r["sd"]["admixture_fractions"]):
                _, ins, outs = g.events[e]
                lines.append(f"| {ins[0]} | {outs[0]} | {m:.4f} | {sd:.4f} |")
            lines.append("")
    (out / "fractions.json").write_text(json.dumps(result, indent=1))
    (out / "fractions.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {out / 'fractions.md'}")


def greedy_steps(c, out, name, folder):
    """The candidates of every step of a finished stepwise search, best first, from its stored
    fits: [(step of greedy.json, fits)]."""
    known, dest = load(out, name), out / name / folder
    j = json.loads((dest / "greedy.json").read_text())

    def fitted(g):
        r = known.get(g.key()) or json.loads((dest / "fits" / file_of(g.key())).read_text())
        f = dest / "fits_refined" / file_of(g.key())
        return _merge(r, json.loads(f.read_text())) if not r.get("refined") and f.exists() else r
    steps, current = [], None
    for step in j["steps"]:
        if step["candidates"] == len(known):              # the start of a search from the enumeration's best
            current = known[step["key"]]
            continue
        if current is None:
            cands = list(gs.enumerate_space(gs.Space(max_admix=0), list(c["datasets"][name]))[0].values())
        else:
            k = current["n_admix"] + 1
            cands = [g for _, g in gs.neighbours(Graph.from_record(current["record"]), gs.Space(max_admix=k)).values()
                     if g.n_admix() == k]
        rows = sorted((r for r in map(fitted, cands) if r["elbo"] is not None), key=lambda r: -r["elbo"])
        assert rows[0]["key"] == step["key"]
        steps.append((step, rows))
        current = rows[0]
    return steps


def groups(c, out, names, window=10.0):
    """Are the graphs next to the best one the same history?  runs/default/groups.{md,json}.

    Two fitted graphs are put in one group when they have the same `graphs.flat_key` after
    `graphs.reduced`: sources with a share below 5% are dropped, and successive admixtures of
    one lineage count as one admixture with several sources.  For the enumeration and for every
    step of both stepwise searches: the graphs within `window` nats of the best, the groups they
    form, and the margin of the best graph over the best graph of another group.  Then the
    selected graphs across datasets, with the admixed population called X."""
    group = lambda r: graphs.flat_key(graphs.reduced(r))
    role = lambda name, s: s.replace(c["datasets"][name][-1], graphs.TARGET)
    lines = ["# Groups of near-best graphs", "",
             f"Group: same graph once sources below {graphs.MINOR:.0%} are dropped and successive admixtures of one "
             f"lineage are read as one multi-way admixture.  Near-best: within {window:.0f} nats of the best candidate.", ""]
    table, selected = [], {}
    for name in names:
        target = c["datasets"][name][-1]
        searches = [("enumeration", [(None, sorted((r for r in load(out, name).values() if r["elbo"] is not None),
                                                   key=lambda r: -r["elbo"]))])]
        searches += [(kind, greedy_steps(c, out, name, folder))
                     for kind, folder in (("from_tree", "greedy"), ("from_best", "greedy_from_best"))]
        for kind, steps in searches:
            lines += [f"## {name}: {kind}", ""]
            for step, rows in steps:
                top, own = rows[0]["elbo"], group(rows[0])
                near = [r for r in rows if r["elbo"] > top - window]
                keys = [group(r) for r in near]
                other = next((r for r in rows[1:] if group(r) != own), None)
                same = [r for r, k in zip(near, keys) if k == own]
                table.append(dict(dataset=name, search=kind, n_admix=rows[0]["n_admix"], candidates=len(rows),
                                  near=len(near), groups=len(set(keys)), in_best_group=len(same),
                                  margin_graph=top - rows[1]["elbo"] if len(rows) > 1 else None,
                                  margin_group=top - other["elbo"] if other else None,
                                  accepted=step["accepted"] if step else True, group=role(name, own),
                                  reduced_admix=graphs.reduced(rows[0]).n_admix()))
                lines += [f"**{rows[0]['n_admix']} admixtures**: {len(rows)} candidates, {len(near)} within {window:.0f} nats "
                          f"in {len(set(keys))} group(s); next graph {rows[1]['elbo'] - top:+.1f}, next group "
                          + (f"{other['elbo'] - top:+.1f}" if other else "none") + ".", "",
                          "| Δ ELBO | group | graph | fractions | " + target + " ancestry by sister lineage |", "|---:|---:|---|---|---|"]
                label = {}
                for r, k in list(zip(near, keys))[:12]:
                    label.setdefault(k, len(label) + 1)
                    anc = graphs.ancestry(r, target)
                    lines.append(f"| {r['elbo'] - top:+.1f} | {label[k]} | `{r['key']}` | "
                                 + ", ".join(f"{x:.2f}" for x in np.atleast_1d(r["mean"].get("admixture_fractions", []))) + " | "
                                 + ", ".join(f"{m} {100 * v:.0f}%" for m, v in sorted(anc.items(), key=lambda t: -t[1])) + " |")
                lines += ["", f"Group 1 is `{own}`.", ""]
            if kind == "enumeration":
                selected[name, kind] = steps[0][1][0]
            else:
                selected[name, kind] = next(rows[0] for step, rows in reversed(steps) if step["accepted"])
    lines += ["## The selected graphs across datasets", "",
              f"The admixed population of each dataset is called {graphs.TARGET}.  `same graph`: identical keys; `same group`: "
              "identical after the reduction above.", "", "| search | same graph | same group | groups |", "|---|---|---|---|"]
    across = {}

    def sources(key, leaves):
        """{leaf: number of sources} of the admixed leaves of a group key."""
        n = {x: max([int(k) for k in re.findall(rf"\[{x}\](\d)", key)], default=1) for x in leaves}
        return {x: k for x, k in n.items() if k > 1}
    for kind in ("enumeration", "from_tree", "from_best"):
        full = [role(n, selected[n, kind]["key"]) for n in names]
        red = [role(n, group(selected[n, kind])) for n in names]
        admixed = [sources(k, c["datasets"][n][:3] + [graphs.TARGET]) for n, k in zip(names, red)]
        across[kind] = dict(keys=full, groups=red, admixed_leaves=admixed,
                            n_admix=[selected[n, kind]["n_admix"] for n in names],
                            n_admix_reduced=[graphs.reduced(selected[n, kind]).n_admix() for n in names])
        lines.append(f"| {kind} | {'yes' if len(set(full)) == 1 else 'no'} | {'yes' if len(set(red)) == 1 else 'no'} | "
                     + "<br>".join(f"{n}: `{k}`; admixed leaves (sources) {a}" for n, k, a in zip(names, red, admixed)) + " |")
    (out / "groups.md").write_text("\n".join(lines) + "\n")
    (out / "groups.json").write_text(json.dumps(dict(window=window, minor=graphs.MINOR, steps=table, across=across), indent=1))
    print("dataset   search       k  cand near groups in_best  margin_graph margin_group reduced_k")
    for t in table:
        print(f"{t['dataset']:9s} {t['search']:11s} {t['n_admix']:2d} {t['candidates']:5d} {t['near']:4d} {t['groups']:5d} "
              f"{t['in_best_group']:6d} {t['margin_graph']:12.1f} " + (f"{t['margin_group']:12.1f}" if t['margin_group'] is not None else "           -")
              + f" {t['reduced_admix']:5d}" + ("" if t["accepted"] else "  (rejected step)"))
    for kind, a in across.items():
        print(kind, "same graph" if len(set(a["keys"])) == 1 else "different graphs", "|", "same group" if len(set(a["groups"])) == 1 else "different groups")
        for n, k, x, k0, k1 in zip(names, a["groups"], a["admixed_leaves"], a["n_admix"], a["n_admix_reduced"]):
            print("   ", n, k, x, f"{k0} admixtures, {k1} after reduction")


def references(c, out, names):
    """Do the selected graphs agree on the reference populations?  runs/default/references.{md,json}.

    The reference populations are the same samples in every dataset, so their relations should
    not depend on the fourth population.  For the best graph of the enumeration and the graph
    selected by each stepwise search: every reference population followed back through its
    admixtures (`graphs.sisters`).  A path counts as "sister of P" when more than half of the
    reference population P descends from the lineage it merges with, and as "neither" when
    that holds for no reference population."""
    lines = ["# The reference populations in the selected graphs", "",
             "Share of a reference population by the lineage its sources first merge with: sister of another "
             "reference population (more than half of that population descends from the lineage), or neither.", ""]
    result = []
    for name in names:
        leaves = c["datasets"][name]
        refs, known = leaves[:-1], load(out, name)
        chosen = [("2 admixtures", max((r for r in known.values() if r["elbo"] is not None), key=lambda r: r["elbo"]))]
        chosen += [(kind, max((rows[0] for _, rows in greedy_steps(c, out, name, folder)), key=lambda r: r["elbo"]))
                   for kind, folder in (("from tree", "greedy"), ("from best", "greedy_from_best"))]
        for kind, r in chosen:
            lines += [f"## {name}, {kind}: {r['n_admix']} admixtures", "", f"`{r['key']}`", "",
                      "| population | " + " | ".join(f"sister of {p}" for p in refs) + " | neither | paths |", "|---|" + "---:|" * (len(refs) + 1) + "---|"]
            for pop in refs:
                share, paths = dict.fromkeys(refs + ["neither"], 0.0), []
                for w, part in graphs.sisters(r, pop):
                    main = [p for p in refs if p != pop and part.get(p, 0.0) > 0.5]
                    assert len(main) <= 1
                    share[main[0] if main else "neither"] += w
                    paths.append(f"{w:.1%} with " + ", ".join(f"{p} {v:.0%}" for p, v in sorted(part.items(), key=lambda kv: -kv[1]) if v >= 0.005))
                result.append(dict(dataset=name, graph=kind, n_admix=r["n_admix"], population=pop, share=share))
                lines.append(f"| {pop} | " + " | ".join("" if p == pop else f"{share[p]:.3f}" for p in refs)
                             + f" | {share['neither']:.3f} | " + "; ".join(paths) + " |")
            lines.append("")
    (out / "references.json").write_text(json.dumps(result, indent=1))
    (out / "references.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def power(c, out, names, workers, top, n_starts, kind):
    """Refit the `top` graphs of the enumeration with the IBD term raised to a power
    (mixed_Nsmooth_poisson_power): `kind` "scalar" uses 1 / phi for every length bin, "bin" uses
    1 / max(phi_b, 1), with phi the dispersion of the counts over genome blocks
    (`data.ibd_dispersion`).  Writes <dataset>/power_<kind>/{fits/, power.json}."""
    spec = MODELS["mixed_Nsmooth_poisson_power"]
    model = normalized_model(spec, out / "models")
    conf = dict(c, fit_seeds=list(c["fit_seeds"]) + list(range(101, 101 + n_starts)))
    score = lambda r: r["elbo"] if r["elbo"] is not None else -np.inf
    for name in names:
        leaves = c["datasets"][name]
        dest = out / name / f"power_{kind}"; (dest / "fits").mkdir(parents=True, exist_ok=True)
        obs, edges, n_haploid = real.observations(c, leaves)
        phi, phi_bin = real.ibd_dispersion(c, leaves)[:2]
        weight = np.full(len(edges) - 1, 1 / phi) if kind == "scalar" else 1 / np.maximum(phi_bin, 1.0)
        obs = dict(obs, ibd_power=weight)
        first = load(out, name)
        order = sorted(first, key=lambda k: -score(first[k]))
        t0 = time.monotonic()

        def one(k):
            f = dest / "fits" / file_of(k)
            if not f.exists():
                f.write_text(json.dumps(fit_graph(model, spec, Graph.from_record(first[k]["record"]), leaves, obs,
                                                  edges, n_haploid, conf)))
            return json.loads(f.read_text())
        with ThreadPoolExecutor(workers) as pool:
            rows = list(pool.map(one, order[:top]))
        ranked = sorted(rows, key=score, reverse=True)
        (dest / "power.json").write_text(json.dumps(dict(
            dataset=name, kind=kind, phi=phi, phi_bin=phi_bin.tolist(), power=weight.tolist(),
            graphs=[dict(key=r["key"], n_admix=r["n_admix"], elbo=score(r), rank=ranked.index(r) + 1,
                         elbo_original=score(first[r["key"]]), rank_original=order.index(r["key"]) + 1)
                    for r in ranked]), indent=1))
        print(f"{name} [{kind}] phi {phi:.2f}, power {weight.min():.2f}-{weight.max():.2f}: best `{ranked[0]['key']}` "
              f"(rank {order.index(ranked[0]['key']) + 1} without the power), next {score(ranked[1]) - score(ranked[0]):+.1f}"
              f"  [{time.monotonic() - t0:.0f} s]", flush=True)


def event_times(c, out, names, warmup=1000, samples=1000):
    """Posterior of the waiting times and event times of each dataset's best graph, by NUTS
    started at the best Pathfinder start: <dataset>/times/{draws.npz, times.json}.  The waits
    are independent a priori; times.json gives their posterior correlations, and each event
    time's interval with its SD against the SD the same waits would give if independent."""
    spec = MODELS[c["model"]]
    model = normalized_model(spec, out / "models")
    params = ("times", "admixture_fractions", "mu_log", "sigma_log", "tau", "Ne_raw")
    for name in names:
        leaves = c["datasets"][name]
        dest = out / name / "times"; dest.mkdir(parents=True, exist_ok=True)
        obs, edges, n_haploid = real.observations(c, leaves)
        rows = load(out, name)
        r = max(rows.values(), key=lambda r: r["elbo"] if r["elbo"] is not None else -np.inf)
        g = Graph.from_record(r["record"])
        stan = stan_data.stan_data(g, obs, spec, edges=edges, n_haploid=n_haploid, T_max=c["T_max"])
        seed = max((s for s in r["starts"] if "elbo" in s), key=lambda s: s["elbo"])["seed"]
        with tempfile.TemporaryDirectory() as tmp:
            pf = model.pathfinder(data=stan, inits=fitting.initial(stan, spec, seed), seed=seed, num_paths=1, draws=1000,
                                  num_single_draws=1000, psis_resample=False, calculate_lp=True,
                                  history_size=fitting.HISTORY_SIZE, output_dir=tmp, sig_figs=12, show_console=False)
            sv = pf.stan_variables()
            init = {k: np.asarray(sv[k]).mean(axis=0).tolist() for k in params if k in sv}
            pf_waits, pf_heights = np.asarray(sv["times"]), np.asarray(sv["cumulative_times"])
            fit = model.sample(data=stan, inits=init, seed=1, chains=4, parallel_chains=4, iter_warmup=warmup,
                               iter_sampling=samples, adapt_delta=0.95, output_dir=tmp, show_progress=False)
            waits, heights = fit.stan_variable("times"), fit.stan_variable("cumulative_times")
            table = fit.summary()
            keys = [k for k in table.index if k.startswith(("times[", "cumulative_times["))]
            diag = dict(max_rhat=float(table.loc[keys, "R_hat"].max()), min_ess=float(table.loc[keys, "ESS_bulk"].min()),
                        divergences=int(fit.method_variables()["divergent__"].sum()))
        events = g.listing()
        pred = [[events.index(q) for q in g.predecessors(e)] for e in events]

        def heights_of(w):                              # event heights from waits, as the model computes them
            h = np.zeros_like(w)
            for k in range(len(events)):
                h[:, k] = w[:, k] + (np.max(h[:, pred[k]], axis=1) if pred[k] else 0.0)
            return h
        assert np.allclose(heights_of(waits), heights, rtol=1e-6)
        rng = np.random.default_rng(1)
        shuffled = heights_of(np.column_stack([rng.permutation(waits[:, k]) for k in range(len(events))]))
        corr = np.corrcoef(waits.T)
        lo, hi = np.percentile(heights, [2.5, 97.5], axis=0)
        np.savez_compressed(dest / "draws.npz", waits=waits, heights=heights, pathfinder_waits=pf_waits,
                            pathfinder_heights=pf_heights, events=np.asarray(events))
        (dest / "times.json").write_text(json.dumps(dict(
            dataset=name, key=r["key"], events=events, predecessors=pred, diagnostics=diag,
            wait_mean=waits.mean(0).tolist(), wait_sd=waits.std(0).tolist(), wait_correlation=corr.tolist(),
            time_mean=heights.mean(0).tolist(), time_sd=heights.std(0).tolist(), time_lo=lo.tolist(),
            time_hi=hi.tolist(), time_sd_if_independent=shuffled.std(0).tolist(),
            pathfinder_time_sd=pf_heights.std(0).tolist(), pathfinder_wait_correlation=np.corrcoef(pf_waits.T).tolist()),
            indent=1))
        off = corr[np.triu_indices(len(events), 1)]
        print(f"{name}: `{r['key']}` NUTS {diag}; wait correlations {off.min():+.2f} to {off.max():+.2f}", flush=True)
        for k, e in enumerate(events):
            print(f"   {e:14s} wait {waits[:, k].mean():7.1f} ({waits[:, k].std():5.1f})   time {heights[:, k].mean():7.1f} "
                  f"[{lo[k]:.0f}, {hi[k]:.0f}]  SD {heights[:, k].std():5.1f}, if independent {shuffled[:, k].std():5.1f}, "
                  f"Pathfinder {pf_heights[:, k].std():5.1f}", flush=True)


def main():
    c = real.config()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["fit", "refine", "report", "figure", "greedy", "greedy-report", "fractions", "groups", "references", "power",
                                    "times"])
    p.add_argument("--datasets", nargs="+", default=list(c["datasets"]))
    p.add_argument("--out", type=Path, default=HERE / "runs" / "default")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--top", type=int, default=40)
    p.add_argument("--starts", type=int, default=12)
    p.add_argument("--model", default=c["model"], help="greedy: the model to fit (default: the config's)")
    p.add_argument("--max-admix", type=int, default=6, help="greedy: stop after this many admixtures")
    p.add_argument("--weights", choices=["scalar", "bin"], default="scalar",
                   help="power: one power for the IBD term, or one per length bin")
    p.add_argument("--start", choices=["tree", "best"], default="tree",
                   help="greedy: start from the best tree, or from the best graph of the enumeration")
    a = p.parse_args()
    {"fit": lambda: fit(c, a.out.resolve(), a.datasets, a.workers),
     "refine": lambda: refine(c, a.out.resolve(), a.datasets, a.workers, a.top, a.starts),
     "report": lambda: report(c, a.out.resolve(), a.datasets),
     "figure": lambda: figure(c, a.out.resolve(), a.datasets),
     "greedy-report": lambda: greedy_report(c, a.out.resolve(), a.datasets),
     "fractions": lambda: fractions(c, a.out.resolve(), a.datasets, a.workers),
     "groups": lambda: groups(c, a.out.resolve(), a.datasets),
     "power": lambda: power(c, a.out.resolve(), a.datasets, a.workers, a.top, a.starts, a.weights),
     "times": lambda: event_times(c, a.out.resolve(), a.datasets),
     "references": lambda: references(c, a.out.resolve(), a.datasets),
     "greedy": lambda: greedy(c, a.out.resolve(), a.datasets, a.workers, a.model, a.top, a.starts, a.max_admix, a.start)}[a.stage]()


if __name__ == "__main__":
    main()
