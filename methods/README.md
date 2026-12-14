# methods

Shared, plotting-free machinery for admixture-graph simulation studies that fit IBD
segments and SNP allele-frequency covariance with Stan.  Every study under
`simulation_study/`, and `topology_selection/`, imports it.

```python
import sys; sys.path.insert(0, "<repo root>")
from methods import graph, ibd, snp, blocks, models, fitting, stan_data, simulate
```

Requires `genetics_env` (msprime, tskit, cmdstanpy + CmdStan, arviz, scipy; pandas and
scikit-learn for `evidence`), a C++ compiler (for `mrca_scan.cpp`), and Java + hap-IBD
for called IBD.

## The graph

A graph is a **topology**: a set of events, each consuming branches and creating
branches, going back in time.

```python
g = graph.Graph(["a", "b", "c", "d"])
g.admix("b", "b1", "b2")          # event "b_admix": b splits into sources b1 (f) and b2 (1 - f)
g.merge("a", "b1", "ab")          # event "ab"
g.merge("b2", "c", "cb")
g.merge("cb", "d", "cbd")
g.merge("ab", "cbd", "root")
```

An event must come after the events that create its inputs; that partial order is all
the graph says about time.  Unrelated events (here `ab` and `cb`) are never put in an
order, so one graph is one model whatever their relative times.  `g.key()` identifies a
graph independently of branch names, the order events were written in, and which
admixture source is called first.

A `graph.History` adds the true parameters a simulation needs: event heights, haploid
sizes per branch (constant, or `(young, old)` for exponential growth) and admixture
fractions.

## Pipeline

| Step | Module | Main entry points |
|---|---|---|
| Describe a graph | `graph` | `Graph` (`merge`, `admix`, `listing`, `branches`, `admixtures`, `predecessors`, `root`, `key`, `record` / `from_record`); `History` (`interval`, `event_heights`, `waits`, `fraction_list`) |
| Search graphs | `graph_search` | `Space` (max admixtures, bubbles, ghost sources, which branches may be admixed), `neighbours` (re-merge, add, remove, optional relocate), `enumerate_space`, `readable` |
| Simulate | `simulate` | `to_msprime(history)` with exponential growth, `simulate_block`, `block_seed`, `size_at` |
| IBD | `ibd` | `true_ibd` (segments from the genealogies, C++ `mrca_scan.cpp`), `hapibd`, `bin_edges`, `pair_counts` |
| SNP | `snp` | `snp_summaries` (per 5 cM sub-block sums), `snp_covariance` (Ŵ, its jackknife SE and the covariance of its entries i < j), `off_diagonal`, `is_current` |
| Observed data | `blocks` | `selections` (blocks without replacement), `load_blocks`, `aggregate` |
| Stan data | `stan_data` | `stan_data(graph, obs, spec, edges, n_haploid, T_max)`; `topology_data` |
| Models | `models` | `MODELS` registry, `normalized_model(spec, folder)` |
| Fit | `fitting` | `pathfinder` (multi-start, pooled importance weights), `nuts`, `initial`, `parameter_summary` |
| Evidence | `evidence` | `log_evidence` (bridge sampling from NUTS draws) |
| Check a fit | `diagnostics` | `fit_summary`, `residual_tilt`, `trajectory_reference`, `true_parameters` |
| Run at scale | `parallel` | `Supervisor` over `--block-slice` / `--candidate-slice` workers, `in_slice` |
| Housekeeping | `utils` | `save_json` (atomic), `open_run` (run-manifest guard), `file_hashes`, `quiet` |

## Models (`stan/`)

Every model is the per-branch likelihood in `stan/branch.stanfunctions`, which each model
file includes; `stan/README.md` explains the data structure and the likelihood.

| Registry name | Data | Branch sizes |
|---|---|---|
| `ibd_Nfixed_poisson`, `snp_Nfixed`, `mixed_Nfixed_poisson` | IBD / SNP / both | one `effective_N`, gamma(4, 4/15000) |
| `ibd_Nvarying_poisson`, `snp_Nvarying`, `mixed_Nvarying_poisson` | IBD / SNP / both | independent log-normal per branch around (`mu_log`, `sigma_log`) |
| `ibd_Nsmooth_poisson`, `snp_Nsmooth`, `mixed_Nsmooth_poisson` | IBD / SNP / both | log-Ne random walk along the flow (`tau`) |
| `mixed_Nsmooth_poisson_separate` | both | separate random walks for the IBD and SNP terms |
| `mixed_Nsmooth_poisson_power` | both | as `mixed_Nsmooth_poisson`, each IBD length bin's log-likelihood times `obs["ibd_power"]` |

- **IBD**: Poisson counts of segments per length bin and leaf pair; mean = expected
  segments per pair per cM × genome cM × haplotype pairs.
- **SNP**: the entries i < j of Ŵ (the diagonal is implied by them) around the model's
  double-centred drift covariance, under a multivariate t: the likelihood with the true
  covariance integrated out given its jackknife estimate from `w_blocks` blocks (Sellentin &
  Heavens 2016; `notes/snp_likelihood.pdf`).
  Mixed models add the two log-likelihoods as if independent (a composite likelihood).
- **Priors** shared by all: each event's wait after its latest predecessor ~
  Exponential(0.01), at least 1 generation; admixture fractions ~ Beta(1, 1).

`normalized_model` compiles a copy whose `lp__` keeps every constant: `~` statements
become explicit `*_lpdf`, and the truncation constants of `times >= 1` and of half-Normal
scales are added.  Posteriors are unchanged; this is what makes ELBO and logZ comparable
between graphs with different numbers of events.  A model's source is read through
`ModelSpec.source`, which expands the `#include`.

## SNP covariance

Ŵ (`snp.snp_covariance`) is the mean over SNPs of each SNP's centred frequencies'
outer product divided by its own heterozygosity `fbar (1 - fbar)`, minus
`C diag(1/n) C` for sampling noise.  Its uncertainty is a delete-one-block jackknife over
5 cM blocks: per-entry SEs for residuals, and the covariance of the L(L − 1)/2 entries
i < j for the likelihood, which needs more blocks than entries.  `snp_standard_errors/`
compares the SE with TreeMix's block SE against the true sampling SD (4–8% below the
truth; blocks of a few hundred SNPs underestimate it by 10–30%).  Cached block summaries
record the definition they were computed with; `load_blocks` refuses stale ones and each
study's simulate stage recomputes them.

## Conventions

- Sizes are **haploid** everywhere (`History`, Stan, `simulate`); msprime receives
  haploid / 2.
- Stan indexing: event k is `graph.listing()[k]` (its height is `cumulative_times[k]`);
  branch a is `graph.branches()[a]` (leaves, then each event's outputs in listing
  order); `admixture_fractions[i]` is the fraction from the FIRST source of the i-th
  admixture in listing order.  `listing()` keeps the order events were written in when
  that respects the partial order.
- Events are named after the branch they create (merges) or `<child>_admix`
  (admixtures) unless a name is given.
- IBD arrays are `[bin, i, j]`, symmetric, populations in the order passed; exposure is
  haplotype pairs (`n(n-1)/2` within, `n_i n_j` between).
- `blocks.aggregate` output (`ibd_count`, `ibd_hat`, `ibd_se`, `w_hat`, `w_se`, `w_cov`, `w_blocks`, `cm`)
  serves every model; a subsample needs at least two blocks.
- Pathfinder evidence: rank by ELBO; logZ, ESS and Pareto k are recorded but k > 1 is
  common, in which case logZ is one draw's weight.
- Pathfinder posteriors: L-BFGS memory `fitting.HISTORY_SIZE` = 30, and equal weights on the
  draws unless the pooled Pareto k ≤ 0.7 (collapsed importance weights give intervals that
  cover the truth about half the time; `posterior_calibration/`).
