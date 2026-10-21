"""Shared methods for admixture-graph simulation studies (IBD + SNP, Stan).

Modules, in pipeline order:

  graph         Graph (a topology: events with a partial order) and History
                (a graph with true heights, sizes, fractions)
  graph_search  the moves between graphs, constrained spaces, enumeration
  simulate      History -> msprime (with per-branch exponential growth); one block
  ibd           true IBD (MRCA spans, C++) and hap-IBD calls, binned by length
  snp           per-block SNP covariance sums; per-SNP scaled W with jackknife SE
  blocks        block subsampling and aggregation into observed data
  stan_data     Stan data (topology block + observations) for the per-branch models
  models        Stan model registry; normalised copies for evidence comparison
  fitting       multi-start Pathfinder + importance sampling; NUTS
  diagnostics   fit summaries, residuals, residual tilt, true-size references
  parallel      worker supervisor for sliced, resumable stages
  utils         atomic JSON, hashing, run-manifest guard

No plotting lives here.  Import submodules directly, e.g.
`from methods.ibd import true_ibd`.
"""
