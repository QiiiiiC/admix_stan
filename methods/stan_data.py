"""Stan data dictionaries for the IBD-only, SNP-only and mixed per-branch models.

Every model takes the same topology block (`topology_data`): the graph as a partial
order of events, with no event order asserted.  Indexing follows methods/graph.py:
event k is `graph.listing()[k]`, branch a is `graph.branches()[a]`, admixture i is
`graph.admixtures()[i]`.  Each model adds its own observations (`ibd_data`,
`snp_data`); the Nsmooth models also need the flow the log-Ne walk runs along.
"""
from __future__ import annotations

import numpy as np

from .graph import MERGE


def topology_data(graph):
    """Topology block shared by every model.

    event_admix   admixture index of each event (0 = merge)
    event_nodes   merge: child, child, parent; admixture: child, source (f), source (1 - f)
    n_pred, pred  the events each event must come after (those creating its inputs)
    n_open, open  the other branches that exist when the event is processed
    start_event   event creating each branch (0 = leaf); end_event: consuming it (0 = root)
    ne_parent     branch each branch flows into (0 = root or admixed branch)
    ne_admix_idx  admixture index of an admixed branch (0 otherwise)
    """
    g = graph.validate()
    order = g.listing()
    names = g.branches()
    idx = {b: i + 1 for i, b in enumerate(names)}
    eidx = {e: k + 1 for k, e in enumerate(order)}
    admixtures = g.admixtures()
    n = len(names)
    start, end = [0] * n, [0] * n
    event_admix, event_nodes, n_pred, pred, n_open, open_ = [], [], [], [], [], []
    parent, admixed = [0] * n, [0] * n
    live = set(g.leaves)
    for e in order:
        kind, ins, outs = g.events[e]
        before = [eidx[p] for p in g.predecessors(e)]
        n_pred.append(len(before)); pred.append(before + [0] * (2 - len(before)))
        others = sorted(idx[x] for x in live - set(ins))
        n_open.append(len(others)); open_.append(others + [0] * (n - len(others)))
        if kind == MERGE:
            event_admix.append(0); event_nodes.append([idx[ins[0]], idx[ins[1]], idx[outs[0]]])
            for x in ins:
                parent[idx[x] - 1] = idx[outs[0]]
        else:
            event_admix.append(admixtures.index(e) + 1)
            event_nodes.append([idx[ins[0]], idx[outs[0]], idx[outs[1]]])
            admixed[idx[ins[0]] - 1] = admixtures.index(e) + 1
        for x in ins:
            end[idx[x] - 1] = eidx[e]
        for x in outs:
            start[idx[x] - 1] = eidx[e]
        live = (live - set(ins)) | set(outs)
    return dict(n_leaves=len(g.leaves), n_nodes=n, n_events=len(order), n_admixture=len(admixtures),
                event_admix=event_admix, event_nodes=event_nodes, n_pred=n_pred, pred=pred, n_open=n_open,
                open=open_, admix_event=[eidx[e] for e in admixtures], start_event=start, end_event=end,
                root=idx[g.root()], ne_parent=parent, ne_admix_idx=admixed)


def ibd_data(edges, obs, n_haploid, T_max):
    """IBD observations.  obs is `blocks.aggregate` output (needs ibd_count and cm).
    obs["ibd_power"] (a number or one per bin; default 1) is used by the *_power models only."""
    edges = np.asarray(edges, float)
    power = np.broadcast_to(np.asarray(obs.get("ibd_power", 1.0), float), (len(edges) - 1,))
    return dict(n_bins=len(edges) - 1, bin_length=[[lo, hi] for lo, hi in zip(edges[:-1], edges[1:])],
                T_max=T_max, cm=obs["cm"], n_samples=[int(n) for n in n_haploid],
                ibd_count=np.asarray(obs["ibd_count"], dtype=int).tolist(), ibd_power=power.tolist())


def snp_data(obs):
    return dict(w_hat=np.asarray(obs["w_hat"]).tolist(), w_cov=np.asarray(obs["w_cov"]).tolist(),
                w_blocks=int(obs["w_blocks"]))


def stan_data(graph, obs, spec, edges=None, n_haploid=None, T_max=1e5):
    """Complete data for model `spec` (a `models.ModelSpec`) fitted on `graph`: exactly
    the variables its `data {}` block declares, no more."""
    data = topology_data(graph)
    if spec.data in ("ibd", "mixed"):
        data.update(ibd_data(edges, obs, n_haploid, T_max))
    if spec.data in ("snp", "mixed"):
        data.update(snp_data(obs))
    names = spec.data_names
    missing = names - set(data)
    if missing:
        raise ValueError(f"{spec.file} needs data this builder does not provide: {sorted(missing)}")
    return {k: v for k, v in data.items() if k in names}
