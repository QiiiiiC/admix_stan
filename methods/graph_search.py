"""The space of admixture graphs on fixed leaves, and the moves between graphs.

Moves (each changes only the topology; parameters are fitted per graph):

    re-merge   detach a branch from the merge consuming it, merge it with another
               branch: NNI, SPR and re-rooting of the tree part, and moving where an
               admixture source joins
    add        split a branch by a new admixture; its second source merges with a branch
    remove     detach one source of an admixture and fuse the other back
    relocate   remove then add as one move (only the end point is scored): moves an
               admixture to another population without passing through a graph with
               one admixture fewer

A `Space` constrains the graphs; the constraints are checked on every proposed graph,
so every move stays reversible.  `neighbours` gives the proposal: one move chosen
uniformly, q(g -> g') = multiplicity / total.  `enumerate_space` lists a whole space
by breadth-first search from one tree (small spaces only).

Counts on four leaves with at most one admixture: 15 trees + 138 graphs with no bubble
and no ghost; 15 + 318 with both allowed.  Three leaves, no bubble, ghosts allowed
(the three-leaf studies' space): 3 + 18.
"""
from __future__ import annotations

from dataclasses import dataclass

from .graph import ADMIX, MERGE, Graph


@dataclass(frozen=True)
class Space:
    max_admix: int = 1
    bubbles: bool = False         # an admixture whose two sources merge with each other next
    ghost: bool = False           # a source that joins only after every other lineage has merged
    targets: str = "any"          # "any" or "leaves": which branches may be admixed


def allowed(g, sp):
    """Constraints a graph must satisfy.  Always excluded: the root lineage admixed
    with itself (its two sources merging into the root)."""
    if g.n_admix() > sp.max_admix:
        return False
    con, root = g.consumer(), g.root()
    for kind, ins, outs in g.events.values():
        if kind != ADMIX:
            continue
        if sp.targets == "leaves" and ins[0] not in g.leaves:
            return False
        y, z = outs
        together = con.get(y) is not None and con.get(y) == con.get(z)
        if together and g.events[con[y]][2][0] == root:
            return False
        if together and not sp.bubbles:
            return False
        if not sp.ghost and any(s in con and g.events[con[s]][0] == MERGE and g.events[con[s]][2][0] == root
                                for s in outs):
            return False
    return True


def caterpillar(leaves):
    g = Graph(tuple(leaves))
    cur = leaves[0]
    for x in leaves[1:]:
        p = g.fresh("m")
        g.events[g.fresh("E")] = (MERGE, (cur, x), (p,))
        cur = p
    return g


def moves(g, sp):
    """Every move from g as (kind, args, new graph), before the space's constraints."""
    out, root, con = [], g.root(), g.consumer()
    for b in g.branches():
        if b not in con or g.events[con[b]][0] != MERGE:
            continue
        h = g.copy()
        c = h.detach(b)
        below = h.down(b)
        for t in h.branches():
            if t not in below and t != c:
                n = h.copy(); n.attach(b, t)
                out.append(("re-merge", (b, t), n))
    if g.n_admix() < sp.max_admix:
        for x in g.branches():
            if x == root or (sp.targets == "leaves" and x not in g.leaves):
                continue
            h = g.copy()
            _, z = h.split(x)
            below = h.down(z)
            for t in h.branches():
                if t not in below:
                    n = h.copy(); n.attach(z, t)
                    out.append(("add", (x, t), n))
    for a, (kind, ins, outs) in g.events.items():
        if kind != ADMIX:
            continue
        for drop in outs:
            if drop in con and g.events[con[drop]][0] == MERGE:
                keep = outs[1] if drop == outs[0] else outs[0]
                h = g.copy(); h.detach(drop); h.unsplit(a, keep)
                out.append(("remove", (a, drop), h))
    return out


def _add_space(sp, g):
    """The add moves from an intermediate graph are not limited by its own admixture count."""
    return Space(max_admix=g.n_admix() + 1, bubbles=sp.bubbles, ghost=sp.ghost, targets=sp.targets)


def neighbours(g, sp, relocate=False):
    """key -> [multiplicity, graph]: the graphs one valid move away."""
    here, out = g.key(), {}
    found = [n for _, _, n in moves(g, sp)]
    if relocate:
        found += [n2 for kind, _, n in moves(g, sp) if kind == "remove"
                  for kind2, _, n2 in moves(n, _add_space(sp, n)) if kind2 == "add"]
    for n in found:
        if not allowed(n, sp):
            continue
        k = n.key()
        if k != here:
            out.setdefault(k, [0, n])[0] += 1
    return out


def enumerate_space(sp, leaves, relocate=False):
    """Every graph reachable from one tree: key -> graph, and key -> neighbours."""
    start = caterpillar(list(leaves))
    seen, nbrs, frontier = {start.key(): start}, {}, [start]
    while frontier:
        nxt = []
        for g in frontier:
            nbrs[g.key()] = neighbours(g, sp, relocate)
            for k, (_, h) in nbrs[g.key()].items():
                if k not in seen:
                    seen[k] = h; nxt.append(h)
        frontier = nxt
    return seen, nbrs


def readable(g, leaves=None):
    """The same graph with readable names: merges named by the leaves below them,
    admixture sources <child>1 / <child>2, events named after their output (merges) or
    <child>_admix.  Keys are unchanged.  Leaves keep their order."""
    leaves = list(leaves or g.leaves)
    out = Graph(tuple(leaves))
    name = {x: x for x in leaves}
    for e in g.listing():
        kind, ins, outs = g.events[e]
        if kind == MERGE:
            below = "".join(x for x in leaves if x in g.down(outs[0]))
            p = below if below not in out.branches() else f"{below}_{len(out.events)}"
            if outs[0] == g.root():
                p = "root"
            out.merge(name[ins[0]], name[ins[1]], p)
            name[outs[0]] = p
        else:
            base = name[ins[0]]
            s1, s2 = f"{base}1", f"{base}2"
            while s1 in out.branches() or s2 in out.branches():
                base += "_"; s1, s2 = f"{base}1", f"{base}2"
            out.admix(name[ins[0]], s1, s2)
            name[outs[0]], name[outs[1]] = s1, s2
    return out
