"""Reading fitted graphs: one drawing, and the comparisons between graphs.

Drawing (`draw`).  Every graph is drawn on its *backbone*, the tree left when each admixture
keeps only its larger source.  The backbone is solid and rectangular, with the leaves in an
order shared by all panels of a figure; every other lineage is a dashed straight line from
its admixture (a diamond) to the lineage it joins, labelled with its share.  Panels whose
graphs are the same once the fourth population of the dataset is renamed (`same graph`)
share the backbone and the order of the events, so they differ only in their numbers.

Comparisons.
  `canonical`   names for the branches and events of a graph that depend only on its
                topology, so the parameters of two fits of the same graph can be matched
  `reduced`     the graph without the sources whose share is below a threshold
  `flat_key`    a key in which successive admixtures of one lineage are one admixture with
                several sources: the order in which three sources are mixed is not part of it
  `ancestry`    the shares of a leaf by the lineage each of its sources first merges with
"""
from __future__ import annotations

import itertools
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from methods.graph import ADMIX, MERGE, Graph

INK, MUTED, ACCENT = "#1a1a1a", "#6a6a6a", "#c2185b"
MINOR = 0.05          # a source with a smaller share is drawn thin and grey, and dropped by `reduced`
TARGET = "X"          # the name of a dataset's fourth population when datasets are compared


# ---------------------------------------------------------------------------
# identity
def renamed(g, old, new):
    """The same graph with leaf `old` called `new`."""
    swap = lambda bs: tuple(new if b == old else b for b in bs)
    out = Graph(swap(g.leaves))
    out.events = {e: (kind, swap(ins), swap(outs)) for e, (kind, ins, outs) in g.events.items()}
    return out


def canonical(g):
    """(key, branch -> label, event -> label) for the side assignment that gives `Graph.key`.
    A merge is labelled by its output, an admixture by `<its input>*`."""
    admixes = sorted(e for e, (kind, _, _) in g.events.items() if kind == ADMIX)
    cre, root, best = g.creator(), g.root(), None
    for flips in itertools.product((0, 1), repeat=len(admixes)):
        flip, memo = dict(zip(admixes, flips)), {}

        def label(b):
            if b not in memo:
                if b not in cre:
                    memo[b] = b
                else:
                    kind, ins, outs = g.events[cre[b]]
                    memo[b] = ("(" + ",".join(sorted(label(x) for x in ins)) + ")" if kind == MERGE
                               else f"[{label(ins[0])}]{(outs.index(b) + flip[cre[b]]) % 2 + 1}")
            return memo[b]
        s = label(root)
        if best is None or s < best[0]:
            best = (s, {b: label(b) for b in g.branches()})
    key, branch = best
    event = {e: branch[outs[0]] if kind == MERGE else branch[ins[0]] + "*" for e, (kind, ins, outs) in g.events.items()}
    return key, branch, event


def source_shares(r, fractions=None):
    """branch -> share, for every admixture source of the fitted graph `r`."""
    g = Graph.from_record(r["record"])
    f = np.atleast_1d(r["mean"].get("admixture_fractions", []) if fractions is None else fractions)
    out = {}
    for e, x in zip(r["admixtures"], f):
        s1, s2 = g.events[e][2]
        out[s1], out[s2] = x, 1 - x
    return out


def _drop(h, b):
    """Remove the lineage b and everything that exists only to feed it."""
    e = h.consumer()[b]
    kind, _, outs = h.events[e]
    if kind == MERGE:
        h.detach(b)
    else:
        del h.events[e]
        for o in outs:
            _drop(h, o)


def reduced(r, minor=MINOR):
    """The graph of the fit `r` without the sources whose share is below `minor`; an
    admixture whose two sources then merge with each other is removed as well."""
    g = Graph.from_record(r["record"])
    share = source_shares(r)
    h = g.copy()
    for e in r["admixtures"]:
        if e not in h.events:
            continue
        s1, s2 = h.events[e][2]
        small, keep = (s1, s2) if share[s1] < share[s2] else (s2, s1)
        if share[small] < minor:
            _drop(h, small)
            h.unsplit(e, keep)
    while True:
        con = h.consumer()
        bubble = [(e, con[outs[0]]) for e, (kind, _, outs) in h.events.items()
                  if kind == ADMIX and con.get(outs[0]) is not None and con.get(outs[0]) == con.get(outs[1])]
        if not bubble:
            return h.validate()
        a, m = bubble[0]
        x, p = h.events[a][1][0], h.events[m][2][0]
        del h.events[a], h.events[m]
        h._replace_input(p, x)


def flat_key(g):
    """`Graph.key` with every run of admixtures on one lineage (a source that is itself
    admixed) read as one admixture with several exchangeable sources."""
    cre, con = g.creator(), g.consumer()
    is_source = lambda b: b in cre and g.events[cre[b]][0] == ADMIX

    def base(b):
        x = g.events[cre[b]][1][0]
        return base(x) if is_source(x) else x
    final = {}
    for b in g.branches():
        if is_source(b) and not (b in con and g.events[con[b]][0] == ADMIX):
            final.setdefault(base(b), []).append(b)
    bases, best = sorted(final), None
    for perms in itertools.product(*[itertools.permutations(range(len(final[x]))) for x in bases]):
        index = {t: p[i] + 1 for x, p in zip(bases, perms) for i, t in enumerate(final[x])}
        memo = {}

        def label(b):
            if b not in memo:
                if b not in cre:
                    memo[b] = b
                elif is_source(b):
                    memo[b] = f"[{label(base(b))}]{index[b]}"
                else:
                    memo[b] = "(" + ",".join(sorted(label(x) for x in g.events[cre[b]][1])) + ")"
            return memo[b]
        s = label(g.root())
        best = s if best is None or s < best else best
    return best


def ancestry(r, leaf, fractions=None):
    """{sister: share} for `leaf`: follow its lineage back through its admixtures; each path
    ends where it first merges, and is named by the leaves of the lineage it merges with.
    `fractions` may be an array of draws (draws x admixtures); the shares are then arrays."""
    g = Graph.from_record(r["record"])
    f = np.asarray(r["mean"].get("admixture_fractions", []) if fractions is None else fractions, float)
    f = dict(zip(r["admixtures"], np.moveaxis(np.atleast_1d(f), -1, 0)))
    con, out = g.consumer(), {}

    def follow(b, w):
        kind, ins, outs = g.events[con[b]]
        if kind == ADMIX:
            follow(outs[0], w * f[con[b]]); follow(outs[1], w * (1 - f[con[b]]))
        else:
            mate = "+".join(g.leaves_below(ins[1] if ins[0] == b else ins[0]))
            out[mate] = out.get(mate, 0.0) + w
    follow(leaf, 1.0)
    return out


def sisters(r, leaf):
    """[(share, {population: part})], largest share first: `leaf` followed back through its
    admixtures.  Each path ends where it first merges; `share` is the part of `leaf` on that
    path, and {population: part} the part of every population that descends from the lineage
    it merges with."""
    g = Graph.from_record(r["record"])
    f = dict(zip(r["admixtures"], np.atleast_1d(r["mean"].get("admixture_fractions", []))))
    con = g.consumer()

    def carried(pop):                                        # branch -> part of pop that descends from it
        part = {}

        def up(b, w):
            part[b] = part.get(b, 0.0) + w
            if b in con:
                e = con[b]
                kind, _, outs = g.events[e]
                if kind == ADMIX:
                    up(outs[0], w * f[e]); up(outs[1], w * (1 - f[e]))
                else:
                    up(outs[0], w)
        up(pop, 1.0)
        return part
    part, out = {pop: carried(pop) for pop in g.leaves}, []

    def follow(b, w):
        e = con[b]
        kind, ins, outs = g.events[e]
        if kind == ADMIX:
            follow(outs[0], w * f[e]); follow(outs[1], w * (1 - f[e]))
        else:
            mate = ins[1] if ins[0] == b else ins[0]
            out.append((w, {pop: part[pop][mate] for pop in g.leaves if mate in part[pop]}))
    follow(leaf, 1.0)
    return sorted(out, key=lambda t: -t[0])


# ---------------------------------------------------------------------------
# layout
def _crossings(segs):
    """Number of pairs of segments that cross, or that touch away from a common end: an end
    of one inside the other, or the same segment twice (a lineage drawn on top of another)."""
    def side(p, q, r):
        v = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        return 0.0 if abs(v) < 1e-9 else np.sign(v)

    def inside(p, q, r):
        d = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2
        u = ((r[0] - p[0]) * (q[0] - p[0]) + (r[1] - p[1]) * (q[1] - p[1])) / d
        return side(p, q, r) == 0 and 1e-9 < u < 1 - 1e-9
    n = 0
    for a in range(len(segs)):
        for b in range(a + 1, len(segs)):
            (p, q), (r, t) = segs[a], segs[b]
            if side(p, q, r) * side(p, q, t) < 0 and side(r, t, p) * side(r, t, q) < 0:
                n += 1
            elif inside(p, q, r) or inside(p, q, t) or inside(r, t, p) or inside(r, t, q) or {p, q} == {r, t}:
                n += 1
    return n


def layout(g, major, height, order):
    """Positions on the backbone.  `major`: admixture -> the source that continues its
    lineage; `height`: event -> y; `order`: the leaves from left to right.
    Returns (solid branches, branch -> x of a solid branch, event -> (x, y), cost), the cost being
    (crossings of the backbone with itself, all crossings, horizontal length)."""
    cre, con, root = g.creator(), g.consumer(), g.root()
    solid, bx = {}, {}

    def is_solid(b):
        if b not in solid:
            if b not in cre:
                solid[b] = True
            else:
                kind, ins, _ = g.events[cre[b]]
                solid[b] = any(is_solid(i) for i in ins) if kind == MERGE else (b == major[cre[b]] and is_solid(ins[0]))
        return solid[b]

    def x_of(b):
        if b not in bx:
            if b not in cre:
                bx[b] = float(order.index(b))
            else:
                kind, ins, _ = g.events[cre[b]]
                bx[b] = float(np.mean([x_of(i) for i in ins if is_solid(i)])) if kind == MERGE else x_of(ins[0])
        return bx[b]
    node = {}
    for e, (kind, ins, outs) in g.events.items():
        b = outs[0] if kind == MERGE else ins[0]
        if is_solid(b):
            node[e] = x_of(b)
    loose = [e for e in g.events if e not in node]           # events of lineages off the backbone
    for _ in range(4 * len(loose)):
        for e in loose:
            kind, ins, outs = g.events[e]
            if kind == ADMIX:                                # between the lineages its two sources join
                xs = [node[con[o]] for o in outs if con[o] in node]
                if not xs and cre[ins[0]] in node:
                    xs = [node[cre[ins[0]]]]
            else:                                            # above the events its two inputs come from
                xs = [node[cre[i]] for i in ins if cre[i] in node]
            if xs:
                node[e] = float(np.mean(xs))
    node = {e: (node[e], height[e]) for e in g.events}
    segs, backbone = [], []
    for b in g.branches():
        if b == root:
            continue
        end = node[con[b]]
        if is_solid(b):
            new = [((x_of(b), 0.0 if b not in cre else height[cre[b]]), (x_of(b), end[1])), ((x_of(b), end[1]), end)]
            backbone += [s for s in new if s[0] != s[1]]
        else:
            segs.append((node[cre[b]], end))
    segs = backbone + [s for s in segs if s[0] != s[1]]
    cost = (_crossings(backbone), _crossings(segs), sum(abs(a[0] - b[0]) for a, b in segs))
    return {b for b in g.branches() if is_solid(b)}, bx, node, cost


def plan(rows, leaves_of):
    """How to draw the fitted graphs `rows` (name -> fit) as the panels of one figure.
    Graphs that are the same once the last leaf of each dataset is called X share their
    backbone (the larger source by mean share) and the order of their events (by mean rank
    of the estimated times).  One leaf order serves every panel (no backbone crossing itself, then fewest
    crossings in total, then least horizontal length), except a panel whose backbone would cross
    itself in that order: it takes the nearest order in which it does not.  Returns name -> dict(major, height, order, group)."""
    info, groups = {}, {}
    for name, r in rows.items():
        g = Graph.from_record(r["record"])
        key, branch, event = canonical(renamed(g, leaves_of[name][-1], TARGET))
        swap = lambda b, name=name: TARGET if b == leaves_of[name][-1] else b
        time = dict(zip(r["events"], r["mean"]["cumulative_times"]))
        rank = {e: k for k, e in enumerate(sorted(time, key=time.get))}
        info[name] = dict(g=g, share={branch[swap(b)]: s for b, s in source_shares(r).items()},
                          rank={event[e]: rank[e] for e in g.events}, branch={b: branch[swap(b)] for b in g.branches()},
                          event=event)
        groups.setdefault(key, []).append(name)
    for members in groups.values():
        share = {b: np.mean([info[n]["share"][b] for n in members]) for b in info[members[0]]["share"]}
        rank = {e: np.mean([info[n]["rank"][e] for n in members]) for e in info[members[0]]["rank"]}
        level = {e: k + 1.0 for k, e in enumerate(sorted(rank, key=lambda e: (rank[e], e)))}
        for n in members:
            g, i = info[n]["g"], info[n]
            i["major"] = {e: max(outs, key=lambda o: (share[i["branch"][o]], i["branch"][o]))
                          for e, (kind, _, outs) in g.events.items() if kind == ADMIX}
            i["height"] = {e: level[i["event"][e]] for e in g.events}
            i["group"] = members
    perms = [p for p in itertools.permutations(range(4)) if p[0] < p[-1]]      # a mirror image is the same drawing
    cost = {(n, p): layout(i["g"], i["major"], i["height"], [leaves_of[n][k] for k in p])[3]
            for n, i in info.items() for p in perms}
    shared = min(perms, key=lambda p: tuple(sum(cost[n, p][k] for n in info) for k in range(3)))
    out = {}
    for n, i in info.items():
        own = shared                 # a panel leaves the shared order only if its backbone would cross itself
        if cost[n, shared][0] > 0:
            own = min(perms, key=lambda p: (cost[n, p][0], sum(a != b for a, b in zip(p, shared)), cost[n, p][1:]))
        out[n] = dict(major=i["major"], height=i["height"], order=[leaves_of[n][k] for k in own], group=i["group"],
                      shared_order=own == shared)
    return out


def draw(r, ax, how, fs=1.0):
    """One fitted graph on its backbone (`how` from `plan`).  Solid: the backbone, each merge
    with its time.  Diamond: an admixture with its time.  Dashed: a lineage off the backbone,
    with its share of the lineage it enters; thin and grey below `MINOR`.  A backbone source
    is not labelled: its share is the complement of the dashed one's."""
    g = Graph.from_record(r["record"])
    time = dict(zip(r["events"], r["mean"]["cumulative_times"]))
    share = source_shares(r)
    solid, bx, node, _ = layout(g, how["major"], how["height"], how["order"])
    cre, con, root = g.creator(), g.consumer(), g.root()
    box = dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85)
    for b in g.branches():
        if b == root:
            x, y = node[cre[b]]
            ax.plot([x, x], [y, y + 0.7], color=INK, lw=2.2, solid_capstyle="round", zorder=1)
            continue
        x1, y1 = node[con[b]]
        if b in solid:
            x0, y0 = bx[b], 0.0 if b not in cre else how["height"][cre[b]]
            ax.plot([x0, x0, x1], [y0, y1, y1], color=INK, lw=2.2, solid_capstyle="round", solid_joinstyle="round", zorder=1)
        else:
            x0, y0 = node[cre[b]]
            small = b in share and share[b] < MINOR
            ax.plot([x0, x1], [y0, y1], color="#9a9a9a" if small else ACCENT, lw=1.1 if small else 2.0,
                    ls=(0, (3, 2)), zorder=2)
            if b in share:
                u = 0.42
                ax.text(x0 + u * (x1 - x0), y0 + u * (y1 - y0), f"{100 * share[b]:.0f}%" if share[b] >= 0.005 else "<1%",
                        ha="center", va="center", fontsize=9 * fs, color=MUTED if small else INK, bbox=box, zorder=4)
    for e, (x, y) in node.items():
        kind, ins, outs = g.events[e]
        if kind == ADMIX:
            ax.plot(x, y, marker="D", ms=8, color=ACCENT, mec="white", mew=1.3, zorder=5)
            ax.annotate(f"{time[e]:.0f} gen", (x, y), xytext=(8, -9), textcoords="offset points", fontsize=8 * fs,
                        color=ACCENT, zorder=6)
        elif outs[0] in solid and all(i in solid for i in ins):
            ax.plot(x, y, marker="o", ms=4.5, color=INK, zorder=3)
            ax.annotate(f"{time[e]:.0f}", (x, y), xytext=(5, 4), textcoords="offset points", fontsize=8 * fs,
                        color=MUTED, zorder=6)
        else:
            ax.plot(x, y, marker="o", ms=3.5, color=INK if outs[0] in solid else ACCENT, zorder=3)
            ax.annotate(f"{time[e]:.0f}", (x, y), xytext=(5, 4), textcoords="offset points", fontsize=7 * fs,
                        color=MUTED, zorder=6)
    for b in g.leaves:
        ax.text(bx[b], -0.35, b, ha="center", va="top", fontsize=11 * fs, color=INK,
                fontweight="bold" if g.events[con[b]][0] == ADMIX else "normal")
    ax.set_xlim(-0.6, len(g.leaves) - 0.4); ax.set_ylim(-1.1, max(y for _, y in node.values()) + 0.9)
    ax.axis("off")
