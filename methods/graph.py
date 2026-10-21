"""Admixture graphs as topologies (partial orders of events), and true histories.

A `Graph` is a set of events.  Each event consumes branches and creates branches,
going back in time:

    merge  (x, y) -> (p,)          two lineages join into one ancestor
    admix  (x,) -> (s1, s2)        one lineage splits into two sources; the
                                   admixture fraction is the share from s1

Leaves have no creator; the root is the one branch with no consumer.  An event must
come after the events that create its inputs; that partial order is all the graph
says about time.  Events that are not ordered by it are never put in an order: one
graph is one model, whatever the relative times of its unrelated events.

Conventions the Stan models and studies rely on:
  * Sizes are HAPLOID everywhere (Stan, `History`, `simulate`); msprime gets
    haploid / 2.
  * `listing()` orders the events: insertion order when that respects the partial
    order (graphs built by hand), otherwise a topological sort.  Stan event k is
    `listing()[k]`; its height is `cumulative_times[k]`.
  * Stan branch a is `branches()[a]`: the leaves, then the outputs of each event in
    listing order (an admixture's sources in the order given).
  * Stan admixture_fractions[i] is the fraction from the FIRST source of the i-th
    admixture in listing order.

`History` adds the true heights, sizes and fractions that a simulation needs.  The
moves between graphs live in `graph_search`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import itertools

import numpy as np

MERGE, ADMIX = "merge", "admix"


@dataclass
class Graph:
    leaves: tuple
    events: dict = field(default_factory=dict)     # event id -> (kind, inputs, outputs)
    counter: int = 0                               # for fresh names (searches)

    def __post_init__(self):
        self.leaves = tuple(self.leaves)

    def copy(self):
        return Graph(self.leaves, dict(self.events), self.counter)

    def fresh(self, prefix):
        names = set(self.branches()) | set(self.events)
        while True:
            self.counter += 1
            if f"{prefix}{self.counter}" not in names:
                return f"{prefix}{self.counter}"

    # ---- building by hand ---------------------------------------------------
    def _open(self, branch):
        if branch not in self.branches():
            raise ValueError(f"branch {branch!r} does not exist")
        if branch in self.consumer():
            raise ValueError(f"branch {branch!r} is already consumed")

    def _new(self, *names):
        taken = set(self.branches())
        for n in names:
            if n in taken or names.count(n) > 1:
                raise ValueError(f"branch name {n!r} is already used")

    def merge(self, x, y, parent, name=None):
        """x and y join into `parent`.  The event is named after the parent by default."""
        self._open(x); self._open(y); self._new(parent)
        if x == y:
            raise ValueError("a branch cannot merge with itself")
        name = name or parent
        if name in self.events:
            raise ValueError(f"event name {name!r} is already used")
        self.events[name] = (MERGE, (x, y), (parent,))
        return name

    def admix(self, child, source_1, source_2, name=None):
        """child splits into source_1 (fraction f) and source_2 (1 - f).  The event is
        named `<child>_admix` by default."""
        self._open(child); self._new(source_1, source_2)
        name = name or f"{child}_admix"
        if name in self.events:
            raise ValueError(f"event name {name!r} is already used")
        self.events[name] = (ADMIX, (child,), (source_1, source_2))
        return name

    # ---- structure ----------------------------------------------------------
    def creator(self):
        return {b: e for e, (_, _, outs) in self.events.items() for b in outs}

    def consumer(self):
        return {b: e for e, (_, ins, _) in self.events.items() for b in ins}

    def listing(self):
        """Events in an order that respects "must come after": insertion order where it
        does, so a graph built by hand keeps the order it was written in."""
        cre, done, order, pending = self.creator(), set(), [], list(self.events)
        while pending:
            for e in pending:
                if all(b not in cre or cre[b] in done for b in self.events[e][1]):
                    break
            else:
                raise ValueError("the graph has a cycle")
            pending.remove(e); done.add(e); order.append(e)
        return order

    def branches(self):
        """Leaves, then the outputs of each event in listing order (Stan's branch index)."""
        out = list(self.leaves)
        for e in (self.listing() if self.events else []):
            out += list(self.events[e][2])
        return out

    def root(self):
        con = self.consumer()
        roots = [b for b in self.branches() if b not in con]
        if len(roots) != 1:
            raise ValueError(f"the graph ends in {len(roots)} branches ({roots}), not one root")
        return roots[0]

    def admixtures(self):
        """Admixture events in listing order (Stan's admixture index)."""
        return [e for e in self.listing() if self.events[e][0] == ADMIX]

    def n_admix(self):
        return sum(kind == ADMIX for kind, _, _ in self.events.values())

    def predecessors(self, e):
        """The events that create e's inputs: e must come after them."""
        cre = self.creator()
        return sorted({cre[b] for b in self.events[e][1] if b in cre}, key=self.listing().index)

    def down(self, b):
        """b and every branch that flows into it (its subnetwork towards the present)."""
        cre, out, todo = self.creator(), set(), [b]
        while todo:
            x = todo.pop()
            if x not in out:
                out.add(x)
                if x in cre:
                    todo.extend(self.events[cre[x]][1])
        return out

    def leaves_below(self, b):
        return [x for x in self.leaves if x in self.down(b)]

    def validate(self):
        """One root, no cycle, every branch consumed at most once, leaves never created."""
        cre = self.creator()
        if set(cre) & set(self.leaves):
            raise ValueError("a leaf is created by an event")
        consumed = [b for _, ins, _ in self.events.values() for b in ins]
        if len(consumed) != len(set(consumed)):
            raise ValueError("a branch is consumed twice")
        self.listing()
        self.root()
        return self

    # ---- primitive operations (graph search) ----------------------------------
    def _replace_input(self, old, new):
        e = self.consumer().get(old)
        if e is not None:
            kind, ins, outs = self.events[e]
            self.events[e] = (kind, tuple(new if b == old else b for b in ins), outs)

    def detach(self, b):
        """b is consumed by merge(b, c) -> p: remove that merge; c takes p's place.  Returns c."""
        e = self.consumer()[b]
        kind, ins, (p,) = self.events[e]
        assert kind == MERGE
        c = ins[1] if ins[0] == b else ins[0]
        del self.events[e]
        self._replace_input(p, c)
        return c

    def attach(self, b, t):
        """New merge(b, t) -> t'; t' takes over t's consumer (t' is the new root if t was)."""
        t2 = self.fresh("m")
        self._replace_input(t, t2)
        self.events[self.fresh("E")] = (MERGE, (b, t), (t2,))

    def split(self, x):
        """New admixture x -> (y, z); y takes over x's consumer, z is left dangling."""
        y = self.fresh("s"); z = self.fresh("s")
        self._replace_input(x, y)
        self.events[self.fresh("A")] = (ADMIX, (x,), (y, z))
        return y, z

    def unsplit(self, a, keep):
        """Remove admixture a = x -> (keep, dropped) whose dropped source is already detached."""
        _, (x,), _ = self.events.pop(a)
        self._replace_input(keep, x)

    # ---- identity -----------------------------------------------------------
    def key(self):
        """Canonical string.  A branch is labelled by its subnetwork: a leaf by its name,
        a merge output by its sorted inputs, an admixture source by [input] and a side.
        An admixture's two sources are exchangeable (f <-> 1 - f), so the key is the
        minimum over the 2^k side assignments.  Branch and event names do not matter."""
        admixes = sorted(e for e, (kind, _, _) in self.events.items() if kind == ADMIX)
        cre, root, best = self.creator(), self.root(), None
        for flips in itertools.product((0, 1), repeat=len(admixes)):
            flip, memo = dict(zip(admixes, flips)), {}

            def label(b):
                if b not in memo:
                    if b not in cre:
                        memo[b] = b
                    else:
                        e = cre[b]
                        kind, ins, outs = self.events[e]
                        memo[b] = ("(" + ",".join(sorted(label(x) for x in ins)) + ")" if kind == MERGE
                                   else f"[{label(ins[0])}]{(outs.index(b) + flip[e]) % 2 + 1}")
                return memo[b]
            s = label(root)
            best = s if best is None or s < best else best
        return best

    # ---- records (JSON) -----------------------------------------------------
    def record(self):
        return dict(leaves=list(self.leaves), events=[[e, *self.events[e]] for e in self.listing()])

    @classmethod
    def from_record(cls, rec):
        g = cls(tuple(rec["leaves"]))
        for e, kind, ins, outs in rec["events"]:
            g.events[e] = (kind, tuple(ins), tuple(outs))
        return g.validate()

    def __str__(self):
        rows = []
        for e in self.listing():
            kind, ins, outs = self.events[e]
            rows.append(f"{e}: {' + '.join(ins)} -> {', '.join(outs)}" if kind == MERGE
                        else f"{e}: {ins[0]} -> {outs[0]} (f), {outs[1]} (1 - f)")
        return "\n".join(rows)


# ---------------------------------------------------------------------------
@dataclass
class History:
    """A graph with true parameters: what a simulation needs.

    heights    {event: generations ago}; an event must be older than its predecessors
    sizes      {branch: haploid size} or {branch: (young, old)} for a branch growing
               exponentially between its start and its end (the root is constant)
    fractions  {admixture event: fraction from its first source}
    """
    graph: Graph
    heights: dict
    sizes: dict
    fractions: dict = field(default_factory=dict)

    def __post_init__(self):
        g = self.graph.validate()
        if set(self.heights) != set(g.events):
            raise ValueError("heights must give every event and nothing else")
        for e in g.events:
            for p in g.predecessors(e):
                if not self.heights[e] > self.heights[p]:
                    raise ValueError(f"event {e} ({self.heights[e]}) must be older than {p} ({self.heights[p]})")
        if set(self.sizes) != set(g.branches()):
            raise ValueError(f"sizes must give every branch: missing {set(g.branches()) - set(self.sizes)}")
        if set(self.fractions) != set(g.admixtures()) or not all(0 < f < 1 for f in self.fractions.values()):
            raise ValueError("fractions must give every admixture, each in (0, 1)")

    def interval(self, b):
        """(start, end) of branch b in generations ago; the root ends at infinity."""
        cre, con = self.graph.creator(), self.graph.consumer()
        start = self.heights[cre[b]] if b in cre else 0.0
        end = self.heights[con[b]] if b in con else np.inf
        return float(start), float(end)

    def size_range(self, b):
        s = self.sizes[b]
        return (float(s), float(s)) if np.isscalar(s) else (float(s[0]), float(s[1]))

    def size(self, b):
        """Haploid size of a constant branch (the young-end size of a growing one)."""
        return self.size_range(b)[0]

    def event_heights(self):
        """Heights in listing order: Stan's cumulative_times."""
        return [float(self.heights[e]) for e in self.graph.listing()]

    def waits(self):
        """Stan's `times`: each event's wait after the latest of its predecessors."""
        g = self.graph
        return [float(self.heights[e] - max([self.heights[p] for p in g.predecessors(e)], default=0.0))
                for e in g.listing()]

    def fraction_list(self):
        """Stan's admixture_fractions."""
        return [float(self.fractions[e]) for e in self.graph.admixtures()]
