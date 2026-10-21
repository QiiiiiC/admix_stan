"""Checks of the search space used here (methods.graph_search).

    python -B -m unittest test_graphs -v
"""
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from methods import stan_data
from methods.graph import Graph
from methods.graph_search import Space, allowed, enumerate_space

SPACES = [("abc", Space(max_admix=1, bubbles=True, ghost=True)), ("abc", Space(max_admix=2)),
          ("abcd", Space(max_admix=1)), ("abcd", Space(max_admix=1, targets="leaves"))]


def four_leaf_truth():
    g = Graph(list("abcd"))
    g.admix("b", "b1", "b2"); g.merge("a", "b1", "ab"); g.merge("b2", "c", "cb")
    g.merge("cb", "d", "cbd"); g.merge("ab", "cbd", "root")
    return g


class GraphTests(unittest.TestCase):
    def test_every_graph_is_valid_for_the_model(self):
        for leaves, sp in SPACES:
            seen, _ = enumerate_space(sp, leaves)
            for g in seen.values():
                self.assertTrue(allowed(g, sp))
                stan_data.topology_data(g)

    def test_relocate_is_reversible(self):
        for leaves, sp in SPACES[1:3]:
            _, nbrs = enumerate_space(sp, leaves, relocate=True)
            for k, n in nbrs.items():
                for k2 in n:
                    self.assertIn(k, nbrs[k2], (leaves, sp, k, k2))

    def test_truth_is_in_the_four_leaf_space(self):
        seen, _ = enumerate_space(Space(max_admix=1), "abcd")
        self.assertIn(four_leaf_truth().key(), seen)

    def test_moves_reach_every_graph(self):
        """From any graph, a random walk of moves eventually visits the whole space."""
        seen, nbrs = enumerate_space(Space(max_admix=1), "abc")
        rng = random.Random(0)
        for start in seen:
            k, visited = start, {start}
            for _ in range(2000):
                k = rng.choice(list(nbrs[k])); visited.add(k)
            self.assertEqual(visited, set(seen))


if __name__ == "__main__":
    unittest.main()
