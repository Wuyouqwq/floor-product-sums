from __future__ import annotations

import unittest

try:
    from .fixed_graph_active_set import solve_by_active_sets
    from .polish import Edge, polish_graph
except ImportError:
    from math_ai.core.fixed_graph_active_set import solve_by_active_sets
    from math_ai.core.polish import Edge, polish_graph


class ActiveSetSolverTest(unittest.TestCase):
    def compare(self, edges: tuple[Edge, ...]) -> None:
        active = solve_by_active_sets(4, edges)
        generic = polish_graph(4, edges, tolerance=2e-14, max_sweeps=500_000)
        self.assertAlmostEqual(active.cost, generic.feasible_cost, places=8)

    def test_symmetric_m490(self) -> None:
        self.compare(
            (
                Edge(0, 1, 91),
                Edge(0, 2, 82),
                Edge(0, 3, 81),
                Edge(1, 2, 82),
                Edge(1, 3, 81),
                Edge(2, 3, 73),
            )
        )

    def test_matching_and_star_like_graphs(self) -> None:
        self.compare(
            (
                Edge(0, 1, 7),
                Edge(0, 2, 5),
                Edge(0, 3, 3),
                Edge(1, 2, 2),
                Edge(1, 3, 2),
                Edge(2, 3, 1),
            )
        )
        self.compare(
            (
                Edge(0, 1, 8),
                Edge(0, 2, 4),
                Edge(0, 3, 3),
                Edge(1, 2, 3),
                Edge(1, 3, 2),
                Edge(2, 3, 2),
            )
        )


if __name__ == "__main__":
    unittest.main()
