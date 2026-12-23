"""Connectivity of induced subgraphs of one amplification network.

Stage 2 of `hybrid` (`HybridOptimizer._network_refine`) ranks every removal on
two figures of the subgraph left without that primer: the algebraic
connectivity and the size of the largest connected component. Asked through
networkx, each candidate cost a copy of the subgraph into a new graph
(`algebraicconnectivity._preprocess_graph`) and a breadth-first search over a
filtered view. In one default `optimize` on wMel against *Drosophila*
(2026-12-23) the copy was 12.4 s of the 16.6 s connectivity cost and the
eigenvalue solve was 1.3 s.

This builds the adjacency matrix once and slices it per subgraph. The value has
to be networkx's own, to the last bit, not merely the same eigenvalue: the
removal ranking breaks near-ties on it, and `tracemin_lu` starts from a seeded
random vector whose effect depends on the row order. So the Laplacian is built
as `nx.laplacian_matrix` builds it, in the node order the subgraph view
iterates, and solved by networkx's own `tracemin_lu` routine with the same
`RandomState`. `tests/test_stage2_connectivity_matches_networkx.py` compares
the two exactly.
"""

from __future__ import annotations

import networkx as nx
import numpy as np


class InducedSubgraphSpectra:
    """Algebraic connectivity and largest component of `graph.subgraph(nodes)`.

    Equal to ``nx.algebraic_connectivity(graph.subgraph(nodes),
    method="tracemin_lu", seed=seed)`` -- with the failures Stage 2 has always
    read as 0.0 -- and to the largest of ``nx.connected_components`` of the same
    subgraph. The graph must not change after construction.
    """

    _TOLERANCE = 1e-8  # networkx's default `tol`

    def __init__(self, graph: nx.Graph, seed: int):
        import scipy.sparse as sparse

        self._graph = graph
        self._seed = seed
        nodes = list(graph)
        self._index = {node: i for i, node in enumerate(nodes)}
        # `_preprocess_graph`: absolute weights, no self-loops, no zero edges.
        adjacency = abs(
            nx.to_scipy_sparse_array(graph, nodelist=nodes, weight="weight", format="csr")
        ).astype(float)
        adjacency = sparse.csr_array(
            adjacency - sparse.dia_array((adjacency.diagonal(), 0), shape=adjacency.shape)
        )
        adjacency.eliminate_zeros()
        self._adjacency = adjacency

    def _induced(self, nodes):
        # The subgraph view decides the order, exactly as networkx would see it:
        # it walks the graph when the subset is large and the subset itself when
        # it is small, and the solver's result depends on that order.
        order = list(self._graph.subgraph(nodes))
        index = np.fromiter((self._index[node] for node in order), dtype=np.intp, count=len(order))
        induced = self._adjacency[index][:, index]
        induced.sort_indices()
        return induced

    def measure(self, nodes) -> tuple[float, int]:
        """``(algebraic connectivity, largest component size)`` of the subgraph."""
        from scipy.sparse.csgraph import connected_components

        adjacency = self._induced(nodes)
        n = adjacency.shape[0]
        if n == 0:
            return 0.0, 0
        n_components, labels = connected_components(adjacency, directed=False)
        largest = int(np.bincount(labels).max())
        if n < 2 or n_components != 1:
            return 0.0, largest
        try:
            return self._fiedler_value(adjacency), largest
        except (nx.NetworkXError, ValueError, np.linalg.LinAlgError):
            return 0.0, largest

    def _fiedler_value(self, adjacency) -> float:
        import scipy.sparse as sparse
        from networkx.linalg.algebraicconnectivity import _get_fiedler_func

        n = adjacency.shape[0]
        # `nx.laplacian_matrix`, line for line.
        degrees = sparse.dia_array((adjacency.sum(axis=1), 0), shape=(n, n)).tocsr()
        laplacian = degrees - adjacency
        if n == 2:
            return 2.0 * float(laplacian[0, 0])
        find_fiedler = _get_fiedler_func("tracemin_lu")
        sigma, _ = find_fiedler(
            laplacian, None, False, self._TOLERANCE, np.random.RandomState(self._seed)
        )
        return float(sigma)
