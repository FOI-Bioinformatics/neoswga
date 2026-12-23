"""Stage 2 reads connectivity from one adjacency matrix, with networkx's answer.

`HybridOptimizer._network_refine` scores every removal on the algebraic
connectivity and the largest component of the induced subgraph left without
that primer. `nx.algebraic_connectivity` copies the subgraph into a new graph
before building its Laplacian, and that copy was 12.4 s of the 16.6 s the call
cost in one default `optimize` (wMel against *Drosophila*, 2026-12-23); the
eigenvalue solve itself was 1.3 s.

`InducedSubgraphSpectra` builds the adjacency once and slices it per subgraph.
It must give the same float as networkx, not a close one: the removal ranking
breaks near-ties on this value, so a last-bit difference can change the
delivered panel. The comparison below is exact, over subsets small enough to
send networkx down its other node-iteration path as well as large ones.
"""

import random

import networkx as nx
import numpy as np
import pytest

from neoswga.core.network_optimizer import AmplificationNetwork
from neoswga.core.stage2_connectivity import InducedSubgraphSpectra

SEED = 0


def _network(n_primers, sites, genome, reach, rng):
    network = AmplificationNetwork(max_extension=reach)
    primers = ["".join(rng.choice("ACGT") for _ in range(10)) for _ in range(n_primers)]
    for primer in primers:
        for strand in ("+", "-"):
            positions = np.array(sorted(rng.sample(range(genome), sites)), dtype=np.int64)
            network.add_primer_sites(primer, positions, strand)
    network.build_edges()
    return network, primers


def _networkx_answer(graph, nodes):
    subgraph = graph.subgraph(nodes)
    if len(subgraph) < 2:
        connectivity = 0.0
    else:
        try:
            connectivity = nx.algebraic_connectivity(subgraph, method="tracemin_lu", seed=SEED)
        except (nx.NetworkXError, ValueError, np.linalg.LinAlgError):
            connectivity = 0.0
    components = list(nx.connected_components(subgraph))
    largest = max(len(c) for c in components) if components else 0
    return connectivity, largest


@pytest.mark.parametrize("trial", range(12))
def test_every_removal_matches_networkx_exactly(trial):
    rng = random.Random(trial)
    network, primers = _network(
        n_primers=rng.randint(3, 9),
        sites=rng.randint(2, 12),
        genome=rng.randint(20_000, 200_000),
        reach=rng.choice([3_000, 20_000, 70_000]),
        rng=rng,
    )
    graph = network.graph
    spectra = InducedSubgraphSpectra(graph, seed=SEED)
    by_primer = {}
    for node in graph.nodes:
        by_primer.setdefault(node.primer, set()).add(node)
    everything = set(graph.nodes)

    subsets = [everything - by_primer[p] for p in primers]
    # Fewer than half the nodes: networkx iterates the filter set instead of
    # the graph, so the node order -- and the solver's starting vector -- differ.
    subsets += [set(rng.sample(sorted(everything, key=hash), max(2, len(everything) // 3)))]
    subsets += [set(list(everything)[:1]), set()]

    for nodes in subsets:
        assert spectra.measure(nodes) == _networkx_answer(graph, nodes)


def test_a_disconnected_subgraph_has_zero_connectivity():
    graph = nx.Graph()
    graph.add_edges_from([(1, 2), (3, 4)])
    connectivity, largest = InducedSubgraphSpectra(graph, seed=SEED).measure({1, 2, 3, 4})
    assert connectivity == 0.0
    assert largest == 2


def test_two_nodes_take_networkx_closed_form():
    graph = nx.Graph()
    graph.add_edge("a", "b")
    assert InducedSubgraphSpectra(graph, seed=SEED).measure({"a", "b"}) == _networkx_answer(
        graph, {"a", "b"}
    )


def test_the_refinement_no_longer_calls_networkx_per_candidate(monkeypatch):
    """One call at most: the final figure the log reports."""
    from neoswga.core import hybrid_optimizer

    calls = []
    real = nx.algebraic_connectivity

    def counting(*args, **kwargs):
        calls.append(kwargs.get("seed"))
        return real(*args, **kwargs)

    monkeypatch.setattr(hybrid_optimizer.nx, "algebraic_connectivity", counting)

    rng = random.Random(3)
    network, primers = _network(8, 6, 60_000, 20_000, rng)

    optimizer = hybrid_optimizer.HybridOptimizer.__new__(hybrid_optimizer.HybridOptimizer)
    optimizer._build_network = lambda ps: network
    optimizer._coverage_bins_by_primer = lambda ps: {p: [] for p in ps}
    optimizer._bin_occupancy = lambda bins: {}
    optimizer._apply_stage1_floor = lambda current, *rest: current
    optimizer.background_pruning = False
    optimizer.bg_prefixes = []
    optimizer.conditions = None
    optimizer.reaction_temp = None
    optimizer.stage2_tm_weight = None

    kept = optimizer._network_refine(primers, target_count=4, verbose=False)
    assert len(kept) == 4
    assert len(calls) <= 1
