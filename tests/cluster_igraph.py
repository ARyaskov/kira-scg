"""Compare Rust and igraph 1.0.0 on identical weighted graphs."""

import json
import random
import subprocess
import sys

import igraph


def cliques(kind):
    """Five weakly joined cliques with one isolate and optional cycle closure."""
    edges = []
    for block in range(5):
        first = 6 * block
        edges.extend((i, j, 2.0) for i in range(first, first + 6) for j in range(i + 1, first + 6))
    for block in range(4):
        edges.append((6 * block + 5, 6 * (block + 1), 0.125))
    if kind == "weighted-cycle":
        edges.append((0, 29, 0.25))
    else:
        edges.append((0, 0, 0.375))
        edges = [edge for edge in edges if edge[:2] != (17, 18)]
    return 31, edges


def check_connected(graph, labels):
    for group in set(labels):
        vertices = [i for i, label in enumerate(labels) if label == group]
        assert graph.induced_subgraph(vertices).is_connected()


def verify(exe, name, nodes, edges):
    graph = igraph.Graph(n=nodes, edges=[(a, b) for a, b, _ in edges])
    weights = [w for _, _, w in edges]
    configs = [
        {"method": method, "resolution": resolution, "random_starts": 12, "seed": 42}
        for method in ["louvain", "leiden"]
        for resolution in [0.5, 1.0, 1.7]
    ]
    configs.append({
        "method": "leiden", "objective": "constant-potts", "resolution": 0.3,
        "random_starts": 12, "seed": 42,
    })
    rust = json.loads(subprocess.check_output(
        [exe], input=json.dumps({"nodes": nodes, "edges": edges, "configs": configs}), text=True
    ))
    for cfg, observed in zip(configs, rust, strict=True):
        metric = cfg.get("objective", "modularity")
        resolution = cfg["resolution"]
        compare = []
        for start in range(cfg["random_starts"]):
            igraph.set_random_number_generator(random.Random(cfg["seed"] + start))
            if cfg["method"] == "louvain":
                result = graph.community_multilevel(weights=weights, resolution=resolution)
            else:
                result = graph.community_leiden(
                    objective_function="CPM" if metric == "constant-potts" else "modularity",
                    weights=weights, resolution=resolution, n_iterations=4
                )
            compare.append(result.membership)
        best = max(compare, key=lambda membership: quality(graph, weights, membership, resolution, metric))
        expected = quality(graph, weights, best, resolution, metric)
        labels = observed["memberships"]
        observed_oracle = quality(graph, weights, labels, resolution, metric)
        assert abs(observed_oracle - observed["objective_value"]) < 1e-10
        if cfg["method"] == "leiden":
            check_connected(graph, labels)
        ari = igraph.compare_communities(best, labels, method="adjusted_rand")
        print(json.dumps({
            "dataset": name, "method": cfg["method"], "objective": metric,
            "resolution": resolution, "ari": ari, "rust": observed_oracle, "igraph": expected,
        }))
        if name != "karate":
            assert all(
                (best[i] == best[j]) == (labels[i] == labels[j])
                for i in range(nodes) for j in range(i)
            )
            assert abs(expected - observed_oracle) < 1e-10
        elif metric == "modularity":
            assert observed_oracle >= expected - 0.03


def quality(graph, weights, labels, resolution, metric):
    if metric == "modularity":
        return graph.modularity(labels, weights=weights, resolution=resolution)
    sizes = [labels.count(group) for group in set(labels)]
    internal = sum(w for edge, w in zip(graph.es, weights, strict=True)
                   if labels[edge.source] == labels[edge.target])
    return internal - resolution * sum(n * (n - 1) / 2 for n in sizes)


if __name__ == "__main__":
    assert igraph.__version__ == "1.0.0", igraph.__version__
    for name in ["weighted-cycle", "disconnected"]:
        verify(sys.argv[1], name, *cliques(name))
    karate = igraph.Graph.Famous("Zachary")
    verify(sys.argv[1], "karate", karate.vcount(), [(a, b, 1.0) for a, b in karate.get_edgelist()])
