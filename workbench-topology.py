"""Undirected STRING centralities and separate Top-k ranks."""

import math


def _topology_mcc(adj, limit):
    """Pivoted Bron–Kerbosch enumeration, with exact integer factorial weights."""
    mcc = [0] * len(adj)
    weights = {}
    visits = 0
    stack = [([], list(range(len(adj))), [])]
    while stack:
        path, candidates, excluded = stack.pop()
        visits += 1
        if visits > limit:
            raise ValueError("MCC search exceeded the computation limit")
        if not candidates:
            if not excluded:
                depth = len(path)
                if depth not in weights:
                    weights[depth] = math.factorial(depth - 1)
                for node in path:
                    mcc[node] += weights[depth]
            continue
        pool = set(candidates)
        pivot = max(candidates + excluded, key=lambda node: len(pool.intersection(adj[node])))
        children = []
        for node in candidates.copy():
            if node in adj[pivot]:
                continue
            neighbors = adj[node]
            children.append((path + [node], [i for i in candidates if i in neighbors],
                             [i for i in excluded if i in neighbors]))
            candidates.remove(node)
            excluded.append(node)
        stack.extend(reversed(children))
    return mcc


def _topology_mnc(adj, node):
    remaining = set(adj[node])
    largest = 0
    while remaining:
        component = [remaining.pop()]
        for current in component:
            unseen = remaining.intersection(adj[current])
            component.extend(unseen)
            remaining.difference_update(unseen)
        largest = max(largest, len(component))
    return largest


def _topology_paths(adj):
    """Brandes betweenness and component-size-adjusted closeness."""
    n = len(adj)
    between = [0.] * n
    close = [0.] * n
    for source in range(n):
        predecessors = [[] for _ in adj]
        paths = [0.] * n
        paths[source] = 1.
        distance = [-1] * n
        distance[source] = 0
        queue = [source]
        for node in queue:
            for peer in adj[node]:
                if distance[peer] == -1:
                    distance[peer] = distance[node] + 1
                    queue.append(peer)
                if distance[peer] == distance[node] + 1:
                    paths[peer] += paths[node]
                    predecessors[peer].append(node)
        total = sum(distance[node] for node in queue)
        if total:
            close[source] = (len(queue) - 1)**2 / ((n - 1) * total)
        delta = [0.] * n
        for node in reversed(queue):
            for peer in predecessors[node]:
                delta[peer] += paths[peer] / paths[node] * (1 + delta[node])
            if node != source:
                between[node] += delta[node] / 2
    return between, close


def _topology_epc(n, edges):
    """Mean connected component size over 256 seeded percolation draws."""
    seed = 2026
    scores = [0.] * n

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for _ in range(256):
        parent = list(range(n))
        sizes = [1] * n
        for a, b in edges:
            seed = (1664525 * seed + 1013904223) % 4294967296
            if seed < 2147483648:
                i, j = root(a), root(b)
                if i != j:
                    parent[i] = j
                    sizes[j] += sizes[i]
        for i in range(n):
            scores[i] += sizes[root(i)] / 256
    return scores


def rank_hubs(edges, top, methodCount=6, maxVisits=200000, clique_rows=None):
    """Return TSV for the protocol's two, three or six centrality rankings."""
    metrics = ["Degree", "MCC", "MNC", "EPC estimated", "Betweenness", "Closeness"]
    if methodCount not in (2, 3, 6) or top < 1:
        raise ValueError("Invalid centrality settings")
    metrics = metrics[:methodCount]
    names = sorted({gene for edge in edges for gene in edge[:2]})
    if not names or any(not gene or any(c in gene for c in "\t\r\n") for gene in names):
        raise ValueError("Expected edges between named proteins.")
    positions = {gene: i for i, gene in enumerate(names)}
    links = [(positions[a], positions[b]) for a, b, *_ in edges]
    # Preserve insertion order for path accumulation, ignoring duplicate neighbors.
    adj = [{} for _ in names]
    for a, b in links:
        if a == b:
            raise ValueError("Self edges must be removed before centrality scoring.")
        adj[a][b] = adj[b][a] = None
    nodes = range(len(names))
    if clique_rows is None:
        mcc = _topology_mcc(adj, maxVisits)
    else:
        mcc = [0] * len(names)
        weights = {k: math.factorial(k - 1) for k in {row[1] for row in clique_rows}}
        for symbol, size, number in clique_rows:
            mcc[positions[symbol]] += number * weights[size]
        if not all(mcc):
            raise ValueError("Incomplete clique histogram")
    columns = [list(map(len, adj)), mcc]
    if methodCount >= 3:
        columns.append([_topology_mnc(adj, i) for i in nodes])
    if methodCount == 6:
        columns.append(_topology_epc(len(names), links))
        columns.extend(_topology_paths(adj))
    ranks = []
    for scores in columns:
        rank = [0] * len(names)
        for k, i in enumerate(sorted(nodes, key=scores.__getitem__, reverse=True), start=1):
            rank[i] = k
        ranks.append(rank)
    counts = [sum(rank[i] <= top for rank in ranks) for i in nodes]
    header = ["Gene", "Top-list count", *metrics, *(key + " rank" for key in metrics)]
    lines = ["\t".join(header)]
    for i in sorted(nodes, key=lambda j: -counts[j]):
        values = [names[i], str(counts[i])] + [str(col[i]) for col in columns + ranks]
        lines.append("\t".join(values))
    return "\n".join(lines)
