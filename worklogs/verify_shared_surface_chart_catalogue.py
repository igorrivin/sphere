"""Enumerate small oriented one-vertex charts by flips of the dual cubic map."""

from collections import deque
from math import factorial


def rooted_tables(twin, triangles):
    """Label triangles in discovery order, starting at each oriented side."""
    next_dart = {}
    for tri in triangles:
        next_dart.update(zip(tri, tri[1:] + tri[:1]))
    for root in range(len(twin)):
        starts = [root]
        labels = {}
        owners = set()
        for dart in starts:
            if dart in owners:
                continue
            x = dart
            for _ in range(3):
                owners.add(x)
                labels[x] = len(labels)
                starts.append(twin[x])
                x = next_dart[x]
        pair = [None] * len(twin)
        for d, label in labels.items():
            pair[label] = labels[twin[d]]
        yield tuple(pair)


def canonical(twin, triangles):
    return min(rooted_tables(twin, triangles))


def polygon_chart(genus):
    """Fan on the standard polygon with boundary blocks a,b,A,B."""
    count = 4 * genus
    triangles = []
    incidence = {}
    for i in range(1, count - 1):
        corners = (0, i, i + 1)
        tri = tuple(3*(i-1) + j for j in range(3))
        triangles.append(tri)
        for j, dart in enumerate(tri):
            u, v = corners[j], corners[(j+1) % 3]
            if (v-u) % count == 1:
                block, residual = divmod(u, 4)
                key = ("side", block, residual % 2)
            else:
                key = ("diagonal", min(u,v), max(u,v))
            incidence.setdefault(key, []).append(dart)
    twin = [None] * (3 * len(triangles))
    for x, y in incidence.values():
        twin[x], twin[y] = y, x
    return canonical(twin, triangles)


def neighbours(twin):
    triples = [tuple(range(x, x + 3)) for x in range(0, len(twin), 3)]
    for x, y in enumerate(twin):
        v, w = x // 3, y // 3
        if x > y or v == w:
            continue
        a, b = 3*v + (x+1)%3, 3*v + (x+2)%3
        c, d = 3*w + (y+1)%3, 3*w + (y+2)%3
        new = triples.copy()
        new[v], new[w] = (x,b,c), (y,d,a)
        yield canonical(twin, new)


def check_chart(twin, genus):
    n = len(twin)
    assert n == 3 * (4*genus-2)
    assert all(twin[twin[x]] == x and twin[x] != x for x in range(n))
    # One face of the oriented cubic dual gives one vertex of the triangle chart.
    cursor = 0
    visited = set()
    while cursor not in visited:
        visited.add(cursor)
        rev = twin[cursor]
        cursor = 3*(rev//3) + (rev+1)%3
    assert cursor == 0 and len(visited) == n


def catalogue(genus):
    root = polygon_chart(genus)
    graph = {}
    discovered = {root}
    tree = {root: []}
    queue = deque([root])
    while queue:
        cur = queue.popleft()
        check_chart(cur, genus)
        graph[cur] = set(neighbours(cur)) - {cur}
        for nxt in sorted(graph[cur] - discovered):
            discovered.add(nxt)
            tree[cur].append(nxt)
            tree[nxt] = []
            queue.append(nxt)
    assert all(cur in graph[nxt] for cur in graph for nxt in graph[cur])
    triples = [tuple(range(x, x+3)) for x in range(0, len(root), 3)]
    rooted_count = sum(len(set(rooted_tables(cur, triples))) for cur in graph)
    formula = 2*factorial(6*genus-3) // (12**genus * factorial(genus) * factorial(3*genus-2))
    assert rooted_count == formula
    walk = []

    def tour(cur):
        walk.append(cur)
        for nxt in tree[cur]:
            tour(nxt)
            walk.append(cur)

    tour(root)
    assert set(walk) == discovered and walk[0] == walk[-1] == root
    assert len(walk) - 1 == 2 * (len(graph) - 1)
    assert all(nxt in graph[cur] for cur, nxt in zip(walk, walk[1:]))
    return len(graph), sum(map(len, graph.values())) // 2, rooted_count


if __name__ == "__main__":
    for h in (1, 2, 3):
        charts, edges, rooted = catalogue(h)
        print(f"genus {h}: {charts} oriented charts, {rooted} rooted, {edges} simple flip adjacencies, "
              f"{2*(charts-1)} traversals in the closed catalogue walk")
