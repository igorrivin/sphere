"""Regina tests of paths between link germs and retreat of their final receipt."""

from collections import defaultdict, deque
from random import Random

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_two_address_four_connected_join import formal_site


def link_arcs(tri, refs, q):
    table = FaceTable(tri, refs)
    graph = defaultdict(list)
    roles = {}
    for face in tri.triangles():
        item = face.embedding(0)
        tet, opposite = item.simplex(), item.face()
        indices = [k for k in range(4) if k != opposite]
        q_corners = [k for k in indices if table.names[tet.vertex(k).index()] == q]
        if not q_corners:
            continue
        (qc,) = q_corners
        i, j = [k for k in indices if k != qc]
        for a, b in ((i, j), (j, i)):
            u, v = (tet.edge(qc, k).index() for k in (a, b))
            graph[u].append((v, (tet.index(), opposite, qc, a, b)))
            roles[u] = table.names[tet.vertex(a).index()]
    return graph, roles


def access_path(tri, refs, q, source, target, allowed=None):
    graph, roles = link_arcs(tri, refs, q)
    pred = {v: None for v in graph if roles[v] == source}
    todo = deque(pred)
    while todo:
        u = todo.popleft()
        if roles[u] == target:
            break
        for v, arc in graph[u]:
            if v in pred or (
                allowed is not None and roles[v] not in allowed | {target}
            ):
                continue
            pred[v] = u, arc
            todo.append(v)
    else:
        raise AssertionError("no allowed path")
    path = []
    while pred[u] is not None:
        u, arc = pred[u]
        path.append(arc)
    return path[::-1]


def check_carrier_tree(tri, refs, q, r, stations, expected_size):
    graph, roles = link_arcs(tri, refs, q)
    carriers = {germ for germ, name in roles.items() if name == r}
    assert len(carriers) == expected_size
    adjacency = {
        germ: [other for other, _ in graph[germ] if other in carriers]
        for germ in carriers
    }
    assert sum(map(len, adjacency.values())) == 2 * (len(carriers) - 1)
    stack = [next(iter(carriers))]
    reached = set(stack)
    while stack:
        for neighbour in adjacency[stack.pop()]:
            if neighbour not in reached:
                stack.append(neighbour)
                reached.add(neighbour)
    assert reached == carriers
    for station in stations:
        germs = [germ for germ, name in roles.items() if name == station]
        assert len(germs) == 1
        assert any(other in carriers for other, _ in graph[germs[0]])


def arc_germ(tri, arc, end):
    tet, _, qc, a, b = arc
    return tri.tetrahedron(tet).edge(qc, (a, b)[end]).index()


def passage(tri, gate, leg):
    a, f, q0, _, v = gate
    b, g, q1, u, _ = leg
    assert arc_germ(tri, gate, 1) == arc_germ(tri, leg, 0)
    assert tri.move02(
        *formal_site(tri, (a, f, q0, v)), *formal_site(tri, (b, g, q1, u))
    )


def run(count, stages, constrained):
    rng = Random(95)
    q, r, p = 0, 1, 2
    labels = list(range(3, 3 + count))
    points = list(range(3 + count, 3 + count + stages))
    order = labels + points
    cells = [(a, b, x, y) for a, b in rim_edges((q, r, p)) for x, y in rim_edges(order)]
    tri, refs, _ = assemble_cells(cells)
    receipts = []
    repeated = total = 0
    if constrained:
        check_carrier_tree(tri, refs, q, r, order, 1)
    for t, target in enumerate(points):
        source = rng.choice(labels)
        path = access_path(tri, refs, q, source, target, {r} if constrained else None)
        expected = tri.size() + max(0, 2 * (len(path) - 1)) + (len(path) > 1)
        table = FaceTable(tri, refs)
        for arc in path:
            i, _, _, a, b = arc
            tet = tri.tetrahedron(i)
            repeated += tet.vertex(a) == tet.vertex(b)
        if len(path) == 1:
            i, _, _, a, b = path[0]
            receipts.append((source, target, i, a, b, False))
            continue
        gate = path[0]
        for j, leg in enumerate(path[1:], 1):
            old = tri.size()
            passage(tri, gate, leg)
            total += 1
            if j + 1 < len(path):
                graph, _ = link_arcs(tri, refs, q)
                root, child = arc_germ(tri, path[0], 0), arc_germ(tri, leg, 1)
                gate = next(
                    arc for v, arc in graph[root] if v == child and arc[0] >= old
                )
        table = FaceTable(tri, refs)
        tet = tri.tetrahedron(old)
        old_roles = [table.names[tet.vertex(k).index()] for k in range(4)]
        (opposite,) = [k for k in range(4) if old_roles[k] not in (q, source, target)]
        assert tri.pachner(tet.triangle(opposite))
        table = FaceTable(tri, refs)
        for i in range(old, tri.size()):
            tet = tri.tetrahedron(i)
            names = [table.names[tet.vertex(k).index()] for k in range(4)]
            if q not in names:
                a, b = names.index(source), names.index(target)
                assert tet.edge(a, b).degree() == 1
                if constrained:
                    corners = [k for k, name in enumerate(names) if name == r]
                    assert len(corners) == 2
                    folded_loop = tet.edge(*corners)
                    assert folded_loop.degree() == 3
                    assert folded_loop.vertex(0) == folded_loop.vertex(1)
                    assert not tri.hasCollapseEdge(folded_loop)
                receipts.append((source, target, i, a, b, True))
        assert tri.size() == expected and len(receipts) == t + 1
        if constrained:
            check_carrier_tree(tri, refs, q, r, order, total + 1)
    table = FaceTable(tri, refs)
    assert len(receipts) == len(points) and tri.isValid() and tri.isSphere()
    for source, target, i, a, b, pushed in receipts:
        tet = tri.tetrahedron(i)
        assert [table.names[tet.vertex(k).index()] for k in (a, b)] == [source, target]
        if pushed:
            assert tet.edge(a, b).degree() == 1
    print(
        count,
        stages,
        "R-only" if constrained else "all germs",
        "lunes",
        total,
        "equal-name link arcs",
        repeated,
        "tetrahedra",
        tri.size(),
    )


if __name__ == "__main__":
    run(4, 7, True)
    run(6, 15, True)
    run(8, 20, False)
    run(8, 29, False)
