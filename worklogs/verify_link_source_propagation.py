"""Propagate a material source to every carrier direction using a priced link graph."""

from collections import defaultdict, deque

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges


def incident_edges(tri, table, u, v):
    return {edge.index() for edge in tri.edges() if
            {table.names[edge.vertex(k).index()] for k in (0, 1)} == {u, v}}


def propagate(tri, refs, q, source, carrier, intermediates):
    """Carrier directions are leaves and all intermediate directions have finite roles."""
    table = FaceTable(tri, refs)
    roles = set(intermediates) | {source, carrier}
    directions = {i: role for role in roles for i in incident_edges(tri, table, q, role)}
    (root,) = [i for i, role in directions.items() if role == source]
    targets = {i for i, role in directions.items() if role == carrier}
    graph = defaultdict(list)
    for face_names, occurrences in table.faces.items():
        if q not in face_names or len(face_names) != 3:
            continue
        a, b = face_names - {q}
        if a not in roles or b not in roles:
            continue
        for face in occurrences:
            left, right = (table.edge_id(face, q, v) for v in (a, b))
            graph[left].append((right, face))
            graph[right].append((left, face))

    todo = deque([root])
    discovered = {root}
    tree = []
    while todo:
        start = todo.popleft()
        if start in targets:
            continue
        for end, face in graph[start]:
            if end not in discovered:
                discovered.add(end)
                todo.append(end)
                tree.append((start, end, face))
    assert targets <= discovered

    old_size = tri.size()
    for parent, child, face in tree:
        a, b = directions[parent], directions[child]
        if a == source:
            continue
        # The chosen tetrahedron and local facet occurrences remain available
        # even if an earlier insertion has split their physical edge directions.
        table = FaceTable(tri, refs)
        target_id = table.edge_id(face, q, b)
        if any(table.edge_id(f, q, b) == target_id for f in table.lookup((q, b, source))):
            continue
        parent_id = table.edge_id(face, q, a)
        gate = next(f for f in table.lookup((q, a, source))
                    if table.edge_id(f, q, a) == parent_id)
        assert tri.move02(*table.site(gate, q, a), *table.site(face, q, a))

    table = FaceTable(tri, refs)
    restored = incident_edges(tri, table, q, carrier)
    assert len(restored) == len(targets)
    assert restored == {table.edge_id(f, q, carrier) for f in table.lookup((q, carrier, source))}
    assert len(incident_edges(tri, table, q, source)) == 1
    assert tri.size() - old_size <= 2*len(tree)
    return len(targets), (tri.size() - old_size)//2


def check(width):
    q, r, p = 0, 1, 2
    sites = tuple(range(3, width + 3))
    cells = [(a, b, x, y) for a, b in rim_edges((q, r, p))
             for x, y in rim_edges(sites)]
    tri, refs, _ = assemble_cells(cells)
    for j in range(2, width-1, 2):
        table = FaceTable(tri, refs)
        offered = [(f, g) for f in table.lookup((q, r, sites[1]))
                   for g in table.lookup((q, r, sites[j]))
                   if table.edge_id(f, q, r) == table.edge_id(g, q, r)]
        f, g = offered[0]
        assert tri.move02(*table.site(f, q, r), *table.site(g, q, r))
    target_count, writes = propagate(tri, refs, q, sites[0], r, [p, *sites[1:]])
    assert tri.isSphere() and target_count > 1
    return target_count, writes


if __name__ == "__main__":
    for width in (9, 17, 33):
        targets, additions = check(width)
        print(f"{width} original stations, {targets} physical carriers, {additions} lune moves")
