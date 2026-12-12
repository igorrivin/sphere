"""Reset a split carrier across the shorter daughter and retire a spent station."""

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_interleaved_two_hub_reset import archive_edge_star
from verify_pushed_chord_link_paths import link_arcs, passage


def framed_edge(tri, index, apex):
    emb = tri.edge(index).embedding(0)
    corners = (emb.vertices()[0], emb.vertices()[1])
    (first,) = (c for c in corners if emb.simplex().vertex(c).index() == apex)
    (second,) = (c for c in corners if c != first)
    return (emb.simplex().index(), first, second)


def replace(tri, refs, q, r, gone, centre, receipts):
    table = FaceTable(tri, refs)
    (apex,) = (i for i, name in table.names.items() if name == q)
    ref = framed_edge(tri, gone, apex)
    fan = framed_edge(tri, centre, apex)
    # Take role witnesses away from the removed star when possible.
    removed = {emb.simplex().index() for emb in tri.edge(gone).embeddings()}
    safe = {}
    for tet in tri.tetrahedra():
        if tet.index() in removed:
            continue
        for c in range(4):
            safe[table.names[tet.vertex(c).index()]] = (tet.index(), c)
    out, fresh_q, fresh_r, survivors = archive_edge_star(
        tri, refs[q], refs[r], axis_ref=ref, fan_radial=fan
    )
    refs = {name: (survivors[i], c) for name, (i, c) in safe.items()}
    refs[q], refs[r] = fresh_q, fresh_r
    return out, refs, [(w, y, survivors[i], a, b) for w, y, i, a, b in receipts]


def check_fan(tri, refs, q, r, p, active):
    graph, roles = link_arcs(tri, refs, q)
    assert len(roles) == len(active) + 2
    inverse = {name: germ for germ, name in roles.items()}
    assert len(inverse) == len(roles)
    for i, station in enumerate(active):
        adjacent = [roles[e] for e, _ in graph[inverse[station]]]
        assert sorted(adjacent) == sorted(
            [p, r, active[i - 1], active[(i + 1) % len(active)]]
        )
    return graph, inverse


def verify(stations, requests, retire):
    q, r, p = -3, -2, -1
    original = list(range(stations))
    cells = [
        (a, b, x, y) for a, b in rim_edges((q, r, p)) for x, y in rim_edges(original)
    ]
    tri, refs, _ = assemble_cells(cells)
    active = original.copy()
    receipts = []
    initial = tri.size()
    charge = 0
    for w, y in requests:
        graph, inv = check_fan(tri, refs, q, r, p, active)
        old_size = tri.size()
        (left,) = (arc for e, arc in graph[inv[w]] if e == inv[r])
        (right,) = (arc for e, arc in graph[inv[r]] if e == inv[y])
        passage(tri, left, right)
        table = FaceTable(tri, refs)
        tet = tri.tetrahedron(old_size)
        (rc,) = (c for c in range(4) if table.names[tet.vertex(c).index()] == r)
        assert tri.pachner(tet.triangle(rc))
        table = FaceTable(tri, refs)
        for i in range(old_size, tri.size()):
            tet = tri.tetrahedron(i)
            names = [table.names[tet.vertex(c).index()] for c in range(4)]
            if q not in names:
                receipts.append((w, y, i, names.index(w), names.index(y)))
        graph, roles = link_arcs(tri, refs, q)
        daughter = sorted(
            (tri.edge(e).degree(), e) for e, name in roles.items() if name == r
        )
        (degree, gone), (_, remaining) = daughter
        distance = abs(active.index(w) - active.index(y))
        shorter = min(distance, len(active) - distance)
        assert degree == shorter + 2
        tri, refs, receipts = replace(tri, refs, q, r, gone, remaining, receipts)
        assert tri.size() == old_size + 3 + degree - 4
        charge += shorter + 1
        graph, inv = check_fan(tri, refs, q, r, p, active)
        if retire:
            neighbour = active[active.index(y) - 1]
            assert tri.edge(inv[y]).degree() == 4
            tri, refs, receipts = replace(
                tri, refs, q, y, inv[y], inv[neighbour], receipts
            )
            active.remove(y)
            check_fan(tri, refs, q, r, p, active)
        table = FaceTable(tri, refs)
        for a, b in rim_edges(original):
            assert table.lookup((p, a, b)) and table.lookup((r, a, b))
        for source, target, i, a, b in receipts:
            tet = tri.tetrahedron(i)
            assert [table.names[tet.vertex(c).index()] for c in (a, b)] == [
                source,
                target,
            ]
            assert tet.edge(a, b).degree() == 1
        assert tri.isValid() and tri.isSphere()
    assert tri.size() == initial + charge and len(receipts) == len(requests)
    print(
        f"{stations} stations, {len(requests)} writes, retire={retire}: {tri.size()} tetrahedra"
    )


if __name__ == "__main__":
    requests = [(0, 7), (4, 8), (0, 5), (2, 11), (1, 9), (4, 6), (3, 10)]
    for retire in (False, True):
        verify(12, requests, retire)
    for distance in range(1, 7):
        verify(13, [(0, distance)], False)
