"""Fill a connector cusp along two source faces and a new corner-to-corner chord."""

from itertools import count

from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_private_bridge_tree_fillings import cap_fan, physical_face, triangle_id
from verify_pure_page_return_connectivity import G, Q, U, V, ConnectorPacket, FaceTable, install, two_direction_book
from verify_recovered_station_edges import R, edges_between


def corner_flag(face, left, right):
    tet, facet, corners = face
    return tet, R.Perm4(corners[G], corners[left], corners[right], facet)


def cap_corner_cycle(tri, refs, flags, centre):
    """Use local corner numbers even when both tip corners name the same vertex."""
    banks = []
    for i, order in flags:
        tet = tri.tetrahedron(i)
        facet = order[3]
        mate = tet.adjacentTetrahedron(facet)
        pair = ((i, order), (mate.index(), tet.adjacentGluing(facet) * order))
        banks.append(pair if tet.orientation() * order.sign() == 1 else pair[::-1])
    for (i, order), _ in banks:
        tri.tetrahedron(i).unjoin(order[3])
    disks = [tri.newTetrahedra(len(flags)) for _ in range(2)]
    for side, disk in enumerate(disks):
        for j, tet in enumerate(disk):
            tet.join(1, disk[(j + 1) % len(disk)], R.Perm4(1, 2))
            i, order = banks[j][side]
            tet.join(3, tri.tetrahedron(i), order)
    for left, right in zip(*disks):
        left.join(0, right, R.Perm4())
    refs[centre] = disks[0][0].index(), 3


def circle(tri, rail):
    return [em.simplex().triangle(em.vertices()[2]).index() for em in tri.edge(rail).embeddings()]


def arc_between(cycle, first, last):
    k = cycle.index(first)
    ordered = cycle[k:] + cycle[:k]
    return set(ordered[1:ordered.index(last)])


def chord_fill(tri, refs, table, a, pos, c, head, cuts, centre):
    first, second = cuts
    rail = table.edge_id(head[0], G, V)
    assert all(table.edge_id(f, G, V) == rail for f in [*head, *cuts])
    directions = [table.edge_id(f, G, U) for f in head]
    assert directions[0] != directions[1]
    assert [table.edge_id(f, G, U) for f in cuts] == directions
    cycle = circle(tri, rail)
    sides = [triangle_id(tri, f) for f in table.lookup((G, V, c))]
    sector = arc_between(cycle, *sides)
    source_faces = [triangle_id(tri, f) for f in table.lookup((G, V, a))]
    if not any(f in sector for f in source_faces):
        sector = arc_between(cycle, *reversed(sides))
    head_ids = [triangle_id(tri, f) for f in head]
    cut_ids = [triangle_id(tri, f) for f in cuts]
    assert len(set(head_ids + cut_ids)) == 4
    assert sum(x in sector for x in head_ids) == 1
    assert (cut_ids[0] in sector) == (cut_ids[1] in sector)
    cut_arc = arc_between(cycle, *cut_ids)
    assert (head_ids[0] in cut_arc) == (head_ids[1] in cut_arc)
    old = tri.size()
    assert tri.move02(*table.site(first, G, V), *table.site(second, G, V))
    table = FaceTable(tri, refs)
    head = [physical_face(tri, table, 8*pos + offset, 3) for offset in (3, 5)]
    assert table.edge_id(head[0], G, V) == table.edge_id(head[1], G, V)
    p, q = [table.edge_id(f, G, U) for f in head]
    tet = tri.tetrahedron(old)
    names = [table.names[tet.vertex(i).index()] for i in range(4)]
    pole, opposite = names.index(G), names.index(V)
    left, right = [i for i in range(4) if names[i] == U]
    if tet.edge(pole, left).index() != q:
        left, right = right, left
    assert [tet.edge(pole, j).index() for j in (left, right)] == [q, p]
    chord = old, R.Perm4(pole, left, right, opposite)
    cap_corner_cycle(tri, refs, [corner_flag(head[0], U, V), corner_flag(head[1], V, U), chord], centre)
    assert tri.size() == old + 8


def example():
    order = (8, 1, 6, 3, 10, 2, 0, 5, 4, 9, 7)
    # Entries give positions in the physical Gv link before the pillow.
    chords = {2: (7, 9), 3: (102, 98), 4: (145, 28), 5: (74, 73),
              7: (86, 73), 8: (76, 75), 9: (98, 69), 10: (36, 41)}
    n = len(order)
    tri, refs, sites = two_direction_book(3*n)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    required = set()
    ends = set()
    for i, j in enumerate(order):
        pos, destination = 2*i, 2*n+j
        a, d, b = [sites[x] for x in (pos, pos+1, destination)]
        tri, tab, c, _, _ = install(tri, refs, sites, (pos, pos+1, destination), packet, fresh)
        head = [physical_face(tri, tab, 8*pos+offset, 3) for offset in (3, 5)]
        rail = tab.edge_id(head[0], G, V)
        assert tab.edge_id(head[1], G, V) == rail
        if i in chords:
            cycle = circle(tri, rail)
            pure = {triangle_id(tri, f): f for f in tab.lookup((G, U, V))}
            cuts = [pure[cycle[h]] for h in chords[i]]
            chord_fill(tri, refs, tab, a, pos, c, head, cuts, next(fresh))
        else:
            assert tab.edge_id(head[0], G, U) == tab.edge_id(head[1], G, U)
            cap_fan(tri, refs, G, [U, V], head, next(fresh))
        assert tri.isValid() and tri.isClosed()
        checked = R.Triangulation3(tri)
        checked.simplify()
        assert checked.isSphere()
        tab = FaceTable(tri, refs)
        required.update(((a, d), (a, b)))
        ends.update((d, b))
        assert all(edges_between(tri, tab, s, z) for s, z in required)
        assert any(cyclic_equal([x for x in ring if x in ends], sorted(ends))
                   for ring in rings(tri, refs, Q, U))
        pending = {2*k for k in range(i+1, n)} | {2*k+1 for k in range(i+1, n)}
        pending |= {2*n + x for x in order[i+1:]}
        remaining = set()
        for k in pending:
            faces = tab.lookup((G, V, sites[k]))
            assert faces
            remaining.update(tab.edge_id(f, G, V) for f in faces)
        assert len(remaining) <= 1
    assert tri.size() == 92*n + 4*len(chords) == 1044
    print(f'{n} sphere fillings, {len(chords)} triangular slopes, {tri.size()} tetrahedra')


if __name__ == '__main__':
    example()
