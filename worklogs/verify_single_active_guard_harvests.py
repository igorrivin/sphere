"""Repeated arbitrary packet harvests through one padded degree-four seam."""

from itertools import pairwise, permutations

from verify_filtered_lookup_run_repairs import carve, rake, rings, seed
from verify_independent_book_page_cuts import FaceTable, R
from verify_link_source_propagation import incident_edges
from verify_reciprocal_run_coalescence import reciprocal
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue


def subdivide_edge(tri, refs, a, b, new):
    (axis,) = incident_edges(tri, FaceTable(tri, refs), a, b)
    output, new_refs = subdivide_parallel_edges(tri, refs, a, b, {axis: new})
    assert output.isSphere()
    return output, new_refs


def subdivide_parallel_edges(tri, refs, a, b, midpoint_by_axis):
    """Stellarly subdivide the specified distinct true a-b edges in a single pass."""
    old = tetra_roles(tri, refs)
    output = R.Triangulation3()
    new_refs = {}
    banks = {}
    internal = []
    for i, row in old.items():
        old_tet = tri.tetrahedron(i)
        axis = old_tet.edge(row.index(a), row.index(b)).index() if a in row and b in row else None
        incident = axis in midpoint_by_axis
        children = []
        for omitted in (a, b) if incident else (None,):
            j = output.newTetrahedron().index()
            labels = tuple(midpoint_by_axis[axis] if name == omitted else name for name in row)
            children.append((j, omitted, labels))
            for k, v in enumerate(labels):
                new_refs[v] = j, k
        for f in range(4):
            parts = {}
            for j, omitted, labels in children:
                if incident and row[f] in (a, b):
                    if row[f] != omitted:
                        continue
                    part = None
                else:
                    part = omitted
                parts[part] = (j, f, labels)
            banks[i, f] = parts
        if incident:
            (j, _, left), (k, _, right) = children
            internal.append(((j, row.index(b), left), (k, row.index(a), right)))
    for (i, f), parts in banks.items():
        t = tri.tetrahedron(i)
        mate = t.adjacentTetrahedron(f).index(), t.adjacentGluing(f)[f]
        if (i, f) < mate:
            for k, side in parts.items():
                glue(output, side, banks[mate][k])
    for one, two in internal:
        glue(output, one, two)
    assert output.size() == tri.size() + sum(tri.edge(e).degree() for e in midpoint_by_axis)
    return output, new_refs


def harvest(tri, refs, g, x, dummy, packet, gates, start):
    q, w = 0, 2
    h0, h1, u, v = range(start, start + 4)
    for (a, y, b), hub in zip((dummy, packet), (h0, h1), strict=True):
        carve(tri, refs, g, q, w, a, b, y, hub)
    rake(tri, refs, q, g, (h0, h1), u)
    tri, refs, first, second = reciprocal(
        tri,
        refs,
        q,
        w,
        u,
        g,
        x,
        v,
        [start + 4, start + 5],
        [start + 6, start + 7],
        gates,
    )
    a, _, b = dummy
    p, y, r = packet
    assert all(
        len(set(edge) & {a, b}) == len(set(edge) & {p, r}) == 1 for edge in first
    )
    assert all(set(rings(tri, refs, *edge)[0]) == {q, w, u, v} for edge in first)
    return tri, refs, u, v, first, second


def check(order):
    tri, refs, sites = seed(10 + 3 * len(order))
    packets = [sites[9 + 3 * j : 12 + 3 * j] for j in range(len(order))]
    g, x = 1, 3
    dummy = sites[2:5]
    gates = ((sites[0], sites[1]), (sites[5], sites[6]))
    reserve = set(order)
    source_size = tri.size()
    for j, i in enumerate(order):
        old_size = tri.size()
        tri, refs, x, g, seams, _ = harvest(
            tri, refs, g, x, dummy, packets[i], gates, 5000 + 20 * j
        )
        assert tri.size() == old_size + 8
        reserve.remove(i)
        table = FaceTable(tri, refs)
        registry = [v for triple in packets for v in triple]
        for first, second in pairwise(registry):
            assert incident_edges(tri, table, first, second)
        for k in reserve:
            p, y, r = packets[k]
            for pole in (0, 2):
                (ring,) = rings(tri, refs, g, pole)
                h = ring.index(y)
                assert {ring[h - 1], ring[(h + 1) % len(ring)]} == {p, r}
        if j + 1 == len(order):
            break
        a, b = seams[0]
        blank = list(range(20000 + 10 * j, 20009 + 10 * j))
        for z in blank:
            tri, refs = subdivide_edge(tri, refs, a, b, z)
            a = z
        dummy = tuple(blank[3:6])
        gates = ((blank[1], blank[2]), (blank[6], blank[7]))
        assert tri.size() == old_size + 44
    assert tri.size() == source_size + 44 * len(order) - 36
    return tri.size()


if __name__ == "__main__":
    for order in permutations(range(3)):
        check(order)
    print("All 6 three-packet orders verified")
    print(
        "Five arbitrary harvests in one sphere:", check((3, 0, 4, 1, 2)), "tetrahedra"
    )
