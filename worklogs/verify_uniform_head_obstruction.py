"""Check the fixed packet path that forbids an increasing pair in the marked rim."""
import argparse
from itertools import count

from connector_three_packet_replacement import ConnectorPacket, packet_indices, two_direction_book

from verify_pairing_loops_on_the_gu_rim import build_registered_sphere
from verify_private_bridge_tree_fillings import FaceTable, edges_between


def boundary_intervals(mesh, refs, patch, port_names, ends):
    """Compute the intervals of the physical edge link inside the replacement patch."""
    table = FaceTable(mesh, refs)
    inside, visited, intervals = set(patch), set(), []
    for t in patch:
        tet = mesh.tetrahedron(t)
        names = [table.names[tet.vertex(j).index()] for j in range(4)]
        starts = [(t, a, b) for a in range(4) for b in range(4) if (names[a], names[b]) == ends]
        for initial in starts:
            if initial in visited:
                continue
            pending, boundary = [initial], []
            visited.add(initial)
            while pending:
                tetrahedron, a, b = pending.pop()
                cell = mesh.tetrahedron(tetrahedron)
                for f in range(4):
                    if f in (a, b):
                        continue
                    neighbour = cell.adjacentTetrahedron(f).index()
                    if neighbour not in inside:
                        boundary.append(port_names[patch.index(tetrahedron), f])
                        continue
                    gluing = cell.adjacentGluing(f)
                    nxt = neighbour, gluing[a], gluing[b]
                    if nxt not in visited:
                        visited.add(nxt)
                        pending.append(nxt)
            intervals.append(tuple(sorted(boundary)))
    return sorted(intervals)


def verify_axis_interfaces():
    stock, refs, sites = two_direction_book(12)
    old_refs, start = refs.copy(), stock.size()
    packet = ConnectorPacket()
    old = packet_indices(2, 3, 9)
    new = old + list(range(start, start + 64))
    changed, _ = packet.insert(stock, refs, sites, sites[2], sites[9], sites[3], {sites[2]}, count(-1, -1))
    old_ports = {(i, f): (i, f) for i in range(len(old)) for f in range(4)}
    new_ports = {(i, f): (j, fj) for i, f, j, fj, _ in packet.exterior}
    for endpoint, first in ((4, 0), (5, 1)):
        expected = [((first + offset, 3), (2 + offset, 3)) for offset in (0, 4, 8)]
        assert boundary_intervals(stock, old_refs, old, old_ports, (0, endpoint)) == expected
        assert boundary_intervals(changed, refs, new, new_ports, (0, endpoint)) == expected


def verify_routes(permutation):
    if not __debug__:
        raise RuntimeError("Run without -O to check the receipt.")
    n = len(permutation)
    tri, refs, sites, deposited, lengths = build_registered_sphere(permutation, range(n), False)
    table = FaceTable(tri, refs)

    def roles(t):
        return [table.names[tri.tetrahedron(t).vertex(i).index()] for i in range(4)]

    def face_edge(t, opposite, x, y):
        vertices = roles(t)
        left, = [i for i in range(4) if i != opposite and vertices[i] == x]
        right, = [i for i in range(4) if i != opposite and vertices[i] == y]
        return tri.tetrahedron(t).edge(left, right).index()

    axis_u, = edges_between(tri, table, 0, 4)
    axis_v, = edges_between(tri, table, 0, 5)
    all_private = set()
    start = 24 * n
    for i, cap_length in enumerate(lengths):
        cap = start + 64
        loop = cap + 2 * cap_length
        a, z = sites[2 * i], deposited[i]
        c = roles(start + 24)[3]

        def other(t, opposite, known):
            value, = [v for j, v in enumerate(roles(t)) if j != opposite and v not in known]
            return value

        t = other(start + 26, 1, {4, c})
        s = other(start + 4, 1, {4, t})
        private = {c, s, t, a, z}
        assert len(private) == 5 and private.isdisjoint(all_private)
        all_private.update(private)
        f = [(loop, 1), (start + 26, 1), (start + 4, 1), (start + 3, 2),
             (start + 6, 0), (start + 29, 1), (start + 25, 0), (start + 25, 2), (loop + 1, 1)]
        needed = [(4, c, z), (4, t, c), (4, t, s), (0, 4, s),
                  (0, s, a), (5, c, a), (0, 5, c), (0, 4, c), (4, c, z)]
        for (tet, opposite), vertices in zip(f, needed, strict=True):
            assert set(v for j, v in enumerate(roles(tet)) if j != opposite) == set(vertices)
        # The cap's true bottom edges are always corners 1 and 2 in the first bank.
        first_bank = [tri.tetrahedron(cap + j).edge(1, 2).index() for j in range(3)]
        assert first_bank == [axis_v.index(), face_edge(*f[4], 0, a), face_edge(*f[5], 5, a)]
        assert all(face_edge(*f[k], 4, 0) == axis_u.index() for k in (3, 7))
        assert face_edge(*f[6], 5, 0) == axis_v.index()
        assert face_edge(*f[0], 4, c) != face_edge(*f[8], 4, c)
        assert face_edge(*f[0], 4, z) != face_edge(*f[8], 4, z)
        assert {e.index() for e in edges_between(tri, table, 4, z)} == {
            face_edge(*f[0], 4, z), face_edge(*f[8], 4, z)}
        for k, j, x, y in [(0, 1, 4, c), (1, 2, 4, t), (2, 3, 4, s), (3, 4, 0, s),
                            (5, 6, 5, c), (6, 7, 0, c), (7, 8, 4, c)]:
            assert face_edge(*f[k], x, y) == face_edge(*f[j], x, y)

        # These facet transitions lie entirely in the fixed packet, its two banks and lune.
        # The v-c equality, which can be visited by later caps, never crosses a face on G.
        source_old = 8 * (2 * i)
        walks = [
            ((loop, 1), (loop + 3, 0), (start + 44, 3), (start + 26, None)),
            ((start + 26, 3), (start + 58, 1), (start + 56, 3), (start + 4, None)),
            ((start + 4, 0), (start + 5, 2), (start + 17, 0), (start + 16, 3), (start + 3, None)),
            ((start + 3, 1), (start + 6, None)),
            ((start + 6, 2), (cap + 1, None)),
            ((cap + 2, 3), (source_old + 3, 2), (start + 31, 1), (start + 29, None)),
            ((start + 29, 3), (start + 27, 0), (start + 25, None)),
            ((start + 25, 1), (start + 46, 1), (loop + 1, None)),
        ]
        for walk in walks:
            for (tet, facet), (neighbour, _) in zip(walk, walk[1:]):
                assert tri.tetrahedron(tet).adjacentTetrahedron(facet).index() == neighbour
        for tet, facet in ((start + 29, 3), (start + 27, 0)):
            assert 1 not in [v for j, v in enumerate(roles(tet)) if j != facet]
        start = loop + 4
    assert start == tri.size()
    if list(permutation) == list(reversed(range(n))):
        assert lengths == [3] * n
    return lengths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("permutation", nargs="+", type=int)
    p = parser.parse_args().permutation
    verify_axis_interfaces()
    print(f"Packet routes verified, cap lengths {verify_routes(p)}")
