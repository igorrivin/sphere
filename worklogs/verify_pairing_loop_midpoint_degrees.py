"""Classify degree-two u-edges at every nonpole in a canonical registered packet."""

from collections import Counter, defaultdict
from itertools import count

from verify_pairing_loops_on_the_gu_rim import (
    ConnectorPacket, FaceTable, cap_fan, insert_subdivided_loop, packet_indices,
    physical_face, two_direction_book,
)


def u_edge_degrees(tri, table):
    degrees = defaultdict(list)
    for edge in tri.edges():
        a, b = [table.names[edge.vertex(i).index()] for i in range(2)]
        if 4 in (a, b):
            degrees[b if a == 4 else a].append(edge.degree())
    return {name: tuple(sorted(row)) for name, row in degrees.items()}


def check_degrees():
    tri, refs, sites = two_direction_book(12)
    old = set(refs)
    poles = {0, 1, 4, 5}
    before = u_edge_degrees(tri, FaceTable(tri, refs))
    assert {before.get(z, ()) for z in old - poles} == {(3,)}
    positions = 2, 3, 9
    a, d, b = [sites[p] for p in positions]
    fresh = count(-1, -1)
    start = tri.size()
    tri, _ = ConnectorPacket().insert(tri, refs, sites, a, b, d, {a}, fresh)
    table = FaceTable(tri, refs)
    c = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
    head = [physical_face(tri, table, *p) for p in
            ((8 * positions[2] + 1, 3), (start + 1, 3), (8 * positions[0] + 1, 0))]
    cap_fan(tri, refs, 1, [5, 0, a], head, next(fresh))
    z = next(fresh)
    insert_subdivided_loop(tri, refs, start, c, z)
    table = FaceTable(tri, refs)
    degrees = u_edge_degrees(tri, table)
    registered = (set(refs) - old) | {a, d, b}
    assert {x for x in registered if degrees.get(x, ()).count(2) >= 2} == {z}
    assert degrees[z] == (2, 2)
    occupied = set(packet_indices(*positions)) | set(range(start, tri.size()))
    for tet in tri.tetrahedra():
        names = {table.names[tet.vertex(i).index()] for i in range(4)}
        if 4 in names and names & registered:
            assert tet.index() in occupied
    others = set(refs) - registered - poles
    assert all(degrees[x] == before[x] for x in others)
    classes = Counter(degrees.get(x, ()) for x in registered)
    return sorted(classes.items())


if __name__ == '__main__':
    print(check_degrees())
