"""Close both links along four-edge circles and recover every source pair."""

from itertools import count

from verify_matchings_on_bounded_degree_book_edges import (
    FaceTable, FourStationPacket, G, Q, U, V, build_matching, cap_fan, cyclic_equal, rings,
)
from verify_single_active_guard_harvests import subdivide_parallel_edges


def planted_matching(order):
    """Interlace one local chord with each freely permuted data chord."""
    g = len(order)
    assert sorted(order) == list(range(g))
    m = 4*g
    theta = {}
    for i, j in enumerate(order):
        for left, right in ((3*i, 3*i+2), (3*i+1, 3*g+j)):
            theta[left], theta[right] = right, left
    permutation = {}
    x = m-1
    while x not in permutation:
        permutation[x] = (m-1+len(permutation)) % m
        x = (theta[x]-1) % m
    assert len(permutation) == m
    return [permutation[i] for i in range(m-1)], theta


def region_tree(certificate, genus):
    """Record regions by the set of first-colour chords enclosing a boundary slot."""
    cuts = [sorted((a, b)) for pole, a, b in certificate if pole == U]
    joins = [sorted((a, b)) for pole, a, b in certificate if pole == G]
    assert len(cuts) == len(joins) == genus
    assert len({z for _, a, b in certificate for z in (a, b)}) == 4*genus
    for chords in (cuts, joins):
        for i, (a, b) in enumerate(chords):
            for c, d in chords[:i]:
                assert (a < c < b) == (a < d < b)

    def region(z):
        return tuple(i for i, (a, b) in enumerate(cuts) if a < z < b)

    graph = {}
    for a, b in joins:
        left, right = region(a), region(b)
        graph.setdefault(left, set()).add(right)
        graph.setdefault(right, set()).add(left)
    assert len(graph) == genus + 1
    visited = set()
    stack = [next(iter(graph))]
    while stack:
        v = stack.pop()
        if v not in visited:
            visited.add(v)
            stack.extend(graph[v] - visited)
    assert len(visited) == genus + 1


def check(order, certificate):
    g = len(order)
    region_tree(certificate, g)
    permutation, theta = planted_matching(order)
    tri, refs = build_matching(permutation, FourStationPacket(U))
    table = FaceTable(tri, refs)
    stations = [10001+6*j for j in range(4*g)]
    axis_by_station = {}
    for z in set(stations) | {v for _, z, w in certificate for v in (z, w)}:
        face, = table.lookup((G, U, z))
        axis_by_station[z] = table.edge_id(face, G, U)
    fresh = count(min(refs)-1, -1)
    recorded_axes = dict.fromkeys(axis_by_station[z] for z in stations)
    midpoints = {axis: next(fresh) for axis in recorded_axes}
    assert len(midpoints) == 2*g
    assert {axis_by_station[z] for _, z, _ in certificate} == set(midpoints)
    sphere, refs = subdivide_parallel_edges(tri, refs, G, U, midpoints)
    for apex, z, w in certificate:
        rail = V if apex == G else Q
        assert axis_by_station[z] == axis_by_station[w]
        mid = midpoints[axis_by_station[z]]
        table = FaceTable(sphere, refs)
        cycle = (rail, z, mid, w)
        faces = []
        for i, left in enumerate(cycle):
            face, = table.lookup((apex, left, cycle[(i+1) % 4]))
            faces.append(face)
        for i, left in enumerate(cycle):
            assert table.edge_id(faces[i-1], apex, left) == table.edge_id(faces[i], apex, left)
        cap_fan(sphere, refs, apex, cycle, faces, next(fresh))
    assert sphere.isValid() and sphere.isClosed() and sphere.size() == 584*g-106
    table = FaceTable(sphere, refs)
    marked = set(stations)
    assert any(cyclic_equal([v for v in rim if v in marked], stations)
               for rim in rings(sphere, refs, Q, V))
    direct = {frozenset(table.names[e.vertex(h).index()] for h in (0, 1)) for e in sphere.edges()}
    for i, j in theta.items():
        mid = midpoints[axis_by_station[stations[i]]]
        assert mid == midpoints[axis_by_station[stations[j]]]
        assert frozenset((mid, stations[i])) in direct and frozenset((mid, stations[j])) in direct
    size = sphere.size()
    sphere.simplify()
    assert sphere.isSphere()
    print(f'{size} tetrahedra, {2*g} marked pairs recovered, recognized sphere.')


if __name__ == '__main__':
    check((4, 0, 3, 1, 5, 2), (
        (U, 10001, 10013), (G, 10007, 10133), (U, 10019, 10031), (G, 10025, 10109),
        (G, 10037, 10049), (U, 10043, 10127), (U, 10061, 10115), (U, 10159, 10163),
        (G, 10161, 10177), (G, 10055, 10067), (U, 10143, 10179), (G, 10139, 10145),
    ))
    check((7, 1, 3, 8, 0, 5, 2, 9, 4, 6), (
        (U, 10001, 10013), (G, 10007, 10223), (U, 10019, 10031), (G, 10025, 10187),
        (G, 10037, 10049), (U, 10043, 10199), (U, 10115, 10193), (G, 10079, 10181),
        (U, 10073, 10085), (G, 10109, 10121), (U, 10245, 10309), (G, 10261, 10265),
        (U, 10263, 10305), (G, 10267, 10271), (U, 10269, 10299), (U, 10255, 10259),
        (G, 10257, 10297), (G, 10239, 10301), (G, 10243, 10247), (U, 10235, 10241),
    ))
