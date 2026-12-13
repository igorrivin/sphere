"""Retire arbitrary targets at one source while restoring the complete target-pole link."""

from collections import Counter, defaultdict
from random import Random

from verify_arbitrary_length_pole_routes import at, certify_port, edge, oriented, stock, table, vertices
from verify_link_disk_reactivation import reactivate
from verify_single_cone_slit import insert_cone


def patch_inside(tri, pole, perimeter, center):
    """Flood through link triangles without crossing any edge of the specified perimeter."""
    blocked = {frozenset(pair) for pair in zip(perimeter, perimeter[1:] + perimeter[:1])}
    interior_vertex = at(tri, center)
    neighbours = defaultdict(set)
    start = None
    for em in tri.vertex(at(tri, pole)).embeddings():
        tet, c = em.simplex(), em.vertex()
        if any(tet.vertex(i).index() == interior_vertex for i in range(4)):
            start = tet.index()
        for f in range(4):
            if f == c:
                continue
            side = frozenset(tet.vertex(i).index() for i in range(4) if i not in (c, f))
            if side not in blocked:
                neighbours[tet.index()].add(tet.adjacentTetrahedron(f).index())
    assert start is not None
    queue, region = [start], {start}
    for k in queue:
        for other in neighbours[k] - region:
            region.add(other)
            queue.append(other)
    return region


def check_link(tri, roles, live):
    actual = Counter()
    for em in tri.vertex(at(tri, roles['Q'])).embeddings():
        tet = em.simplex()
        actual[tuple(sorted(tet.vertex(c).index() for c in range(4) if c != em.vertex()))] += 1
    expected = Counter(tuple(sorted((at(tri, roles[p]), at(tri, roles['B'][i]),
                                     at(tri, roles['B'][j]))))
                       for p in ('U', 'H') for i, j in zip(live, live[1:] + live[:1]))
    assert actual == expected and all(v == 1 for v in actual.values())


def verify(n=15, seed=42):
    assert n >= 4
    tri, roles = stock(3, n)
    S, X, U, H = [roles['A'][1], roles['X'], roles['U'], roles['H']]
    initial = tri.size()
    live, archive = list(range(n + 1)), []
    order = live[1:-2]
    Random(seed).shuffle(order)
    for j in order:
        Q, B = roles['Q'], roles['B'][j]
        faces = table(tri)
        s, x, u, b, q = [at(tri, z) for z in (S, X, U, B, Q)]
        def flags(material):
            return [oriented(f, material) for f in faces[frozenset(material)]]
        target, = flags((u, x, b))
        ear, = flags((u, b, q))
        source = next(f for f in flags((s, x, u)) if edge(tri, f, 1, 2) == edge(tri, target, 0, 1))
        patch = [source, target, ear]
        outline = [('S', 'X', 'U'), ('U', 'X', 'B'), ('U', 'B', 'Q')]
        assert certify_port(tri, outline, patch) == 0
        center = insert_cone(tri, outline, patch)
        at_j = live.index(j)
        left = roles['B'][live[at_j - 1]]
        right = roles['B'][live[(at_j + 1) % len(live)]]
        perimeter = [at(tri, v) for v in (U, left, H, right)]
        region = patch_inside(tri, Q, perimeter, center)
        roles['Q'], retired, cost = reactivate(tri, Q, region, fan_tip=left)
        assert cost == 4
        live.remove(j)
        archive.append((B, center, retired))
        check_link(tri, roles, live)
    edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
    for b, center, retired in archive:
        for a, v in ((b, center), (S, center), (center, retired), (b, retired), (H, retired)):
            assert frozenset((at(tri, a), at(tri, v))) in edges
    total = tri.size()
    assert total == initial + 10 * len(order)
    tri.simplify()
    assert tri.isSphere()
    return len(order), total


if __name__ == '__main__':
    print(verify())
