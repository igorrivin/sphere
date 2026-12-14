"""Sew spherical cylinders with numerical orders specified independently at both ends."""

from collections import Counter

from verify_direct_exterior_permutation_tags import R, between, cyclic


# The fixed triple tile obtained by bisecting both numerical interblock gaps.
SIGNATURE = (
    '-cCbLLvPLrwrwLOzvrwLvgvAwAKfMPzzMKKvwgfjyHQwAvszzPswQKckAQQwHQckLPLPQcc'
    'aeahahaiamaqapataqaoasaEaIaMazaKaLazaJaDaTaEaHaWaRaZaYa1a2a4aPa-aTaabVabbbb'
    'ZaXadbgb+alb5ambib+aqbqb9apbjbbbobibhblbjbjbnbobnbnbmbsbsbsbtbrbrbwbvbxbxb'
    'AbAbzbBbBbBbaaaavaavaavvaaavatgvcaboavaaaaaoacacaaobaafafaagaaoilcbbofffbb'
    'bbgtttpooafafaafaaf'
)
PORTS = (
    ((88, 53, 89, 128, 110, 153), (155, 175, 139, 169, 73, 114)),
    ((21, 39, 30, 14, 102, 148), (104, 66, 106, 150, 177, 179)),
)
PRIVATE_MIDPOINTS = ((12, 24), (6, 16))
READERS = ((2, 7), (1, 4))
INTERIOR_TAGS = (3, 13, 11)


def vertex_flag(v):
    em = v.embedding(0)
    return em.simplex().index(), em.face()


def port_pairs(tile, end):
    first, second = PORTS[end]
    private, image = PRIVATE_MIDPOINTS[end]
    pairs = []
    def corners(f):
        return [f.vertex(j).index() for j in range(3)]

    others = {frozenset(corners(tile.triangle(j))): tile.triangle(j) for j in second}
    for index in first:
        face = tile.triangle(index)
        names = [image if v == private else v for v in corners(face)]
        other = others.pop(frozenset(names))
        em, op = face.embedding(0), other.embedding(0)
        a, b = em.simplex(), op.simplex()
        permutation = {}
        for j in range(4):
            if j == em.face():
                permutation[j] = op.face()
            else:
                v = a.vertex(j).index()
                target = image if v == private else v
                permutation[j], = [k for k in range(4) if k != op.face() and b.vertex(k).index() == target]
        pairs.append((a.index(), em.face(), b.index(), R.Perm4(*(permutation[j] for j in range(4)))))
    assert not others
    return pairs


def check_tile(tile):
    assert tile.isValid() and tile.isOrientable() and tile.isConnected() and tile.size() == 92
    assert [b.eulerChar() for b in tile.boundaryComponents()] == [2, 2]
    reduced = R.Triangulation3(tile)
    reduced.simplify()
    assert reduced.group().countGenerators() == 0
    all_faces = []
    for ports, mids in zip(PORTS, PRIVATE_MIDPOINTS):
        boundaries = []
        for ids, midpoint in zip(ports, mids):
            faces = [tile.triangle(j) for j in ids]
            assert all(f.isBoundary() for f in faces)
            vertices = {f.vertex(j).index() for f in faces for j in range(3)}
            edges = Counter(f.edge(j).index() for f in faces for j in range(3))
            assert len(vertices)-len(edges)+len(faces) == 1 and max(edges.values()) == 2
            boundary = {e for e, degree in edges.items() if degree == 1}
            ends = Counter(tile.edge(e).vertex(i).index() for e in boundary for i in range(2))
            assert len(boundary) == 6 and set(ends.values()) == {2}
            assert vertices-set(ends) == {midpoint}
            boundaries.append(boundary)
            all_faces += list(ids)
        assert boundaries[0] == boundaries[1]
    assert len(set(all_faces)) == 24 == sum(b.countTriangles() for b in tile.boundaryComponents())
    boundary_number = {v.index(): b.index() for b in tile.boundaryComponents() for v in b.vertices()}
    for ends in ((10, 9), (14, 5)):
        edge, = between(tile, *ends)
        assert edge.degree() == 1 and not edge.isBoundary()
        assert len({boundary_number[v] for v in ends}) == 2


def check_through_arcs(tile):
    # Complete both outside spheres by balls. The two old through arcs and
    # an unknotted two-edge path in each cap form the closure knot.
    tri = R.Triangulation3(tile)
    knot = []
    for a, b in ((10, 9), (14, 5)):
        edge, = between(tri, a, b)
        knot.append((edge.front().simplex().index(), edge.front().face()))
    end_flags = [[vertex_flag(tri.vertex(i)) for i in row] for row in ((10, 14), (9, 5))]
    sectors, boundary_edges = [], {}
    for triangle in tri.triangles():
        if not triangle.isBoundary():
            continue
        em = triangle.embedding(0)
        tet, facet = em.simplex(), em.face()
        corners = [c for c in range(4) if c != facet]
        j = len(sectors)
        sectors.append((tet.index(), facet, corners))
        for f in range(3):
            a, b = [corners[c] for c in range(3) if c != f]
            mapping = tet.edgeMapping(R.Edge3.edgeNumber[a][b])
            germ = j, f, corners.index(mapping[0]), corners.index(mapping[1])
            boundary_edges.setdefault(tet.edge(a, b).index(), []).append(germ)
    start = tri.size()
    tri.newTetrahedra(len(sectors))
    for j, (k, facet, corners) in enumerate(sectors):
        perm = R.Perm4(*(3 if c == facet else corners.index(c) for c in range(4)))
        tri.tetrahedron(k).join(facet, tri.tetrahedron(start+j), perm)
    for (i, f, a, b), (j, h, c, d) in boundary_edges.values():
        mapping = {f: h, a: c, b: d, 3: 3}
        tri.tetrahedron(start+i).join(f, tri.tetrahedron(start+j),
                                      R.Perm4(*(mapping[s] for s in range(4))))
    closed = R.Triangulation3(tri)
    closed.simplify()
    assert closed.isSphere()
    cones = {tri.tetrahedron(j).vertex(3).index() for j in range(start, tri.size())}
    for flags in end_flags:
        ends = [tri.tetrahedron(k).vertex(c).index() for k, c in flags]
        apex, = [v for v in cones if all(between(tri, v, w) for w in ends)]
        for w in ends:
            edge, = between(tri, apex, w)
            knot.append((edge.front().simplex().index(), edge.front().face()))
    while knot:
        def ready(flag):
            k, c = flag
            e = tri.tetrahedron(k).edge(c)
            return (e.vertex(0) == e.vertex(1)) == (len(knot) == 1)

        flag = next(f for f in knot if ready(f))
        knot.remove(flag)
        k, c = flag
        tri.pinchEdge(tri.tetrahedron(k).edge(c))
    tri.simplify()
    assert tri.recogniseHandlebody() == 1


def sew(second_order):
    n = len(second_order)
    assert n >= 2 and sorted(second_order) == list(range(n))
    tile = R.Triangulation3.fromIsoSig(SIGNATURE)
    check_tile(tile)
    total = R.Triangulation3()
    for _ in range(n):
        total.insertTriangulation(tile)
    width = tile.size()
    for end, order in enumerate((list(range(n)), list(second_order))):
        pairs = port_pairs(tile, end)
        for current, following in zip(order, order[1:] + order[:1]):
            for a, f, b, perm in pairs:
                total.tetrahedron(width*current+a).join(f, total.tetrahedron(width*following+b), perm)
    assert total.isValid() and total.isConnected() and total.isClosed() and total.isOrientable()

    def at(copy, vertex):
        k, c = vertex_flag(tile.vertex(vertex))
        return total.tetrahedron(width*copy+k).vertex(c).index()

    # One fixed tag per tile suffices to read the two cyclic word orders.
    tag_sets = [{at(i, tag): i for i in range(n)} for tag in INTERIOR_TAGS]
    assert len({v for names in tag_sets for v in names}) == n*len(INTERIOR_TAGS)
    for end, expected in enumerate((list(range(n)), list(second_order))):
        a, b = READERS[end]
        for v in (a, b):
            assert all(at(i, v) == at(0, v) for i in range(n))
        rail, = between(total, at(0, a), at(0, b))
        for names in tag_sets:
            row = [names[v] for em in rail.embeddings()
                   if (v := em.simplex().vertex(em.vertices()[2]).index()) in names]
            assert len(row) == n and cyclic(row) == cyclic(expected), (row, expected)
    return total


if __name__ == '__main__':
    check_through_arcs(R.Triangulation3.fromIsoSig(SIGNATURE))
    for order in ((2, 0, 3, 1), (1, 3, 0, 5, 2, 4)):
        tri = sew(order)
        reduced = R.Triangulation3(tri)
        reduced.simplify()
        group = reduced.group()
        assert group.countGenerators() == len(order)-1 and group.countRelations() == 0
        print(f'{len(order)} labels recovered across {tri.size()} tetrahedra; '
              f'closed fundamental group free of rank {len(order)-1}.')
