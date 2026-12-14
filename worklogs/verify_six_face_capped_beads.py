"""Verify the six-face ball and the permutation formula for its lookup vertex link."""

from itertools import permutations

from verify_bulk_permutation_edge_registers import R, cells, compress, reference_bulk, reference_read


def capped_ball():
    tri = reference_bulk([0, 1, 2])
    q, h, d, ref, _, _ = reference_read(tri, 3)
    rims = [tri.tetrahedron(12 * i + 1).edge(2, 3).index() for i in range(3)]
    slots, = cells(tri, q, h, d, rims + [ref]).values()
    compress(tri, q, h, d, slots[3][0], slots[0][0])
    q, _, _, ref, _, _ = reference_read(tri, 3)
    seams = []
    for em in tri.edge(ref).embeddings():
        tet, perm = em.simplex(), em.vertices()
        if tet.vertex(perm[2]).index() == q:
            seams.append((tet.index(), perm[3]))
    for index, face in seams:
        tri.tetrahedron(index).unjoin(face)
    parts = tri.triangulateComponents()
    assert sorted(item.size() for item in parts) == [24, 24, 28]
    ball, = [item for item in parts if item.size() == 28]
    assert ball.isBall() and ball.countBoundaryTriangles() == 6
    return ball


def ports(ball):
    # Finite face table of the capped component, with Q,H,D,X,Y = 0,1,2,3,7.
    faces = (2, 8, 28, 33, 54, 58)
    wanted = [
        ((0, 2, 3), (5, 2, 1)), ((0, 3, 2), (5, 7, 2)),
        ((0, 1, 7), (23, 21, 20)), ((0, 7, 1), (23, 0, 21)),
        ((0, 1, 2), (40, 1, 0)), ((0, 2, 1), (40, 20, 7)),
    ]
    ports = []
    for face, expected in zip(faces, wanted):
        obj = ball.triangle(face)
        actual = tuple(tuple(f(i).index() for i in range(3)) for f in (obj.vertex, obj.edge))
        assert obj.isBoundary() and actual == expected
        em = obj.embedding(0)
        tet, facet = em.simplex(), em.face()
        corners = [tet.vertex(i).index() if i != facet else None for i in range(4)]
        ports.append((tet.index(), facet, corners))
    return [(src, dst) for src, dst in zip(ports[::2], ports[1::2])]


def cycles(perm):
    unseen = set(range(len(perm)))
    total = 0
    while unseen:
        total += 1
        i = next(iter(unseen))
        while i in unseen:
            unseen.remove(i)
            i = perm[i]
    return total


def verify(ball, templates, a, b, c):
    p = len(a)
    tri = R.Triangulation3()
    for _ in a:
        tri.insertTriangulation(ball)
    for pairing, (src, dst) in zip((a, b, c), templates):
        k, facet, old = src
        other, _, new = dst
        match = R.Perm4(*(new.index(v) for v in old))
        for i, j in enumerate(pairing):
            tri.tetrahedron(28 * i + k).join(facet, tri.tetrahedron(28 * j + other), match)
    q_node = ball.vertex(0).embedding(0)
    q = tri.tetrahedron(q_node.simplex().index()).vertex(q_node.face())
    chi = cycles(a) + cycles(b) + cycles([a.index(c[i]) for i in range(p)])
    chi += cycles([b[c[i]] for i in range(p)]) - 2 * p
    ribbon_chi = cycles(a) + cycles(b) + cycles([a[b[i]] for i in range(p)]) - p
    assert tri.isValid() and tri.isOrientable() and tri.countComponents() == 1
    assert q.buildLink().eulerChar() == chi <= ribbon_chi
    if tuple(c) != tuple(a):
        return
    assert chi == ribbon_chi
    ideal = [v.buildLink().eulerChar() for v in tri.vertices() if v.isIdeal()]
    assert ideal == ([chi, chi] if chi < 2 else [])
    assert tri.homology().rank() == 2 - chi
    if chi == 2:
        tri.simplify()
        assert tri.isSphere()


if __name__ == '__main__':
    model = capped_ball()
    templates = ports(model)
    count = 0
    for a, b in [
        ((1, 2, 0), (2, 0, 1)),
        ((1, 2, 3, 0), (3, 2, 0, 1)),
        ((1, 2, 0, 4, 5, 3), (3, 5, 1, 4, 0, 2)),
    ]:
        others = permutations(range(len(a))) if len(a) < 6 else (a, b, tuple(range(6)))
        for c in others:
            verify(model, templates, a, b, c)
            count += 1
    print(f'Verified the capped ball and {count} closures, including the sharp suspension cases.')
