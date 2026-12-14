"""Read both exterior registers of a transverse book and compress a true two-panel disk."""

from argparse import ArgumentParser
from collections import defaultdict
from random import Random

from verify_arbitrary_length_pole_routes import lift_banks, oriented
from verify_coidentifying_cohort_tips import between, panel, weld_transversely
from verify_single_rail_path_writes import polygon_stock
from verify_two_choice_meridian_splice import R, at, vertices


def bulk(permutation):
    n = len(permutation)
    tri, donor = polygon_stock(n), polygon_stock(n)
    host = [panel(tri, (0, 0), (0, 2), (i, 3)) for i in range(n)]
    other = [panel(donor, (0, 2), (i, 3), (0, 0)) for i in permutation]
    weld_transversely(tri, donor, host, other)
    assert tri.size() == 8 * n and tri.isValid() and tri.isOrientable()
    return tri


def register(tri, centre, opposite, endpoint):
    rail, = between(tri, centre, opposite)
    result = []
    for emb in rail.embeddings():
        tet, perm = emb.simplex(), emb.vertices()
        assert tet.vertex(perm[2]).index() == endpoint
        c = next(perm[i] for i in (0, 1) if tet.vertex(perm[i]).index() == centre)
        result.append(tet.edge(c, perm[2]).index())
    return result


def cyclic(word):
    return min(tuple(xs[k:] + xs[:k]) for xs in (word, word[::-1]) for k in range(len(xs)))


def read(tri, perm):
    n = len(perm)
    h, r, d, u = (at(tri, f) for f in ((0, 2), (n, 2), (0, 3), (7 * n, 0)))
    a, b = register(tri, h, r, d), register(tri, d, u, h)
    assert len(a) == len(b) == len(set(a)) == n and set(a) == set(b)
    # Original host and donor flags verify the result of the label-free register walks.
    source = [tri.tetrahedron(i).edge(2, 3).index() for i in range(n)]
    target = [tri.tetrahedron(4 * n + i).edge(0, 3).index() for i in range(n)]
    assert cyclic(a) == cyclic(source) and cyclic(b) == cyclic(target)
    assert all(source[i] == target[j] for i, j in enumerate(perm))
    return source


def cells(tri, q, h, d, labels):
    result = defaultdict(lambda: defaultdict(list))
    for f in tri.triangles():
        vs = vertices(f, 3)
        if set(vs) == {q, h, d}:
            dirs = tuple(f.edge(vs.index(v)).index() for v in (d, h))
            root = labels.index(f.edge(vs.index(q)).index())
            result[dirs][root].append(f.index())
    return result


def compress(tri, q, a, b, face_i, face_j):
    first, second = (tri.triangle(j) for j in (face_i, face_j))
    pairs = [[f.edge(vertices(f, 3).index(v)).index() for v in (q, a, b)]
             for f in (first, second)]
    assert pairs[0][0] != pairs[1][0] and pairs[0][1:] == pairs[1][1:]
    banks = lift_banks(tri, [oriented(first, (q, a, b)), oriented(second, (q, b, a))])
    for (k, cs), _ in banks:
        tri.tetrahedron(k).unjoin(cs[3])
    start = tri.size()
    tri.newTetrahedra(4)

    def new(bank, face):
        return tri.tetrahedron(start + 2 * bank + face)

    for shore in (0, 1):
        for facet in (2, 3):
            new(shore, 0).join(facet, new(shore, 1), R.Perm4())
    for i in (0, 1):
        new(0, i).join(1, new(1, i), R.Perm4())
    for i, sides in enumerate(banks):
        ds = (1, 2, 3, 0) if i == 0 else (1, 3, 2, 0)
        for shore, (k, cs) in enumerate(sides):
            tri.tetrahedron(k).join(cs[3], new(shore, i), R.Perm4(*(ds[cs.index(c)] for c in range(4))))
    assert tri.isValid() and tri.isOrientable() and tri.size() == start + 4


def verify(permutation, recognise):
    n = len(permutation)
    tri = bulk(permutation)
    q, h, d = (at(tri, f) for f in ((0, 0), (0, 2), (0, 3)))
    labels = read(tri, permutation)
    assert tri.vertex(q).buildLink().eulerChar() == 4 - 2 * n
    if recognise:
        assert tri.recogniseHandlebody() == n - 1
    before, = cells(tri, q, h, d, labels).values()
    assert len(before) == n and all(len(ff) == 2 for ff in before.values())
    # Test every bank combination, including the off-diagonal copies of the unused mates.
    i, j = 0, n // 2
    full = False
    for f in before[i]:
        for g in before[j]:
            cut = R.Triangulation3(tri)
            compress(cut, q, h, d, f, g)
            q1, h1, d1 = (at(cut, flag) for flag in ((0, 0), (0, 2), (0, 3)))
            assert cut.vertex(q1).buildLink().eulerChar() == 6 - 2 * n
            after = cells(cut, q1, h1, d1, read(cut, permutation))
            assert len(between(cut, q1, h1)) == len(between(cut, q1, d1)) == 2
            assert all(sum(len(v.get(k, ())) for v in after.values()) == 2 + int(k in (i, j))
                       for k in range(n))
            assert sum(bool(v.get(i)) and bool(v.get(j)) for v in after.values()) >= 2
            full |= sum(bool(v.get(i) or v.get(j)) for v in after.values()) == 4
            if recognise:
                assert cut.recogniseHandlebody() == n - 2
    assert full


def pocket_book(count):
    tri = R.Triangulation3()
    seams, tips = [], []
    for _ in range(count):
        bead = polygon_stock(3)
        _, face_id = panel(bead, (0, 0), (0, 2), (0, 3))
        em = bead.triangle(face_id).embedding(0)
        tet, f = em.simplex(), em.face()
        p, off = tet.adjacentGluing(f), tri.size()
        seams.append((off + tet.index(), f, off + tet.adjacentTetrahedron(f).index(), p))
        tet.unjoin(f)
        tri.insertTriangulation(bead)
        tips.append((off + 1, 3))
    for i, (k, f, _, p) in enumerate(seams):
        tri.tetrahedron(k).join(f, tri.tetrahedron(seams[(i + 1) % count][2]), p)
    k, f, _, _ = seams[0]
    return tri, tips, tri.tetrahedron(k).triangle(f).index()


def reference_bulk(permutation):
    n = len(permutation)
    tri, tips, guard = pocket_book(n)
    donor, sites, mate = pocket_book(n)
    q, h, ref = (0, 0), (0, 2), (0, 3)
    first = [panel(tri, q, h, item) for item in tips]
    other = [panel(donor, q, sites[j], h) for j in permutation]
    first.append((tuple(at(tri, f) for f in (q, h, ref)), guard))
    other.append((tuple(at(donor, f) for f in (q, ref, h)), mate))
    weld_transversely(tri, donor, first, other)
    assert tri.size() == 24 * n and tri.isValid() and tri.isOrientable()
    return tri


def reference_read(tri, n):
    q, h, d = (at(tri, f) for f in ((0, 0), (0, 2), (0, 3)))
    guard = tri.tetrahedron(0).edge(2, 3)
    words = {h: [], d: []}
    for emb in guard.embeddings():
        tet, perm = emb.simplex(), emb.vertices()
        tip = tet.vertex(perm[2]).index()
        if tip in words:
            opposite, = [perm[j] for j in (0, 1) if tet.vertex(perm[j]).index() != tip]
            words[tip].append(tet.edge(opposite, perm[2]).index())
    assert all(len(w) == len(set(w)) == n for w in words.values())
    assert set(words[h]) == set(words[d]) and guard.index() not in words[h]
    return q, h, d, guard.index(), words[d], words[h]


def verify_reference(permutation, recognise):
    n = len(permutation)
    tri = reference_bulk(permutation)

    def check_reading(t):
        q, h, d, ref, source, target = reference_read(t, n)
        host = [t.tetrahedron(12 * i + 1).edge(2, 3).index() for i in range(n)]
        donor = [t.tetrahedron(12 * n + 12 * i + 1).edge(2, 3).index() for i in range(n)]
        assert cyclic(source) == cyclic(host) and cyclic(target) == cyclic(donor)
        assert all(host[i] == donor[j] for i, j in enumerate(permutation))
        return q, h, d, cells(t, q, h, d, host + [ref])

    q, h, d, bins = check_reading(tri)
    start, = bins.values()
    assert len(start[n]) == 2 * n and all(len(start[i]) == 2 for i in range(n))
    assert tri.vertex(q).buildLink().eulerChar() == 2 - 2 * n
    if recognise:
        assert tri.recogniseHandlebody() == n
    compress(tri, q, h, d, start[n][0], start[0][0])
    q1, _, _, _ = check_reading(tri)
    assert tri.vertex(q1).buildLink().eulerChar() == 4 - 2 * n
    if recognise:
        assert tri.recogniseHandlebody() == n - 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--max-width", type=int, default=6)
    parser.add_argument("--recognise", action="store_true")
    opts = parser.parse_args()
    rng = Random(217)
    for width in range(3, opts.max_width + 1):
        order = list(range(width))
        verify(order, opts.recognise)
        rng.shuffle(order)
        verify(order, opts.recognise)
        verify_reference(order, opts.recognise)
        print(f"width {width}: exterior edge words survive all four first-compression bank choices")
