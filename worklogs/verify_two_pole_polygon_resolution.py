"""Resolve a one-vertex one-face polygon by dual compressions and two disk folds."""

from argparse import ArgumentParser
from random import Random

from verify_bulk_permutation_edge_registers import R, compress


def sample_word(genus, seed):
    """Pair sides until the orientable 4g-gon has one vertex."""
    rng = Random(seed)
    n = 4 * genus
    sides = list(range(n))
    while True:
        rng.shuffle(sides)
        mate = [None] * n
        for i, j in zip(sides[::2], sides[1::2]):
            mate[i], mate[j] = j, i
        seen = {0}
        i = (mate[0] + 1) % n
        while i not in seen:
            seen.add(i)
            i = (mate[i] + 1) % n
        if len(seen) == n:
            return mate


def double_fan(mate):
    """Each side has a private true midpoint shared with its mate."""
    n = len(mate)
    tri = R.Triangulation3()
    tri.newTetrahedra(4 * n)

    def tet(pole, side, half):
        return tri.tetrahedron(2 * n * pole + 2 * side + half)

    for pole in (0, 1):
        for i, j in enumerate(mate):
            for k in (0, 1):
                # Local corners are face centre, start, end, pole.
                nxt, h = (i, 1) if k == 0 else ((i + 1) % n, 0)
                tet(pole, i, k).join(1, tet(pole, nxt, h), R.Perm4(1, 2))
                if i < j:
                    tet(pole, i, k).join(0, tet(pole, j, 1 - k), R.Perm4(1, 2))
                if pole == 0:
                    tet(0, i, k).join(3, tet(1, i, k), R.Perm4())
    return tri


def values(tri, n):
    q = tri.tetrahedron(0).vertex(3).index()
    h = tri.tetrahedron(2 * n).vertex(3).index()
    w = tri.tetrahedron(0).vertex(1).index()
    return q, h, w


def half_faces(tri, n, pole, side):
    return [tri.tetrahedron(2 * n * pole + 2 * side + k).triangle(0) for k in (0, 1)]


def directions(tri, n, pole, side):
    return [tri.tetrahedron(2 * n * pole + 2 * side + k).edge(3, 1 + k).index()
            for k in (0, 1)]


def cap(tri, n, pole, side):
    q, h, w = values(tri, n)
    m = tri.tetrahedron(2 * side).vertex(2).index()
    f, g = half_faces(tri, n, pole, side)
    start = tri.size()
    compress(tri, (q, h)[pole], w, m, f.index(), g.index())
    return start


def fold_bank_pairs(tri, pairs):
    pending = []
    for first, second in pairs:
        sides = [[], []]
        for k, face in (first, second):
            tet = tri.tetrahedron(k)
            mate = tet.adjacentTetrahedron(face)
            other_face = tet.adjacentGluing(face)[face]
            for group, (item, slot) in zip(sides, ((tet, face), (mate, other_face))):
                names = [None if v == slot else item.vertex(v).index() for v in range(4)]
                group.append((item.index(), slot, names))
        pending.extend(sides)
    for pair in pairs:
        for k, f in pair:
            tri.tetrahedron(k).unjoin(f)
    for (k, f, source), (j, _, target) in pending:
        assert len(set(source)) == 4 and set(source) == set(target)
        perm = R.Perm4(*(target.index(v) for v in source))
        tri.tetrahedron(k).join(f, tri.tetrahedron(j), perm)


def fold(tri, n, pole, side, cap_index):
    # First pair is seen from this polygon occurrence on both half-edges.
    # Second pair is seen from shore zero of the opposite two-edge cap.
    outer = [(2 * n * pole + 2 * side + k, 0) for k in (0, 1)]
    inner = [(cap_index + k, 1) for k in (0, 1)]
    fold_bank_pairs(tri, (outer, inner))


def verify(genus, seed):
    mate = sample_word(genus, seed)
    tri = double_fan(mate)
    n = len(mate)
    left = [i for i, j in enumerate(mate) if i < j]
    assert tri.isValid() and tri.isOrientable()
    for step in range(genus):
        assert all(len(set(directions(tri, n, pole, i))) == 1 for pole in (0, 1) for i in left)
        a = left[0]
        red = cap(tri, n, 0, a)
        b = next(i for i in left if i != a and len(set(directions(tri, n, 0, i))) == 2)
        blue = cap(tri, n, 1, b)
        assert len(set(directions(tri, n, 1, a))) == 2
        fold(tri, n, 0, b, blue)
        fold(tri, n, 1, a, red)
        left.remove(a)
        left.remove(b)
        q, h, _ = values(tri, n)
        assert tri.isValid() and tri.isOrientable() and tri.countComponents() == 1
        for v in tri.vertices():
            expected = 2 - 2 * (genus - step - 1) if v.index() in (q, h) else 2
            assert v.buildLink().eulerChar() == expected
        assert tri.homology().rank() == 2 * (genus - step - 1)
    assert tri.size() == 24 * genus
    tri.simplify()
    assert tri.isSphere()


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--max-genus', type=int, default=6)
    p.add_argument('--samples', type=int, default=3)
    args = p.parse_args()
    for genus in range(1, args.max_genus + 1):
        for seed in range(args.samples):
            verify(genus, seed)
        print(f'Genus {genus}: recognized {args.samples} resolved spheres at {24 * genus} tetrahedra.')
