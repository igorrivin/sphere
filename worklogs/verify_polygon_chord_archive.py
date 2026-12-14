"""Read protected real polygon pairings after the two-pole sphere resolution."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_two_pole_polygon_resolution import R, compress, fold_bank_pairs


def matchings(indices):
    if not indices:
        yield ()
        return
    for j in range(1, len(indices), 2):
        for inner in matchings(indices[1:j]):
            for outer in matchings(indices[j + 1:]):
                yield ((indices[0], indices[j]), *inner, *outer)


def polygon(matching):
    g = len(matching)
    n = 4 * g
    w = [('w', s) for s in range(n)]
    mid = [('m', s) for s in range(n)]
    x = [('x', s) for s in range(n)]
    y = [('y', s) for s in range(n)]
    mate = [None] * n
    pairs = [(4 * i, 4 * i + 2) for i in range(g)]
    chords = [(2 * i + 1, 2 * j + 1) for i, j in matching]
    for i, j in [*pairs, *chords]:
        mate[i], mate[j] = j, i
    rows = []
    for s in range(n):
        t = (s + 1) % n
        rows.extend(((x[s], w[s], mid[s]), (x[s], mid[s], w[t])))
    for s in range(n):
        t = (s + 1) % n
        rows.extend(((w[t], x[t], x[s]), (x[s], x[t], y[t]), (x[s], y[t], y[s])))

    regions = [y]
    for i, j in chords:
        k, = [k for k, reg in enumerate(regions) if y[i] in reg and y[j] in reg]
        reg = regions.pop(k)
        a, b = sorted((reg.index(y[i]), reg.index(y[j])))
        u = ('u', i)
        regions.extend((reg[a:b + 1] + [u], reg[b:] + reg[:a + 1] + [u]))
    for k, reg in enumerate(regions):
        for a, b in zip(reg, reg[1:] + reg[:1]):
            rows.append((('region', k), a, b))

    surf = R.Triangulation2()
    surf.newTriangles(len(rows))
    pending = {}
    for k, face in enumerate(rows):
        for z in range(3):
            key = frozenset(face[j] for j in range(3) if j != z)
            if key not in pending:
                pending[key] = k, z
                continue
            l, h = pending.pop(key)
            P = R.Perm3(*(h if j == z else rows[l].index(face[j]) for j in range(3)))
            surf.triangle(k).join(z, surf.triangle(l), P)
    assert len(pending) == 2 * n
    for s, t in enumerate(mate):
        if s < t:
            for half in (0, 1):
                surf.triangle(2 * s + half).join(0, surf.triangle(2 * t + 1 - half), R.Perm3(1, 2))
    assert surf.isValid() and surf.isOrientable() and surf.eulerChar() == 2 - 2 * g
    L = surf.size()
    tri = R.Triangulation3()
    tri.newTetrahedra(2 * L)
    for k, face in enumerate(surf.triangles()):
        for z in range(3):
            P = face.adjacentGluing(z)
            l = face.adjacentTriangle(z).index()
            if (l, P[z]) < (k, z):
                continue
            for off in (0, L):
                tri.tetrahedron(off + k).join(z, tri.tetrahedron(off + l), R.Perm4(P[0], P[1], P[2], 3))
        tri.tetrahedron(k).join(3, tri.tetrahedron(k + L), R.Perm4())
    assert L == 28 * g
    return tri, L, mate


def read(tri, q, h, w):
    adj = defaultdict(set)
    for e in tri.edges():
        a, b = [e.vertex(i).index() for i in (0, 1)]
        if a != b:
            adj[a].add(b)
            adj[b].add(a)
    inside = (adj[q] & adj[h]) - {w}
    x = {a for a in inside & adj[w] if len(adj[a] & inside) >= 2}
    y = {a for a in inside - x if len(adj[a] & x) == 2}
    u = {a for a in inside - x - y if len(adj[a] & y) == 2}
    assert all(len(adj[a] & x) == 2 for a in x)
    assert all(len(adj[a] & y) == 2 for a in y)
    start = min(y)
    walk = [start, min(adj[start] & y)]
    while True:
        b, = (adj[walk[-1]] & y) - {walk[-2]}
        if b == start:
            break
        walk.append(b)
    assert len(walk) == len(y) == len(x) == 4 * len(u)
    return walk, {frozenset(adj[a] & y) for a in u}


def verify(matching):
    tri, L, mate = polygon(matching)
    g = len(matching)

    def role():
        return (tri.tetrahedron(0).vertex(3).index(),
                tri.tetrahedron(L).vertex(3).index(),
                tri.tetrahedron(0).vertex(1).index())

    def cap(off, i):
        q, h, w = role()
        mid = tri.tetrahedron(2 * i).vertex(2).index()
        ff = [tri.tetrahedron(off + 2 * i + k).triangle(0).index() for k in (0, 1)]
        first = tri.size()
        compress(tri, h if off else q, w, mid, *ff)
        return first

    def fold(off, i, center):
        fold_bank_pairs(tri, ([(off + 2 * i + k, 0) for k in (0, 1)],
                              [(center + k, 1) for k in (0, 1)]))

    remaining = [i for i, j in enumerate(mate) if i < j]
    for _ in range(g):
        a = remaining.pop(0)
        red = cap(0, a)
        b = next(i for i in remaining if tri.tetrahedron(2 * i).edge(3, 1) !=
                 tri.tetrahedron(2 * i + 1).edge(3, 2))
        remaining.remove(b)
        blue = cap(L, b)
        fold(0, b, blue)
        fold(L, a, red)

    assert tri.isValid() and tri.isOrientable() and not tri.isIdeal() and tri.size() == 64 * g
    walk, pairs = read(tri, *role())
    # The third triangle of each outer-ring block has its private y_s at corner 2.
    n = len(mate)
    actual_y = [tri.tetrahedron(2 * n + 3 * s + 2).vertex(2).index() for s in range(n)]
    assert pairs == {frozenset((actual_y[2 * i + 1], actual_y[2 * j + 1])) for i, j in matching}
    for order in (actual_y, actual_y[::-1]):
        k = order.index(walk[0])
        if walk == order[k:] + order[:k]:
            break
    else:
        raise AssertionError('Wrong boundary cycle')
    tri.simplify()
    assert tri.isSphere()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--max-genus', type=int, default=4)
    args = parser.parse_args()
    for genus in range(1, args.max_genus + 1):
        count = 0
        for matching in matchings(tuple(range(2 * genus))):
            verify(matching)
            count += 1
        print(f'Genus {genus}: all {count} archived matchings recognized.')
