"""Fill a matched surface suspension while keeping two common true directions at every live packet."""

from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from random import Random

from verify_arbitrary_length_pole_routes import R, at, lift_banks
from verify_folding_an_embedded_bigon import fold_bigon


def marked_surface(matching):
    # At slot k the two successive darts are 2k,2k+1. Face successor is
    # vertex successor after the edge pairing, giving this one polygon.
    darts = [d for k, partner in enumerate(matching) for d in (2*k, 2*partner+1)]
    width = len(darts)
    rows = []
    for j in range(width):
        nxt = (j+1) % width
        corners = [('W', j), ('W', nxt), ('T', nxt), ('O', 0), ('T', j)]
        rows.extend((corners[i], corners[(i+1) % 5], ('S', j)) for i in range(5))
    surface = R.Triangulation2()
    surface.newTriangles(len(rows))
    boundary = {}
    for i, row in enumerate(rows):
        for f in range(3):
            key = frozenset(v for c, v in enumerate(row) if c != f)
            if key not in boundary:
                boundary[key] = (i, f)
                continue
            j, g = boundary.pop(key)
            gluing = R.Perm3(*(g if c == f else rows[j].index(v) for c, v in enumerate(row)))
            surface.triangle(i).join(f, surface.triangle(j), gluing)
    assert len(boundary) == width
    sites = {d: (5*j, 0, 1) for j, d in enumerate(darts)}
    for d, flag in sites.items():
        other = 2*matching[d//2] + d%2
        if d < other:
            surface.triangle(flag[0]).join(2, surface.triangle(sites[other][0]), R.Perm3(0, 1))
    assert surface.isValid() and surface.isOrientable() and surface.isClosed()
    assert surface.eulerChar() == 2 - len(matching)
    labels = {v: (i, c) for i, row in enumerate(rows) for c, v in enumerate(row)}
    tags = [labels['T', darts.index(d)] for d in range(width)]
    return surface, labels['W', 0], labels['O', 0], tags, sites


def suspension(surface):
    tri = R.Triangulation3()
    n = surface.size()
    tri.newTetrahedra(2*n)
    for side in (0, n):
        for t in surface.triangles():
            i = t.index()
            for f in range(3):
                j, p = t.adjacentTriangle(f).index(), t.adjacentGluing(f)
                if (i, f) < (j, p[f]):
                    tri.tetrahedron(side+i).join(f, tri.tetrahedron(side+j), R.Perm4(p[0], p[1], p[2], 3))
    for i in range(n):
        tri.tetrahedron(i).join(3, tri.tetrahedron(n+i), R.Perm4())
    return tri


def working_faces(tri, apex, station):
    result = {}
    for f in tri.triangles():
        vs = [f.vertex(j).index() for j in range(3)]
        if sorted(vs) != sorted((apex, station, station)):
            continue
        q = vs.index(apex)
        label = f.edge(q).index()
        directions = tuple(f.edge(i).index() for i in range(3) if i != q)
        result.setdefault(label, []).append((f.index(), directions))
    return result


def monogon(tri, face, apex):
    """Insert the two caps at a one-edge loop based at a single direction."""
    f = tri.triangle(face)
    em = f.embedding(0)
    tet, facet = em.simplex(), em.face()
    q, = [c for c in range(4) if c != facet and tet.vertex(c).index() == apex]
    w, v = [c for c in range(4) if c not in (facet, q)]
    assert tet.edge(q, w) == tet.edge(q, v)
    p, other = tet.adjacentGluing(facet), tet.adjacentTetrahedron(facet)
    first = (q, w, v, facet)
    second = tuple(p[c] for c in first)
    tet.unjoin(facet)
    start = tri.size()
    a, b = tri.newTetrahedra(2)
    for cell in (a, b):
        cell.join(2, cell, R.Perm4(2, 3))
    a.join(1, b, R.Perm4())
    perm = (1, 2, 3, 0)
    for old, cs, new in ((tet, first, a), (other, second, b)):
        old.join(cs[-1], new, R.Perm4(*(perm[cs.index(c)] for c in range(4))))
    assert tri.isValid() and tri.isOrientable()
    return start


def two_edge_cap(tri, faces, q, first_ray):
    flags = []
    for i, index in enumerate(faces):
        em = tri.triangle(index).embedding(0)
        tet, f = em.simplex(), em.face()
        c, = [j for j in range(4) if f != j and tet.vertex(j).index() == q]
        u, v = [j for j in range(4) if j not in (c, f)]
        if tet.edge(c, u).index() != first_ray:
            u, v = v, u
        assert tet.edge(c, u).index() == first_ray != tet.edge(c, v).index()
        flags.append((tet.index(), f, (c, v, u) if i else (c, u, v)))
    banks = lift_banks(tri, flags)
    for (k, cs), _ in banks:
        tri.tetrahedron(k).unjoin(cs[3])
    start = tri.size()
    tri.newTetrahedra(4)

    def child(shore, side):
        return tri.tetrahedron(start + 2*shore + side)

    for shore in (0, 1):
        for f in (2, 3):
            child(shore, 0).join(f, child(shore, 1), R.Perm4())
    for i, sides in enumerate(banks):
        child(0, i).join(1, child(1, i), R.Perm4())
        perm = (1, 3, 2, 0) if i else (1, 2, 3, 0)
        for shore, (k, cs) in enumerate(sides):
            tri.tetrahedron(k).join(cs[3], child(shore, i), R.Perm4(*(perm[cs.index(c)] for c in range(4))))
    assert tri.isValid() and tri.isOrientable()
    return start


def rail_rows(tri, q, w, tags):
    names = {v: i for i, v in enumerate(tags)}
    rows = []
    for e in tri.edges():
        if {e.vertex(0).index(), e.vertex(1).index()} != {q, w}:
            continue
        labels = []
        for em in e.embeddings():
            tip = em.simplex().vertex(em.vertices()[2]).index()
            if tip in names:
                labels.append(names[tip])
        rows.append(labels)
    return rows


def verify(permutation, recognise=False):
    m = len(permutation)
    assert m >= 1 and set(permutation) == set(range(m))
    mate = [None] * (2*m + 2)
    mate[0], mate[m+1] = m+1, 0
    for i, dest in enumerate(permutation, 1):
        j = m+2+dest
        mate[i], mate[j] = j, i
    surface, station, centre, tags, sites = marked_surface(mate)
    tri = suspension(surface)
    pole_flags = [(0, 3), (surface.size(), 3), station]
    initial = tri.size()

    def poles():
        return [at(tri, f) for f in pole_flags]

    def label(d):
        k, a, b = sites[d]
        return tri.tetrahedron(k).edge(a, b).index()

    def lookup(q, w, dart):
        row, = working_faces(tri, q, w)[label(dart)]
        return row

    q, h, w = poles()
    cal = monogon(tri, lookup(q, w, 0)[0], q)
    expected_singletons = set()
    for i in range(1, m+1):
        q, h, w = poles()
        assert tri.vertex(q).linkEulerChar() == 2-2*(m-i+1)
        assert tri.vertex(h).linkEulerChar() == 2-2*(m-i+2)
        available = working_faces(tri, q, w)
        first, second = (available[label(2*i+j)][0] for j in (0, 1))
        axes = set(first[1])
        assert len(axes) == 2
        for j in range(2*i, 2*m+2):
            row, = available[label(j)]
            assert set(row[1]) == axes
        pair_cap = two_edge_cap(tri, (first[0], second[0]), q, first[1][0])
        q, h, w = poles()
        hcap = monogon(tri, lookup(h, w, 2*i+1)[0], h)
        q, h, w = poles()
        mouth, directions = lookup(h, w, 2*i)
        assert len(set(directions)) == 2
        disk = [mouth, *[tri.tetrahedron(k).triangle(1).index()
                         for k in (pair_cap, pair_cap+1, hcap)]]
        fold_bigon(tri, disk, h, w)
        q, h, w = poles()
        positions = [at(tri, f) for f in tags]
        expected_singletons.update((2*i+1, 2*mate[i]+1))
        rows = rail_rows(tri, q, w, positions)
        assert {row[0] for row in rows if len(row) == 1} == expected_singletons
        assert sorted(v for row in rows for v in row) == list(range(len(tags)))
        assert len(rail_rows(tri, h, w, positions)) == 1
        # Every original radial corner marker still appears in the face clock.
        clock, = rail_rows(tri, q, at(tri, centre), positions)
        assert set(clock) == set(range(len(tags))) and len(clock) == len(tags)

    q, h, w = poles()
    assert tri.vertex(q).linkEulerChar() == 2 and tri.vertex(h).linkEulerChar() == 0
    final_cap = monogon(tri, lookup(h, w, 1)[0], h)
    for apex_flag, dart, cap_start in ((pole_flags[0], 1, final_cap), (pole_flags[1], 0, cal)):
        apex, w = at(tri, apex_flag), at(tri, station)
        mouth, dirs = lookup(apex, w, dart)
        assert len(set(dirs)) == 2
        fold_bigon(tri, [mouth, tri.tetrahedron(cap_start).triangle(1).index()], apex, w)
    assert initial == 40*(m+1)
    assert tri.size() == initial + 18*m + 20
    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected()
    assert tri.homology().isTrivial()
    if recognise:
        check = R.Triangulation3(tri)
        check.simplify()
        assert check.isSphere()
    return tri


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=6)
    parser.add_argument('--seed', type=int, default=710)
    parser.add_argument('--all-orders', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    order = list(range(args.width))
    Random(args.seed).shuffle(order)
    orders = permutations(range(args.width)) if args.all_orders else [order]
    signatures = Counter()
    for perm in orders:
        tri = verify(perm, args.recognise)
        signatures[tri.isoSig()] += 1
    print(f'{sum(signatures.values())} input permutations, {len(signatures)} unmarked signatures, {tri.size()} tetrahedra each.')
