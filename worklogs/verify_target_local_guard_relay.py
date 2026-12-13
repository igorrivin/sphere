"""Print two material incidences by consuming a guard at the source and one at its first target."""

from argparse import ArgumentParser
from itertools import permutations, product
from random import Random

from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_paired_annulus_banks import polygon_book
from verify_single_rail_path_writes import R, fold_wings, split_pillow_tip


def around(tri, rail, o, tip):
    faces = {}
    for em in rail.embeddings():
        tet, p = em.simplex(), em.vertices()
        if tet.vertex(p[2]).index() == tip:
            a, b = p[0], p[1]
            if tet.vertex(a).index() != o:
                a, b = b, a
            faces[tet.triangle(p[3]).index()] = tet.index(), p[3], (a, b, p[2])
    return list(faces.values())


def prepare(m):
    guards, positions = [], {}
    size = 1
    for bank in ('source', 'first', 'second'):
        for j in range(m):
            if bank != 'second':
                guards.append((bank, j, 0, size))
                size += 1
            positions[bank, j] = size + 1
            size += 2
            if bank != 'second':
                guards.append((bank, j, 1, size))
                size += 1
    tri = polygon_book(size)
    for tet in tri.tetrahedra():
        tet.setDescription(f'original-{tet.index()}')

    def original(slot):
        return next(t for t in tri.tetrahedra() if t.description() == f'original-{slot}')

    guard_marks = []
    for number, (bank, j, side, slot) in enumerate(guards):
        assert tri.pachner(original(slot).edge(1, 3))
        added, peer = (tri.tetrahedron(tri.size() - d) for d in (2, 1))
        opposite, = [f for f in range(4) if added.adjacentTetrahedron(f) == peer]
        added.setDescription(f'guard-{number}')
        guard_marks.append((bank, j, side, number, opposite))
    o = original(0).vertex(0).index()
    w = original(0).vertex(2).index()
    x = original(size).vertex(2).index()
    panels = {}
    for bank, j, side, number, f in guard_marks:
        tet = next(t for t in tri.tetrahedra() if t.description() == f'guard-{number}')
        vs = [tet.vertex(h).index() for h in range(4)]
        roles = [vs.index(v) for v in (o, x, w)] + [f]
        panels[bank, j, side] = tet.index(), roles
    return tri, {k: original(v).index() for k, v in positions.items()}, panels


def guarded_write(tri, left, right, guards, xflag):
    src, _, sr = left
    dst, _, dr = right
    first = insert_pillow(tri, left, right)
    s, d = tri.tetrahedron(src), tri.tetrahedron(dst)
    o, w, u = (s.vertex(j).index() for j in sr)
    g = d.vertex(dr[2]).index()
    wings = []
    for c in (first, first + 1):
        tet = tri.tetrahedron(c)
        vs = [tet.vertex(j).index() for j in range(4)]
        wings.append((c, [vs.index(v) for v in (o, u, w, g)]))
    x = tri.tetrahedron(xflag[0]).vertex(xflag[1]).index()
    length, _ = split_pillow_tip(tri, wings, 2, 1, 3, 0, 0, via=x)
    assert length == 2
    (a, p), (b, q) = guards
    if tri.tetrahedron(a).vertex(p[2]) == tri.tetrahedron(b).vertex(q[2]):
        return None
    fold_wings(tri, guards)
    return first, wings[0][1][1], wings[0][1][3]


def run(first_targets, second_targets):
    m = len(first_targets)
    assert sorted(first_targets) == sorted(second_targets) == list(range(m))
    tri, slots, panels = prepare(m)
    before = tri.size()
    xcell, roles = panels['source', 0, 0]
    xflag = xcell, roles[1]
    receipts = []
    for j, (a, b) in enumerate(zip(first_targets, second_targets)):
        source = slots['source', j]
        for dest, guardbank, guardno in [(slots['first', a], 'source', j),
                                         (slots['second', b], 'first', a)]:
            s, d = tri.tetrahedron(source), tri.tetrahedron(dest)
            assert s.edge(0, 2) == d.edge(0, 2)
            rail = s.edge(0, 2)
            o = s.vertex(0).index()
            source_faces = around(tri, rail, o, s.vertex(3).index())
            target_faces = around(tri, rail, o, d.vertex(3).index())
            guard = [panels[guardbank, guardno, k] for k in (0, 1)]
            for sf, tf in product(source_faces, target_faces):
                candidate = R.Triangulation3(tri)
                result = guarded_write(candidate, sf, tf, guard, xflag)
                if result is not None:
                    tri = candidate
                    receipts.append((result, source, dest))
                    break
            else:
                raise ValueError('No two working guard shores for the requested second visit')
    for (cell, a, b), source, dest in receipts:
        te = tri.tetrahedron(cell)
        assert te.vertex(a) == tri.tetrahedron(source).vertex(3)
        assert te.vertex(b) == tri.tetrahedron(dest).vertex(3)
    assert tri.size() - before == 32*m
    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected()
    return tri


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    for m in (2, 3):
        signatures = {run(p, list(range(m))).isoSig() for p in permutations(range(m))}
        assert len(signatures) == 1
    rng = Random(2)
    m = 8
    tri = run(rng.sample(range(m), m), rng.sample(range(m), m))
    print(f'{2*m} retained true edges in {tri.size()} tetrahedra. One unmarked result for all first-bank '
          'permutations at sizes 2 and 3 with the second permutation fixed.')
    if args.recognise:
        tri.simplify()
        assert tri.isSphere()
        print('Sphere recognised.')
