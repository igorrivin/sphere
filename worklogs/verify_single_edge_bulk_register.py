"""Read a transverse permutation in two consecutive runs on one material edge."""

from argparse import ArgumentParser
from random import Random

from verify_bulk_permutation_edge_registers import R, at, between, cells, compress, panel, vertices, weld_transversely
from verify_doubled_fan_pair_merger import from_cells


def guarded_join(n):
    poles = ('q', 'h', 'g')
    labels = tuple(str(i) for i in range(n))
    tetrahedra = [(a, b, c, d) for a, b in zip(poles, poles[1:] + poles[:1])
                  for c, d in zip(labels, labels[1:] + labels[:1])]
    tri = from_cells(tetrahedra)
    for cell in tri.tetrahedra():
        cell.setDescription(str(cell.index()))
    names = {v: (i, c) for i, tet in enumerate(tetrahedra) for c, v in enumerate(tet)}
    wanted = {at(tri, names[v]) for v in ('h', '0', '1')}
    face, = [f for f in tri.triangles() if set(vertices(f, 3)) == wanted]
    assert {em.simplex().vertex(em.face()).index() for em in face.embeddings()} == {
        at(tri, names[v]) for v in ('q', 'g')}
    removed = {em.simplex().index() for em in face.embeddings()}
    flags = {v: (i, c) for i, tet in enumerate(tetrahedra) if i not in removed
             for c, v in enumerate(tet)}
    assert tri.pachner(face)
    renumber = {t.description(): t.index() for t in tri.tetrahedra()}
    names = {v: (renumber[str(i)], c) for v, (i, c) in flags.items()}
    def edge_flag(name):
        e, = between(tri, at(tri, names['h']), at(tri, names[name]))
        em = e.embedding(0)
        a, b = em.vertices()[0], em.vertices()[1]
        if em.simplex().vertex(a).index() != at(tri, names['h']):
            a, b = b, a
        return em.simplex().index(), a, b
    assert tri.size() == 3*n + 1
    return tri, names, edge_flag('g'), [edge_flag(s) for s in labels]


def read_marked_edge(tri, flag):
    """Only the actual edge and the endpoint order in the supplied flag are used."""
    k, c, d = flag
    cell = tri.tetrahedron(k)
    h, g = cell.vertex(c).index(), cell.vertex(d).index()
    annotated = []
    for em in cell.edge(c, d).embeddings():
        tet, p = em.simplex(), em.vertices()
        other = tet.vertex(p[2]).index()
        if other not in (h, g):
            continue
        fixed = next(p[j] for j in (0, 1) if tet.vertex(p[j]).index() != other)
        marked = tet.edge(fixed, p[2]).index()
        annotated.append((other == h, marked))
    switches = [i for i in range(len(annotated)) if annotated[i][0] != annotated[i-1][0]]
    assert len(switches) == 2
    start = next(i for i in switches if not annotated[i][0])
    ordered = annotated[start:] + annotated[:start]
    words = [[e for tag, e in ordered if tag == v] for v in (False, True)]
    assert len(words[0]) == len(words[1]) == len(set(words[0]))
    assert set(words[0]) == set(words[1])
    return words


def guarded_permutation(permutation):
    n = len(permutation)
    tri, host, guard, left = guarded_join(n)
    donor, other, _, right = guarded_join(n)
    off = tri.size()
    right = [(k + off, a, b) for k, a, b in right]
    panels = [panel(tri, host['q'], host['h'], host[v]) for v in ('g', *map(str, range(n)))]
    targets = [panel(donor, other['q'], other[v], other['h']) for v in ('g', *map(str, permutation))]
    weld_transversely(tri, donor, panels, targets)
    assert tri.isValid() and tri.isOrientable() and tri.size() == 6*n + 2

    return tri, host, guard, left, right


def verify(permutation):
    n = len(permutation)
    tri, host, guard, left, right = guarded_permutation(permutation)

    def read(space):
        def indices(rows):
            return [space.tetrahedron(k).edge(a, b).index() for k, a, b in rows]
        source, destination = map(indices, (left, right))
        assert all(source[i] == destination[j] for i, j in enumerate(permutation))
        a, b = read_marked_edge(space, guard)
        for row, expected in ((a, source), (b, destination)):
            linear = expected[1:] + expected[:1]
            assert row == linear or row == linear[::-1]
        e0, = indices([guard])
        q, h, d = [at(space, host[v]) for v in ('q', 'h', 'g')]
        return q, h, d, [e0, *source]

    q, h, d, indexed = read(tri)
    assert tri.vertex(q).buildLink().eulerChar() == 2 - 2*n
    locations, = cells(tri, q, h, d, indexed).values()
    for i, j in ((0, 1), (1, 2)):
        for a in locations[i]:
            for b in locations[j]:
                cut = R.Triangulation3(tri)
                compress(cut, q, h, d, a, b)
                q1, *_ = read(cut)
                assert cut.vertex(q1).buildLink().eulerChar() == 4 - 2*n


    goal = min(4, n)
    def sequence(space, parts, depth):
        if depth == goal:
            if goal == n:
                final = R.Triangulation3(space)
                final.simplify()
                assert final.isSphere()
            return True
        q1, h1, d1, ids = read(space)
        for rows in cells(space, q1, h1, d1, ids).values():
            for i, fs in rows.items():
                for j, gs in rows.items():
                    if i >= j or parts[i] == parts[j]:
                        continue
                    merged = [parts[i] if v == parts[j] else v for v in parts]
                    for f in fs:
                        for g in gs:
                            cut = R.Triangulation3(space)
                            compress(cut, q1, h1, d1, f, g)
                            q2, *_ = read(cut)
                            assert cut.vertex(q2).buildLink().eulerChar() == 4 - 2*n + 2*depth
                            if sequence(cut, merged, depth + 1):
                                return True
        return False
    assert sequence(tri, list(range(n + 1)), 0)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--max-width', type=int, default=8)
    args = parser.parse_args()
    rng = Random(4242)
    for n in range(3, args.max_width + 1):
        order = list(range(n))
        verify(order)
        rng.shuffle(order)
        verify(order)
    print(f'Both filtered runs read every tested permutation through width {args.max_width}.')
