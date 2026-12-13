"""Stamp a subset of edge-link pockets and read the cyclic order after private bigon folds."""

from collections import defaultdict

from verify_arbitrary_length_pole_routes import R, at, oriented, splice, table, vertices
from verify_doubled_fan_pair_merger import from_cells
from verify_folding_an_embedded_bigon import fold_bigon


def circle_join(count):
    poles = ['Q', 'H', 'F', 'K']
    stations = [str(i) for i in range(count)]
    cells = [(a, b, x, y) for a, b in zip(poles, poles[1:] + poles[:1])
             for x, y in zip(stations, stations[1:] + stations[:1])]
    flags = {v: (i, c) for i, cell in enumerate(cells) for c, v in enumerate(cell)}
    return from_cells(cells), flags


def triangle(tri, flags):
    ids = [at(tri, flag) for flag in flags]
    face, = table(tri)[frozenset(ids)]
    return oriented(face, ids)


def pockets(count):
    tri, roles = circle_join(count)
    for i in range(count):
        donor, tags = circle_join(3)
        orig = triangle(tri, [roles[s] for s in ('Q', 'H', str(i))])
        face = triangle(donor, [tags[s] for s in ('Q', 'H', '0')])
        off = splice(tri, [orig], donor, [face])
        for kind, name in (('T', '0'), ('B', '1')):
            k, c = tags[name]
            roles[kind + str(i)] = off + k, c
    return tri, roles


def stamp(tri, roles, indices):
    q, h = (at(tri, roles[v]) for v in 'QH')
    all_sides = []
    for i in indices:
        b = at(tri, roles['B' + str(i)])
        face, = table(tri)[frozenset((q, h, b))]
        sides = []
        for em in face.embeddings():
            tet, f = em.simplex(), em.face()
            corners = [next(c for c in range(4) if c != f and tet.vertex(c).index() == v)
                       for v in (q, h, b)]
            sides.append((tet.index(), corners + [f]))
        all_sides.append(sides)
    for (k, cs), _ in all_sides:
        tri.tetrahedron(k).unjoin(cs[-1])
    intervals = defaultdict(list)
    for i, sides in enumerate(all_sides):
        for j, (k, cs) in enumerate(sides):
            intervals[tri.tetrahedron(k).edge(*cs[:2]).index()].append((i, j))
    assert len(intervals) == len(indices) and all(len(s) == 2 for s in intervals.values())
    start = tri.size()
    cells = [[tri.newTetrahedron() for _ in range(2)] for i in indices]
    for sides, pair in zip(all_sides, cells):
        for (k, cs), cell in zip(sides, pair):
            cell.join(0, tri.tetrahedron(k), R.Perm4(cs[-1], *cs[:3]))
        for f in (1, 2):
            pair[0].join(f, pair[1], R.Perm4())
    for (a, b), (i, j) in intervals.values():
        cells[a][b].join(3, cells[i][j], R.Perm4())
    assert tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable()
    qs = {c.edge(0, 1).index() for pair in cells for c in pair}
    hs = {c.edge(0, 2).index() for pair in cells for c in pair}
    rails = {c.edge(1, 2).index() for pair in cells for c in pair}
    assert len(qs) == len(hs) == 1 and len(rails) == len(indices)
    return start, 0


def family(count, batches):
    tri, roles = pockets(count)
    marks, folded, last = [], set(), set()
    start = tri.size()
    for batch in batches:
        marks.append((stamp(tri, roles, batch), batch))
        for i in batch[:-1]:
            q, h, z = (at(tri, roles[v]) for v in ('Q', 'H', 'T' + str(i)))
            faces = table(tri)[frozenset((q, h, z))]
            assert len(faces) == 2
            fold_bigon(tri, [f.index() for f in faces], q, h)
            folded.add(i)
        last.add(batch[-1])
        q, h = (at(tri, roles[v]) for v in 'QH')
        rails = [e for e in tri.edges() if set(vertices(e, 2)) == {q, h}]
        assert len(rails) == 1
        for i in folded:
            assert at(tri, roles[str(i)]) != at(tri, roles['T' + str(i)])
        for i in last:
            assert at(tri, roles[str(i)]) == at(tri, roles['T' + str(i)])
        neighbours = {frozenset(vertices(e, 2)) for e in tri.edges()}
        for m, batch0 in marks:
            hub = at(tri, m)
            assert all(frozenset((hub, at(tri, roles['B' + str(i)]))) in neighbours for i in batch0)
        outer = [at(tri, roles[str(i)]) for i in range(count)]
        assert all(frozenset(pair) in neighbours for pair in zip(outer, outer[1:] + outer[:1]))
    assert tri.size() == start + sum(2*len(batch) + 8*(len(batch)-1) for batch in batches)
    signature = tri.isoSig()
    tri.simplify()
    assert tri.isSphere()
    return signature


if __name__ == '__main__':
    first = family(8, [(1, 4), (2, 6)])
    second = family(8, [(2, 4), (1, 6)])
    assert first == second
    family(11, [(1, 4, 7), (0, 3, 8), (2, 5, 10)])
    print('Two distinct assignments give one isomorphism signature. Three crossing triples restore the rail.')
