"""Splice two independent numerical choices into a sphere and reclaim their common bridge."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, product

from verify_dividing_the_alphabet_direction import vertices
from verify_folding_an_embedded_bigon import fold_bigon
from verify_single_rail_path_writes import R, polygon_stock
from verify_two_pole_payload_sweep import vertex


PANELS = ('PGI', 'PIU', 'UIX', 'UXJ', 'UJQ', 'QJH')


def at(tri, flag):
    return vertex(tri.tetrahedron(flag[0]), flag[1])


def shift(flag, offset):
    return offset+flag[0], flag[1]


def chart(tri, tags, patterns):
    faces = defaultdict(list)
    for f in tri.triangles():
        faces[frozenset(vertices(f, 3))].append(f.index())
    result = []
    for pattern in patterns:
        roles = tuple(at(tri, tags[c]) for c in pattern)
        f, = faces[frozenset(roles)]
        result.append((roles, f))
    return result


def sum_disks(first, second, first_chart, second_chart):
    """The supplied face orders orient each disk; pair its opposite ambient banks."""
    def banks(tri, rows):
        result = []
        for roles, f in rows:
            sides = {}
            for em in tri.triangle(f).embeddings():
                tet, opposite = em.simplex(), em.face()
                cs = tuple(next(j for j in range(4) if j != opposite and vertex(tet, j) == v)
                           for v in roles) + (opposite,)
                sign = tet.orientation()*R.Perm4(*cs).sign()
                sides[sign] = tet.index(), cs
            assert set(sides) == {-1, 1}
            result.append(sides)
        return result

    offset = first.size()
    a, b = banks(first, first_chart), banks(second, second_chart)
    first.insertTriangulation(second)
    for a_sides, b_sides in zip(a, b):
        for sides, k in ((a_sides, 0), (b_sides, offset)):
            i, roles = sides[1]
            first.tetrahedron(i+k).unjoin(roles[3])
    for a_sides, b_sides in zip(a, b):
        for sign in (1, -1):
            i, ac = a_sides[sign]
            j, bc = b_sides[-sign]
            perm = [bc[ac.index(k)] for k in range(4)]
            first.tetrahedron(i).join(ac[3], first.tetrahedron(j+offset), R.Perm4(*perm))
    assert first.isValid() and first.isClosed() and first.isConnected() and first.isOrientable()
    return offset


def stock(left, right):
    def component(count):
        n = count+1
        tri = polygon_stock(n)
        tags = dict(X=(0, 0), U=(0, 2), P=(n, 2), G=(2*n, 2), R=(0, 3))
        return tri, tags, [(i, 3) for i in range(n)]

    tri, tags, a = component(left)
    other, b_tags, b = component(right)
    offset = sum_disks(tri, other, chart(tri, tags, ['UXR']), chart(other, b_tags, ['UXR']))
    tags['Q'], tags['H'] = [shift(b_tags[z], offset) for z in 'PG']
    tags['A'], tags['B'] = a, [shift(f, offset) for f in b]
    assert at(tri, tags['A'][0]) == at(tri, tags['B'][0])
    return tri, tags


def port(tri, tags, i, j):
    tips = dict(tags, I=tags['A'][i], J=tags['B'][j])
    out = chart(tri, tips, PANELS)
    incidence = defaultdict(list)
    for roles, face_id in out:
        f = tri.triangle(face_id)
        names = vertices(f, 3)
        for a, b in combinations(range(3), 2):
            edge = f.edge(3-a-b).index()
            incidence[edge].append(frozenset((names[a], names[b])))
    assert all(len(set(keys)) == 1 for keys in incidence.values())
    inner = {keys[0] for keys in incidence.values() if len(keys) == 2}
    assert inner == {frozenset(at(tri, tips[z]) for z in name) for name in ('PI','UI','UX','UJ','QJ')}
    assert len(incidence) == 13 and sum(len(x) == 1 for x in incidence.values()) == 8
    return out


def write(tri, tags, i, j):
    bead, slots = stock(3, 3)
    old_faces, new_faces = port(tri, tags, i, j), port(bead, slots, 1, 1)
    offset = sum_disks(tri, bead, old_faces, new_faces)
    assert at(tri, tags['A'][i]) == at(tri, shift(slots['A'][1], offset))
    assert at(tri, tags['B'][j]) == at(tri, shift(slots['B'][1], offset))
    return shift(slots['R'], offset)


def bigon(tri, tags, center):
    u, x, w = [at(tri, f) for f in (tags['U'], tags['X'], center)]
    faces = [f for f in tri.triangles() if set(vertices(f, 3)) == {u, x, w}]
    assert len(faces) == 2
    for a, expected in ((u, 1), (x, 1), (w, 2)):
        assert len({f.edge(vertices(f, 3).index(a)).index() for f in faces}) == expected
    return [f.index() for f in faces]


def read(tri, tags, writes, apexes):
    clock = [[at(tri, f) for f in tags[z]] for z in 'AB']
    edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
    for circle in clock:
        assert len(set(circle)) == len(circle)
        assert all(frozenset((a, b)) in edges for a, b in zip(circle, circle[1:]+circle[:1]))
    assert set(clock[0]).isdisjoint(clock[1])
    used = set(clock[0]+clock[1])
    poles = {at(tri, tags[z]) for z in 'UXPGQH'}
    reduced = defaultdict(set)
    for edge in edges:
        if len(edge) == 2 and edge.isdisjoint(poles):
            a, b = edge
            reduced[a].add(b)
            reduced[b].add(a)
    private = {at(tri, f) for f in apexes}
    assert private.isdisjoint(used) and len(private) == 2
    bases = [circle[0] for circle in clock]
    matched = [reduced[v] & private for v in bases]
    assert all(len(m) == 1 for m in matched) and matched[0] != matched[1]
    assert all(len(reduced[v]) >= 3 for v in bases)
    assert all(len(reduced[v]) == 2 for v in private)
    for i, j, flag in writes:
        center = at(tri, flag)
        assert center not in used
        assert frozenset((clock[0][i], center)) in edges
        assert frozenset((clock[1][j], center)) in edges
        used.add(center)


def verify(k, l, recognise, signatures=False):
    base, tags = stock(k, l)
    total = 0
    fibres = Counter()
    for i, j in product(range(1, k+1), range(1, l+1)):
        tri = R.Triangulation3(base)
        first = write(tri, tags, i, j)
        # The bead-origin and stock-origin disks have the same two boundary edges.
        new_faces, old_faces = bigon(tri, tags, first), bigon(tri, tags, tags['R'])
        assert set(new_faces).isdisjoint(old_faces)
        start = tri.size()
        apexes = [(start, 3), (start+4, 3)]
        fold_bigon(tri, old_faces, at(tri, tags['U']), at(tri, tags['X']))
        assert tri.size() == base.size()+40
        read(tri, tags, [(i, j, first)], apexes)
        for h, v in product(range(1, k+1), range(1, l+1)):
            if h == i or v == j:
                continue
            out = R.Triangulation3(tri)
            second = write(out, tags, h, v)
            read(out, tags, [(i, j, first), (h, v, second)], apexes)
            assert out.size() == base.size()+72
            if signatures:
                fibres[out.isoSig()] += 1
            if recognise:
                out.simplify()
                assert out.isSphere()
            total += 1
    print(f'{k} by {l} independent first choices and {total} ordered two-write histories; '
          f'both numerical circles and both disjoint two-edge assignments survived.')
    if signatures:
        histogram = Counter(fibres.values())
        if (k, l) == (4, 5):
            assert histogram == {2: 120}
        print(f'{len(fibres)} unmarked spheres. Multiplicities: {dict(sorted(histogram.items()))}.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--left', type=int, default=3)
    parser.add_argument('--right', type=int, default=4)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--signatures', action='store_true')
    args = parser.parse_args()
    assert min(args.left, args.right) >= 2
    verify(args.left, args.right, args.recognise, args.signatures)
