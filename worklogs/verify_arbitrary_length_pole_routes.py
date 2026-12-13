"""Validate partial identifications of port boundary vertices and iterate arbitrary assignments."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from itertools import combinations, pairwise
from random import Random

from verify_two_choice_meridian_splice import R, at, stock, vertices


def table(tri):
    faces = defaultdict(list)
    for face in tri.triangles():
        faces[frozenset(vertices(face, 3))].append(face)
    return faces


def oriented(face, roles):
    em = face.embedding(0)
    tet, f = em.simplex(), em.face()
    cs = [next(i for i in range(4) if i != f and tet.vertex(i).index() == label) for label in roles]
    return tet.index(), f, cs


def edge(tri, flag, i, j):
    k, _, cs = flag
    return tri.tetrahedron(k).edge(cs[i], cs[j]).index()


def end_flags(tri, tags, i, j):
    faces = table(tri)
    tags = dict(tags, A=tags['A'][i], B=tags['B'][j])
    def get(pattern):
        roles = [at(tri, tags[c]) for c in pattern]
        face, = faces[frozenset(roles)]
        return oriented(face, roles)
    return [get(w) for w in ('PGA', 'PAU', 'UAX')], [get(w) for w in ('UXB', 'UBQ', 'QBH')]


def path(tri, active, start, stop):
    neighbours = defaultdict(list)
    rim = set()
    for flag in active:
        k, f, (a, x, b) = flag
        e, g, h = [edge(tri, flag, *ij) for ij in ((0, 1), (1, 2), (0, 2))]
        assert e != g and h not in rim
        rim.add(h)
        neighbours[e].append((g, flag))
        neighbours[g].append((e, (k, f, [b, x, a])))
    queue = deque([start])
    parent = {start: None}
    while queue:
        v = queue.popleft()
        for w, flag in neighbours[v]:
            if w not in parent:
                parent[w] = v, flag
                queue.append(w)
    assert set(neighbours) <= parent.keys() and stop in parent
    route = []
    while stop != start:
        stop, flag = parent[stop]
        route.append(flag)
    return route[::-1]


def donor(length):
    us = [f'u{i}' for i in range(length + 1)]
    disk = [('P', 'G', 'A'), ('P', 'A', us[0]), (us[0], 'A', 'X')]
    disk += [(a, 'X', b) for a, b in zip(us, us[1:])]
    disk += [(us[-1], 'X', 'B'), (us[-1], 'B', 'Q'), ('Q', 'B', 'H')]
    degree = Counter(frozenset(pair) for tri in disk for pair in combinations(tri, 2))
    boundary = [tuple(sorted(e)) for e, d in degree.items() if d == 1]
    base = disk + [('W', a, b) for a, b in boundary]
    cells = [(apex, *f) for f in base for apex in ('M', 'N')]
    tri = R.Triangulation3()
    tri.newTetrahedra(len(cells))
    waiting, flags, corners = {}, {}, {}
    for i, tet in enumerate(cells):
        for f, label in enumerate(tet):
            corners[label] = i, f
            side = frozenset(tet[:f] + tet[f + 1:])
            flags[side] = i, f
            if side in waiting:
                k, g = waiting.pop(side)
                perm = [g if c == f else cells[k].index(tet[c]) for c in range(4)]
                tri.tetrahedron(i).join(f, tri.tetrahedron(k), R.Perm4(*perm))
            else:
                waiting[side] = i, f
    assert not waiting and tri.size() == 4 * length + 28
    def face_flag(labels):
        k, f = flags[frozenset(labels)]
        return k, f, [cells[k].index(label) for label in labels]
    spokes = [face_flag((u, 'X', a)) for a in ('M', 'N') for u in (*us, 'W')]
    return tri, disk, [face_flag(f) for f in disk], spokes, corners['M']


def certify_port(tri, outline, faces):
    """Every triangle and full edge is injected. Only distinct rim vertices may coincide."""
    degree, material, edges, distinct_faces = Counter(), {}, {}, set()
    for ids, (k, f, cs) in zip(outline, faces):
        tet = tri.tetrahedron(k)
        distinct_faces.add(tet.triangle(f).index())
        for abstract, c in zip(ids, cs):
            v = tet.vertex(c).index()
            assert material.setdefault(abstract, v) == v
        assert len({material[a] for a in ids}) == 3
        for a, b in combinations(range(3), 2):
            key = frozenset((ids[a], ids[b]))
            eid = tet.edge(cs[a], cs[b]).index()
            assert edges.setdefault(key, eid) == eid
            degree[key] += 1
    assert len(distinct_faces) == len(faces) and len(set(edges.values())) == len(edges)
    assert all(v in (1, 2) for v in degree.values())
    assert set().union(*(e for e, d in degree.items() if d == 1)) == set(material)
    return len(material) - len(set(material.values()))


def lift_banks(tri, flags):
    result = []
    for k, f, cs in flags:
        tet = tri.tetrahedron(k)
        peer, p = tet.adjacentTetrahedron(f), tet.adjacentGluing(f)
        left = (k, [*cs, f])
        right = (peer.index(), [p[c] for c in (*cs, f)])
        if tet.orientation() * R.Perm4(*cs, f).sign() < 0:
            left, right = right, left
        result.append((left, right))
    return result


def splice(tri, cells, inserted, insert_flags):
    a, b = lift_banks(tri, cells), lift_banks(inserted, insert_flags)
    off = tri.size()
    tri.insertTriangulation(inserted)
    for rows, shift in ((a, 0), (b, off)):
        for (k, cs), _ in rows:
            tri.tetrahedron(k + shift).unjoin(cs[-1])
    for old, new in zip(a, b):
        for (k, cs), (j, ds) in zip(old, reversed(new)):
            p = [ds[cs.index(c)] for c in range(4)]
            tri.tetrahedron(k).join(cs[-1], tri.tetrahedron(j + off), R.Perm4(*p))
    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected()
    return off


def read(tri, tags, receipts):
    clocks = [[at(tri, f) for f in tags[k]] for k in 'AB']
    edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
    assert clocks[0][0] == clocks[1][0]
    assert set(clocks[0]) & set(clocks[1]) == {clocks[0][0]}
    for ring in clocks:
        assert len(set(ring)) == len(ring)
        assert all(frozenset((a, b)) in edges for a, b in zip(ring, ring[1:] + ring[:1]))
    seen = set(clocks[0] + clocks[1])
    for i, j, flag in receipts:
        v = at(tri, flag)
        assert v not in seen
        seen.add(v)
        assert all(frozenset((v, row[k])) in edges for row, k in zip(clocks, (i, j)))


def matching_orbit(k, l, pairs):
    """Canonicalize the two path orientations and the exchange of the paths."""
    options = []
    for reverse_left in (False, True):
        for reverse_right in (False, True):
            oriented = [(k + 1 - i if reverse_left else i,
                         l + 1 - j if reverse_right else j) for i, j in pairs]
            options.append((k, l, tuple(sorted(oriented))))
            options.append((l, k, tuple(sorted((j, i) for i, j in oriented))))
    return min(options)


def decode_unmarked(tri):
    """Use only distinct vertex neighbours; all tetrahedron labels may be discarded."""
    neighbours = {v.index(): set() for v in tri.vertices()}
    for e in tri.edges():
        a, b = e.vertex(0).index(), e.vertex(1).index()
        if a != b:
            neighbours[a].add(b)
            neighbours[b].add(a)
    ranked = sorted(neighbours, key=lambda v: len(neighbours[v]), reverse=True)
    assert len(neighbours[ranked[5]]) > len(neighbours[ranked[6]])
    poles = set(ranked[:6])
    stations = defaultdict(set)
    for v in set(neighbours) - poles:
        incident = frozenset(neighbours[v] & poles)
        assert len(incident) in (4, 6)
        if len(incident) == 4:
            stations[incident].add(v)
    assert len(stations) == 2
    paths = []
    for group in stations.values():
        ends = [v for v in group if len(neighbours[v] & group) == 1]
        assert len(ends) == 2
        order = [min(ends)]
        seen = set(order)
        while unseen := (neighbours[order[-1]] & group) - seen:
            nxt, = unseen
            order.append(nxt)
            seen.add(nxt)
        assert seen == group
        paths.append({v: i for i, v in enumerate(order, 1)})
    left, right = paths
    extra = set(neighbours) - poles - set(left) - set(right)
    pairs = Counter()
    origins = 0
    for v in extra:
        a, b = neighbours[v].intersection(left), neighbours[v].intersection(right)
        if len(a) == len(b) == 2:
            origins += 1
            assert {left[u] for u in a} == {1, len(left)}
            assert {right[u] for u in b} == {1, len(right)}
        else:
            u, = a
            w, = b
            pairs[left[u], right[w]] += 1
    assert origins == 1 and set(pairs.values()) == {3}
    return matching_orbit(len(left), len(right), pairs)


def chord_route_lengths(left_width, right_width, pairs):
    """Compute the lengths in the active tree from its cuts of the station circle."""
    circumference = left_width + right_width
    barriers = Counter()
    for i, j in pairs:
        start, stop = i, left_width + j
        cuts = {start, stop}
        length = 0
        for (u, v), multiplicity in list(barriers.items()):
            if (start < u < stop) != (start < v < stop):
                cuts.update((u, v))
                length += multiplicity
                del barriers[u, v]
        # Repeated cuts at one position enclose no available station.
        ordered = sorted(cuts, key=lambda v: (v - start) % circumference)
        barriers[start, stop] += 2
        for a, b in pairwise(ordered + ordered[:1]):
            barriers[min(a, b), max(a, b)] += 1
        yield length


def verify(n, seed, recognise, right_width=None, jobs=None, unmarked=False, shuffle_sources=False):
    right_width = n if right_width is None else right_width
    jobs = min(n, right_width) if jobs is None else jobs
    assert 1 <= jobs <= min(n, right_width)
    if unmarked:
        assert min(n, right_width) >= 5
    tri, tags = stock(n, right_width)
    sources = list(range(1, n + 1))
    sequence = list(range(1, right_width + 1))
    rng = Random(seed)
    rng.shuffle(sequence)
    if shuffle_sources:
        rng.shuffle(sources)
    active, receipts, lengths, pinches = [], [], [], 0
    for step, (i, j) in enumerate(zip(sources[:jobs], sequence), 1):
        before = tri.size()
        left, right = end_flags(tri, tags, i, j)
        route = path(tri, active, edge(tri, left[-1], 0, 2), edge(tri, right[0], 0, 1))
        entered = {tri.tetrahedron(k).triangle(f).index() for k, f, _ in route}
        active = [z for z in active if tri.tetrahedron(z[0]).triangle(z[1]).index() not in entered]
        d = len(route)
        assert d <= 4 * (step - 1)
        insert, outline, flags, spokes, (p, c) = donor(d)
        faces = left + route + right
        pinches += certify_port(tri, outline, faces)
        off = splice(tri, faces, insert, flags)
        assert tri.size() == before + 4 * d + 28
        receipts.append((i, j, (off + p, c)))
        active.extend((off + k, f, cs) for k, f, cs in spokes)
        read(tri, tags, receipts)
        lengths.append(d)
    predicted = chord_route_lengths(n, right_width, [(i, j) for i, j, _ in receipts])
    assert lengths == list(predicted)
    total = tri.size()
    if unmarked:
        copy = R.Triangulation3.fromIsoSig(tri.isoSig())
        expected = matching_orbit(n, right_width, [(i, j) for i, j, _ in receipts])
        assert decode_unmarked(copy) == expected
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    return lengths, pinches, total


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=8)
    parser.add_argument('--seed', type=int, default=35)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--right-width', type=int)
    parser.add_argument('--jobs', type=int)
    parser.add_argument('--unmarked', action='store_true')
    parser.add_argument('--shuffle-sources', action='store_true')
    args = parser.parse_args()
    print(verify(args.width, args.seed, args.recognise, args.right_width, args.jobs,
                 args.unmarked, args.shuffle_sources))
