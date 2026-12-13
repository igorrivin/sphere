"""Write a third independent pair across a split working pole in a sphere."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

from verify_two_choice_meridian_splice import (
    PANELS, R, at, bigon, chart, fold_bigon, shift, stock, sum_disks, vertices, write,
)

from verify_link_disk_reactivation import reactivate


CROSS = ('PGI', 'PIU', 'UIX', 'UXZ', 'ZXJ', 'ZJQ', 'QJH')


def cuts(tri, tags, second):
    """Enumerate true six-cycles in the U link, then their two complementary disks."""
    u = at(tri, tags['U'])
    corners = [tags['A'][second[0]], tags['P'], tags['first'], tags['Q'], tags['B'][second[1]], tags['X']]
    rims, directions, incident = defaultdict(set), defaultdict(set), defaultdict(set)
    cells = set()
    for em in tri.vertex(u).embeddings():
        tet, c = em.simplex(), em.vertex()
        cells.add(tet.index())
        for f in range(4):
            if f == c:
                continue
            a, b = [i for i in range(4) if i not in (c, f)]
            rays = [tet.edge(c, i).index() for i in (a, b)]
            for i, ray in zip((a, b), rays):
                directions[tet.vertex(i).index()].add(ray)
            face = tet.triangle(f).index()
            rims[frozenset(rays)].add(face)
            incident[face].add(tet.index())
    for loop in product(*(directions[at(tri, flag)] for flag in corners)):
        assert len(set(loop)) == 6
        options = [rims[frozenset((a, b))] for a, b in zip(loop, loop[1:] + loop[:1])]
        for border in product(*options):
            adj = defaultdict(set)
            for face, pair in incident.items():
                if face not in border:
                    for k in pair:
                        adj[k].update(pair)
            queue = [min(cells)]
            visited = set(queue)
            for k in queue:
                new = adj[k] - visited
                visited.update(new)
                queue.extend(new)
            assert visited and cells - visited
            yield visited
            yield cells - visited


def pivot(tri, tags):
    """Layer a 2-3 move across the doubled free polygon, retaining all vertex flags."""
    u, z, x = [at(tri, tags[c]) for c in 'UZX']
    for face in tri.triangles():
        if x not in vertices(face, 3) or face.degree() != 2:
            continue
        ends = {at(tri, (em.simplex().index(), em.face())) for em in face.embeddings()}
        if ends != {u, z} or not tri.hasPachner(face):
            continue
        deleted = {em.simplex().index() for em in face.embeddings()}
        flags = {k: (v if k in ('A', 'B') else [v]) for k, v in tags.items()}
        witnesses = {}
        for group in flags.values():
            for flag in group:
                material = tri.vertex(at(tri, flag))
                occ = next(e for e in material.embeddings() if e.simplex().index() not in deleted)
                witnesses[flag] = str(occ.simplex().index()), occ.vertex()
        cp = R.Triangulation3(tri)
        for te in cp.tetrahedra():
            te.setDescription(str(te.index()))
        assert cp.pachner(cp.triangle(face.index()))
        remap = {te.description(): te.index() for te in cp.tetrahedra() if te.description()}
        reindexed = {f: (remap[s], v) for f, (s, v) in witnesses.items()}
        yield cp, {k: ([reindexed[f] for f in group] if k in ('A', 'B') else reindexed[group[0]])
                   for k, group in flags.items()}


def cross_donor():
    sides = Counter(frozenset(edge) for face in CROSS for edge in combinations(face, 2))
    rim = [tuple(sorted(side)) for side, count in sides.items() if count == 1]
    assert len(rim) == 9
    sphere_faces = list(CROSS) + ['L' + a + b for a, b in rim]
    cells = [v + face for face in sphere_faces for v in 'MN']
    donor = R.Triangulation3()
    donor.newTetrahedra(len(cells))
    waiting, flags = {}, {}
    for i, word in enumerate(cells):
        for f, label in enumerate(word):
            flags[label] = i, f
            side = frozenset(word[:f] + word[f + 1:])
            if side in waiting:
                k, g = waiting.pop(side)
                p = [g if h == f else cells[k].index(word[h]) for h in range(4)]
                donor.tetrahedron(i).join(f, donor.tetrahedron(k), R.Perm4(*p))
            else:
                waiting[side] = i, f
    assert not waiting and donor.size() == 32 and donor.isSphere()
    return donor, chart(donor, flags, CROSS), flags['M']


def port(tri, tags, names, patterns):
    sites = dict(tags, I=tags['A'][names[0]], J=tags['B'][names[1]])
    triangles = defaultdict(list)
    for face in tri.triangles():
        vs = vertices(face, 3)
        if len(set(vs)) != 3:
            continue
        sides = {frozenset((vs[i], vs[j])): face.edge(3 - i - j).index()
                 for i, j in combinations(range(3), 2)}
        triangles[frozenset(vs)].append((face.index(), sides))
    roles = [tuple(at(tri, sites[c]) for c in face) for face in patterns]
    assert len(set().union(*roles)) == len(patterns) + 2
    for choice in product(*(triangles[frozenset(vs)] for vs in roles)):
        edges = {}
        for _, sides in choice:
            if any(key in edges and edges[key] != edge for key, edge in sides.items()):
                break
            edges.update(sides)
        else:
            assert len(set(edges.values())) == 2 * len(patterns) + 1
            return [(vs, i) for vs, (i, _) in zip(roles, choice)]
    return None


def expanders(tri, tags, gaps):
    edges = defaultdict(list)
    for edge in tri.edges():
        edges[frozenset(vertices(edge, 2))].append(edge)
    poles = set()
    for k, row in gaps.items():
        for a in row:
            x, y = [at(tri, tags[k][i]) for i in (a, a + 1)]
            edge, = edges[frozenset((x, y))]
            assert edge.degree() == 4
            for em in edge.embeddings():
                poles.update(em.simplex().vertex(em.vertices()[j]).index() for j in (2, 3))
    return poles


def prepare(n, first, second, gaps):
    tri, tags = stock(n, n)
    expanders(tri, tags, gaps)
    tags['first'] = write(tri, tags, *first)
    start = tri.size()
    fold_bigon(tri, bigon(tri, tags, tags['R']), at(tri, tags['U']), at(tri, tags['X']))
    tags['origin1'], tags['origin2'] = (start, 3), (start + 4, 3)
    new = write(tri, tags, *second)
    expanders(tri, tags, gaps)
    before = tri.size()
    for region in cuts(tri, tags, second):
        cp = R.Triangulation3(tri)
        u, z, p = reactivate(cp, tags['U'], region, fan_tip=tags['A'][second[0]])
        assert p == 6 and cp.size() == before + 8
        expanders(cp, tags, gaps)
        for pole in (u, z):
            try:
                faces = bigon(cp, dict(tags, U=pole), new)
            except AssertionError:
                continue
            folded = R.Triangulation3(cp)
            fold_bigon(folded, faces, at(folded, pole), at(folded, tags['X']))
            assert folded.size() == before + 16
            expanders(folded, tags, gaps)
            for routed, marked in pivot(folded, dict(tags, U=u, Z=z)):
                expanders(routed, marked, gaps)
                assert routed.size() == before + 17
                yield routed, marked


def decoder(tri, tags, first, second, third, final_center, expansion_poles):
    clock = [[at(tri, f) for f in tags[k]] for k in 'AB']
    edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
    for ring in clock:
        assert len(set(ring)) == len(ring)
        assert all(frozenset((a, b)) in edges for a, b in zip(ring, ring[1:] + ring[:1]))
    assert set(clock[0]).isdisjoint(clock[1])
    r, s = at(tri, tags['first']), at(tri, final_center)
    assert r != s and {r, s}.isdisjoint(set(clock[0]) | set(clock[1]))
    anchors = {at(tri, tags[k]) for k in ('origin1', 'origin2')}
    assert len(anchors) == 2 and anchors.isdisjoint(set(clock[0]) | set(clock[1]))
    assert expansion_poles.isdisjoint({*clock[0], *clock[1], r, s} | anchors)
    for ring in clock:
        assert any(frozenset((ring[0], apex)) in edges for apex in anchors)
    used = set()
    for (a, b), interior in zip((first, second, third), ((r,), (), (s,))):
        path = (clock[0][a], *interior, clock[1][b])
        assert set(path).isdisjoint(used)
        used.update(path)
        assert all(frozenset((a, b)) in edges for a, b in zip(path, path[1:]))


def continuations(n, first, second, final_pairs, recognise, gaps=None):
    gaps = gaps or {}
    cross = cross_donor()
    native, base = stock(3, 3)
    simple = native, chart(native, dict(base, I=base['A'][1], J=base['B'][1]), PANELS), base['R']
    for tri, tags in prepare(n, first, second, gaps):
        found = {}
        for third in final_pairs:
            for flip in (False, True):
                tips = dict(tags, U=tags['Z'], Z=tags['U']) if flip else tags
                for patterns, donor in ((PANELS, simple), (CROSS, cross)):
                    fs = port(tri, tips, third, patterns)
                    if fs:
                        found[third] = len(patterns), fs, donor
                        break
                if third in found:
                    break
        if set(found) != set(final_pairs):
            continue
        kinds = Counter()
        for third, (kind, disk, (donor, matching, center)) in found.items():
            out = R.Triangulation3(tri)
            off = sum_disks(out, donor, disk, matching)
            poles = expanders(out, tags, gaps)
            decoder(out, tags, first, second, third, shift(center, off), poles)
            assert out.size() == 8 * (n + 1) + 121
            if recognise:
                out.simplify()
                assert out.isSphere()
            kinds[kind] += 1
        return kinds
    raise AssertionError('No routed stock supplies every requested continuation.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--all-orders', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    clauses = continuations(8, (3, 6), (5, 2), list(product((1, 2, 4, 6, 7, 8), (1, 3, 4, 5, 7, 8))), args.recognise)
    print(f'Width-eight third writes, by disk length: {dict(clauses)}')
    expanded = continuations(12, (3, 9), (6, 3), [(9, 6)], args.recognise,
                             {'A': (1, 4, 7, 10), 'B': (1, 4, 7, 10)})
    print(f'Eight expandable four-sector edges at width twelve; third disk: {dict(expanded)}')
    if args.all_orders:
        total = Counter()
        for p, q in product(permutations(range(1, 4)), repeat=2):
            first, second, third = zip(p, q)
            total.update(continuations(3, first, second, [third], args.recognise))
        print(f'All minimal relative orders, by disk length: {dict(total)}')
