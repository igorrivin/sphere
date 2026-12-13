"""Locate both writable degree-four edge stars after cutting a banked polygon strip."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from verify_dividing_the_alphabet_direction import directions, vertices
from verify_healed_clock_writes import get_path, install_backup
from verify_renewable_midpoint_spares import subdivide_ear
from verify_socket_hopf_band import R, fold
from verify_two_pole_payload_sweep import exchange, free_gap, polygon_stock, vertex, write_gates


def panels(tri, charts, fixed, repeated):
    """Match material faces, including all prescribed actual edge identifications."""
    choices = defaultdict(list)
    for face in tri.triangles():
        names = vertices(face, 3)
        if len(set(names)) != 3:
            continue
        edges = {frozenset((names[i], names[j])): face.edge(3-i-j).index()
                 for i, j in combinations(range(3), 2)}
        choices[frozenset(names)].append((face.index(), edges))

    def extend(i, assigned, row):
        if i == len(charts):
            yield row
            return
        for fid, edges in choices[frozenset(charts[i])]:
            if fid in row:
                continue
            extra = {}
            for pair, edge in edges.items():
                key = (pair, i) if pair == repeated else pair
                if pair in fixed and edge not in fixed[pair]:
                    break
                if key in assigned and assigned[key] != edge:
                    break
                if key not in assigned and edge in assigned.values():
                    break
                extra[key] = edge
            else:
                yield from extend(i+1, {**assigned, **extra}, [*row, fid])

    yield from extend(0, {}, [])


def make_stock(n):
    gap, target = 3, n-6
    tri = polygon_stock(n)
    p, _, u, _, _, _ = free_gap(tri, n, gap)
    install_backup(tri, n, gap, p, u)
    low, high = exchange(tri, n, gap)

    def point(j):
        return vertex(tri.tetrahedron(j), 3)

    lower, upper = tri.tetrahedron(low), tri.tetrahedron(high)
    g = vertex(upper, 2)
    routes = []
    for side, path in enumerate(([point(gap+1), point(gap+2), g], [point(target), g])):
        routes.append(get_path(tri, vertex(lower, side), lower.edge(side, 2).index(),
                               upper.edge(side, 2).index(), path))
    assert all(routes)
    ends = write_gates(tri, (low, (0, 1, 2, 3)), (high, (0, 1, 2, 3)), routes)

    s = vertex(tri.tetrahedron(gap-1), 1)
    t = point(gap+1)
    spare, = directions(tri, s, t)
    cell, corner, _ = subdivide_ear(tri, spare, s, t, 2)
    v = vertex(tri.tetrahedron(cell), corner)
    p, q, u, g, _, _ = free_gap(tri, n, gap+3)
    p, = [o for o in (p, q) if len(directions(tri, u, o)) == 2]
    outer = directions(tri, u, p)
    s, t, h = vertex(tri.tetrahedron(gap-1), 1), point(gap+1), point(gap+2)
    inner_pairs = [(g, t), (g, s), (v, s), (v, t)]
    inner = [directions(tri, a, b)[0] for a, b in inner_pairs]
    fixed = {frozenset(z): [e] for z, e in zip(inner_pairs, inner)}
    repeated = frozenset((u, p))
    fixed[repeated] = outer
    l, m = [vertex(tri.tetrahedron(k), c) for k, c in ends]
    route = [s, *[point((gap-j) % n) for j in range(1, 10)], m, l]
    assert len(set(route)) == len(route) and route[-3] == point(target)
    charts = [(p, u, s), (p, v, s), (p, v, t), (p, u, t)]
    for a, b in zip(route, route[1:]):
        charts.extend(((u, a, b), (g, a, b)))
    charts.extend(((u, l, t), (l, h, t), (g, l, h), (g, h, t)))
    for chart in panels(tri, charts, fixed, repeated):
        out = R.Triangulation3(tri)
        added = fold(out, chart, outer, inner, (u, v, p, g, s, t))
        assert len(chart) == 30 and added == 80 and out.size() == 4*n+128
        return out
    raise AssertionError('No matching strip')


def root_axes(tri, eid, u, g):
    edge = tri.edge(eid)
    assert edge.degree() == 4
    ring, axes = [], {}
    for em in edge.embeddings():
        tet, turn = em.simplex(), em.vertices()
        a, b = [vertex(tet, turn[j]) for j in (2, 3)]
        ring.append(a)
        axes[frozenset((a, b))] = tet.edge(turn[2], turn[3]).index()
    assert len(set(ring)) == 4 and ring[(ring.index(u)+2) % 4] == g
    poles = set(ring) - {u, g}
    return {p: tuple(axes[frozenset((p, z))] for z in (u, g)) for p in poles}


def all_targets(tri, pole, axes, u, g, stations):
    """Test both true radial axes and the common true edge at each station."""
    rays = defaultdict(lambda: [set(), set()])
    for f in tri.triangles():
        names = vertices(f, 3)
        if len(set(names)) != 3 or pole not in names:
            continue
        for k, hub in enumerate((u, g)):
            if hub not in names:
                continue
            i, j = names.index(pole), names.index(hub)
            h = 3-i-j
            if f.edge(h).index() == axes[k]:
                rays[names[h]][k].add(f.edge(j).index())
    return all(rays[v][0] & rays[v][1] for v in stations)


def verify(n, recognise):
    assert n >= 18
    tri = make_stock(n)
    u, g = [vertex(tri.tetrahedron(i*n-1), 2) for i in (1, 3)]
    targets = [vertex(tri.tetrahedron(j), 3) for j in range(6, n-6)]
    # A uniformly extendible target sector supplies the same true meridian on each new station.
    interior = [tri.tetrahedron(r*n+8) for r in range(4)]
    extension_pole = vertex(interior[0], 0)
    extension_axes = (interior[0].edge(0, 2).index(), interior[3].edge(0, 2).index())
    assert len({te.edge(1, 3).index() for te in interior}) == 1
    assert interior[0].edge(1, 3).degree() == 4
    assert vertex(interior[3], 2) == extension_pole
    assert vertex(interior[0], 2) == u and vertex(interior[3], 0) == g
    slots = [(3-i) % n for i in range(2, 9)]
    all_copies = set()
    common = None
    all_copies = set()
    for j in slots:
        copies = {tri.tetrahedron(r*n+j).edge(1, 3).index() for r in range(4)}
        assert len(copies) == 2 and all_copies.isdisjoint(copies)
        all_copies.update(copies)
        for e in copies:
            roots = root_axes(tri, e, u, g)
            assert roots[extension_pole] == extension_axes
            assert all_targets(tri, extension_pole, extension_axes, u, g, targets)
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    print(f'{n} polygon stations, 14 distinct four-tetrahedron roots, '
          f'all {len(targets)} numerical targets available at each root.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=24)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    verify(args.width, args.recognise)
