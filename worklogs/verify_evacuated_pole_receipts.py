"""Replace a six-tetrahedron edge star to renew the next two-pole payload root."""

from argparse import ArgumentParser
from collections import defaultdict
from random import Random

from verify_two_pole_payload_sweep import R, free_gap, other, polygon_stock, vertex, write, write_gates


def face_flags(charts):
    flags = defaultdict(list)
    for index, corners in charts.items():
        for f in range(4):
            flags[frozenset(corners[i] for i in other(f))].append((index, f))
    return flags


def replace_ball(tri, old, charts):
    """Keep the abstract boundary map, including identifications between its own faces."""
    outer = {}
    for names, flags in face_flags(old).items():
        if len(flags) == 2:
            continue
        (k, f), = flags
        cell = tri.tetrahedron(k)
        perm = cell.adjacentGluing(f)
        outer[names] = (cell.adjacentTetrahedron(f).index(), perm[f],
                        {old[k][i]: perm[i] for i in other(f)})
    for k in old:
        cell = tri.tetrahedron(k)
        for f in range(4):
            if cell.adjacentTetrahedron(f) is not None:
                cell.unjoin(f)
    ids = list(old)
    ids.extend(tri.newTetrahedron().index() for _ in range(len(charts) - len(ids)))
    new = dict(zip(ids, charts))
    boundary = {}

    def join(k, f, peer, g, coordinates):
        p = [g if j == f else coordinates[new[k][j]] for j in range(4)]
        tri.tetrahedron(k).join(f, tri.tetrahedron(peer), R.Perm4(*p))

    for names, flags in face_flags(new).items():
        if len(flags) == 1:
            boundary[names], = flags
        else:
            (k, f), (peer, g) = flags
            join(k, f, peer, g, {new[peer][j]: j for j in other(g)})
    assert boundary.keys() == outer.keys()
    for names, (k, f) in boundary.items():
        if tri.tetrahedron(k).adjacentTetrahedron(f) is not None:
            continue
        peer, g, coordinates = outer[names]
        if peer in old:
            old_corners = old[peer]
            peer_key = frozenset(old_corners[i] for i in other(g))
            peer, g = boundary[peer_key]
            coordinates = {v: new[peer].index(old_corners[i]) for v, i in coordinates.items()}
        join(k, f, peer, g, coordinates)
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    return ids


def corner(tri, flag):
    return vertex(tri.tetrahedron(flag[0]), flag[1])


def renew(tri, mid, printed, other_mid, opposite_axis, reflect, with_bridge=False, strip_length=2):
    """Remove the active U–L (or G–L) edge and return flags for the renewed root and pivot."""
    k, l = mid
    # The first strip runs from U to H, the second from H to G.
    if opposite_axis:
        k += strip_length - 1
    end = 2 + int(opposite_axis)
    cell = tri.tetrahedron(k)
    axis, h, m = vertex(cell, end), corner(tri, printed), corner(tri, other_mid)
    sectors, ring = [], []
    for embedding in cell.edge(end, l).embeddings():
        tet, p = embedding.simplex(), embedding.vertices()
        sectors.append((tet.index(), [p[i] for i in range(4)]))
        ring.append((vertex(tet, p[2]), vertex(tet, p[3])))
    assert len(ring) == 6 and all(pair[1] == ring[(i + 1) % 6][0] for i, pair in enumerate(ring))
    points = [pair[0] for pair in ring]
    pos = points.index(h)
    direction = -1 if reflect else 1
    positions = [(pos + direction * (i - 1)) % 6 for i in range(6)]
    assert points[positions[4]] == m and points[positions[3]] == points[positions[5]]
    assert len(set(points)) == 5
    # A and B are different abstract G corners on the boundary of this ball.
    labels = dict(zip(positions, ('P', 'H', 'Q', 'A', 'M', 'B')))
    old = {}
    for i, (index, (u, v, c, d)) in enumerate(sectors):
        if vertex(tri.tetrahedron(index), u) != axis:
            u, v = v, u
        corners = [None] * 4
        corners[u], corners[v], corners[c], corners[d] = 'U', 'L', labels[i], labels[(i + 1) % 6]
        old[index] = corners
    panels = [('P', 'H', 'Q'), ('P', 'Q', 'A'), ('P', 'A', 'Z'),
              ('A', 'M', 'Z'), ('P', 'M', 'Z'), ('P', 'M', 'B')]
    charts = [(apex, *panel) for apex in ('U', 'L') for panel in panels]
    ids = replace_ball(tri, old, charts)
    root = ids[1], (1, 2, 0, 3)   # P,Q,U,A
    z_panel = ids[2]              # U,P,A,Z
    pivot_path = [(z_panel, 2), (z_panel, 0)]
    result = root, pivot_path, (z_panel, 3), (ids[len(panels)], 0)
    if with_bridge:
        return (*result, (ids[5], 3), [(ids[5], 0), (ids[4], 0), (ids[2], 0)])
    return result


def all_station_paths(tri, width, station, pole, ends):
    """Enumerate every true pair of radial endpoint edges, including parallel incidences."""
    h = vertex(tri.tetrahedron(station), 3)
    sides = [[], []]
    for row in range(4):
        k = row * width + station
        tet = tri.tetrahedron(k)
        corners = {vertex(tet, j): j for j in other(1)}
        for side, end in enumerate(ends):
            if set(corners) == {pole, h, end}:
                middle = tet.edge(corners[pole], corners[h]).index()
                axis = tet.edge(corners[pole], corners[end]).index()
                sides[side].append((middle, axis, (k, 1)))
    return [((a, b), (first, last)) for x, a, first in sides[0]
            for y, b, last in sides[1] if x == y]


def compatible_pool(tri, width, remaining, pole, ends, wanted):
    hits = {}
    for j in sorted(remaining):
        for axes, flags in all_station_paths(tri, width, j, pole, ends):
            if axes == wanted:
                hits[j] = flags
                break
    return hits


def root_pool(tri, width, root, remaining):
    k, r = root
    tet = tri.tetrahedron(k)
    pole, u, g = [vertex(tet, i) for i in r[1:]]
    axes = tuple(tet.edge(r[1], c).index() for c in r[2:])
    return compatible_pool(tri, width, remaining, pole, (u, g), axes)


def spare_pool(tri, width, root, spare, remaining):
    k, (p, _, u, g) = root
    tet = tri.tetrahedron(k)
    last, corner_g = spare
    axes = tet.edge(p, u).index(), tri.tetrahedron(last).edge(1, corner_g).index()
    return compatible_pool(tri, width, remaining, vertex(tet, p),
                           (vertex(tet, u), vertex(tet, g)), axes)


def check_chain(tri, flags):
    path = [corner(tri, flag) for flag in flags]
    assert len(path) == len(set(path))
    pairs = {frozenset((a, b)) for a, b in zip(path, path[1:])}
    for edge in tri.edges():
        pairs.discard(frozenset(edge.vertex(i).index() for i in (0, 1)))
    assert not pairs


def experiment(width, seed, extra):
    assert width >= 10 and extra >= 1
    tri = polygon_stock(width)
    first, unused_pivot = 3, width - 2
    mids = write(tri, width, 0, (first, unused_pivot))
    mid, other_mid = mids
    printed = first, 3
    pending = set(range(4, width - 2))
    rng = Random(seed)
    pool_sizes, selected, chain, leaves = [], [], [], []
    for time in range(extra):
        candidates = []
        for reflect in (False, True):
            trial = R.Triangulation3(tri)
            root, path, z, l = renew(trial, mid, printed, other_mid, time > 0, reflect)
            candidates.append((trial, root, path, z, l, root_pool(trial, width, root, pending)))
        pool_sizes.append([len(row[-1]) for row in candidates])
        trial, root, path, z, l, pool = max(candidates, key=lambda row: len(row[-1]))
        if not pool:
            break
        tri = trial
        # Only current-midpoint flags need updating across the replacement.
        if chain:
            chain[-1] = l
        else:
            chain.append(l)
        chain.append(z)
        leaves.append((printed, l))
        j = rng.choice(sorted(pool))
        k, (p, q, u, g) = root
        mids = write_gates(tri, root, (k, (p, q, g, u)), (path, pool[j]))
        chain.extend(mids)
        mid, other_mid = mids[1], mids[0]
        printed = j, 3
        selected.append(j)
        pending.remove(j)
        check_chain(tri, chain)
        for leaf in leaves:
            check_chain(tri, leaf)
        check_chain(tri, (mid, printed))
    good = [d for d in range(1, width - 1) if free_gap(tri, width, d)]
    return tri, pool_sizes, selected, good


def spend_spare(tri, small, axis, other_axis, reflect):
    """Exchange the short print's E–S octahedron and keep E attached to the clock."""
    c, midpoint = small
    cell = tri.tetrahedron(c)
    edge = cell.edge(midpoint, 3)
    assert edge.degree() == 4
    e = vertex(cell, midpoint)
    ring, sectors = [], []
    for embedding in edge.embeddings():
        tet, perm = embedding.simplex(), embedding.vertices()
        v, w, a, b = [perm[j] for j in range(4)]
        if vertex(tet, v) != e:
            v, w = w, v
        ring.append((vertex(tet, a), vertex(tet, b)))
        sectors.append((tet.index(), v, w, a, b))
    assert all(pair[1] == ring[(i + 1) % 4][0] for i, pair in enumerate(ring))
    points = [pair[0] for pair in ring]
    i = points.index(axis)
    assert len(set(points)) == 4 and points[(i + 2) % 4] == other_axis
    step = -1 if reflect else 1
    names = {points[(i + step * j) % 4]: name for j, name in enumerate(('U', 'P', 'G', 'Q'))}
    old = {}
    for (index, v, w, a, b), (first, last) in zip(sectors, ring):
        labels = [None] * 4
        labels[v], labels[w], labels[a], labels[b] = 'E', 'S', names[first], names[last]
        old[index] = labels
    chart = [('P', 'Q', 'U', 'E'), ('P', 'Q', 'E', 'G'),
             ('P', 'Q', 'G', 'S'), ('P', 'Q', 'S', 'U')]
    ids = replace_ball(tri, old, chart)
    return (ids[0], ids[2]), (ids[0], 3), [(ids[0], 1), (ids[1], 1)]


def two_payload_experiment(width, seed, extra, test_spare=False):
    assert width >= 10 and extra >= 1
    tri = polygon_stock(width)
    first = 3
    mid, other_mid = write(tri, width, 0, (first, width - 2))
    printed = first, 3
    remaining = set(range(4, width - 2))
    rng = Random(seed)
    pool_sizes, selected = [], []
    for time in range(extra):
        choices = []
        for reflect in (False, True):
            trial = R.Triangulation3(tri)
            root, _, z, l, spare, bridge = renew(
                trial, mid, printed, other_mid, time > 0, reflect, with_bridge=True)
            left = spare_pool(trial, width, root, spare, remaining)
            right = root_pool(trial, width, root, remaining)
            count = len(left) * len(right) - len(left.keys() & right.keys())
            choices.append((count, trial, root, z, l, left, right, bridge))
        pool_sizes.append([(len(c[5]), len(c[6])) for c in choices])
        count, trial, root, z, l, left, right, bridge = max(choices, key=lambda c: c[0])
        if count == 0:
            break
        tri = trial
        small, large = rng.choice([(a, b) for a in left for b in right if a != b])
        k, (p, q, u, g) = root
        before = tri.size()
        paths = ([*left[small], *bridge], right[large])
        mids = write_gates(tri, root, (k, (p, q, g, u)), paths)
        assert tri.size() == before + 44
        for start, _ in mids:
            assert all(len({vertex(tri.tetrahedron(i), c) for c in range(4)}) == 4
                       for i in range(start, start + 6))
        check_chain(tri, [(small, 3), *mids, (large, 3)])
        check_chain(tri, (printed, l, z, mids[0]))
        mid, other_mid = mids[1], mids[0]
        printed = large, 3
        remaining.difference_update((small, large))
        if test_spare:
            reloads = []
            # These root corner flags survive the write and retain the chosen U,G identities.
            axis, other_axis = corner(tri, (k, u)), corner(tri, (k, g))
            for reflect in (False, True):
                trial = R.Triangulation3(tri)
                (left_gate, right_gate), e, _ = spend_spare(trial, mids[0], axis, other_axis, reflect)
                check_chain(trial, (z, e, mids[1], (large, 3)))
                a, b = trial.tetrahedron(left_gate), trial.tetrahedron(right_gate)
                directions = (a.edge(1, 2).index(), b.edge(1, 2).index())
                row = compatible_pool(trial, width, remaining, vertex(a, 1),
                                      (vertex(a, 2), vertex(b, 2)), directions)
                reloads.append(len(row))
            print(f'After write {time + 1}, spare-root large-side pools {reloads}')
        selected.append((small, large))
    return tri, pool_sizes, selected, [d for d in range(1, width - 1) if free_gap(tri, width, d)]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=38)
    parser.add_argument('--seed', type=int, default=12)
    parser.add_argument('--extra', type=int, default=12)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--two-payloads', action='store_true')
    parser.add_argument('--test-spare', action='store_true')
    args = parser.parse_args()
    if args.two_payloads or args.test_spare:
        sphere, sizes, selected, gaps = two_payload_experiment(
            args.size, args.seed, args.extra, args.test_spare)
    else:
        sphere, sizes, selected, gaps = experiment(args.size, args.seed, args.extra)
    if args.recognise:
        copy = R.Triangulation3(sphere)
        copy.simplify()
        assert copy.isSphere()
    print(f'{sphere.size()} tetrahedra, usable pools {sizes}, selected {selected}, free gaps {gaps}')
