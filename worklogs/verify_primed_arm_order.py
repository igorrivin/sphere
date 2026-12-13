"""Make the order of a repeated hub's arms a material path with one tet per join."""

from argparse import ArgumentParser

from verify_dividing_the_alphabet_direction import directions, vertices
from verify_evacuated_pole_receipts import replace_ball
from verify_healed_clock_writes import stock_pools
from verify_two_pole_payload_sweep import exchange, other, polygon_stock, vertex, write_gates


def prime(count):
    width = 6 * count + 9
    common = width - 2
    tri = polygon_stock(width)
    arms, branches = [], []
    for i in range(count):
        gap, pivot = 3 * i, 3 * i + 2
        pools = stock_pools(tri, width, gap, (common, pivot))
        side = next(s for s in (0, 1) if common in pools[s] and pivot in pools[1 - s])
        paths = [None, None]
        paths[side], paths[1 - side] = pools[side][common], pools[1 - side][pivot]
        src, dst = exchange(tri, width, gap)
        mids = write_gates(tri, (src, (0, 1, 2, 3)), (dst, (0, 1, 2, 3)), paths)
        arms.append(mids[side])
        branches.append(((pivot, 3), mids[1 - side]))
    return tri, (width - 1, 2), (3 * width - 1, 2), (common, 3), arms, branches


def archive(tri, axis, opposite, hub, arms, branches, double_cone):
    def at(flag):
        return vertex(tri.tetrahedron(flag[0]), flag[1])

    labels = {at(flag): i for i, flag in enumerate(arms)}
    edge, = directions(tri, at(axis), at(hub))
    ring = []
    for em in tri.edge(edge).embeddings():
        ids = em.vertices()
        tet = em.simplex()
        ring.append((labels.get(vertex(tet, ids[2])), tet.index(), ids[3]))

    jobs = []
    for i, (label, k, f) in enumerate(ring):
        prev = ring[i - 1][0]
        after = ring[(i + 1) % len(ring)][0]
        if label is None and prev is not None and after is not None:
            assert abs(after - prev) == 1
            jobs.append((min(prev, after), k, f))
    assert sorted(i for i, _, _ in jobs) == list(range(len(arms) - 1))

    # Read each support by true edge occurrence, since different separators
    # can be different edges with the same pair of material vertices.
    supports = []
    disturbed = set()
    for _, k, f in jobs:
        tet = tri.tetrahedron(k)
        face = [vertex(tet, c) for c in other(f)]
        q, = set(face) - {at(axis), at(hub)}
        cells = {k, tet.adjacentTetrahedron(f).index()}
        if double_cone:
            coords = vertices(tet, 4)
            rail = tet.edge(coords.index(q), coords.index(at(hub)))
            cells = {em.simplex().index() for em in rail.embeddings()}
            assert rail.degree() == len(cells) == 4
        assert disturbed.isdisjoint(cells)
        supports.append(sorted(cells))
        disturbed.update(cells)

    def safe(flag):
        v = tri.tetrahedron(flag[0]).vertex(flag[1])
        em = next(e for e in v.embeddings() if e.simplex().index() not in disturbed)
        return em.simplex().index(), em.vertex()

    arms = list(map(safe, arms))
    branches = [(safe(p), safe(l)) for p, l in branches]
    axis, opposite, hub = safe(axis), safe(opposite), safe(hub)
    added = 0
    for (i, k, f), cells in zip(jobs, supports):
        tet = tri.tetrahedron(k)
        old = {r: vertices(tri.tetrahedron(r), 4) for r in cells}
        face = [vertex(tet, c) for c in other(f)]
        u, j = at(axis), at(hub)
        q, = set(face) - {u, j}
        left, right = at(arms[i]), at(arms[i + 1])
        assert len({u, j, q, left, right}) == 5
        g = at(opposite)
        ends = (u, g) if double_cone else (u, j)
        rays = []
        for v in ends:
            r = next(r for r in cells if {v, q} <= set(old[r]))
            e = tri.tetrahedron(r).edge(old[r].index(q), old[r].index(v))
            em = next(e0 for e0 in e.embeddings() if e0.simplex().index() not in old)
            rays.append((em.simplex().index(), em.vertices()[0], em.vertices()[1]))
        new = [(left, right, q, v) for v in ends]
        if double_cone:
            assert len({u, j, g, q, left, right}) == 6
            before = {frozenset(row) for row in old.values()}
            assert before == {frozenset((j, q, m, v)) for m in (left, right) for v in ends}
            new.extend((left, right, j, v) for v in ends)
        else:
            new.append((left, right, u, j))
        ids = replace_ball(tri, old, new)
        if double_cone:
            fan = [tri.tetrahedron(z) for z in ids[2:]]
            assert fan[0].edge(0, 1) == fan[1].edge(0, 1)
            for cell, end in zip(fan, (axis, opposite)):
                common, = directions(tri, at(hub), at(end))
                assert cell.edge(2, 3).index() == common
        a, b = [tri.tetrahedron(z) for z in ids[:2]]
        for cell, (r, start, end) in zip((a, b), rays):
            assert cell.edge(2, 3) == tri.tetrahedron(r).edge(start, end)
        for c in (0, 1):
            assert a.edge(2, c) == b.edge(2, c)
        added += 1
    for i, _, _ in jobs:
        assert directions(tri, at(arms[i]), at(arms[i + 1]))
    track = list(map(at, arms))
    tips = [(at(p), at(l)) for p, l in branches]
    assert len(set(track + [v for pair in tips for v in pair])) == 3 * len(arms)
    for (tip, inner), arm in zip(tips, track):
        assert directions(tri, tip, inner) and directions(tri, inner, arm)
    assert added == len(arms) - 1
    return added, arms, branches


def check_next_writes(tri, count, arms, branches, signatures=False):
    types = set()
    width, gap = 6 * count + 9, 3 * count
    targets = [3 * i + 2 for i in range(count)]
    pivot = gap + 2
    pools = stock_pools(tri, width, gap, [pivot, *targets])
    for i, target in enumerate(targets):
        side = next(s for s in (0, 1) if target in pools[s] and pivot in pools[1 - s])
        out = type(tri)(tri)
        src, dst = exchange(out, width, gap)
        paths = [None, None]
        paths[side], paths[1 - side] = pools[side][target], pools[1 - side][pivot]
        mids = write_gates(out, (src, (0, 1, 2, 3)), (dst, (0, 1, 2, 3)), paths)

        def at(flag):
            return vertex(out.tetrahedron(flag[0]), flag[1])

        graph = {frozenset(vertices(e, 2)) for e in out.edges()}
        track = list(map(at, arms))
        inventory = [(at(h), at(inner), arm) for (h, inner), arm in zip(branches, track)]
        assert len({v for path in inventory for v in path}) == 3 * len(track)
        receipt = [at((pivot, 3)), at(mids[1 - side]), at(mids[side]), inventory[i][0]]
        assert len(set(receipt)) == 4
        assert set(receipt[:-1]).isdisjoint(v for path in inventory for v in path)
        for path in [track, receipt, *inventory]:
            assert all(frozenset((a, b)) in graph for a, b in zip(path, path[1:]))
        if signatures:
            types.add(out.isoSig_EdgeDegrees())
    return len(types)


def verify(count, recognise, double_cone, test_write, signatures):
    tri, axis, opposite, hub, arms, branches = prime(count)
    before = tri.size()
    edges, arms, branches = archive(tri, axis, opposite, hub, arms, branches, double_cone)
    cost = tri.size() - before
    assert edges == count - 1 and cost == (0 if double_cone else edges)
    size = tri.size()
    if test_write or signatures:
        distinct = check_next_writes(tri, count, arms, branches, signatures)
        if signatures:
            print(f'{distinct} distinct unmarked isomorphism signatures among {count} outputs.')
        print(f'All {count} choices retained their assignment on the full ordered inventory.')
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    print(f'{count} ordered arms, {cost} additional tetrahedra, final size {size}.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--arms', type=int, default=8)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--double-cone', action='store_true')
    parser.add_argument('--test-write', action='store_true')
    parser.add_argument('--signatures', action='store_true')
    args = parser.parse_args()
    assert args.arms >= 2
    verify(args.arms, args.recognise, args.double_cone, args.test_write, args.signatures)
