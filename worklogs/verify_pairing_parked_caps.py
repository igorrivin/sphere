"""Isolate two high caps and merge their bounded-degree rails into a readable pair."""

from verify_evacuated_pole_receipts import replace_ball
from verify_folding_an_embedded_bigon import fold_bigon
from verify_folding_remote_registers import (
    FIRST, SECOND, boundaries, cap_edge, cap_vertex, check_chain, corner, face_edges,
    gap_pools, insert_pillow, local_block, polygon_stock, repair, stock_write, vertex,
)


def subdivide_guard_face(tri, flag):
    cell, opposite, order = flag
    tet = tri.tetrahedron(cell)
    other = tet.adjacentTetrahedron(opposite).index()
    outside = tet.adjacentGluing(opposite)[opposite]
    p, g, _ = (vertex(tet, c) for c in order)
    old = {k: [vertex(tri.tetrahedron(k), j) for j in range(4)] for k in (cell, other)}
    charts = []
    for k, f in ((cell, opposite), (other, outside)):
        for j in range(4):
            if j != f:
                row = old[k][:]
                row[j] = -1
                charts.append(row)
    ids = replace_ball(tri, old, charts)
    for k, row in zip(ids, charts):
        if {p, g, -1} <= set(row):
            guard = row.index(-1)
            roles = row.index(p), row.index(g), guard
            f, = set(range(4)) - set(roles)
            return (k, f, roles), (k, guard)
    raise AssertionError('Missing marked face after stellar subdivision')


def isolate(tri, live, apex, high, pole):
    ring = []
    for em in tri.edge(live).embeddings():
        tet, pm = em.simplex(), em.vertices()
        p, g, h, f = (pm[j] for j in range(4))
        if vertex(tet, p) != pole:
            p, g = g, p
        ring.append((vertex(tet, h), (tet.index(), f, (p, g, h))))
    # Only the high cap and its local cells belong between the two high flags.
    instances = [i for i, (v, _) in enumerate(ring) if v == high]
    for i in instances:
        for j in instances:
            if i == j:
                continue
            arc = ring[i:j + 1] if i < j else ring[i:] + ring[:j + 1]
            if len(arc) > 32 or apex not in {v for v, _ in arc}:
                continue
            (a, x), (b, y) = [subdivide_guard_face(tri, ring[k][1]) for k in (i, j)]
            insert_pillow(tri, a, b)
            return x, y
    raise AssertionError('The selected cap is not between two close occurrences of its high')


def comparison_faces(tri, first, second, marker, p, g):
    w = corner(tri, marker)
    rows = face_edges(tri, {p, g, w})
    pg = tuple(sorted((p, g)))
    for a, left in rows.items():
        for b, right in rows.items():
            if (left[pg] == first and right[pg] == second
                    and all(left[k] == right[k] for k in left if k != pg)):
                return a, b
    raise AssertionError('The private comparison faces do not share both radial edges')


def join_two(tri, width, gap, roots, numbers, wanted):
    markers = []
    for start, high in zip(roots, numbers):
        p, axes, _ = gap_pools(tri, width, gap, wanted)[0]
        assert cap_edge(tri, start, 0) == axes[1]
        markers.append(isolate(
            tri, axes[1], cap_vertex(tri, start, 0), corner(tri, (high, 3)), p))
        assert tri.edge(cap_edge(tri, start, 0)).degree() == 27
    p, axes, _ = gap_pools(tri, width, gap, wanted)[0]
    g = corner(tri, (3 * width - 1, 2))
    # Keep the opposite guard in each pair for the marked final readout.
    walls = []
    keep = []
    for start, pair in zip(roots, markers):
        ordered = sorted(pair, key=lambda flag: corner(tri, flag))
        walls.extend(comparison_faces(tri, cap_edge(tri, start, 0), axes[1], ordered[0], p, g))
        keep.append(ordered[1])
    fold_bigon(tri, walls, p, g)
    return tuple(roots), keep, numbers


def decode(tri, records):
    whole = {corner(tri, guard): station for _, guards, stations in records
             for guard, station in zip(guards, stations)}
    assert len(whole) == 2 * len(records)
    seen = set()
    names = []
    for starts, guards, stations in records:
        edges = {cap_edge(tri, start, 0) for start in starts}
        assert len(edges) == 1
        edge = edges.pop()
        assert edge not in seen
        seen.add(edge)
        link = {vertex(em.simplex(), em.vertices()[2]) for em in tri.edge(edge).embeddings()}
        registered = link & whole.keys()
        assert registered == {corner(tri, g) for g in guards}
        for guard, station in zip(guards, stations):
            check_chain(tri, [guard, (station, 3)])
        names.append(tuple(sorted(whole[v] for v in registered)))
    return names


def run(recognise=False):
    count = 8
    base0, low, right, high, far, n = boundaries(count)
    tri = polygon_stock(n)
    a = local_block(tri, n, 0, False, 23, FIRST)
    b = local_block(tri, n, 0, True, far, SECOND)
    check_chain(tri, a + b[::-1])
    stock_write(tri, n, 30, 32, right, 0)
    roots, groups = [], []
    order = (2, 6, 0, 4)
    for i, j in enumerate(order):
        base = base0 + 18 * i
        a = local_block(tri, n, base, False, low + count - i - 1, SECOND)
        b = local_block(tri, n, base, True, high + j, FIRST)
        check_chain(tri, a + b[::-1])
        gap = base + 22
        roots.append(repair(tri, n, 32, gap, b))
        if i % 2:
            numbers = [high + k for k in order[i - 1:i + 1]]
            groups.append(join_two(tri, n, gap, roots[-2:], numbers, set(range(high, high + count))))
        read = decode(tri, groups)
        assert read == [tuple(sorted(high + k for k in order[i:i + 2]))
                        for i in range(0, 2 * len(groups), 2)]
        lows = set(range(low, low + count - i - 1))
        highs = set(range(high, high + count)) - {high + k for k in order[:i + 1]}
        pools = gap_pools(tri, n, gap, lows | highs)
        counts = [(len(lows & hits.keys()), len(highs & hits.keys())) for _, _, hits in pools]
        print(f'After high {j}, recovered {[(a - high, b - high) for a, b in read]}, '
              f'remaining low/high pools {counts}')
    # Two guard-face subdivisions and a 0-to-2 cost ten per isolated rail.
    # Two such rails and a four-face fold add 32 per recovered pair.
    assert tri.size() == 4 * n + 352 + 38 + 4 * 364 + 2 * 32
    if recognise:
        assert tri.isSphere()
    return tri


if __name__ == '__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    run(parser.parse_args().recognise)
