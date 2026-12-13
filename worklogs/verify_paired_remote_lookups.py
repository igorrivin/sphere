"""Verify the two remote lookups on each side of a persistent local edge."""

from argparse import ArgumentParser

from verify_evacuated_pole_receipts import (
    all_station_paths, check_chain, compatible_pool, corner, free_gap, polygon_stock,
    renew, root_pool, spare_pool, spend_spare, vertex, write_gates,
)
from verify_single_rail_path_writes import link_edges
from verify_two_pole_payload_sweep import exchange


def gap_pools(tri, width, gap, stations):
    p, q, u, g, _, _ = free_gap(tri, width, gap)
    result = []
    for pole, rows in ((p, (0, 3)), (q, (1, 2))):
        axes = tuple(tri.tetrahedron(row * width + gap).edge(0, 2).index() for row in rows)
        hits = compatible_pool(tri, width, stations, pole, (u, g), axes)
        result.append((pole, axes, hits))
    return result


def stock_write(tri, width, gap, remote, donor, side):
    pools = gap_pools(tri, width, gap, {remote, donor})
    paths = [None, None]
    paths[side] = pools[side][2][remote]
    paths[1 - side] = pools[1 - side][2][donor]
    a, b = exchange(tri, width, gap)
    mids = write_gates(tri, (a, (0, 1, 2, 3)), (b, (0, 1, 2, 3)), paths)
    return mids[side], mids[1 - side]


def renewed_write(tri, width, active, old_station, other, opposite, reflect, left, right):
    root, _, z, _, spare, bridge = renew(
        tri, active, (old_station, 3), other, opposite, reflect, with_bridge=True)
    cell, (p, q, u, g) = root
    small = spare_pool(tri, width, root, spare, {left})[left]
    large = root_pool(tri, width, root, {right})[right]
    mids = write_gates(tri, root, (cell, (p, q, g, u)), ([*small, *bridge], large))
    return z, mids


def local_block(tri, width, base, second, remote, orientations):
    roles = (8, 9, 10, 11, 13, 14, 15) if second else (1, 2, 3, 4, 6, 7, 16)
    b, middle, t, d, j, r, s = [base + delta for delta in roles]
    side, first_axis, first_reflection, second_reflection, reset_at_left = orientations
    l, m = stock_write(tri, width, d, remote, j, side)
    z, (e, c) = renewed_write(tri, width, m, j, l, first_axis, first_reflection, s, middle)
    _, (f, _) = renewed_write(
        tri, width, c, middle, e, not first_axis, second_reflection, t, b)
    axes = corner(tri, (width - 1, 2)), corner(tri, (3 * width - 1, 2))
    if not first_axis:
        axes = axes[::-1]
    (sk, tk), _, _ = spend_spare(tri, f, *axes, False)
    source, target = tri.tetrahedron(sk), tri.tetrahedron(tk)
    # Each of the four boundary paths via the old endpoints survives the 4-to-4.
    # The first role at both gates is P and the second is Q.
    slot = 0 if reset_at_left else 1
    other_slot = 1 - slot
    wanted = (source.edge(slot, 2).index(), target.edge(slot, 2).index())
    ends = vertex(source, 2), vertex(target, 2)
    site = corner(tri, (r, 3))
    pole = vertex(source, slot)
    halves = [{}, {}]
    for em in tri.vertex(site).embeddings():
        tet, c0 = em.simplex(), em.vertex()
        for face in range(4):
            if face == c0:
                continue
            cs = {vertex(tet, a): a for a in range(4) if a != face}
            for index, (end, axis) in enumerate(zip(ends, wanted)):
                if set(cs) == {site, pole, end} and tet.edge(cs[pole], cs[end]).index() == axis:
                    halves[index][tet.edge(cs[pole], c0).index()] = tet.index(), face
    common = min(halves[0].keys() & halves[1].keys())
    by_r = [half[common] for half in halves]
    # Old endpoint T is corner 3 of the G gate. Find the matching face at U
    # via the common inside triangle P,Q,T.
    peer = target.adjacentTetrahedron(2)
    gluing = target.adjacentGluing(2)
    via_t = [(peer.index(), gluing[slot]), (tk, slot)]
    assert vertex(peer, gluing[other_slot]) == vertex(source, other_slot)
    paths = (by_r, via_t) if reset_at_left else (via_t, by_r)
    write_gates(tri, (sk, (0, 1, 2, 3)), (tk, (0, 1, 2, 3)), paths)
    receipt = [(remote, 3), l, z, e, (s, 3)]
    check_chain(tri, receipt)
    return receipt


def certify_sectors(tri, width, h1, h2):
    stations = set(range(17, width)) - {h1, h2}
    # d labels the edge between d and d+1. Ignore the wrap edge into the register.
    for d in range(17, width - 1):
        pools = gap_pools(tri, width, d, stations)
        for side, (pole, axes, supported) in enumerate(pools):
            threshold = (h1, h2)[side]
            wanted = {j for j in stations if (j < threshold) == (d < threshold)}
            assert set(supported) == wanted, (d, side, set(supported) ^ wanted)
            cell = tri.tetrahedron(d)
            u = vertex(cell, 2)
            g = vertex(tri.tetrahedron(2 * width + d), 2)
            for j in wanted:
                paths = all_station_paths(tri, width, j, pole, (u, g))
                sheets = {a[0] // width for dirs, (a, _) in paths if dirs == axes}
                assert sheets == {side}, (d, j, side, sheets)


def link_lifts(tri, centre, flags):
    rows, _ = link_edges(tri, centre)
    arcs = {}
    for sides in rows.values():
        a, b = sides[0][3]
        ends = []
        for direction in (a, b):
            edge = tri.edge(direction)
            ends.append(next(edge.vertex(i).index() for i in (0, 1)
                             if edge.vertex(i).index() != centre))
        x, y = ends
        arcs.setdefault((x, y), set()).add((a, b))
        arcs.setdefault((y, x), set()).add((b, a))
    vs = [corner(tri, flag) for flag in flags]
    alive = None
    for x, y in zip(vs, vs[1:]):
        pairs = arcs.get((x, y), ())
        alive = {target for source, target in pairs if alive is None or source in alive}
    return alive


FIRST = (0, False, True, False, True)
SECOND = (1, True, True, True, True)


def certify_pair(n, h1, h2, recognise=False):
    assert 17 <= min(h1, h2) < max(h1, h2) < n
    tri = polygon_stock(n)
    a = local_block(tri, n, 0, False, h1, FIRST)
    b = local_block(tri, n, 0, True, h2, SECOND)
    check_chain(tri, a + b[::-1])
    certify_sectors(tri, n, h1, h2)
    assert tri.size() == 4 * n + 352
    assert not link_lifts(tri, corner(tri, (n - 1, 2)), a + b[::-1])
    assert not link_lifts(tri, corner(tri, (3 * n - 1, 2)), a + b[::-1])
    if recognise:
        assert tri.isSphere()
    return tri.size()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=34)
    parser.add_argument('--targets', nargs=2, type=int, default=(23, 28))
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--middle-register', action='store_true',
                        help='also write a second pair from inside the first numerical interval')
    parser.add_argument('--templates', action='store_true',
                        help='check all 40 profiles with up to five exterior stations')
    args = parser.parse_args()
    if args.templates:
        count = 0
        for width in range(19, 23):
            for h1 in range(17, width):
                for h2 in range(17, width):
                    if h1 != h2:
                        certify_pair(width, h1, h2, args.recognise)
                        count += 1
        print(f'Verified all {count} exterior templates')
        return
    if args.middle_register:
        n = 108
        tri = polygon_stock(n)
        a = local_block(tri, n, 0, False, 48, FIRST)
        b = local_block(tri, n, 0, True, 82, SECOND)
        c = local_block(tri, n, 55, False, 37, SECOND)
        d = local_block(tri, n, 55, True, 95, FIRST)
        p, q = a + b[::-1], c + d[::-1]
        check_chain(tri, p)
        check_chain(tri, q)
        assert {corner(tri, x) for x in p}.isdisjoint({corner(tri, x) for x in q})
        assert tri.size() == 4 * n + 704
        if args.recognise:
            assert tri.isSphere()
        print(f'Paired (48,82) and (37,95) in {tri.size()} tetrahedra')
        return
    n = args.width
    h1, h2 = args.targets
    size = certify_pair(n, h1, h2, args.recognise)
    print(f'{n} stations; paired {h1} with {h2}; verified both original meridian '
          f'families at every untouched exterior gap; {size} tetrahedra')


if __name__ == '__main__':
    main()
