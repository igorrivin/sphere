"""Run the fixed lookup programs and inspect the two sides of the repairing fold."""

from argparse import ArgumentParser
from itertools import permutations, product

from verify_folding_an_embedded_bigon import R, fold_bigon
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_paired_remote_lookups import (
    FIRST, SECOND, check_chain, corner, gap_pools, local_block, polygon_stock, stock_write, vertex,
)


def face_edges(tri, wanted):
    """List the true edges on each triangle having the three specified vertices."""
    result = {}
    for em in tri.vertex(min(wanted, key=lambda v: tri.vertex(v).degree())).embeddings():
        tet = em.simplex()
        for f in range(4):
            corners = {vertex(tet, j): j for j in range(4) if j != f}
            if corners.keys() != wanted:
                continue
            edges = {(a, b): tet.edge(corners[a], corners[b]).index()
                     for a in wanted for b in wanted if a < b}
            result[tet.triangle(f).index()] = edges
    return result


def repair(tri, width, comparison, next_gap, high_path):
    p, first, _ = gap_pools(tri, width, comparison, [])[0]
    q, second, _ = gap_pools(tri, width, next_gap, [])[0]
    assert p == q and first[0] == second[0] and first[1] != second[1]
    g = corner(tri, (3 * width - 1, 2))
    l, z = (corner(tri, flag) for flag in high_path[1:3])
    pg = tuple(sorted((p, g)))
    kinds = ({p, g, z}, {p, g, l}, {p, z, l}, {g, z, l})
    rows = [face_edges(tri, kind) for kind in kinds]
    rows[0] = {f: es for f, es in rows[0].items() if es[pg] == first[1]}
    rows[1] = {f: es for f, es in rows[1].items() if es[pg] == second[1]}
    for faces in product(*rows):
        records = [row[f] for row, f in zip(rows, faces)]
        if all(len({entry[pair] for entry in records if pair in entry}) == 1
               for pair in set().union(*records) - {pg}):
            start = tri.size()
            fold_bigon(tri, list(faces), p, g)
            assert tri.size() == start + 12
            return start
    raise AssertionError('The two actual PG edges lack the four-face disk in the named tetrahedra')


def boundaries(count):
    first_base = 35
    low = first_base + 18 * count + 5
    right = low + count - 1 + 5
    high = right + 5
    far = high + count - 1 + 5
    return first_base, low, right, high, far, far + 8


def cap_edge(tri, start, side):
    return tri.tetrahedron(start + 6 * side + 4).edge(0, 1).index()


def cap_vertex(tri, start, side):
    return vertex(tri.tetrahedron(start + 6 * side + 4), 3)


def archive_high_caps(tri, edge_no, markers, guards, pole, width, gap, lows, highs):
    """Split off the interval containing all right cap apices and no left ones."""
    positives = {cap_vertex(tri, start, 0) for start in markers}
    negatives = {cap_vertex(tri, start, 1) for start in markers}
    ring = []
    for em in tri.edge(edge_no).embeddings():
        tet, pm = em.simplex(), em.vertices()
        p, g, k, f = (pm[j] for j in range(4))
        if vertex(tet, p) != pole:
            p, g = g, p
        ring.append((vertex(tet, k), (tet.index(), f, (p, g, k))))
    for i, (a, f1) in enumerate(ring):
        for j, (b, f2) in enumerate(ring):
            if {a, b} != set(guards):
                continue
            segment = ring[i:j + 1] if i <= j else ring[i:] + ring[:j + 1]
            labels = {name for name, _ in segment}
            if positives <= labels and negatives.isdisjoint(labels):
                trial = R.Triangulation3(tri)
                insert_pillow(trial, f1, f2)
                ids = {cap_edge(trial, start, 0) for start in markers}
                if len(ids) != 1 or any(cap_edge(trial, s, 1) in ids for s in markers):
                    continue
                archived = ids.pop()
                pools = gap_pools(trial, width, gap, highs | lows)
                if (archived != pools[0][1][1] and highs | lows <= pools[0][2].keys()
                        and lows <= pools[1][2].keys()):
                    return trial, archived, pools
    raise AssertionError('The marked caps have no guard-bounded interval')


def read_archive(tri, edge_no, starts, high, count):
    caps = {cap_vertex(tri, start, 0) for start in starts}
    stations = {corner(tri, (high + i, 3)): i for i in range(count)}
    word = []
    for em in tri.edge(edge_no).embeddings():
        v = vertex(em.simplex(), em.vertices()[2])
        if v in caps or v in stations:
            if not word or word[-1] != v:
                word.append(v)
    if len(word) > 1 and word[0] == word[-1]:
        word.pop()
    members = set()
    for i, v in enumerate(word):
        if v in caps:
            left, right = word[i - 1], word[(i + 1) % len(word)]
            assert left == right and left in stations
            members.add(stations[left])
    assert len(members) == len(starts)
    return members


def construct(count, order, archive_after=0):
    base0, low, right, high, far, n = boundaries(count)
    tri = polygon_stock(n)
    first = local_block(tri, n, 0, False, 23, FIRST)
    second = local_block(tri, n, 0, True, far, SECOND)
    check_chain(tri, first + second[::-1])
    stock_write(tri, n, 30, 32, right, 0)
    lows = set(range(low, low + count))
    highs = set(range(high, high + count))
    repairs, archived, history = [], None, []
    for i, j in enumerate(order):
        base = base0 + 18 * i
        lo, hi = low + count - 1 - i, high + j
        source = local_block(tri, n, base, False, lo, SECOND)
        target = local_block(tri, n, base, True, hi, FIRST)
        check_chain(tri, source + target[::-1])
        next_gap = base + 22 if i + 1 < count else lo - 1
        start = repair(tri, n, 32, next_gap, target)
        repairs.append(start)
        lows.remove(lo)
        highs.remove(hi)
        pools = gap_pools(tri, n, next_gap, highs | lows)
        assert all(lows <= hits.keys() for _, _, hits in pools)
        assert highs | lows <= pools[0][2].keys()
        if archive_after and i + 1 == archive_after:
            pole, axes, _ = pools[0]
            guards = [corner(tri, (station, 3)) for station in (high - 1, high + count)]
            tri, archived, pools = archive_high_caps(
                tri, axes[1], repairs, guards, pole, n, next_gap, lows, highs)
            assert highs | lows <= pools[0][2].keys() and lows <= pools[1][2].keys()
            assert pools[0][1][1] != archived
        if archive_after and i + 1 >= archive_after:
            ids = {cap_edge(tri, s, 0) for s in repairs[:archive_after]}
            assert len(ids) == 1 and pools[0][1][1] not in ids
            assert read_archive(tri, ids.pop(), repairs[:archive_after], high, count) == set(order[:archive_after])
        history.append(sorted((len(lows & hits.keys()), len(highs & hits.keys())) for _, _, hits in pools))
    required = 4 * n + 352 + 38 + len(order) * 364
    assert tri.size() == required + 2 * (archived is not None)
    return tri, repairs, history


def rooted_table(tri, root, repairs):
    """Full ordered face table, with finitely many roles repeated in every job."""
    cell_role, vertex_role = {}, {}
    for start in repairs:
        for i in range(364):
            cell_role[start - 352 + i] = i
        for side in (0, 1):
            vertex_role[cap_vertex(tri, start, side)] = side + 1
    queue = [(root, (0, 1, 2, 3))]
    known = {root: (0, (0, 1, 2, 3))}
    table = bytearray()
    for index, ordering in queue:
        tet = tri.tetrahedron(index)
        table.extend(cell_role.get(index, 364).to_bytes(2, 'little'))
        table.extend(vertex_role.get(vertex(tet, j), 0) for j in ordering)
        for f in ordering:
            peer = tet.adjacentTetrahedron(f).index()
            gluing = tet.adjacentGluing(f)
            image = tuple(gluing[j] for j in ordering)
            if peer not in known:
                known[peer] = len(queue), image
                queue.append((peer, image))
            number, previous = known[peer]
            table.extend(number.to_bytes(4, 'little'))
            table.extend(previous.index(j) for j in image)
    assert len(queue) == tri.size()
    return bytes(table)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--count', type=int, default=7)
    parser.add_argument('--order', type=int, nargs='+', default=None)
    parser.add_argument('--archive-after', type=int, default=0)
    parser.add_argument('--fibres', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    if args.fibres:
        tables = set()
        for order in permutations(range(3)):
            tri, repairs, _ = construct(3, order)
            tables.add(rooted_table(tri, boundaries(3)[-1] - 2, repairs))
        assert len(tables) == 1
        print('The six rank-three programs have one identical decorated rooted face table')
        return
    count = args.count
    order = list(range(count)) if args.order is None else args.order
    assert count > 0 and len(order) == len(set(order)) and set(order) <= set(range(count))
    assert 0 <= args.archive_after <= len(order)
    tri, _, history = construct(count, order, args.archive_after)
    if args.recognise:
        assert tri.isSphere()
    print(f'{len(order)} folded pairs, {tri.size()} tetrahedra, remaining low/high pools {history}')


if __name__ == '__main__':
    main()
