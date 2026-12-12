"""Repeated pair registration, with fresh guard edges from each known source."""

from collections import Counter
from itertools import pairwise, permutations

from verify_filtered_lookup_run_repairs import cyclic_equal, rings, seed
from verify_independent_book_page_cuts import FaceTable
from verify_link_source_propagation import incident_edges
from verify_shared_class_carrier import tetra_roles
from verify_single_active_guard_harvests import harvest


def check(order):
    count = len(order)
    assert sorted(order) == list(range(count))
    tri, refs, sites = seed(12 * count + 3)
    sources = [sites[9 * i : 9 * i + 9] for i in range(count)]
    targets = [sites[9 * count + 3 * j : 9 * count + 3 * j + 3] for j in range(count)]
    active, far = 1, 3
    receipts = []
    for i, target in enumerate(order):
        for virgin in sources[i:]:
            for left, right in pairwise(virgin):
                (ring,) = rings(tri, refs, left, right)
                assert len(ring) == 4 and set(ring) == {0, 2, active, far}
        packet = sources[i]
        guards = [(packet[1], packet[2]), (packet[6], packet[7])]
        start = 5000 + 20 * i
        tri, refs, private, active, new, registers = harvest(
            tri, refs, active, far, packet[3:6], targets[target], guards, start
        )
        assert {frozenset(e) for e in registers} == {
            frozenset((packet[1], packet[7])),
            frozenset((packet[2], packet[6])),
        }
        receipts.extend((tuple(e), i, target) for e in new)
        table = FaceTable(tri, refs)
        for edge, source, j in receipts:
            assert incident_edges(tri, table, *edge)
            assert len(set(edge).intersection(sources[source][3:6:2])) == 1
            assert len(set(edge).intersection(targets[j][::2])) == 1
        role_sets = [set(row) for row in tetra_roles(tri, refs).values()]
        assert all(len(row.intersection((0, 2))) == 1 for row in role_sets)
        assert Counter(
            frozenset(row - {0}) for row in role_sets if 0 in row
        ) == Counter(frozenset(row - {2}) for row in role_sets if 2 in row)
        (private_rim,) = rings(tri, refs, 0, private)
        assert cyclic_equal(private_rim, [*packet[3:6], *targets[target]])
        copies = (start + 6, start + 7)
        far, small = sorted(
            copies, key=lambda k: sites[-1] not in rings(tri, refs, 0, k)[0]
        )
        assert cyclic_equal(rings(tri, refs, 0, small)[0], list(packet[2:7]))
        prefix = []
        for n, row in enumerate(sources):
            prefix.extend([*row[:2], *row[7:]] if n <= i else row)
        far_rim = [*prefix, *(v for row in targets for v in row), *sites[-3:]]
        assert cyclic_equal(rings(tri, refs, 0, far)[0], far_rim)
        active_rim = prefix.copy()
        used = {j: sources[k] for k, j in enumerate(order[: i + 1])}
        for j, (p, y, r) in enumerate(targets):
            if j in used:
                b = used[j]
                active_rim.extend((p, b[5], b[6], b[2], b[3], r))
            else:
                active_rim.extend((p, y, r))
        active_rim.extend(sites[-3:])
        assert cyclic_equal(rings(tri, refs, 0, active)[0], active_rim)
    assert tri.size() == 56 * count + 12 and tri.isSphere()
    return tri.size()


if __name__ == "__main__":
    for order in permutations(range(3)):
        check(order)
    for order in ((2, 0, 3, 1), (3, 0, 4, 1, 2)):
        print(order, check(order), "tetrahedra; every pair survives")
    print("All six three-pair permutations verified.")
