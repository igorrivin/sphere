"""Census of the openings obtained by removing all final 16-cell pinched folds."""

from collections import defaultdict
from itertools import count, permutations

from connector_three_packet_replacement import ConnectorPacket
from verify_recovered_station_edges import two_direction_book


def open_matching(packet, matching):
    n = len(matching)
    tri, refs, sites = two_direction_book(3 * n)
    folds = []
    fresh = count(-1, -1)
    for i, target in enumerate(matching):
        start = tri.size()
        a, d, b = [sites[p] for p in (2 * i, 2 * i + 1, 2 * n + target)]
        tri, _ = packet.insert(tri, refs, sites, a, b, d, (), fresh)
        folds.append(start + 48)
    for start in reversed(folds):
        for i in reversed(range(start, start + 16)):
            tri.removeTetrahedron(tri.tetrahedron(i))
    assert tri.size() == 72 * n
    bad, = [v for v in tri.vertices() if not v.isValid()]
    link = bad.buildLink()
    assert link.isConnected() and link.isOrientable() and link.eulerChar() == 0
    assert link.countBoundaryComponents() == 2
    return tri


def census(packet, n):
    groups = defaultdict(set)
    for matching in permutations(range(n)):
        tri = open_matching(packet, matching)
        sig = tri.isoSig()
        if sig not in groups:
            assert tri.truncateIdeal() and tri.isValid()
            tri.simplify()
            assert tri.isSolidTorus()
        groups[sig].add(matching)
    observed = {frozenset(matches) for matches in groups.values()}
    expected = {frozenset(p for p in permutations(range(n)) if p[-1] == last) for last in range(n)}
    assert observed == expected
    print(f'{n} pairs give {len(observed)} open signatures, distinguished by the final target. '
          f'Every compactification is a solid torus.')


if __name__ == '__main__':
    template = ConnectorPacket()
    for order in (3, 4):
        census(template, order)
