"""Read an entire involution from numbered source faces on physical Gu edges."""

from collections import Counter, defaultdict
from itertools import count
from random import Random

from connector_four_station_replacement import FourStationPacket, G, Q, U, V, POSITIONS
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_private_bridge_tree_fillings import cap_fan, physical_face
from verify_recovered_station_edges import FaceTable, two_direction_book


def apply_tile(tri, refs, sites, positions, packet, fresh):
    tri = packet.transplant(tri, refs, sites, positions, fresh)
    table = FaceTable(tri, refs)
    source = positions[0]
    seam = [physical_face(tri, table, 8 * source + offset, 3) for offset in (3, 5)]
    for tip in (U, V):
        assert table.edge_id(seam[0], G, tip) == table.edge_id(seam[1], G, tip)
    cap_fan(tri, refs, G, (U, V), seam, next(fresh))
    return tri


def traces(tri, refs, cells, first, second):
    table = FaceTable(tri, refs)
    through, private = [], []
    for edge in tri.edges():
        if {table.names[edge.vertex(j).index()] for j in (0, 1)} != {first, second}:
            continue
        visits = [em.simplex().index() for em in edge.embeddings()]
        inside = [cell in cells for cell in visits]
        if all(inside):
            private.append(len(visits))
            continue
        for i, start in enumerate(inside):
            if not start or inside[i - 1]:
                continue
            length = 1
            while inside[(i + length) % len(inside)]:
                length += 1
            ends = sorted((visits[i - 1], visits[(i + length) % len(visits)]))
            through.append((*ends, length))
    return sorted(through), sorted(private)


def verify_tile(packet):
    old, refs, sites = two_direction_book(10)
    tri = apply_tile(old, refs, sites, POSITIONS, packet, count(-1, -1))
    cells = set(range(8, 28)) | set(range(56, 60)) | set(range(old.size(), tri.size()))
    assert tri.size() - old.size() == 90 and tri.isSphere()
    expected = {
        (G, U): ([(6, 61, 4), (29, 54, 12)], [20]),
        (Q, U): ([(6, 28, 22), (54, 60, 14)], []),
        (G, V): ([(7, 29, 12), (55, 61, 2)], [14]),
        (Q, V): ([(7, 28, 12), (55, 60, 2)], []),
    }
    for rim, passes in expected.items():
        assert traces(tri, refs, cells, *rim) == passes


def matching_instance(genus):
    """Draw a matching with long-cycle partner and convert it to the two bank orders."""
    m = 4 * genus
    generator = Random(27 + genus)
    order = list(range(m))
    while True:
        generator.shuffle(order)
        match = {}
        for a, b in zip(order[::2], order[1::2]):
            match[a], match[b] = b, a
        permutation = {}
        x = m - 1
        while x not in permutation:
            permutation[x] = (m - 1 + len(permutation)) % m
            x = (match[x] - 1) % m
        if len(permutation) == m:
            return [permutation[i] for i in range(m - 1)], match


def build_matching(permutation, packet):
    n = len(permutation)
    tri, refs, sites = two_direction_book(4 * n + 3)
    fresh = count(-1, -1)
    for i, target in enumerate(permutation):
        row = (3*i + 2, 3*i + 3, 3*n + 2 + target, 3*i + 1)
        tri = apply_tile(tri, refs, sites, row, packet, fresh)
    return tri, refs


def verify_matching(genus, packet):
    permutation, match = matching_instance(genus)
    n = len(permutation)
    tri, refs = build_matching(permutation, packet)
    table = FaceTable(tri, refs)
    assert tri.isValid() and tri.size() == 122*n + 24
    links = {table.names[v.index()]: v.linkEulerChar() for v in tri.vertices() if v.isIdeal()}
    assert links == {G: 2-2*genus, U: 2-2*genus}
    stations = [10001 + 6*j for j in range(n+1)]
    chosen = set(stations)
    assert any(cyclic_equal([z for z in ring if z in chosen], stations)
               for ring in rings(tri, refs, Q, V))
    edges = defaultdict(list)
    for j, station in enumerate(stations):
        receipt, = table.lookup((G, U, station))
        assert len(table.lookup((Q, V, station))) == 1
        edges[table.edge_id(receipt, G, U)].append(j)
    assert all(len(pair) == 2 and match[pair[0]] == pair[1] for pair in edges.values())
    degrees = Counter(tri.edge(e).degree() for e in edges)
    assert degrees == Counter([34, 38] + [40] * (2 * genus - 2))
    print(f'g={genus}, {tri.size()} tetrahedra, {len(edges)} pairs, degree counts {dict(degrees)}')


if __name__ == '__main__':
    packet = FourStationPacket(U)
    verify_tile(packet)
    for genus in (1, 2, 4):
        verify_matching(genus, packet)
