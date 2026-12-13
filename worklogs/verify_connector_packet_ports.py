"""Compare the isolated three station packets and the fixed 76-cell pre-cap replacement."""

from collections import defaultdict
from itertools import combinations, count

from verify_adjacent_connector_cusp import before_fill
from verify_recovered_station_edges import FaceTable, R, two_direction_book


def restrict_to(tri, included):
    sub = R.Triangulation3()
    copies = {i: sub.newTetrahedron() for i in sorted(included)}
    ports = {}
    for i in sorted(included):
        tet = tri.tetrahedron(i)
        for f in range(4):
            j = tet.adjacentTetrahedron(f).index()
            perm = tet.adjacentGluing(f)
            h = perm[f]
            if j not in included:
                ports[j, h] = i, f, perm.inverse()
            elif (i, f) < (j, h):
                copies[i].join(f, copies[j], perm)
    return sub, copies, ports


def exterior_corner_partitions(tri, included, stock, original_table):
    sub, copies, ports = restrict_to(tri, included)
    classes = defaultdict(lambda: defaultdict(set))
    for (outside, face), (inside, _, perm) in ports.items():
        external = stock.tetrahedron(outside)
        available = [i for i in range(4) if i != face]
        for dimension in (0, 1):
            for corners in combinations(available, dimension + 1):
                roles = tuple(sorted(original_table.names[external.vertex(j).index()] for j in corners))
                matching = [perm[j] for j in corners]
                cell = copies[inside]
                index = cell.vertex(matching[0]).index() if dimension == 0 else cell.edge(*matching).index()
                classes[roles][index].add((outside, face, corners))
    return {k: {frozenset(g) for g in groups.values()} for k, groups in classes.items()}, ports


def angular_words(tri, table, included, ports, stock, old_table, sites):
    """Read the ordered packet portion of the numerical edge link from each external port."""
    words = {}
    for (exterior, facet), (i, incoming, perm) in ports.items():
        te = stock.tetrahedron(exterior)
        corners = {old_table.names[te.vertex(j).index()]: j for j in range(4) if j != facet}
        if not {0, 4} <= corners.keys():
            continue
        a, b = perm[corners[0]], perm[corners[4]]
        seen, word = set(), []
        while i in included:
            state = i, incoming, a, b
            assert state not in seen
            seen.add(state)
            cell = tri.tetrahedron(i)
            out, = set(range(4)) - {incoming, a, b}
            name = table.names[cell.vertex(incoming).index()]
            if name in sites:
                word.append(name)
            relabel = cell.adjacentGluing(out)
            i = cell.adjacentTetrahedron(out).index()
            incoming, a, b = relabel[out], relabel[a], relabel[b]
        words[exterior, facet] = ((i, incoming), tuple(word))
    return words


def check_side_edges_reach_ports(tri, table, included):
    sub, copies, ports = restrict_to(tri, included)
    exposed = set()
    for i, f, _ in ports.values():
        for a, b in combinations(set(range(4)) - {f}, 2):
            exposed.add(copies[i].edge(a, b).index())
    sides = {frozenset((p, h)) for p in (0, 1) for h in (4, 5)}
    for i, cell in copies.items():
        roles = [table.names[tri.tetrahedron(i).vertex(j).index()] for j in range(4)]
        for a, b in combinations(range(4), 2):
            if frozenset((roles[a], roles[b])) in sides:
                assert cell.edge(a, b).index() in exposed


def verify_packet(sites_count, a_position, b_position, d_position):
    stock, refs, sites = two_direction_book(sites_count)
    a, b, d = (sites[i] for i in (a_position, b_position, d_position))
    packet = {8 * p + j for p in (a_position, b_position, d_position) for j in range(4)}
    old = FaceTable(stock, refs)
    classes, ports = exterior_corner_partitions(stock, packet, stock, old)
    old_words = angular_words(stock, old, packet, ports, stock, old, set(sites))
    result, small = before_fill(stock, refs, sites, a, b, d, {a}, count(-1, -1))
    block = packet | set(range(stock.size(), result.size()))
    current = FaceTable(result, refs)
    new, new_ports = exterior_corner_partitions(result, block, stock, old)
    check_side_edges_reach_ports(stock, old, packet)
    check_side_edges_reach_ports(result, current, block)
    assert len(packet) == 12 and len(block) == 76
    assert ports.keys() == new_ports.keys() and len(ports) == 12
    assert classes.keys() == new.keys()
    assert {key for key in classes if classes[key] != new[key]} == {(1,)}
    assert sorted(map(len, classes[1,])) == [3, 3, 3]
    assert sorted(map(len, new[1,])) == [3, 6]
    assert all(any(group <= joined for joined in new[1,]) for group in classes[1,])
    for i in range(stock.size()):
        if i in packet:
            continue
        left, right = stock.tetrahedron(i), result.tetrahedron(i)
        for f in range(4):
            j = left.adjacentTetrahedron(f).index()
            if j not in packet:
                assert right.adjacentTetrahedron(f).index() == j
                assert left.adjacentGluing(f) == right.adjacentGluing(f)
    new_words = angular_words(result, current, block, new_ports, stock, old, set(sites))
    expected = {port: (end, tuple(x for x in word if x != a)) for port, (end, word) in old_words.items()}
    assert new_words == expected
    small_cells = {te.index() for te in result.tetrahedra()
                   if any(current.names[te.vertex(k).index()] == small for k in range(4))}
    assert small_cells <= block
    return len(ports), len(new_words), len(small_cells)


if __name__ == '__main__':
    for positions in ((2, 9, 3), (7, 10, 8), (0, 6, 1)):
        counts = verify_packet(12, *positions)
        print(f'Packets {positions}: {counts[0]} labelled exterior faces, {counts[1]} rim ports, '
              f'{counts[2]} tetrahedra incident to the private q daughter.')
