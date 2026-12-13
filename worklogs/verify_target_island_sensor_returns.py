"""Check fixed Gv ports, island visits, and immediate source marks on genuine connector fillings."""

from itertools import count

from connector_three_packet_replacement import ConnectorPacket, packet_indices
from verify_connector_packet_ports import restrict_to
from verify_private_bridge_tree_fillings import (
    FaceTable, bridge_graph, cap_fan, cyclic_equal, directions, edges_between, physical_face,
    return_path, rings, triangle_id, two_direction_book, verify_private_disk, verify_source_sector,
)


def fixed_angular_traces():
    """Read Gv from external face germs. Include the entrance germ and exclude the exit."""
    width = 12
    a_pos, d_pos, b_pos = 2, 3, 9
    stock, refs, sites = two_direction_book(width)
    old = FaceTable(stock, refs)
    a, d, b = [sites[j] for j in (a_pos, d_pos, b_pos)]
    start = stock.size()
    result, _ = ConnectorPacket().insert(stock, refs, sites, a, b, d, {a}, count(-1, -1))
    table = FaceTable(result, refs)
    private = table.names[result.tetrahedron(start + 24).vertex(3).index()]
    special = {}
    for label, faces in (
        ('A', [physical_face(result, table, 8 * a_pos + 1, 0)]),
        ('B', [physical_face(result, table, 8 * b_pos + 1, 3)]),
        ('D', table.lookup((1, 5, d))),
        ('C', table.lookup((1, 5, private))),
    ):
        for f in faces:
            special[triangle_id(result, f)] = label
    block = set(packet_indices(a_pos, d_pos, b_pos)) | set(range(start, result.size()))
    _, _, ports = restrict_to(result, block)
    def predecessor(p):
        return 8 * p - 1, 3
    def successor(p):
        return 8 * p + 5, 3
    for p, expected in ((a_pos, []), (d_pos, ['D', 'C', 'A', 'C']), (b_pos, ['B'])):
        outside = predecessor(p)
        exterior = stock.tetrahedron(outside[0])
        ends = {old.names[exterior.vertex(j).index()]: j for j in range(3)}
        cell, incoming, transform = ports[outside]
        x, y = transform[ends[1]], transform[ends[5]]
        events = []
        while cell in block:
            tet = result.tetrahedron(cell)
            label = special.get(tet.triangle(incoming).index())
            if label:
                events.append(label)
            outgoing, = set(range(4)) - {incoming, x, y}
            perm = tet.adjacentGluing(outgoing)
            cell = tet.adjacentTetrahedron(outgoing).index()
            incoming, x, y = perm[outgoing], perm[x], perm[y]
        assert (cell, incoming) == successor(p)
        assert events == expected, (p, events, expected)


def mark_source(tri, refs, h, d):
    table = FaceTable(tri, refs)
    candidates = [(l, r) for l in table.lookup((1, 5, h)) for r in table.lookup((1, 5, d))
                  if table.edge_id(l, 1, 5) == table.edge_id(r, 1, 5)]
    left, right = candidates[0]
    assert tri.move02(*table.site(left, 1, 5), *table.site(right, 1, 5))
    out = FaceTable(tri, refs)
    sides = out.lookup((1, 5, d))
    assert len(sides) == 2
    assert len({out.edge_id(f, 1, 5) for f in sides}) == 2
    for pole in (1, 5):
        assert len({out.edge_id(f, pole, d) for f in sides}) == 1


def verify_marks(tri, table, payloads, sensors):
    for a, d, c, h, j in payloads:
        lower = table.lookup((5, a, c))
        assert len(lower) == 2
        assert len({table.edge_id(f, a, c) for f in lower}) == 1
        assert len({table.edge_id(f, 5, a) for f in lower}) == 1
        rim = {table.edge_id(f, 5, c) for f in lower}
        assert len(rim) == 2
        assert rim == {table.edge_id(f, 5, c) for f in table.lookup((1, 5, c))}
        assert len({table.edge_id(f, 5, d) for f in table.lookup((1, 5, d))}) == 1
        receipt, = edges_between(tri, table, h, d)
        assert receipt.degree() == 2
        actual = [sensor for sensor, s in sensors.items() if edges_between(tri, table, h, s)]
        assert actual == [j]
        cone_banks = {table.edge_id(f, 1, h) for f in table.lookup((1, h, d))}
        assert cone_banks & {table.edge_id(f, 1, h) for f in table.lookup((1, h, sensors[j]))}


def verify_history(groups, slots, matching, recognise=True):
    n = groups * slots
    assert sorted(matching) == list(range(n))
    tri, refs, sites = two_direction_book(3 * (n + groups))
    packet = ConnectorPacket()
    fresh, colours, peeled, sensors, payloads, lengths = count(-1, -1), [], set(), {}, [], []
    starts = [2 * n + j * (slots + 3) for j in range(groups)]
    jobs = [(s, s + 1, s + 2 + slots, j, True) for j, s in enumerate(starts)]
    jobs.extend((2 * i, 2 * i + 1, starts[target // slots] + 2 + target % slots,
                 target // slots, False) for i, target in enumerate(matching))
    for a_pos, d_pos, b_pos, j, is_sensor in jobs:
        a, d, b = [sites[pos] for pos in (a_pos, d_pos, b_pos)]
        peeled.add(a)
        start = tri.size()
        tri, _ = packet.insert(tri, refs, sites, a, b, d, peeled, fresh)
        table = FaceTable(tri, refs)
        c = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
        sides = verify_private_disk(tri, table, c, a)
        tree = bridge_graph(tri, table, colours)
        polygon = [physical_face(tri, table, cell, side) for cell, side in
                   ((8 * b_pos + 1, 3), (start + 1, 3), (8 * a_pos + 1, 0))]
        (vb, q1), (q2, a1), (a2, va) = [directions(table, f, x, y) for f, (x, y) in
                                         zip(polygon, ((5, 0), (0, a), (a, 5)))]
        assert q1 == q2 and a1 == a2 and va == table.edge_id(sides[0], 1, 5)
        tips = [5, 0, a]
        for colour, first, second in return_path(tree, va, vb):
            tips.extend((5, colour))
            polygon.extend((first, second))
        visits = [j0 for z in tips for j0, s in sensors.items() if z == s]
        assert visits == ([] if is_sensor else [j])
        assert len({table.edge_id(f, 1, x) for f, x in zip(polygon, tips)}) == len(tips)
        verify_source_sector(tri, table, sides, polygon, a, a_pos, start, set(colours))
        if recognise:
            assert tri.isSolidTorus()
        h = next(fresh)
        cap_fan(tri, refs, 1, tips, polygon, h)
        colours.append(c)
        if is_sensor:
            sensors[j] = c
        else:
            mark_source(tri, refs, h, d)
            colours.append(d)
            payloads.append((a, d, c, h, j))
        out = FaceTable(tri, refs)
        bridge_graph(tri, out, colours)
        verify_marks(tri, out, payloads, sensors)
        rim, = rings(tri, refs, 0, 4)
        assert cyclic_equal([z for z in rim if z in sites], [z for z in sites if z not in peeled])
        assert tri.isValid() and tri.isClosed() and tri.homology().isTrivial()
        if recognise:
            assert tri.isSphere()
        lengths.append(len(tips))
    assert tri.size() == 88 * (n + groups) + 2 * sum(lengths) + 2 * n
    return lengths, tri.size()


if __name__ == '__main__':
    fixed_angular_traces()
    for groups, slots, matching in ((1, 2, (1, 0)), (2, 2, (3, 1, 0, 2)),
                                   (3, 2, (4, 2, 1, 5, 0, 3))):
        lengths, size = verify_history(groups, slots, matching)
        print(f'{groups} islands, targets {matching}, native caps {lengths}, sphere size {size}', flush=True)
