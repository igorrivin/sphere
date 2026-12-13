"""Check the physical qv port of a cap head and the first sensor of reversed-island returns."""

from itertools import count

from connector_three_packet_replacement import ConnectorPacket, packet_indices
from verify_connector_packet_ports import restrict_to
from verify_private_bridge_tree_fillings import (
    FaceTable, bridge_graph, cap_fan, directions, physical_face, return_path, rings,
    triangle_id, two_direction_book,
)


def qv_tracks(stock, original, tri, included, marked):
    """Read the forward qv interval, including its entrance and excluding its exit."""
    _, _, ports = restrict_to(tri, included)
    tracks = {}
    for (outside, face), (cell, incoming, transform) in ports.items():
        if outside % 8 != 7 or face != 3:
            continue
        tet = stock.tetrahedron(outside)
        corners = {original.names[tet.vertex(j).index()]: j for j in range(3)}
        assert 0 in corners and 5 in corners
        x, y = transform[corners[0]], transform[corners[5]]
        events = []
        while cell in included:
            tet = tri.tetrahedron(cell)
            occurrence = tet.triangle(incoming).index()
            if occurrence in marked:
                events.append(marked[occurrence])
            outgoing, = set(range(4)) - {incoming, x, y}
            perm = tet.adjacentGluing(outgoing)
            cell, incoming = tet.adjacentTetrahedron(outgoing).index(), perm[outgoing]
            x, y = perm[x], perm[y]
        tracks[outside, face] = (cell, incoming), events
    return tracks


def verify_qv_ports():
    stock, refs, sites = two_direction_book(12)
    old = FaceTable(stock, refs)
    positions = (2, 3, 9)
    a, d, b = (sites[p] for p in positions)
    cells = set(packet_indices(*positions))
    old_germs = {triangle_id(stock, f): 'site' for x in (a, d, b)
                 for f in old.lookup((0, 5, x))}
    before = qv_tracks(stock, old, stock, cells, old_germs)
    tri, _ = ConnectorPacket().insert(stock, refs, sites, a, b, d, {a}, count(-1, -1))
    table = FaceTable(tri, refs)
    numerical, = table.lookup((0, 5, d))
    head = physical_face(tri, table, 8 * positions[2] + 1, 3)
    germs = {triangle_id(tri, numerical): 'D', triangle_id(tri, head): 'head'}
    cells.update(range(stock.size(), tri.size()))
    after = qv_tracks(stock, old, tri, cells, germs)
    assert len(before) == len(after) == 3
    for p, expected in zip(positions, ([], ['D'], ['head'])):
        entrance = 8 * p - 1, 3
        exit_port = 8 * p + 4, 3
        assert before[entrance] == (exit_port, ['site'])
        assert after[entrance] == (exit_port, expected)


def crosses(left, right):
    a, b = sorted(left)
    c, d = right
    return (a < c < b) != (a < d < b)


def verify_reversed(groups, slots, assignments, payload_order):
    n = groups * slots
    assert sorted(assignments) == sorted(payload_order) == list(range(n))
    tri, refs, sites = two_direction_book(3 * (n + groups))
    first = [s * (3 + 2 * slots) for s in range(groups)]
    jobs = [(p, p + 1, p + 2 + 2 * slots, s, True) for s, p in enumerate(first)]
    for i in payload_order:
        s, offset = divmod(i, slots)
        a_pos = first[s] + 2 + 2 * offset
        b_pos = groups * (3 + 2 * slots) + assignments[i]
        jobs.append((a_pos, a_pos + 1, b_pos, s, False))
    packet = ConnectorPacket()
    fresh, colours, peeled = count(-1, -1), [], set()
    sensors, prior, heads = {}, [], {}
    total = 0
    for a_pos, d_pos, b_pos, s, is_sensor in jobs:
        a, d, b = (sites[p] for p in (a_pos, d_pos, b_pos))
        peeled.add(a)
        start = tri.size()
        tri, _ = packet.insert(tri, refs, sites, a, b, d, peeled, fresh)
        table = FaceTable(tri, refs)
        colour = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
        graph = bridge_graph(tri, table, colours)
        faces = [physical_face(tri, table, cell, face) for cell, face in
                 ((8 * b_pos + 1, 3), (start + 1, 3), (8 * a_pos + 1, 0))]
        vb, _ = directions(table, faces[0], 5, 0)
        _, va = directions(table, faces[2], a, 5)
        tips, route = [5, 0, a], []
        for old, left, right in return_path(graph, va, vb):
            route.append(old)
            tips.extend((5, old))
            faces.extend((left, right))
        if is_sensor:
            assert not route
            sensors[colour] = s
        else:
            visits = [sensors[z] for z in route if z in sensors]
            assert visits[0] == s
            assert all(visits.count(t) % 2 == (t == s) for t in range(groups))
            for old, old_slot, group in prior:
                crossing = crosses(old_slot, (d_pos, b_pos))
                assert route.count(old) % 2 == crossing
                if crossing and group != s:
                    assert visits.count(group) >= 2
            total += len(visits)
            prior.append((colour, (d_pos, b_pos), s))
        head = next(fresh)
        cap_fan(tri, refs, 1, tips, faces, head)
        assert tri.isValid() and tri.isClosed() and tri.homology().isTrivial()
        colours.append(colour)
        heads[head] = b_pos
    final_ring, = rings(tri, refs, 0, 5)
    read = [heads[z] for z in final_ring if z in heads]
    ordered = sorted(heads.values())
    assert any(read == direction[j:] + direction[:j]
               for direction in (ordered, ordered[::-1]) for j in range(len(ordered)))
    return total


if __name__ == '__main__':
    verify_qv_ports()
    for assignment, order in (((1, 3, 0, 2), (0, 1, 2, 3)), ((2, 0, 3, 1), (2, 0, 3, 1))):
        visits = verify_reversed(2, 2, assignment, order)
        print(f'Targets {assignment}, write order {order}, {visits} sensor visits')
