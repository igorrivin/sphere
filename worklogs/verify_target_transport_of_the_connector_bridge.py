"""Move a connector's bridge along the two shores of its three-edge head."""

from collections import deque
from itertools import count

from connector_three_packet_replacement import ConnectorPacket
from verify_private_bridge_tree_fillings import (
    FaceTable, bridge_graph, cap_fan, directions, physical_face, return_path,
    triangle_id, two_direction_book, verify_private_disk,
)
from verify_recovered_station_edges import R


def cap_round(tri, refs, sites, packet, positions, colours, fresh):
    s, anchor, target = positions
    a, d, b = [sites[i] for i in positions]
    start = tri.size()
    tri, _ = packet.insert(tri, refs, sites, a, b, d, (), fresh)
    table = FaceTable(tri, refs)
    c = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
    verify_private_disk(tri, table, c, a)
    graph = bridge_graph(tri, table, colours)
    head = [physical_face(tri, table, i, f) for i, f in
            ((8 * target + 1, 3), (start + 1, 3), (8 * s + 1, 0))]
    (vb, _), (_, va) = directions(table, head[0], 5, 0), directions(table, head[-1], a, 5)
    tips, polygon = [5, 0, a], list(head)
    for old, first, second in return_path(graph, va, vb):
        tips.extend((5, old))
        polygon.extend((first, second))
    base = tri.size()
    h = next(fresh)
    cap_fan(tri, refs, 1, tips, polygon, h)
    assert tri.isSphere()
    return tri, c, h, base, len(tips)


def refan_cap_prefix(tri, refs, head, length, h, path, w):
    """Retriangulate both banks over a proper prefix with distinct parameter tips."""
    steps = len(path) - 1
    assert length > steps and len(set(path)) == len(path)
    cells = [head + length * bank + j for bank in (0, 1) for j in range(steps)]
    boundary = [h, *path]
    refs[h] = head + steps, 3
    rows = [(('pole', bank), path[j], path[j + 1], h)
            for bank in (0, 1) for j in range(steps)]

    outer = {}
    for cell, row in zip(cells, rows):
        tet = tri.tetrahedron(cell)
        for f in range(4):
            other = tet.adjacentTetrahedron(f).index()
            if other not in cells:
                key = frozenset(row) - {row[f]}
                assert key not in outer
                outer[key] = row, f, other, tet.adjacentGluing(f)
    assert len(outer) == 2 * len(boundary)
    for cell in cells:
        tet = tri.tetrahedron(cell)
        for f in range(4):
            if tet.adjacentTetrahedron(f):
                tet.unjoin(f)

    cells.extend(tri.newTetrahedron().index() for _ in range(4))
    pending, wings = {}, {}
    for bank in (0, 1):
        pole = 'pole', bank
        for j in range(len(boundary)):
            cell = cells[len(boundary) * bank + j]
            row = pole, w, boundary[j], boundary[(j + 1) % len(boundary)]
            for f in range(4):
                key = frozenset(row) - {row[f]}
                for label in path:
                    if key == {pole, w, label}:
                        wings[bank, label] = cell, f
                if key in outer:
                    old, g, other, original = outer.pop(key)
                elif key in pending:
                    old, g, other = pending.pop(key)
                    original = R.Perm4()
                else:
                    pending[key] = row, f, cell
                    continue
                correspondence = R.Perm4(*[g if k == f else old.index(row[k]) for k in range(4)])
                tri.tetrahedron(cell).join(f, tri.tetrahedron(other), original * correspondence)
    assert not outer and not pending and tri.isValid()
    refs[w] = cells[0], 1
    return wings


def fan_pentagon(tri, refs, head, length, h, a, w):
    """Retriangulate the two cones on the head fan relative to all ten boundary faces."""
    source_v, target_v = 'source v', 'target v'
    path = [target_v, 0, a, source_v]
    wings = refan_cap_prefix(tri, refs, head, length, h, path, w)
    return [[wings[bank, label] for label in (source_v, target_v)] for bank in (0, 1)]


def transport(tri, refs, a, c, w, wings):
    table = FaceTable(tri, refs)
    lower = [f[:2] for f in table.lookup((5, c, a))]
    assert len(lower) == 2
    spokes = [None, None]
    for j, (x, y) in enumerate(((5, w), (w, 5))):
        for bank in (0, 1):
            table = FaceTable(tri, refs)
            face = physical_face(tri, table, *wings[bank][j])
            axis = table.edge_id(face, 1, x)
            if spokes[bank] is None:
                bridge, = [f for f in table.lookup((1, x, c)) if table.edge_id(f, 1, x) == axis]
            else:
                bridge = physical_face(tri, table, *spokes[bank])
                assert table.edge_id(bridge, 1, x) == axis
            start = tri.size()
            assert tri.move02(*table.site(bridge, 1, x), *table.site(face, 1, x))
            current = FaceTable(tri, refs)
            tet = tri.tetrahedron(start)
            names = {current.names[tet.vertex(k).index()]: k for k in range(4)}
            assert set(names) == {1, c, x, y}
            spokes[bank] = start, names[x]
            lower.append((start, names[1]))
        table = FaceTable(tri, refs)
        ends = [physical_face(tri, table, *flag) for flag in spokes]
        assert len({table.edge_id(f, 1, c) for f in ends}) == 1
        assert all(len({table.edge_id(f, y, pole) for f in ends}) == 2 for pole in (1, c))
    return lower, spokes


def v_link_patch(tri, refs, lower, spokes, allowed):
    table = FaceTable(tri, refs)
    faces = [physical_face(tri, table, *flag) for flag in lower]
    cuts = {triangle_id(tri, f) for f in faces[:4]}
    end = {triangle_id(tri, f) for f in faces[4:]}
    v = tri.tetrahedron(refs[5][0]).vertex(refs[5][1])
    corners = {em.simplex().index(): em.face() for em in v.embeddings()}
    unseen = set(corners)
    sectors = []
    while unseen:
        start = unseen.pop()
        sector, pending = {start}, deque([start])
        while pending:
            i = pending.popleft()
            tet = tri.tetrahedron(i)
            for k in range(4):
                if k == corners[i] or tet.triangle(k).index() in cuts:
                    continue
                j = tet.adjacentTetrahedron(k).index()
                if j not in sector:
                    unseen.discard(j)
                    sector.add(j)
                    pending.append(j)
        sectors.append(sector)
    assert len(sectors) == 2
    small, = [sector for sector in sectors if not end.intersection(
        tri.tetrahedron(i).triangle(k).index() for i in sector for k in range(4) if k != corners[i])]
    assert len(small) == 18 and small <= allowed
    upper = [physical_face(tri, table, *flag) for flag in spokes]
    endpoints = {table.edge_id(f, 1, 5) for f in upper}
    directions_inside = {tri.tetrahedron(i).edge(corners[i], k).index()
                         for i in small for k in range(4) if k != corners[i]
                         and table.names[tri.tetrahedron(i).vertex(k).index()] == 1}
    assert not endpoints & directions_inside
    assert sorted(tri.edge(e).degree() for e in directions_inside) == [4, 8]
    assert all({em.simplex().index() for em in tri.edge(e).embeddings()} <= small
               for e in directions_inside)


def check(sensor, payload):
    tri, refs, sites = two_direction_book(6)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    tri, old, _, _, first_length = cap_round(tri, refs, sites, packet, sensor, [], fresh)
    assert first_length == 3
    start = tri.size()
    tri, c, h, head, length = cap_round(tri, refs, sites, packet, payload, [old], fresh)
    assert length == 5
    a = sites[payload[0]]
    w = next(fresh)
    wings = fan_pentagon(tri, refs, head, length, h, a, w)
    lower, spokes = transport(tri, refs, a, c, w, wings)
    packet_cells = {8 * p + j for p in payload for j in range(4)}
    packet_cells.update(range(start, start + 64))
    packet_cells.update(head + length*b + j for b in (0, 1) for j in range(3))
    packet_cells.update(range(head + 2*length, tri.size()))
    v_link_patch(tri, refs, lower, spokes, packet_cells)
    assert tri.isSphere()
    print(f'Sensor {sensor}, payload {payload}: 12 added tetrahedra transfer the bridge; '
          f'the 18-triangle source sector avoids both target germs.')


if __name__ == '__main__':
    check((2, 3, 5), (0, 1, 4))
    check((0, 1, 4), (2, 3, 5))
