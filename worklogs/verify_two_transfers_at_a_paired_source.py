"""Construct paired cap centres and audit the lower carrier on native face pairings."""

import argparse
from collections import defaultdict, deque
from itertools import count

from verify_connector_support_homology import chain_data, triangle_data
from verify_private_bridge_tree_fillings import edges_between, verify_source_sector
from verify_target_transport_of_the_connector_bridge import (
    ConnectorPacket, FaceTable, cap_fan, physical_face, transport, two_direction_book,
    verify_private_disk,
)


def incidence_graph(table, colours):
    graph, role = defaultdict(list), {}
    for c in colours:
        for face in table.lookup((1, 5, c)):
            x = table.edge_id(face, 1, 5)
            y = table.edge_id(face, 1, c)
            role[x], role[y] = 5, c
            graph[x].append((y, face))
            graph[y].append((x, face))
    return graph, role


def path(graph, x, y):
    parent, pending = {x: None}, deque([x])
    while y not in parent and pending:
        u = pending.popleft()
        for v, face in graph[u]:
            if v not in parent:
                parent[v] = u, face
                pending.append(v)
    if y not in parent:
        return None
    nodes, faces = [y], []
    while nodes[-1] != x:
        v, face = parent[nodes[-1]]
        nodes.append(v)
        faces.append(face)
    return nodes[::-1], faces[::-1]


def install(tri, refs, sites, positions, packet, fresh):
    a, d, b = (sites[j] for j in positions)
    first = tri.size()
    tri, _ = packet.insert(tri, refs, sites, a, b, d, (), fresh)
    table = FaceTable(tri, refs)
    c = table.names[tri.tetrahedron(first + 24).vertex(3).index()]
    head = [physical_face(tri, table, i, k) for i, k in (
        (8 * positions[2] + 1, 3), (first + 1, 3), (8 * positions[0] + 1, 0))]
    return tri, table, c, head, first


def close(tri, refs, table, c, head, first, position, a, extra, roles, fresh):
    tips = [5, 0, a] + roles
    polygon = head + extra
    assert len({table.edge_id(f, 1, v) for f, v in zip(polygon, tips)}) == len(tips)
    verify_source_sector(tri, table, verify_private_disk(tri, table, c, a),
                         polygon, a, position, first, set(roles) - {5})
    centre, base = next(fresh), tri.size()
    cap_fan(tri, refs, 1, tips, polygon, centre)
    return centre, base, len(tips)


def extend_bridge(tri, refs, c, middle, base, length):
    lower, ends = [], [None, None]
    for offset, (x, y) in enumerate(zip(middle, middle[1:]), 3):
        for bank in range(2):
            table = FaceTable(tri, refs)
            face = physical_face(tri, table, base + bank * length + offset, 3)
            axis = table.edge_id(face, 1, x)
            if ends[bank] is None:
                bridge, = (f for f in table.lookup((1, x, c)) if table.edge_id(f, 1, x) == axis)
            else:
                bridge = physical_face(tri, table, *ends[bank])
            assert table.edge_id(bridge, 1, x) == axis
            first = tri.size()
            assert tri.move02(*table.site(bridge, 1, x), *table.site(face, 1, x))
            table = FaceTable(tri, refs)
            tet = tri.tetrahedron(first)
            corners = {table.names[tet.vertex(k).index()]: k for k in range(4)}
            assert set(corners) == {1, c, x, y}
            ends[bank] = first, corners[x]
            lower.append((first, corners[1]))
    return lower


def cut_link(tri, table, vertex_ref, cut_faces, germ):
    facet, corner = vertex_ref
    vertex = tri.tetrahedron(facet).vertex(corner)
    corners = {e.simplex().index(): e.face() for e in vertex.embeddings()}
    unseen, sectors, marked = set(corners), [], {}
    while unseen:
        start = unseen.pop()
        cells, todo = {start}, [start]
        while todo:
            i = todo.pop()
            tet = tri.tetrahedron(i)
            for k in range(4):
                if k == corners[i] or tet.triangle(k).index() in cut_faces:
                    continue
                j = tet.adjacentTetrahedron(k).index()
                if j in unseen:
                    unseen.remove(j)
                    cells.add(j)
                    todo.append(j)
        for label in germ:
            if any(table.names[tri.tetrahedron(i).vertex(k).index()] == label
                   for i in cells for k in range(4)):
                assert label not in marked
                marked[label] = len(sectors)
        sectors.append(len(cells))
    return sectors, marked


def run(permutation):
    n = len(permutation)
    assert sorted(permutation) == list(range(n))
    tri, refs, sites = two_direction_book(9 * n)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    sensors, supports, used, pairs = [], [], [], []
    for i in range(n):
        pos = [7 * i, 7 * i + 1, 7 * i + 6]
        tri, table, s, head, first = install(tri, refs, sites, pos, packet, fresh)
        assert table.edge_id(head[0], 1, 5) == table.edge_id(head[-1], 1, 5)
        close(tri, refs, table, s, head, first, pos[0], sites[pos[0]], [], [], fresh)
        sensors.append((s, [f[:2] for f in table.lookup((sites[pos[0]], 5, s))]))

    for i, target in enumerate(permutation):
        s, lower = sensors[i]
        pos = [7 * i + 2, 7 * i + 3, 7 * n + i]
        tri, table, k, head, first = install(tri, refs, sites, pos, packet, fresh)
        graph, role = incidence_graph(table, used + [s])
        nodes, faces = path(graph, table.edge_id(head[-1], 1, 5), table.edge_id(head[0], 1, 5))
        assert role[nodes[1]] == s and sum(role[x] == s for x in nodes) == 1
        h, base, length = close(tri, refs, table, k, head, first, pos[0], sites[pos[0]],
                                faces, [role[x] for x in nodes[:-1]], fresh)
        wings = [[(base + bank * length + off, 3) for off in (3, 4)] for bank in range(2)]
        prefix, _ = transport(tri, refs, sites[pos[0]], k, s, wings)
        lower = lower + prefix + [(base + 3, 0), (base + 4, 0)]

        pos = [7 * i + 4, 7 * i + 5, 8 * n + target]
        tri, table, c, head, first = install(tri, refs, sites, pos, packet, fresh)
        lower += [f[:2] for f in table.lookup((sites[pos[0]], 5, c))]
        graph, role = incidence_graph(table, used)
        options = []
        for bank in range(2):
            start = base + bank * length
            h_in = physical_face(tri, table, start + 3, 2)
            h_out = physical_face(tri, table, start + 4, 1)
            assert table.edge_id(h_in, 1, h) == table.edge_id(h_out, 1, h)
            suffix = path(graph, table.edge_id(h_out, 1, 5), table.edge_id(head[0], 1, 5))
            if suffix is not None:
                options.append((len(suffix[1]), bank, h_in, h_out, suffix))
        _, _, h_in, h_out, (nodes, suffix) = min(options, key=lambda x: x[:2])
        k_faces = []
        for face in (head[-1], h_in):
            spoke = table.edge_id(face, 1, 5)
            k_face, = [f for f in table.lookup((1, 5, k)) if table.edge_id(f, 1, 5) == spoke]
            k_faces.append(k_face)
        assert table.edge_id(k_faces[0], 1, k) == table.edge_id(k_faces[1], 1, k)
        middle = [5, k, 5, h, 5]
        z, base1, length1 = close(tri, refs, table, c, head, first, pos[0], sites[pos[0]],
                                  k_faces + [h_in, h_out] + suffix,
                                  middle[:-1] + [role[x] for x in nodes[:-1]], fresh)
        lower += extend_bridge(tri, refs, c, middle, base1, length1)
        supports += lower
        used += [s, k, c]
        pairs.append((h, z))
        table = FaceTable(tri, refs)
        faces = {tri.tetrahedron(t).triangle(f).index() for t, f in supports}
        assert len(faces) == 20 * len(pairs)
        edges, boundaries = triangle_data(tri)
        present, basis, b1 = chain_data(tri, faces, edges, boundaries)
        assert b1 == 0 and len(basis) == len(faces)
        for colour in used:
            assert all(table.edge_id(f, 5, colour) in present for f in table.lookup((1, 5, colour)))
        centres = [v for pair in pairs for v in pair]
        for j, vertex in enumerate(centres):
            for earlier in centres[:j]:
                assert len(edges_between(tri, table, vertex, earlier)) == ((earlier, vertex) in pairs)
        sectors, germs = cut_link(tri, table, refs[h], faces, [0, z])
        assert germs[0] != germs[z] and sectors[germs[z]] == 8
        assert sorted(sectors) == sorted([2 * length, 8, 4])
        print(f'Pair {i} has cap lengths {length},{length1} and link sectors {sorted(sectors)}.')
    assert tri.isSphere()
    print(f'{n} pairs, {len(supports)} bottom triangles and {tri.size()} chronological tetrahedra.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', type=int, nargs='*', default=[1, 0])
    run(parser.parse_args().permutation)
