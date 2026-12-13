"""Trace the two Gu occurrences of each subdivided loop through genuine connector spheres."""

from collections import deque
from itertools import count

from connector_three_packet_replacement import ConnectorPacket, packet_indices
from verify_connector_packet_ports import restrict_to
from verify_private_bridge_tree_fillings import (
    FaceTable, cap_fan, cyclic_equal, edges_between, physical_face, rings, triangle_id,
    two_direction_book, verify_private_disk, verify_source_sector,
)


def verify_birth_ports():
    stock, refs, sites = two_direction_book(12)
    original = FaceTable(stock, refs)
    pos = (2, 3, 9)
    a, d, b = (sites[p] for p in pos)
    start = stock.size()
    tri, _ = ConnectorPacket().insert(stock, refs, sites, a, b, d, {a}, count(-1, -1))
    table = FaceTable(tri, refs)
    c = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
    included = set(packet_indices(*pos)) | set(range(start, tri.size()))
    _, _, ports = restrict_to(tri, included)
    expected_words = ([], [d, c], [a, c, b])
    for p, expected in zip(pos, expected_words):
        exterior = stock.tetrahedron(8 * p - 2)
        corners = {original.names[exterior.vertex(j).index()]: j for j in range(3)}
        cell, incoming, shift = ports[exterior.index(), 3]
        g, u = shift[corners[1]], shift[corners[4]]
        word = []
        while cell in included:
            tet = tri.tetrahedron(cell)
            outgoing, = set(range(4)) - {g, u, incoming}
            tip = table.names[tet.vertex(incoming).index()]
            if tip in (a, d, b, c):
                word.append(tip)
            perm = tet.adjacentGluing(outgoing)
            cell, incoming = tet.adjacentTetrahedron(outgoing).index(), perm[outgoing]
            g, u = perm[g], perm[u]
        assert (cell, incoming) == (8 * p + 5, 3) and word == expected


def birth_faces(tri, table, start, c):
    faces = [physical_face(tri, table, start + offset, opposite)
             for offset, opposite in ((44, 1), (47, 1), (47, 0), (46, 0))]
    for pole, group in ((4, faces[:2]), (5, faces[2:])):
        assert {triangle_id(tri, f) for f in group} == {
            triangle_id(tri, f) for f in table.lookup((1, pole, c))}
    radial, = {table.edge_id(f, 1, c) for f in faces}
    ring = [table.names[corn.simplex().vertex(corn.vertices()[2]).index()]
            for corn in tri.edge(radial).embeddings()]
    assert cyclic_equal(ring, [4, 5, 4, 5])
    return faces[:2]


def insert_subdivided_loop(tri, refs, start, c, z):
    table = FaceTable(tri, refs)
    first, second = birth_faces(tri, table, start, c)
    before = tri.size()
    assert tri.move02(*table.site(first, 1, c), *table.site(second, 1, c))
    pillow = tri.tetrahedron(before)
    u = tri.tetrahedron(refs[4][0]).vertex(refs[4][1])
    ends = [i for i in range(4) if pillow.vertex(i) == u]
    assert len(ends) == 2
    loop = pillow.edge(*ends)
    assert loop.isLoop() and loop.degree() == 2
    left, right = loop.embeddings()
    donor, other, position = left.simplex(), right.simplex(), right.face()
    assert donor != other and tri.pachner(donor)
    edge = other.edge(position)
    assert edge.degree() == 3 and tri.pachner(edge)
    assert tri.size() == before + 4
    known = {tri.tetrahedron(i).vertex(j).index() for i, j in refs.values()}
    vertex, = [v for v in tri.vertices() if v.index() not in known]
    emb = vertex.embedding(0)
    refs[z] = emb.simplex().index(), emb.face()
    table = FaceTable(tri, refs)
    bypass = table.lookup((1, c, z))
    marks = table.lookup((1, 4, z))
    assert len(bypass) == len(marks) == 2
    assert len({table.edge_id(f, 1, c) for f in bypass}) == 2
    assert len({table.edge_id(f, 1, z) for f in bypass + marks}) == 1
    assert len({table.edge_id(f, c, z) for f in bypass}) == 1
    assert len({table.edge_id(f, 4, z) for f in marks}) == 2
    assert len({table.edge_id(f, 1, 4) for f in marks}) == 1


def stored_tree(tri, table, stations):
    """Keep every physical G-spoke; check each suppressed edge is v,c,z,c,v."""
    terminals = {e.index() for e in edges_between(tri, table, 1, 5)}
    tips = {v: 5 for v in terminals}
    graph = {v: [] for v in terminals}
    for c, z in stations.items():
        spokes = set()
        for name in (c, z):
            spokes.update(e.index() for e in edges_between(tri, table, 1, name))
        bottom_edges = set()
        for a, b in ((5, c), (c, z)):
            for face in table.lookup((1, a, b)):
                x, y = [table.edge_id(face, 1, name) for name in (a, b)]
                tips[x], tips[y] = a, b
                graph.setdefault(x, []).append((y, face))
                graph.setdefault(y, []).append((x, face))
                if b == z:
                    bottom_edges.add(table.edge_id(face, c, z))
        assert len(bottom_edges) == 1
        assert all(len(graph[e]) == 2 for e in spokes)
    root = next(iter(terminals))
    seen, queue = {root}, deque([root])
    while queue:
        for y, _ in graph[queue.popleft()]:
            if y not in seen:
                seen.add(y)
                queue.append(y)
    assert seen == graph.keys()
    assert sum(map(len, graph.values())) == 2 * (len(graph) - 1)
    for home in terminals:
        for other, _ in graph[home]:
            chain, prev = [], home
            while other not in terminals:
                chain.append(tips[other])
                nxt, = [w for w, _ in graph[other] if w != prev]
                prev, other = other, nxt
            c, z, same = chain
            assert same == c and stations[c] == z
    return graph, tips


def path_faces(graph, tips, begin, end):
    queue, previous = deque([begin]), {begin: None}
    while queue and end not in previous:
        x = queue.popleft()
        for y, f in graph[x]:
            if y not in previous:
                previous[y] = x, f
                queue.append(y)
    path = []
    while end != begin:
        x, f = previous[end]
        path.append((tips[x], f))
        end = x
    return path[::-1]


def read_matching(tri, refs, matching, deposited):
    ring, = rings(tri, refs, 1, 4)
    selected = set(deposited.values())
    word = [x for x in ring if x in selected]
    source = [deposited[i] for i in sorted(deposited)]
    target = [deposited[i] for i in sorted(deposited, key=matching.__getitem__)]
    assert cyclic_equal(word, source + target)
    assert all(word.count(z) == 2 for z in selected)


def build_registered_sphere(matching, write_order, recognise=True):
    n = len(matching)
    assert sorted(matching) == sorted(write_order) == list(range(n))
    tri, refs, sites = two_direction_book(3 * n)
    packet = ConnectorPacket()
    fresh, peeled = count(-1, -1), set()
    stations, deposited, lengths = {}, {}, []
    for i in write_order:
        ac, bc = 2 * i, 2 * n + matching[i]
        a, d, b = (sites[p] for p in (ac, ac + 1, bc))
        peeled.add(a)
        start = tri.size()
        tri, _ = packet.insert(tri, refs, sites, a, b, d, peeled, fresh)
        tab = FaceTable(tri, refs)
        c = tab.names[tri.tetrahedron(start + 24).vertex(3).index()]
        private = verify_private_disk(tri, tab, c, a)
        birth_faces(tri, tab, start, c)
        graph, roles = stored_tree(tri, tab, stations)
        head = [physical_face(tri, tab, idx, k) for idx, k in
                ((8 * bc + 1, 3), (start + 1, 3), (8 * ac + 1, 0))]
        va, vb = tab.edge_id(head[-1], 1, 5), tab.edge_id(head[0], 1, 5)
        suffix = path_faces(graph, roles, va, vb)
        tips = [5, 0, a] + [tip for tip, _ in suffix]
        faces = head + [f for _, f in suffix]
        assert len({tab.edge_id(f, 1, x) for f, x in zip(faces, tips)}) == len(tips)
        verify_source_sector(tri, tab, private, faces, a, ac, start,
                             stations.keys() | set(stations.values()))
        if recognise:
            assert tri.isSolidTorus()
        cap_fan(tri, refs, 1, tips, faces, next(fresh))
        z = next(fresh)
        insert_subdivided_loop(tri, refs, start, c, z)
        stations[c], deposited[i] = z, z
        stored_tree(tri, FaceTable(tri, refs), stations)
        read_matching(tri, refs, matching, deposited)
        assert tri.isValid() and tri.isClosed() and tri.homology().isTrivial()
        if recognise:
            assert tri.isSphere()
        lengths.append(len(tips))
    assert tri.size() == 92 * n + 2 * sum(lengths)
    return tri, refs, sites, deposited, lengths


def registered_sphere(matching, write_order, recognise=True):
    tri, _, _, _, lengths = build_registered_sphere(matching, write_order, recognise)
    return tri, lengths


def verify_history(matching, write_order, recognise=True):
    tri, lengths = registered_sphere(matching, write_order, recognise)
    return lengths, tri.size()


if __name__ == '__main__':
    verify_birth_ports()
    for matching, order in [((0, 1, 2), (0, 1, 2)), ((1, 2, 0), (2, 0, 1)),
                            ((1, 3, 0, 2), (0, 1, 2, 3))]:
        lengths, volume = verify_history(matching, order)
        print(f'Targets {matching}, write order {order}, cap lengths {lengths}, {volume} tetrahedra',
              flush=True)
