"""Follow the two folded bigons, their live shores, and the optional exterior folds."""

import argparse
from collections import Counter, defaultdict
from itertools import count, permutations

from verify_folding_an_embedded_bigon import fold_bigon
from verify_private_bridge_tree_fillings import edges_between
from verify_target_pillow_receiver_duals import G, Q, U, V, components, edge_sector, flagged_face
from verify_target_transport_of_the_connector_bridge import ConnectorPacket, FaceTable, two_direction_book
from verify_two_transfers_at_a_paired_source import close, install, path


def fold(tri, refs, fresh, faces, ends):
    endpoints = [tri.tetrahedron(refs[z][0]).vertex(refs[z][1]).index() for z in ends]
    assert len(faces) in (2, 4)
    fold_bigon(tri, [f[:2] for f in faces], *endpoints)
    existing = {tri.tetrahedron(t).vertex(k).index() for t, k in refs.values()}
    assert len(existing) == len(refs)
    for vertex in tri.vertices():
        if vertex.index() not in existing:
            em = vertex.embedding(0)
            refs[next(fresh)] = em.simplex().index(), em.face()
    return FaceTable(tri, refs)


def matching_bigon(table, faces, shared, different):
    a, b = different
    return [(f, g) for j, f in enumerate(faces) for g in faces[j+1:]
            if table.edge_id(f, a, b) != table.edge_id(g, a, b)
            and all(table.edge_id(f, x, y) == table.edge_id(g, x, y) for x, y in shared)]


def direct_receiver_edge(tri, table, w, b, sensor):
    pair, = [(f, g) for f in table.lookup((V, w, b)) for g in table.lookup((V, w, sensor))
             if table.edge_id(f, V, w) == table.edge_id(g, V, w)]
    assert tri.move02(*table.site(pair[0], V, w), *table.site(pair[1], V, w))


def disk_with_receiver(tri, refs, table, w, b, sensor, sensor_station):
    wings = table.lookup((G, V, w))
    disks = []
    for j, f in enumerate(wings):
        for g in wings[j+1:]:
            if table.edge_id(f, G, w) != table.edge_id(g, G, w):
                continue
            if table.edge_id(f, G, V) == table.edge_id(g, G, V):
                continue
            rails = {table.edge_id(t, V, w) for t in (f, g)}
            faces = [t for t in table.lookup((V, w, b)) if table.edge_id(t, V, w) in rails]
            if len(rails) == len(faces) == 2 and {table.edge_id(t, V, w) for t in faces} == rails:
                disks.append([f, g, *faces])
    disk, = disks
    assert {b, sensor, sensor_station, U}.intersection({G, V, w, b}) == {b}
    assert len({b, sensor, sensor_station, U}) == 4
    loop = [b, sensor, sensor_station, U, b]
    assert all(edges_between(tri, table, x, y) for x, y in zip(loop, loop[1:]))
    cut = {flagged_face(tri, t) for t in disk}
    sides = components(tri, refs, b, cut)
    assert len(set(sides.values())) == 2
    assert edge_sector(tri, table, sides, b, sensor) != edge_sector(tri, table, sides, b, U)
    return disk


def ordered_root_code(tri):
    """Full relabeling-invariant face-pairing code fixing the ordered tetrahedron zero."""
    ids, charts, queue, code = {0: 0}, {0: (0, 1, 2, 3)}, [0], []
    for i in queue:
        tet = tri.tetrahedron(i)
        chart = charts[i]
        for f in chart:
            j = tet.adjacentTetrahedron(f).index()
            gluing = tet.adjacentGluing(f)
            transported = tuple(gluing[k] for k in chart)
            if j not in ids:
                ids[j] = len(queue)
                queue.append(j)
                charts[j] = transported
            code.append((ids[j], *(charts[j].index(k) for k in transported)))
    assert len(queue) == tri.size()
    return tuple(code)


def run(permutation, restore_target=False, recognise=False, code=False, sensor_edge=False):
    restore_target = restore_target or sensor_edge
    n = len(permutation)
    assert n and sorted(permutation) == list(range(n))
    tri, refs, slots = two_direction_book(9*n + 7)
    fresh, packet = count(-1, -1), ConnectorPacket()
    initial = (0, 1, 4*n + 3)
    tri, table, sensor, head, first = install(tri, refs, slots, initial, packet, fresh)
    close(tri, refs, table, sensor, head, first, 0, slots[0], [], [], fresh)
    for i, target in enumerate(permutation):
        pos = (2 + 4*i, 3 + 4*i, 4*n + 4 + 5*target)
        a, d, b = [slots[j] for j in pos]
        tri, table, c, head, first = install(tri, refs, slots, pos, packet, fresh)
        graph = defaultdict(list)
        for f in table.lookup((G, V, sensor)):
            x, y = table.edge_id(f, G, V), table.edge_id(f, G, sensor)
            graph[x].append((y, f))
            graph[y].append((x, f))
        end = table.edge_id(head[0], G, V)
        start = table.edge_id(head[-1], G, V)
        nodes, tail = path(graph, start, end)
        assert len(nodes) == 3 and len(tail) == 2
        w, _, length = close(tri, refs, table, c, head, first, pos[0], a,
                             tail, [V, sensor], fresh)
        assert length == 5

        table = FaceTable(tri, refs)
        table = fold(tri, refs, fresh, table.lookup((V, a, c)), (V, c))
        upper = table.lookup((G, V, c))
        pair, = matching_bigon(table, upper, [(V, c), (G, c)], (G, V))
        table = fold(tri, refs, fresh, pair, (G, V))
        target_face, = table.lookup((Q, V, b))
        printer_face, = table.lookup((Q, V, w))
        assert table.edge_id(target_face, Q, V) == table.edge_id(printer_face, Q, V)
        assert tri.move02(*table.site(target_face, Q, V), *table.site(printer_face, Q, V))
        table = FaceTable(tri, refs)
        assert len(edges_between(tri, table, w, b)) == len(edges_between(tri, table, w, sensor)) == 1

        if restore_target:
            if sensor_edge:
                direct_receiver_edge(tri, table, w, b, sensor)
                table = FaceTable(tri, refs)
            source_pair, = matching_bigon(table, table.lookup((G, V, w)),
                                          [(G, V), (V, w)], (G, w))
            table = fold(tri, refs, fresh, source_pair, (G, w))
            if sensor_edge:
                disk = disk_with_receiver(tri, refs, table, w, b, sensor, slots[0])
                table = fold(tri, refs, fresh, disk, (G, V))
            else:
                old_w = tri.tetrahedron(refs[w][0]).vertex(refs[w][1])
                corners = [(em.simplex().index(), em.face()) for em in old_w.embeddings()]
                target_pair, = matching_bigon(table, table.lookup((G, V, w)),
                                              [(G, w), (V, w)], (G, V))
                table = fold(tri, refs, fresh, target_pair, (G, V))
                daughters = {table.names[tri.tetrahedron(t).vertex(k).index()] for t, k in corners}
                incidence = [(len(edges_between(tri, table, x, b)), len(edges_between(tri, table, x, sensor)))
                             for x in daughters]
                assert sorted(incidence) == [(0, 1), (1, 0)]

    increment = 186 if sensor_edge else 180 if restore_target else 164
    assert tri.size() == 126 + increment*n
    assert tri.isClosed() and tri.isValid()
    signature = ordered_root_code(tri) if code else None
    final_size = tri.size()
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    return final_size, signature


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='*', type=int, default=[2, 0, 3, 1])
    parser.add_argument('--restore-target', action='store_true')
    parser.add_argument('--sensor-edge', action='store_true', help='print the sensor–receiver edge and verify its linking cycle')
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--census', type=int, help='compare every complete rooted output at this degree')
    args = parser.parse_args()
    if args.census:
        multiplicities = Counter(run(p, args.restore_target, args.recognise, True, args.sensor_edge)[1]
                                 for p in permutations(range(args.census)))
        print('Rooted outputs:', len(multiplicities), 'multiplicity histogram:', Counter(multiplicities.values()))
    else:
        volume, _ = run(args.permutation, args.restore_target, args.recognise, sensor_edge=args.sensor_edge)
        print('Tetrahedra:', volume, 'sphere recognition:', args.recognise)
