"""Build the opening-only stock and test private return paths at its two target poles."""

import argparse
from collections import defaultdict, deque
from itertools import count

from verify_connector_support_homology import chain_data, triangle_data
from verify_one_sided_sensor_order import face_rail, true_rail
from verify_private_bridge_tree_fillings import edges_between, physical_face
from verify_target_transport_of_the_connector_bridge import (
    ConnectorPacket, FaceTable, refan_cap_prefix, two_direction_book,
)
from verify_two_transfers_at_a_paired_source import close, install, path


Q, G, U, V = 0, 1, 4, 5


def flagged_face(tri, face):
    return tri.tetrahedron(face[0]).triangle(face[1]).index()


def on_edge(table, roles, a, b, number):
    return [f for f in table.lookup(roles) if table.edge_id(f, a, b) == number]


def working_path(tri, table, sensor, bridges, head):
    graph, roles = defaultdict(list), {}
    for colour, flags in [(sensor, None), *bridges.items()]:
        rails = {true_rail(tri, f) for f in flags} if flags else None
        for f in table.lookup((G, V, colour)):
            if rails is not None and table.edge_id(f, V, colour) not in rails:
                continue
            a, b = table.edge_id(f, G, V), table.edge_id(f, G, colour)
            graph[a].append((b, f))
            graph[b].append((a, f))
            roles[a], roles[b] = V, colour
    result = path(graph, table.edge_id(head[-1], G, V), table.edge_id(head[0], G, V))
    assert result is not None
    nodes, faces = result
    names = [roles[node] for node in nodes]
    assert names[:3] == [V, sensor, V]
    return faces, names


def carry(tri, refs, colour, start, via, faces, panels):
    branch = start[:2]
    for x, face in zip(via, faces):
        table = FaceTable(tri, refs)
        original = physical_face(tri, table, *branch)
        face = physical_face(tri, table, *face[:2])
        assert table.edge_id(original, G, x) == table.edge_id(face, G, x)
        first = tri.size()
        assert tri.move02(*table.site(original, G, x), *table.site(face, G, x))
        table = FaceTable(tri, refs)
        tet = tri.tetrahedron(first)
        corners = {table.names[tet.vertex(k).index()]: k for k in range(4)}
        assert colour in corners
        panels.append((first, corners[G]))
        branch = first, corners[x]
    return physical_face(tri, table, *branch)


def equator(tri, refs, table, centre):
    t, k = refs[centre]
    vertex = tri.tetrahedron(t).vertex(k)
    wings = defaultdict(list)
    for em in vertex.embeddings():
        tet = em.simplex()
        poles = [j for j in range(4) if table.names[tet.vertex(j).index()] == G]
        assert len(poles) == 1
        face = tet.index(), poles[0]
        wings[flagged_face(tri, face)].append(face)
    assert all(len(pair) == 2 for pair in wings.values())
    return list(wings.values())


def components(tri, refs, name, forbidden):
    t, k = refs[name]
    vertex = tri.tetrahedron(t).vertex(k)
    corner = {em.simplex().index(): em.face() for em in vertex.embeddings()}
    unseen, component = set(corner), {}
    while unseen:
        start = unseen.pop()
        todo = [start]
        component[start] = start
        for cell in todo:
            tet = tri.tetrahedron(cell)
            for facet in range(4):
                if facet == corner[cell] or tet.triangle(facet).index() in forbidden:
                    continue
                next_cell = tet.adjacentTetrahedron(facet).index()
                if next_cell in unseen:
                    unseen.remove(next_cell)
                    component[next_cell] = start
                    todo.append(next_cell)
    return component


def edge_sector(tri, table, component, a, b):
    edge, = edges_between(tri, table, a, b)
    result = {component[em.simplex().index()] for em in edge.embeddings()}
    assert len(result) == 1
    return result.pop()


def target_intervals(tri, table, w, b):
    """The two numerical qvb faces bound the disk whose interior contains b."""
    disk = table.lookup((Q, V, b))
    assert len(disk) == 2
    assert len({table.edge_id(f, Q, V) for f in disk}) == 2
    assert all(len({table.edge_id(f, p, b) for f in disk}) == 1 for p in (Q, V))
    for p in (Q, V):
        assert any(table.edge_id(f, b, w) == table.edge_id(table.lookup((Q, b, w))[0], b, w)
                   for f in table.lookup((p, b, w)))
    return {flagged_face(tri, f) for f in disk}


def shortest_return(tri, table, pole, starts, ends, blocked, allowed):
    parent = {i: None for i in starts}
    todo = deque(starts)
    while todo:
        cell = todo.popleft()
        if cell in ends:
            trace = []
            while cell is not None:
                trace.append(cell)
                cell = parent[cell]
            return trace[::-1]
        tet = tri.tetrahedron(cell)
        for k in range(4):
            if table.names[tet.vertex(k).index()] == pole or tet.triangle(k).index() in blocked:
                continue
            adj = tet.adjacentTetrahedron(k).index()
            if adj not in parent and (allowed is None or adj in allowed):
                parent[adj] = cell
                todo.append(adj)
    return []


def run(permutation, recognise=False, guarded=False):
    assert sorted(permutation) == list(range(len(permutation)))
    if guarded:
        permutation = tuple(rank for x in permutation for rank in (2*x, 2*x+1))
    n = len(permutation)
    positions = [(2 + 4*i, 3 + 4*i, 4*n + 4 + 5*target)
                 for i, target in enumerate(permutation)]
    tri, refs, slots = two_direction_book(9*n + 7)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    sensor_slots = [0, 1, 4*n + 3]
    tri, table, sensor, head, first = install(tri, refs, slots, sensor_slots, packet, fresh)
    close(tri, refs, table, sensor, head, first, 0, slots[0], [], [], fresh)
    panels = [f[:2] for f in table.lookup((V, sensor, slots[0]))]
    bridges, rows, long_fans, visitation = {}, [], [], []
    gu_source = None
    for i, pos in enumerate(positions):
        a, d, b = [slots[j] for j in pos]
        tri, table, c, head, first = install(tri, refs, slots, pos, packet, fresh)
        panels.extend(f[:2] for f in table.lookup((V, c, a)))
        tail, names = working_path(tri, table, sensor, bridges, head)
        visitation.append([colour for colour in names if colour in bridges])
        h, start, length = close(tri, refs, table, c, head, first, pos[0], a,
                                 tail, names[:-1], fresh)
        table = FaceTable(tri, refs)
        bank_flags = [[physical_face(tri, table, start + bank*length + j, 3)
                       for j in (3, 4)] for bank in (0, 1)]
        nodes = [table.edge_id(wings[0], G, V) for wings in bank_flags]
        future_tet = tri.tetrahedron(8*(pos[0]+4) + 1)
        corners = {table.names[future_tet.vertex(k).index()]: k for k in range(4)}
        live = nodes.index(future_tet.edge(corners[G], corners[V]).index())
        old = [on_edge(table, (G, V, c), G, V, node)[0] for node in nodes]
        outer = carry(tri, refs, c, old[live], [V, sensor], bank_flags[live], panels)
        w = h
        if length > 5:
            w = next(fresh)
            refan_cap_prefix(tri, refs, start, length, h,
                             ['target', Q, a, 'source', sensor, 'outside'], w)
        table = FaceTable(tri, refs)
        birth = equator(tri, refs, table, w)
        if w != h:
            long_fans.extend(pair[0] for pair in equator(tri, refs, table, h))
        spent = old[1-live][:2]
        axis = table.edge_id(physical_face(tri, table, *spent), G, V)
        ds, = on_edge(table, (G, V, d), G, V, axis)
        ws, = on_edge(table, (G, V, w), G, V, axis)
        assert tri.move02(*table.site(ds, G, V), *table.site(ws, G, V))
        table = FaceTable(tri, refs)
        axis = table.edge_id(physical_face(tri, table, *spent), G, V)
        routes = []
        for f in on_edge(table, (G, V, a), G, V, axis):
            for g in on_edge(table, (G, a, Q), G, a, table.edge_id(f, G, a)):
                for k in on_edge(table, (G, Q, V), G, Q, table.edge_id(g, G, Q)):
                    routes.append((f, g, k))
        (first_head, second_head, last_head), = routes
        terminal = carry(tri, refs, c, physical_face(tri, table, *spent),
                         [V, a, Q], [first_head, second_head, last_head], panels)
        table = FaceTable(tri, refs)
        receiver, = table.lookup((Q, V, b))
        printer, = table.lookup((Q, V, w))
        assert table.edge_id(receiver, Q, V) == table.edge_id(printer, Q, V)
        if not guarded or i % 2 == 0:
            assert tri.move02(*table.site(receiver, Q, V), *table.site(printer, Q, V))
        table = FaceTable(tri, refs)
        bridges[c] = [face_rail(outer, V, c), face_rail(terminal, V, c)]
        rows.append((pos, d, b, c, w, first, tri.size(), birth))
        if gu_source is None:
            gu_source = face_rail(table.lookup((G, U, d))[0], G, U)

    carrier = {flagged_face(tri, f) for f in panels + long_fans}
    for i, (pos, d, b, c, w, first, end, birth) in enumerate(rows):
        cuts = [[flagged_face(tri, f) for f in banks] for banks in birth]
        if guarded and i % 2:
            assert all(a == b for a, b in cuts)
            carrier.update(a for a, _ in cuts)
            continue
        doubled, = [pair for pair in cuts if pair[0] != pair[1]]
        fixed = {pair[0] for pair in cuts if pair[0] == pair[1]}
        choices = []
        for face in doubled:
            fan = fixed | {face}
            link = components(tri, refs, w, fan)
            if edge_sector(tri, table, link, w, d) == edge_sector(tri, table, link, w, b):
                choices.append(fan)
        chosen, = choices
        carrier.update(chosen)

    marked = range(0, n, 2 if guarded else 1)
    disks = [target_intervals(tri, table, rows[i][4], rows[i][2]) for i in marked]
    edges, boundaries = triangle_data(tri)
    rank = chain_data(tri, carrier, edges, boundaries)[2]
    all_disks = set().union(*disks)
    final_rank = chain_data(tri, carrier | all_disks, edges, boundaries)[2]
    assert rank == len(marked) and final_rank == 0
    returns, paired_returns = [], []
    for i in marked:
        pos, d, b, c, w, first, end, birth = rows[i]
        assert all(table.edge_id(table.lookup((G, U, x))[0], G, U) == true_rail(tri, gu_source)
                   for x in (d, b))
        link = components(tri, refs, w, carrier)
        side = edge_sector(tri, table, link, w, d)
        assert edge_sector(tri, table, link, w, b) == side
        for x in (d, b):
            station = components(tri, refs, x, carrier)
            assert edge_sector(tri, table, station, x, w) == edge_sector(tri, table, station, x, U)
        inside = components(tri, refs, b, all_disks)
        assert edge_sector(tri, table, inside, b, w) != edge_sector(tri, table, inside, b, G)
        starts = set()
        for f in table.lookup((Q, V, w)):
            t, k = f[:2]
            for cell in (t, tri.tetrahedron(t).adjacentTetrahedron(k).index()):
                if link[cell] == side:
                    starts.add(cell)
        allowed = set(range(first, end)) | set(range(8*(pos[2]-1), 8*(pos[2]+2)))
        result = {}
        for pole in (Q, V):
            # This terminal tetrahedron meets the exterior G direction at b.
            ends = {f[0] for f in table.lookup((G, pole, b))}
            trace = shortest_return(tri, table, pole, starts, ends, carrier | all_disks, allowed)
            result[pole] = len(trace)
        returns.append((result[Q], result[V]))
        if guarded:
            guard = rows[i+1]
            assert visitation[i+1] == [c]
            assert not any(c in visit for visit in visitation[i+2:])
            allowed.update(range(guard[5], guard[6]))
            allowed.update(range(8*(pos[0]-1), 8*(guard[0][1]+2)))
            allowed.update(range(8*(pos[2]-1), 8*(guard[0][2]+2)))
            inner = edge_sector(tri, table, inside, b, w)
            starts = {t for t in inside if inside[t] == inner}
            # Leave the receiver star through the first face outside its inside sector,
            # and return to its exterior side without crossing one of the disk faces.
            ends = set(inside) - starts
            route = shortest_return(tri, table, None, starts, ends, carrier | all_disks, allowed)
            paired_returns.append(len(route))
    uses = [sum(word.count(row[3]) for word in visitation[i+1:]) for i, row in enumerate(rows)]
    print(f'{permutation=} tetrahedra={tri.size()} ranks={rank},{final_rank} '
          f'private_q_v_return_lengths={returns} later_traversals={uses}', flush=True)
    if guarded:
        print(f'full_data_and_guard_gallery_lengths={paired_returns}', flush=True)
    if recognise:
        tri.simplify()
        assert tri.isSphere()
        print(f'Regina recognised S^3 with {tri.size()} tetrahedra after simplification.', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('permutation', nargs='*', type=int, default=[2, 0, 3, 1])
    ap.add_argument('--recognise', action='store_true')
    ap.add_argument('--successor-guards', action='store_true',
                    help='follow each data write with its unprinted immediate target successor')
    args = ap.parse_args()
    run(tuple(args.permutation), args.recognise, args.successor_guards)
