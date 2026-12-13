"""Route a cap through a prescribed material address and check the resulting sphere."""

import argparse
from collections import Counter
from itertools import count, permutations

import networkx as nx

from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_private_bridge_tree_fillings import cap_fan, verify_private_disk, verify_source_sector
from verify_retired_pair_cores import (
    ConnectorPacket, FaceTable, G, Q, U, V, edges_between, fold, install, matching_bigon,
    physical_face, print_on_axis, refan_cap_prefix, retire, return_path, subdivide_edge,
    two_direction_book,
)


def link_return(tri, table, head, sensors, current, colour, lane):
    """Find a shortest allowed simple return containing one numerical G--lane direction."""
    start, end = (table.edge_id(face, G, V) for face in (head[-1], head[0]))
    head_q = table.edge_id(head[0], G, Q)
    sensor = sensors[current]
    graph, labels = {}, {}
    for face in tri.triangles():
        names = {table.names[face.vertex(k).index()] for k in range(3)}
        if G not in names or len(names) != 3:
            continue
        x, y = names - {G}
        # Even book positions include all reserved stations. The unused intervening
        # positions have odd names. No sensor other than the prescribed prefix is used.
        if any(z == colour or (z > V and z % 2 == 0) or (z in sensors and z != sensor)
               for z in (x, y)):
            continue
        if sensor in (x, y) and V not in (x, y):
            continue
        em = face.embedding(0)
        physical = physical_face(tri, table, em.simplex().index(), em.face())
        a, b = (table.edge_id(physical, G, z) for z in (x, y))
        if head_q in (a, b):
            continue
        labels[a], labels[b] = x, y
        graph.setdefault(a, {})[b] = physical
        graph.setdefault(b, {})[a] = physical

    network = nx.DiGraph()
    for node, neighbors in graph.items():
        if node == start or labels[node] == sensor:
            continue
        network.add_edge((node, 0), (node, 1), capacity=1, weight=0)
        for other in neighbors:
            if other != start and labels[other] != sensor:
                network.add_edge((node, 1), (other, 0), capacity=1, weight=1)
    sink = 'two endpoints'
    network.add_node(sink, demand=2)
    candidates = []
    for gs in graph[start]:
        if labels[gs] != sensor:
            continue
        for outside in graph[gs]:
            if outside in (start, end) or labels[outside] != V:
                continue
            for terminal in (outside, end):
                network.add_edge((terminal, 1), sink, capacity=1, weight=0)
            for via, name in labels.items():
                if name != lane:
                    continue
                network.nodes[via, 1]['demand'] = -2
                try:
                    _, flow = nx.network_simplex(network)
                except nx.NetworkXUnfeasible:
                    continue
                finally:
                    network.nodes[via, 1]['demand'] = 0
                arms = []
                for first, value in flow[via, 1].items():
                    if not value:
                        continue
                    path, point = [via], first
                    while point != sink:
                        physical, side = point
                        if side == 0:
                            path.append(physical)
                        point, = (other for other, units in flow[point].items() if units)
                    arms.append(path)
                assert len(arms) == 2
                if arms[0][-1] != outside:
                    arms.reverse()
                route = [start, gs] + arms[0][::-1] + arms[1][1:]
                assert route[-1] == end and len(set(route)) == len(route)
                candidates.append(route)
            for terminal in (outside, end):
                network.remove_edge((terminal, 1), sink)
    if not candidates:
        raise ValueError(f'No admissible return through numerical address {lane}')
    route = min(candidates, key=lambda p: (len(p), p))
    return [graph[a][b] for a, b in zip(route, route[1:])], [labels[node] for node in route]


def cap(tri, refs, table, colour, head, first, position, a, faces, roles, fresh):
    tips = [V, Q, a] + roles
    polygon = head + faces
    assert len({table.edge_id(f, G, v) for f, v in zip(polygon, tips)}) == len(tips)
    # The verifier counts the actual triangle incidences of both slopes in the
    # small source sector. A different numerical Gu direction can occur elsewhere.
    verify_source_sector(tri, table, verify_private_disk(tri, table, colour, a),
                         polygon, a, position, first, set())
    centre, base = next(fresh), tri.size()
    cap_fan(tri, refs, G, tips, polygon, centre)
    assert tri.isValid() and tri.isClosed()
    return centre, base, len(tips)


def run(permutation, degree_profile=False):
    k = len(permutation)
    if k < 1 or sorted(permutation) != list(range(k)):
        raise ValueError('Supply a nonempty permutation of the consecutive integers from zero.')
    n = 2*k + 2
    order = [0, n-1] + [r for i, p in enumerate(permutation) for r in (1+i, 1+k+p)]
    tri, refs, sites = two_direction_book(12*n + 7)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    sensors, heads, lanes, readers, lengths = [], [], [], [], []
    for j in range(n // 2):
        base = 14*j
        tri, table, s, head, first = install(tri, refs, sites, (base, base+1, base+12), packet, fresh)
        cap(tri, refs, table, s, head, first, base, sites[base], [], [], fresh)
        sensors.append(s)
    for i, rank in enumerate(order):
        j = i // 2
        source = 14*j + 2 + 4*(i % 2)
        target = (13, 7*n+1)[i] if i < 2 else 7*n+4+5*rank
        a, b = sites[source], sites[target]
        tri, table, c, head, first = install(tri, refs, sites, (source, source+1, target), packet, fresh)
        if i < 2:
            faces, names = return_path(table, head, sensors[j:], [])
        else:
            lane = lanes[n-i]
            faces, names = link_return(tri, table, head, sensors, j, c, lane)
            lengths.append(len(faces))
        w, base, length = cap(tri, refs, table, c, head, first, source, a, faces, names[:-1], fresh)
        if i >= 2:
            h, w = w, next(fresh)
            refan_cap_prefix(tri, refs, base, length, h, ['target', Q, a, 'source', sensors[j], 'outside'], w)
            if i % 2:
                readers.append((lane, h, w, b))
        table = FaceTable(tri, refs)
        table = fold(tri, refs, fresh, table.lookup((V, a, c)), (V, c))
        pair, = matching_bigon(table, table.lookup((G, V, c)), [(V, c), (G, c)], (G, V))
        table = fold(tri, refs, fresh, pair, (G, V))
        table = print_on_axis(tri, refs, table, (Q, V), b, w)
        heads.append(w)
        if i % 2 == 0:
            continue
        first_w, second_w = heads[-2:]
        table, tip = retire(tri, refs, fresh, table, sensors[j], sites[14*j], (first_w, second_w))
        if i == 1:
            lanes.append(first_w)
            for _ in range(n-2):
                label = next(fresh)
                tri, refs = subdivide_edge(tri, refs, lanes[-1], second_w, label)
                lanes.append(label)
            lanes.append(second_w)
        else:
            pair, = matching_bigon(table, table.lookup((G, tip, first_w)), [(G, first_w), (tip, first_w)], (G, tip))
            table = fold(tri, refs, fresh, pair, (G, tip))
            pair, = matching_bigon(table, table.lookup((G, V, tip)), [(G, tip), (V, tip)], (G, V))
            table = fold(tri, refs, fresh, pair, (G, V))
    table = FaceTable(tri, refs)
    assert all(edges_between(tri, table, a, b) for a, b in zip(lanes, lanes[1:]))
    assert len({x for row in readers for x in row}) == 4*k
    for row in readers:
        assert all(edges_between(tri, table, a, b) for a, b in zip(row, row[1:]))
    targets = {row[-1] for row in readers}
    assert any(cyclic_equal([b for b in rim if b in targets], sorted(targets)) for rim in rings(tri, refs, Q, U))
    assert tri.size() == 246*n + 36 + 2*sum(lengths)
    assert tri.isSphere()
    if degree_profile:
        profile = tuple(sorted(Counter(edge.degree() for edge in tri.edges()).items()))
        return tri.size(), lengths, profile
    return tri.size(), lengths


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='*', type=int)
    parser.add_argument('--census', type=int, metavar='K', help='check all K! input permutations')
    args = parser.parse_args()
    if args.census is None:
        if not args.permutation:
            parser.error('supply a permutation or --census K')
        size, lengths = run(args.permutation)
        print(f'{args.permutation} has return lengths {lengths} and {size} tetrahedra. '
              'Regina recognizes S^3 and all prescribed addresses read back.')
    else:
        if args.permutation or args.census < 1:
            parser.error('--census requires K >= 1 and no positional permutation')
        profiles, sizes = Counter(), Counter()
        for permutation in permutations(range(args.census)):
            size, _, profile = run(permutation, degree_profile=True)
            profiles[profile] += 1
            sizes[size] += 1
        print(f'{sum(sizes.values())} certified inputs, {len(profiles)} different uncoloured '
              f'edge-degree profiles, largest profile multiplicity {max(profiles.values())}.')
        print(f'Volume multiplicities: {sorted(sizes.items())}')
