"""Check a sphere carrying a pairing, its retained cells, and repairs by cap disks."""

import argparse
from collections import defaultdict, deque
from itertools import count

from verify_cap_shore_region_cost import Components
from verify_connector_support_homology import add_column, chain_data, triangle_data
from verify_double_folded_sensor_returns import fold, matching_bigon
from verify_filtered_lookup_run_repairs import cyclic_equal
from verify_private_bridge_tree_fillings import edges_between, physical_face
from verify_target_pillow_receiver_duals import G, Q, U, V
from verify_target_transport_of_the_connector_bridge import (
    ConnectorPacket, FaceTable, refan_cap_prefix, two_direction_book,
)
from verify_two_transfers_at_a_paired_source import close, install, path


def print_on_axis(tri, refs, table, axis, left, right):
    a, b = axis
    candidates = [(f, g) for f in table.lookup((a, b, left))
                  for g in table.lookup((a, b, right))
                  if table.edge_id(f, a, b) == table.edge_id(g, a, b)]
    (f, g), = candidates
    assert tri.move02(*table.site(f, a, b), *table.site(g, a, b))
    return FaceTable(tri, refs)


def retire(tri, refs, fresh, table, sensor, anchor, heads):
    groups = defaultdict(list)
    for f in table.lookup((G, V, sensor)):
        groups[table.edge_id(f, G, sensor)].append(f[:2])
    assert len(groups) == 3 and all(len(group) == 2 for group in groups.values())
    table = fold(tri, refs, fresh, table.lookup((V, anchor, sensor)), (V, sensor))
    table = print_on_axis(tri, refs, table, (G, sensor), *heads)
    remaining = []
    for group in groups.values():
        pair = [physical_face(tri, table, *f) for f in group]
        assert set(pair[0][2]) == set(pair[1][2])
        tip, = set(pair[0][2]) - {G, V}
        assert len({table.edge_id(f, V, tip) for f in pair}) == 1
        assert len({table.edge_id(f, G, V) for f in pair}) == 2
        if table.edge_id(pair[0], G, tip) == table.edge_id(pair[1], G, tip):
            table = fold(tri, refs, fresh, pair, (G, V))
        else:
            remaining.append(group)
    group, = remaining
    f, g = [physical_face(tri, table, *flag) for flag in group]
    assert set(f[2]) == set(g[2])
    tip, = set(f[2]) - {G, V}
    assert len(edges_between(tri, table, V, tip)) == 1
    assert len(edges_between(tri, table, tip, heads[0])) == 1
    return table, tip


def return_path(table, head, active, retired):
    graph, roles = defaultdict(list), {}
    segments = [(V, s) for s in active]
    for s, w in retired:
        segments.extend(((V, s), (s, w)))
    for a, b in segments:
        for f in table.lookup((G, a, b)):
            x, y = table.edge_id(f, G, a), table.edge_id(f, G, b)
            graph[x].append((y, f))
            graph[y].append((x, f))
            roles[x], roles[y] = a, b
    start, end = (table.edge_id(f, G, V) for f in (head[-1], head[0]))
    nodes, faces = path(graph, start, end)
    names = [roles[x] for x in nodes]
    assert names[:3] == [V, active[0], V]
    assert (len(names) - 3) % 4 == 0
    for offset in range(2, len(names)-1, 4):
        v, s, w, t, u = names[offset:offset+5]
        assert v == u == V and s == t and (s, w) in retired
    return faces, names


def build(order):
    n = len(order)
    assert n > 0 and n % 2 == 0 and sorted(order) == list(range(n))
    target_start = 7*n + 4
    tri, refs, sites = two_direction_book(12*n + 7)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    sensors, retired, heads, tails = [], [], [], []
    visits = 0
    for i in range(n // 2):
        base = 14*i
        pos = (base, base+1, base+12)
        tri, table, s, head, first = install(tri, refs, sites, pos, packet, fresh)
        close(tri, refs, table, s, head, first, base, sites[base], [], [], fresh)
        sensors.append(s)
    for i, rank in enumerate(order):
        j = i // 2
        source = 14*j + 2 + 4*(i % 2)
        pos = (source, source+1, target_start+5*rank)
        a, _, b = (sites[x] for x in pos)
        tri, table, c, head, first = install(tri, refs, sites, pos, packet, fresh)
        faces, names = return_path(table, head, sensors[j:], retired)
        w, start, length = close(tri, refs, table, c, head, first, source, a,
                                 faces, names[:-1], fresh)
        visits += (length-5) // 4
        if length > 5:
            tails.append(w)
            w = next(fresh)
            refan_cap_prefix(tri, refs, start, length, tails[-1],
                             ['target', Q, a, 'source', sensors[j], 'outside'], w)
        table = FaceTable(tri, refs)
        table = fold(tri, refs, fresh, table.lookup((V, a, c)), (V, c))
        pair, = matching_bigon(table, table.lookup((G, V, c)),
                               [(V, c), (G, c)], (G, V))
        table = fold(tri, refs, fresh, pair, (G, V))
        table = print_on_axis(tri, refs, table, (Q, V), b, w)
        heads.append((w, b))
        if i % 2:
            table, tip = retire(tri, refs, fresh, table, sensors[j], sites[14*j],
                                (heads[-2][0], w))
            retired.append((tip, heads[-2][0]))
    rim = set()
    for i in range(0, n, 2):
        (a, b), (c, d) = heads[i:i+2]
        for x, y in [(b, a), (a, c), (c, d)]:
            assert len(edges_between(tri, table, x, y)) == 1
        for station in (b, d):
            f, = table.lookup((Q, U, station))
            rim.add(table.edge_id(f, Q, U))
    assert len(rim) == 1 and tri.isValid() and tri.isClosed()
    targets = [sites[target_start+5*rank] for rank in range(n)]
    station_set = set(targets)
    rail, = rim
    around = [table.names[em.simplex().vertex(em.vertices()[2]).index()]
              for em in tri.edge(rail).embeddings()]
    assert cyclic_equal([x for x in around if x in station_set], targets)

    assert tri.size() == 236*n + 56 + 8*visits + 4*len(tails)
    return tri, table, set(tails), visits


def crosscut_repairs(tri, table, tails, present, basis):
    # A cap slot has two side faces with the same physical h-x edge.
    slots = defaultdict(list)
    for f in tri.triangles():
        names = {table.names[f.vertex(k).index()]: k for k in range(3)}
        centres = tails.intersection(names)
        if G not in names or not centres:
            continue
        h, = centres
        g, c = names[G], names[h]
        radial = f.edge(g).index()
        slots[h, radial].append((f.index(), f.edge(c).index(), f.edge(3-g-c).index()))
    references = {}
    for (h, _), ((f, x, a), (g, y, b)) in slots.items():
        assert a != b
        if x in present and y in present:
            references.setdefault(h, (f, g, (1 << x) ^ (1 << y)))
    assert set(references) == tails
    root = -1
    graph, comparisons = defaultdict(list), []
    for (h, _), ((f, x, _), (g, y, _)) in slots.items():
        u, v, ref = references[h]
        if f == u and g == v:
            continue
        left = root if x in present else x
        right = root if y in present else y
        vector = ref ^ (1 << x) ^ (1 << y)
        index = len(comparisons)
        graph[left].append((right, index))
        graph[right].append((left, index))
        comparisons.append((left, right, vector, (u, v, f, g)))

    single_basis, single = basis.copy(), set()
    for left, right, vector, faces in comparisons:
        if left == right == root and add_column(single_basis, vector):
            single.update(faces)

    parent, distance, potential = {}, {root: 0}, {root: 0}
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for other, idx in graph[node]:
            if other in distance:
                continue
            parent[other] = node, idx
            distance[other] = distance[node] + 1
            potential[other] = potential[node] ^ comparisons[idx][2]
            queue.append(other)
    assert graph.keys() <= distance.keys()
    candidates = sorted(comparisons, key=lambda c: distance[c[0]] + distance[c[1]])
    chosen = set()
    for left, right, vector, faces in candidates:
        if not add_column(basis, potential[left] ^ potential[right] ^ vector):
            continue
        chosen.update(faces)
        for node in (left, right):
            while node != root:
                node, idx = parent[node]
                chosen.update(comparisons[idx][3])
    return single, chosen


def core_test(tri, table, tails, n):
    structural, owner, equators, banks = set(), {}, defaultdict(set), {}
    for t in tri.tetrahedra():
        corners = {table.names[t.vertex(k).index()]: k for k in range(4)}
        found = tails.intersection(corners)
        if not found:
            structural.add(t.index())
            continue
        h, = found
        owner[t.index()] = h
        equators[h].add(t.triangle(corners[G]).index())
        banks[t.index()] = t.edge(corners[G], corners[h]).index()
    assert len(structural) == 236*n + 56
    faces = {tri.tetrahedron(t).triangle(j).index() for t in structural for j in range(4)}
    edges, boundaries = triangle_data(tri)
    present, basis, rank = chain_data(tri, faces, edges, boundaries)
    # Every basal edge of a discarded cone is a physical edge of the core.
    for t, h in owner.items():
        tet = tri.tetrahedron(t)
        base = [k for k in range(4) if table.names[tet.vertex(k).index()] not in {G, h}]
        assert tet.edge(*base).index() in present
    apex, = (v for v in tri.vertices() if table.names[v.index()] == G)
    link, inclusion = apex.buildLink(), apex.buildLinkInclusion()
    regions = Components(j for j in range(link.size()) if inclusion.simpImage(j) in owner)
    for j in regions.parent:
        for k in range(3):
            other = link.triangle(j).adjacentSimplex(k).index()
            if other in regions.parent:
                regions.merge(j, other)
    tips = defaultdict(dict)
    for j in regions.parent:
        t = inclusion.simpImage(j)
        region = regions.root(j)
        assert tips[owner[t]].setdefault(banks[t], region) == region
    forest = Components({regions.root(j) for j in regions.parent})
    repair = set()
    for h in sorted(tails, key=lambda h: len(equators[h]), reverse=True):
        a, b = tips[h].values()
        if not forest.merge(a, b):
            repair.update(equators[h])
    repaired_rank = chain_data(tri, faces | repair, edges, boundaries)[-1]
    crosscuts, pooled = crosscut_repairs(tri, table, tails, present, basis)
    after_cuts = chain_data(tri, faces | crosscuts, edges, boundaries)[-1]
    assert len(crosscuts) <= 4*(rank-after_cuts)
    pooled_rank = chain_data(tri, faces | pooled, edges, boundaries)[-1]
    assert pooled_rank == 0
    return ((len(structural), rank, len(repair), repaired_rank),
            (len(crosscuts), after_cuts), (len(pooled), pooled_rank))


def guarded_target_order(perm):
    """Assign successive low targets to openings, payloads, closings and even guards."""
    k = len(perm)
    assert k and sorted(perm) == list(range(k))
    half = 6*k
    high = ([6*i+3 for i in range(k)] + [6*i+1 for i in perm] +
            [6*i+5 for i in reversed(range(k))] + list(range(0, half, 2)))
    return [value for j, x in enumerate(high) for value in (half-1-j, half+x)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('order', type=int, nargs='+', help='consecutive entries are one paired group')
    parser.add_argument('--guarded-order', action='store_true',
                        help='interpret the arguments as the order of the variable high targets')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    order = guarded_target_order(args.order) if args.guarded_order else args.order
    tri, table, tails, visits = build(order)
    print('Chronological size, visits and long centres:', tri.size(), visits, len(tails))
    disks, cuts, pooled = core_test(tri, table, tails, len(order))
    print('Core size, initial rank, repair triangles, final rank:', *disks)
    print('Crosscut triangles, final rank:', *cuts)
    print('Crosscut triangles using shared missing spokes, final rank:', *pooled)
    if args.recognise:
        tri.simplify()
        assert tri.isSphere()
        print('Regina recognised S^3.')
