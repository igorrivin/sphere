"""Write a two-station edge, then recover all such edges on the numerical q-u rim."""

import argparse
from collections import defaultdict, deque
from itertools import count

from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_independent_sentinel_reads import cap
from verify_pairing_loops_on_the_gu_rim import birth_faces
from verify_private_bridge_tree_fillings import edges_between, physical_face
from verify_retired_pair_cores import (
    ConnectorPacket,
    FaceTable,
    G,
    Q,
    U,
    V,
    fold,
    install,
    matching_bigon,
    print_on_axis,
    refan_cap_prefix,
    retire,
    return_path,
    two_direction_book,
)


def check_chart(table, sites, positions):
    for x, y in [(Q, U), (G, U), (Q, V), (G, V)]:
        used = positions[:2] if (x, y) == (G, V) else positions
        sets = [
            {table.edge_id(f, x, y) for f in table.lookup((x, y, sites[i]))}
            for i in used
        ]
        assert len(sets[0]) == 1 and all(z == sets[0] for z in sets)


def edge_circle(tri, table, edge):
    """Record the material opposite tip for each incident G-u face in cyclic order."""
    circle = []
    for emb in edge.embeddings():
        tri_face = emb.simplex().triangle(emb.vertices()[3])
        names = {table.names[tri_face.vertex(j).index()] for j in range(3)} - {G, U}
        (tip,) = names
        circle.append((tri_face.index(), tip))
    return circle


def gaps(circle, protected):
    start = next((j for j, (_, x) in enumerate(circle) if x in protected), 0)
    group, result = 0, {}
    for flag, tip in circle[start:] + circle[:start]:
        if tip in protected:
            group += 1
        else:
            result[flag] = group
    return result


def gap_route(tri, table, head, sensors, j, colour, protected):
    start, end = [table.edge_id(f, G, V) for f in (head[-1], head[0])]
    (head_a,) = set(head[1][2]) - {G, Q}
    banned = {table.edge_id(head[0], G, Q), table.edge_id(head[1], G, head_a)}
    graph, role, ids = defaultdict(list), {}, {}
    for tri_face in tri.triangles():
        emb = tri_face.embedding(0)
        face = physical_face(tri, table, emb.simplex().index(), emb.face())
        tips = set(face[2]) - {G}
        if G not in face[2] or len(tips) != 2:
            continue
        if any(x == colour or x in sensors[j + 1 :] or x in protected for x in tips):
            continue
        x, y = tips
        a, b = [table.edge_id(face, G, z) for z in (x, y)]
        if a in banned or b in banned:
            continue
        graph[a].append((b, face))
        graph[b].append((a, face))
        role[a], role[b] = x, y
        ids[face[:2]] = tri_face.index()

    pending = {
        table.edge_id(f, G, U) for x in protected for f in table.lookup((G, U, x))
    }
    assert len(pending) == 1
    (main,) = pending
    partition = gaps(edge_circle(tri, table, tri.edge(main)), protected)
    masks = {None} | set(partition.values())
    best = None
    for gs, f0 in graph[start]:
        if role[gs] != sensors[j]:
            continue
        for outside, f1 in graph[gs]:
            if outside == start or role[outside] != V:
                continue
            for mask in masks:
                prev = {start: None, gs: None, outside: None}
                queue = deque([outside])
                while end not in prev and queue:
                    u = queue.popleft()
                    for v, face in graph[u]:
                        if v in prev or role[v] in sensors[j:]:
                            continue
                        if main in (u, v) and (
                            mask is None or partition.get(ids[face[:2]]) != mask
                        ):
                            continue
                        prev[v] = u, face
                        queue.append(v)
                if end not in prev:
                    continue
                nodes, faces = [end], []
                while nodes[-1] != outside:
                    before, face = prev[nodes[-1]]
                    nodes.append(before)
                    faces.append(face)
                nodes = [start, gs] + list(reversed(nodes))
                faces = [f0, f1] + list(reversed(faces))
                if best is None or len(faces) < len(best[0]):
                    best = faces, [role[v] for v in nodes]
    if best is None:
        raise ValueError("No admissible path through a single unreserved gap")
    return best


def birth_loop(tri, refs, first, c, z):
    """The two old G-u-c triangles may now belong to separate true G-u edges."""
    table = FaceTable(tri, refs)
    f, g = birth_faces(tri, table, first, c)
    base = tri.size()
    assert tri.move02(*table.site(f, G, c), *table.site(g, G, c))
    tet = tri.tetrahedron(base)
    u = tri.tetrahedron(refs[U][0]).vertex(refs[U][1])
    ends = [i for i in range(4) if tet.vertex(i) == u]
    loop = tet.edge(*ends)
    assert loop.isLoop() and loop.degree() == 2
    left, right = loop.embeddings()
    donor, other, position = left.simplex(), right.simplex(), right.face()
    assert donor != other and tri.pachner(donor)
    assert other.edge(position).degree() == 3 and tri.pachner(other.edge(position))
    known = {tri.tetrahedron(i).vertex(k).index() for i, k in refs.values()}
    (vertex,) = [v for v in tri.vertices() if v.index() not in known]
    emb = vertex.embedding(0)
    refs[z] = emb.simplex().index(), emb.face()
    table = FaceTable(tri, refs)
    marks = table.lookup((G, U, z))
    assert len(marks) == 2 and len({table.edge_id(f, G, z) for f in marks}) == 1
    return table


def local_receipt(tri, refs, table, z, endpoint, virgin):
    options = []
    for f in table.lookup((G, U, z)):
        rail = table.edge_id(f, G, U)
        for g in table.lookup((G, U, endpoint)):
            if table.edge_id(g, G, U) != rail:
                continue
            circle = edge_circle(tri, table, tri.edge(rail))
            which = {idx: i for i, (idx, _) in enumerate(circle)}
            p, q = sorted(
                which[tri.tetrahedron(f0[0]).triangle(f0[1]).index()] for f0 in (f, g)
            )
            for interval in (circle[p + 1 : q], circle[q + 1 :] + circle[:p]):
                if not any(x in virgin for _, x in interval):
                    options.append((len(interval), f, g))
    if not options:
        raise ValueError("No local receipt sector avoids all virgin stations")
    _, f, g = min(options, key=lambda it: it[0])
    assert tri.move02(*table.site(f, G, U), *table.site(g, G, U))
    return FaceTable(tri, refs)


def reset(tri, refs, table, fresh, tip, w):
    (pair,) = matching_bigon(
        table, table.lookup((G, tip, w)), [(G, w), (tip, w)], (G, tip)
    )
    table = fold(tri, refs, fresh, pair, (G, tip))
    (pair,) = matching_bigon(
        table, table.lookup((G, V, tip)), [(G, tip), (V, tip)], (G, V)
    )
    return fold(tri, refs, fresh, pair, (G, V))


def build(permutation, recognise):
    k = len(permutation)
    if k == 0 or sorted(permutation) != list(range(k)):
        raise ValueError("Supply a permutation of 0 through k-1")
    m = k + 3
    n = 2 * m
    high = [k + 2, 0, k + 1] + [1 + x for x in permutation]
    order = [v for j, t in enumerate(high) for v in (m - 1 - j, m + t)]
    targets = 7 * n + 4
    tri, refs, sites = two_direction_book(12 * n + 7)
    fresh, packet = count(-1, -1), ConnectorPacket()
    sensors, stock, heads, registered, lengths = [], [], [], [], []
    for j in range(m):
        pos = (14 * j, 14 * j + 1, 14 * j + 12)
        tri, table, sensor, head, first = install(tri, refs, sites, pos, packet, fresh)
        cap(tri, refs, table, sensor, head, first, pos[0], sites[pos[0]], [], [], fresh)
        sensors.append(sensor)
    pos = [
        (
            14 * (i // 2) + 2 + 4 * (i % 2),
            14 * (i // 2) + 3 + 4 * (i % 2),
            targets + 5 * rank,
        )
        for i, rank in enumerate(order)
    ]
    for i, (s, d, t) in enumerate(pos):
        j = i // 2
        a, anchor, b = [sites[x] for x in (s, d, t)]
        check_chart(FaceTable(tri, refs), sites, (s, d, t))
        tri, table, c, head, first = install(tri, refs, sites, (s, d, t), packet, fresh)
        virgin = {sites[p] for row in pos[i + 1 :] for p in row}
        if j < 3:
            faces, names = return_path(table, head, sensors[j:], stock)
        else:
            faces, names = gap_route(
                tri, table, head, sensors, j, c, virgin | {a, anchor, b}
            )
            lengths.append(len(faces))
        w, base, l = cap(
            tri, refs, table, c, head, first, s, a, faces, names[:-1], fresh
        )
        if l > 5 or j >= 3:
            old, w = w, next(fresh)
            prefix = ["target", Q, a, "source", sensors[j]]
            if j < 3:
                prefix.append("outside")
            refan_cap_prefix(tri, refs, base, l, old, prefix, w)
        table = FaceTable(tri, refs)
        tagged = j >= 3 and i % 2
        if tagged:
            z = next(fresh)
            table = birth_loop(tri, refs, first, c, z)
            table = local_receipt(tri, refs, table, z, anchor, virgin)
            table = local_receipt(tri, refs, table, z, b, virgin)
            (f,) = table.lookup((G, z, anchor))
            (g,) = table.lookup((G, z, b))
            assert table.edge_id(f, G, z) == table.edge_id(g, G, z)
            assert tri.move02(*table.site(f, G, z), *table.site(g, G, z))
            table = FaceTable(tri, refs)
            registered.append((anchor, b))
        table = fold(tri, refs, fresh, table.lookup((V, a, c)), (V, c))
        if not tagged:
            (pair,) = matching_bigon(
                table, table.lookup((G, V, c)), [(V, c), (G, c)], (G, V)
            )
            table = fold(tri, refs, fresh, pair, (G, V))
        table = print_on_axis(tri, refs, table, (Q, V), b, w)
        heads.append(w)
        if i % 2:
            table, tip = retire(
                tri, refs, fresh, table, sensors[j], sites[14 * j], heads[-2:]
            )
            if j == 0:
                stock.append((tip, heads[-2]))
            else:
                table = reset(tri, refs, table, fresh, tip, heads[-2])
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    assert all(len(edges_between(tri, table, d, b)) == 1 for d, b in registered)
    numerical = [d for d, _ in registered] + sorted(b for _, b in registered)
    assert any(
        cyclic_equal([x for x in w if x in set(numerical)], numerical)
        for w in rings(tri, refs, Q, U)
    )
    size = tri.size()
    assert size == 1528 + 490 * k + 2 * sum(lengths)
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    return size, lengths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("permutation", nargs="+", type=int)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    size, lengths = build(args.permutation, args.recognise)
    print(f"{size} tetrahedra; return lengths {lengths}")
