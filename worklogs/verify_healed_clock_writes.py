"""Restore a full polygon clock and check the disjoint paths that record its writes."""

from collections import defaultdict
from itertools import combinations

from verify_dividing_the_alphabet_direction import directions, vertices
from verify_evacuated_pole_receipts import compatible_pool
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_renewable_midpoint_spares import subdivide_ear
from verify_single_rail_path_writes import link_edges, polygon_stock
from verify_socket_hopf_band import R, fold
from verify_two_pole_payload_sweep import exchange, free_gap, vertex, write_gates


def stock_pools(tri, width, gap, stations):
    p, q, u, g, _, _ = free_gap(tri, width, gap)
    pools = []
    for pole, rows in [(p, (0, 3)), (q, (1, 2))]:
        axes = tuple(tri.tetrahedron(r * width + gap).edge(0, 2).index() for r in rows)
        pools.append(compatible_pool(tri, width, stations, pole, (u, g), axes))
    return pools


def install_backup(tri, width, gap, pole, u):
    cell = next(
        tri.tetrahedron(r * width + gap)
        for r in range(4)
        if set(vertices(tri.tetrahedron(r * width + gap), 4)[::2]) == {pole, u}
    )
    k = cell.index()
    first = insert_pillow(tri, (k, 1, (0, 2, 3)), (k, 3, (0, 2, 1)))
    wing = tri.tetrahedron(first + 1)
    face = next(j for j in range(4) if vertex(wing, j) == pole)
    assert tri.pachner(tri.tetrahedron(first))
    # Removing the first added tetrahedron shifts the untouched wing down by one.
    assert tri.pachner(tri.tetrahedron(first).triangle(face))
    assert free_gap(tri, width, gap)


def get_path(tri, pole, first, last, tips):
    faces, _ = link_edges(tri, pole)
    adjacent = defaultdict(list)
    for row in faces.values():
        k, f, _, ends = row[0]
        a, b = ends
        adjacent[a].append((b, (k, f)))
        adjacent[b].append((a, (k, f)))

    def walk(edge, k, visited):
        if k == len(tips):
            if edge == last:
                yield []
            return
        for nxt, flag in adjacent[edge]:
            if nxt in visited or tips[k] not in vertices(tri.edge(nxt), 2):
                continue
            for tail in walk(nxt, k + 1, visited | {nxt}):
                yield [flag, *tail]

    return next(walk(first, 0, {first}), None)


def print_pair(tri, width, gap, target_side, target):
    p, q, u, _, _, _ = free_gap(tri, width, gap)
    install_backup(tri, width, gap, (p, q)[1 - target_side], u)
    a, b = exchange(tri, width, gap)
    lower, upper = tri.tetrahedron(a), tri.tetrahedron(b)
    t = vertex(tri.tetrahedron(gap + 1), 3)
    h = vertex(tri.tetrahedron(gap + 2), 3)
    name = vertex(tri.tetrahedron(target), 3)
    g = vertex(upper, 2)
    walks = []
    for side in (0, 1):
        tips = [name, g] if side == target_side else [t, h, g]
        flags = get_path(
            tri,
            vertex(lower, side),
            lower.edge(side, 2).index(),
            upper.edge(side, 2).index(),
            tips,
        )
        if flags is None:
            return False
        walks.append(flags)
    write_gates(tri, (a, (0, 1, 2, 3)), (b, (0, 1, 2, 3)), walks)
    return True


def backup_panels(tri, width, gap):
    def old_ends():
        return vertex(tri.tetrahedron((gap - 1) % width), 1), vertex(
            tri.tetrahedron(gap + 1), 3
        )

    s, t = old_ends()
    (st,) = directions(tri, s, t)
    index, corner, _ = subdivide_ear(tri, st, s, t, tri.edge(st).degree())
    v = vertex(tri.tetrahedron(index), corner)
    p, q, u, g, _, _ = free_gap(tri, width, gap + 3)
    s, t = old_ends()
    h = vertex(tri.tetrahedron(gap + 2), 3)
    by_vertices = defaultdict(list)
    for face in tri.triangles():
        points = vertices(face, 3)
        if len(set(points)) != 3:
            continue
        edges = {
            frozenset((points[a], points[b])): face.edge(3 - a - b).index()
            for a, b in combinations(range(3), 2)
        }
        by_vertices[frozenset(points)].append((face.index(), edges))

    # Both PUs faces share Us. Their PU and Ps edges are distinct. The
    # prescribed gluings on every other true edge use the ordinary names.
    names = ("PUs", "PUs", "GPs", "HPt", "HGt", "HGP", "PVs", "PVt")
    for pole in (p, q):
        if len(directions(tri, u, pole)) < 2:
            continue
        material = dict(zip("PUGstVH", [pole, u, g, s, t, v, h]))
        assigned, row = {}, []

        def search(i):
            if i == len(names):
                outer = [assigned[z] for z in ("PUa", "PUb")]
                inner = [assigned[z] for z in ("Gt", "Gs", "Vs", "Vt")]
                yield tuple(row), outer, inner, (u, v, pole, g, s, t)
                return
            chart = names[i]
            for f, edges in by_vertices[frozenset(material[j] for j in chart)]:
                if f in row:
                    continue
                extra = {}
                for a, b in combinations(chart, 2):
                    label = "".join(sorted([a, b]))
                    if label == "PU":
                        label = "PUa" if i == 0 else "PUb"
                    if label == "Ps":
                        label = "Psa" if i in (0, 2) else "Psb"
                    e = edges[frozenset([material[a], material[b]])]
                    if label in assigned:
                        if assigned[label] != e:
                            break
                    elif e in assigned.values() or e in extra.values():
                        break
                    else:
                        extra[label] = e
                else:
                    row.append(f)
                    assigned.update(extra)
                    yield from search(i + 1)
                    for j in extra:
                        del assigned[j]
                    row.pop()

        yield from search(0)


def clocks(tri, width, receipts, detours=None):
    gaps = {3 * i for i in receipts}
    retained = [j for j in range(width) if j not in gaps]
    possible = []
    for j in retained:
        if detours and j in detours:
            possible.append({detours[j]})
            continue
        possible.append(
            {
                tuple(vertex(tri.tetrahedron(r * width + j), a) for a in (3, 1))
                for r in range(4)
            }
        )
    states = [(a, b, (a,)) for a, b in possible[0]]
    for pairs in possible[1:]:
        states = [
            (start, b, path + (a,))
            for start, end, path in states
            for a, b in pairs
            if a == end and a not in path
        ]
    for start, end, path in states:
        if start == end:
            yield dict(zip(retained, path))


def check_readout(tri, width, receipts):
    poles = set(free_gap(tri, width, 3 * (max(receipts) + 1))[:4])
    adjacent = defaultdict(set)
    for e in tri.edges():
        a, b = vertices(e, 2)
        adjacent[a].add(b)
        adjacent[b].add(a)
    for clock in clocks(tri, width, receipts):
        blocked = set(clock.values()) | poles
        paths = []
        for i, j in receipts.items():
            pivot, target = clock[3 * i + 2], clock[j]
            queue = [pivot]
            parent = {pivot: None}
            for a in queue:
                if a == target:
                    break
                for b in sorted(adjacent[a]):
                    if b not in parent and (b == target or b not in blocked):
                        queue.append(b)
                        parent[b] = a
            if target not in parent:
                break
            path = [target]
            while path[-1] != pivot:
                path.append(parent[path[-1]])
            blocked.update(path)
            paths.append(path)
        else:
            return paths
    return None


def certify(recognise):
    width = 29
    targets = (26, 27, 23, 25, 24)

    def extend(tri, completed):
        i = len(completed) + 1
        if i > len(targets):
            return []
        gap, target = 3 * i, targets[i - 1]
        for side, pool in enumerate(stock_pools(tri, width, gap, targets[i - 1 :])):
            if target not in pool:
                continue
            base = R.Triangulation3(tri)
            if not print_pair(base, width, gap, side, target):
                continue
            for panels, rr, jj, ids in backup_panels(base, width, gap):
                out = R.Triangulation3(base)
                fold(out, panels, rr, jj, ids)
                assert out.size() == tri.size() + 84
                history = {**completed, i: target}
                paths = check_readout(out, width, history)
                if not paths:
                    continue
                remaining = set(targets[i:])
                pools = stock_pools(out, width, gap + 3, remaining)
                visible = set(pools[0]) | set(pools[1])
                if visible != remaining:
                    continue
                tail = extend(out, history)
                if tail is None:
                    continue
                if recognise:
                    copy = R.Triangulation3(out)
                    copy.simplify()
                    assert copy.isSphere()
                return [
                    (target, out.size(), [len(p) - 1 for p in paths], len(visible)),
                    *tail,
                ]
        return None

    result = extend(polygon_stock(width), {})
    assert result is not None
    for target, size, lengths, available in result:
        print(
            f"Target {target}, {size} tetrahedra, path lengths {lengths}, {available} remaining targets accessible"
        )


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--recognise", action="store_true")
    certify(parser.parse_args().recognise)
