"""Run-level filtering, two interleaved branches and restoring their physical lookups."""

from collections import defaultdict, deque
from itertools import pairwise

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_shared_class_carrier import (
    contract_source,
    incident_edges,
    occurrence_split,
    split_vertex_disk,
    tetra_roles,
)


def rings(tri, refs, a, b):
    table = FaceTable(tri, refs)
    return [
        [
            table.names[e.simplex().vertex(e.vertices()[2]).index()]
            for e in tri.edge(i).embeddings()
        ]
        for i in incident_edges(tri, table, a, b)
    ]


def cyclic_equal(first, second):
    if first and len(first) == len(second):
        return any(
            first == row[k:] + row[:k]
            for row in (second, second[::-1])
            for k in range(len(row))
        )
    return first == second


def seed(width):
    sites = tuple(range(100000, 100000 + width))
    cells = [
        (*axis, *edge)
        for axis in rim_edges(tuple(range(4)))
        for edge in rim_edges(sites)
    ]
    tri, refs, boundary = assemble_cells(cells)
    assert not boundary and tri.isSphere()
    return tri, refs, sites


def side_of_square(tri, refs, centre, boundary, front, witness):
    table = FaceTable(tri, refs)
    stops = set()
    for left, right in rim_edges(boundary):
        ((i, f, _),) = table.lookup((centre, left, right))
        stops.add(tri.tetrahedron(i).triangle(f).index())
    roles = tetra_roles(tri, refs)
    star = {i for i, row in roles.items() if centre in row}
    seed_cell = next(i for i in star if {front, witness} <= set(roles[i]))
    todo = [seed_cell]
    disk = set()
    while todo:
        i = todo.pop()
        if i in disk:
            continue
        disk.add(i)
        tet = tri.tetrahedron(i)
        for j, name in enumerate(roles[i]):
            if name != centre and tet.triangle(j).index() not in stops:
                todo.append(tet.adjacentTetrahedron(j).index())
    assert disk < star
    return disk


def change_hub(tri, refs, centre, new, disk, boundary):
    # The existing helper keeps the old true name on the selected side.
    split_vertex_disk(tri, refs, centre, new, disk, boundary)
    refs[centre], refs[new] = refs[new], refs[centre]


def carve(tri, refs, centre, front, back, first, last, witness, new):
    square = (front, first, back, last)
    disk = side_of_square(tri, refs, centre, square, front, witness)
    change_hub(tri, refs, centre, new, disk, square)


def rake(tri, refs, front, centre, hubs, owner):
    table = FaceTable(tri, refs)
    frames = []
    for h in hubs:
        ((i, f, corners),) = table.lookup((front, centre, h))
        frames.append((i, f, (corners[centre], corners[h], corners[front])))
    refs[owner] = occurrence_split(tri, (), refs[front], face_frames=frames)
    for h in hubs:
        contract_source(tri, refs, owner, h)


def partition(tri, refs, sites, centre, front, back, intervals, fresh, joined):
    start = tri.size()
    hubs = []
    for j, (a, b, witness) in enumerate(intervals):
        hub = fresh + j
        carve(tri, refs, centre, front, back, sites[a], sites[b], sites[witness], hub)
        hubs.append(hub)
    rake(tri, refs, front, centre, hubs, joined)
    assert tri.size() == start + 4 * len(hubs) and tri.isSphere()


def uniform_runs(tri, refs, sites, centre, front, active):
    roles = tetra_roles(tri, refs)
    by_edge = defaultdict(list)
    site_set = set(sites)
    for row in roles.values():
        pair = frozenset(site_set.intersection(row))
        if len(pair) == 2:
            by_edge[pair].append(set(row) - pair)
    runs = []
    last = None
    for i, edge in enumerate(rim_edges(sites)):
        if i not in active:
            last = None
            continue
        local = by_edge[frozenset(edge)]
        assert {centre, front} in local
        others = {next(iter(z - {centre})) for z in local if centre in z}
        (back,) = others - {front}
        (far,) = {
            next(iter(z - {back})) for z in local if back in z and centre not in z
        }
        if last == (back, far):
            runs[-1][2].append(edge[1])
        else:
            runs.append((back, far, list(edge)))
        last = back, far
    return runs


def peel_plain_run(tri, refs, centre, new, front, far, run):
    roles = tetra_roles(tri, refs)
    segments = {frozenset(edge) for edge in pairwise(run)}
    disk = [
        i
        for i, row in roles.items()
        if centre in row
        and (front in row or far in row)
        and frozenset(set(row) - {centre, front, far}) in segments
    ]
    assert len(disk) == 2 * (len(run) - 1)
    change_hub(tri, refs, centre, new, disk, (front, run[0], far, run[-1]))


def seam_tree(tri, refs, centre, protected, leaves, allowed_names):
    table = FaceTable(tri, refs)
    labels = tetra_roles(tri, refs)
    targets = {next(iter(incident_edges(tri, table, centre, h))) for h in leaves}
    (avoid,) = incident_edges(tri, table, centre, protected)
    adj = defaultdict(list)
    for face in tri.triangles():
        emb = face.embedding(0)
        tet, f = emb.simplex(), emb.face()
        row = labels[tet.index()]
        if centre not in row or row[f] == centre:
            continue
        k, l = (k for k in range(4) if k != f and row[k] != centre)
        if row[k] not in allowed_names or row[l] not in allowed_names:
            continue
        c = row.index(centre)
        v, w = (tet.edge(c, j).index() for j in (k, l))
        if avoid in (v, w):
            continue
        frame = tet.index(), f, (k, l, c)
        adj[v].append((w, frame))
        adj[w].append((v, frame))
    root = next(
        v
        for v, row in adj.items()
        if v not in targets and any(w in targets for w, _ in row)
    )
    parents = {root: None}
    parity = {root: 0}
    todo = deque([root])
    while todo:
        v = todo.popleft()
        for w, frame in adj[v]:
            if w in parents:
                continue
            parents[w] = v, frame
            parity[w] = 1 - parity[v]
            if w not in targets:
                todo.append(w)
    assert targets <= parents.keys()
    branches = {}
    for vertex in sorted(targets):
        while parents[vertex] is not None and vertex not in branches:
            previous, (i, f, (k, l, c)) = parents[vertex]
            left = tri.tetrahedron(i).edge(c, k).index()
            if (left == vertex) != (parity[vertex] == 0):
                k, l = l, k
            branches[vertex] = i, f, (k, l, c)
            vertex = previous
    return list(branches.values())


def restore(tri, refs, sites, centre, front, active, fresh):
    original_size = tri.size()
    runs = uniform_runs(tri, refs, sites, centre, front, active)
    leaves = []
    terminals = set()
    for j, (back, far, run) in enumerate(runs):
        private = fresh + j
        peel_plain_run(tri, refs, back, private, centre, far, run)
        leaves.append(private)
        terminals.update((run[0], run[-1]))
    frames = seam_tree(
        tri, refs, centre, front, leaves, (set(refs) - set(sites)) | terminals
    )
    new = fresh + 100
    refs[new] = occurrence_split(tri, (), refs[centre], face_frames=frames)
    for h in leaves:
        contract_source(tri, refs, new, h)
    assert tri.size() == original_size + 2 * len(runs) + 2 * len(frames)
    assert tri.isSphere()
    ordinary = {y for _, _, run in runs for y in run[1:-1]} - terminals
    assert ordinary
    verify_pair(tri, refs, centre, front, new, ordinary)
    return new, ordinary, len(runs), len(frames)


def verify_pair(tri, refs, centre, front, back, ordinary):
    readings = []
    table = FaceTable(tri, refs)
    for pole in (front, back):
        (circle,) = rings(tri, refs, centre, pole)
        readings.append([y for y in circle if y in ordinary])
    for y in ordinary:
        directions = []
        for pole in (front, back):
            (face,) = table.lookup((centre, pole, y))
            directions.append(table.edge_id(face, centre, y))
        assert directions[0] == directions[1]
    assert set(readings[0]) == ordinary and len(readings[0]) == len(ordinary)
    assert cyclic_equal(*readings)


def normalize_sectors(tri, refs, centre, front, back, ordinary, first_guard):
    table = FaceTable(tri, refs)
    roles = tetra_roles(tri, refs)
    barriers = {}
    for y in ordinary:
        for pole in (front, back):
            ((i, f, _),) = table.lookup((centre, pole, y))
            barriers[tri.tetrahedron(i).triangle(f).index()] = y
    star = {i for i, row in roles.items() if centre in row}
    (rim,) = rings(tri, refs, centre, front)
    ordered = [y for y in rim if y in ordinary]
    arcs = {frozenset(pair): pair for pair in rim_edges(tuple(ordered))}
    pockets = []
    while star:
        seed_cell = next(iter(star))
        todo = [seed_cell]
        component = set()
        ends = set()
        while todo:
            i = todo.pop()
            if i in component:
                continue
            component.add(i)
            t = tri.tetrahedron(i)
            for k, name in enumerate(roles[i]):
                if name == centre:
                    continue
                edge = t.triangle(k).index()
                if edge in barriers:
                    ends.add(barriers[edge])
                else:
                    todo.append(t.adjacentTetrahedron(k).index())
        star.difference_update(component)
        a, b = arcs[frozenset(ends)]
        if len(component) == 2 and all({a, b} <= set(roles[i]) for i in component):
            continue
        pockets.append((component, (front, a, back, b)))
    for j, (disk, square) in enumerate(pockets):
        change_hub(tri, refs, centre, first_guard + j, disk, square)
    (first,) = rings(tri, refs, centre, front)
    (second,) = rings(tri, refs, centre, back)
    assert cyclic_equal(first, second)
    assert set(first) == ordinary | set(range(first_guard, first_guard + len(pockets)))
    assert len(first) == len(set(first))
    full = {
        frozenset((centre, pole, a, b))
        for pole in (front, back)
        for a, b in rim_edges(tuple(first))
    }
    actual = [
        frozenset(row) for row in tetra_roles(tri, refs).values() if centre in row
    ]
    assert set(actual) == full and len(actual) == len(full)
    return len(pockets)


def check(scale):
    tri, refs, sites = seed(60 * scale)
    q, g, w, e = range(4)
    data = (
        [(1, 10, 2), (16, 25, 17), (31, 40, 32), (46, 55, 47)],
        [(5, 20, 6), (36, 50, 37)],
        [(12, 28, 13), (42, 58, 43)],
    )
    first, upper, lower = [
        [tuple(scale * x for x in row) for row in intervals] for intervals in data
    ]
    partition(tri, refs, sites, g, q, w, first, 100, 200)
    (archived,) = rings(tri, refs, e, q)
    assert cyclic_equal(archived, list(sites))
    assert len(rings(tri, refs, q, g)) == len(rings(tri, refs, w, 200)) == 4
    partition(tri, refs, sites, q, 200, e, upper, 300, 400)
    partition(tri, refs, sites, w, g, e, lower, 310, 410)
    after_rakes = tri.size()
    scope = set(range(len(sites)))
    a, b, d = [
        {i for p, s, _ in cycles for i in range(p, s)}
        for cycles in (first, upper, lower)
    ]
    tasks = [
        (400, 200, 1000, a & b),
        (410, 1, 2000, d - a),
        (0, e, 3000, a - b),
        (2, e, 4000, scope - a - d),
    ]
    renewals = []
    costs = []
    for c, u, start, active in tasks:
        new, ordinary, h, s = restore(tri, refs, sites, c, u, active, start)
        renewals.append((c, u, new, ordinary))
        costs.append((h, s))
    after_repairs = tri.size()
    normalized = type(tri)(tri)
    normalized_refs = refs.copy()
    pockets = []
    for c, u, new, ordinary in renewals:
        pockets.append(
            normalize_sectors(
                normalized, normalized_refs, c, u, new, ordinary, 20000 + 20 * c
            )
        )
    assert (
        normalized.size() == after_repairs + 4 * sum(pockets) and normalized.isSphere()
    )
    for (c, u, new, ordinary), pocket_count in zip(renewals, pockets, strict=True):
        (first,) = rings(normalized, normalized_refs, c, u)
        (second,) = rings(normalized, normalized_refs, c, new)
        assert cyclic_equal(first, second)
        assert len(first) == len(ordinary) + pocket_count
        full = {
            frozenset((c, p, a, b))
            for p in (u, new)
            for a, b in rim_edges(tuple(first))
        }
        actual = [
            frozenset(row)
            for row in tetra_roles(normalized, normalized_refs).values()
            if c in row
        ]
        assert set(actual) == full and len(actual) == len(full)
    print(f"Normalized four vertex links at {len(sites)} sites at {pockets} sectors")
    for c, u, new, ordinary in renewals:
        verify_pair(tri, refs, c, u, new, ordinary)
        records = sorted(sites.index(x) for x in ordinary)
        cut = [(records[1], records[-2], records[2])]
        partition(tri, refs, sites, c, u, new, cut, 10000 + c, 11000 + c)
    # The old true rank circle and its edges survive every surgery.
    table = FaceTable(tri, refs)
    for x, y in rim_edges(sites):
        assert incident_edges(tri, table, x, y)
    print(
        f"{len(sites)} sites; {after_rakes} after two levels; repairs {costs}; "
        f"{after_repairs} after four repairs; {tri.size()} after four third-level cuts"
    )


if __name__ == "__main__":
    check(1)
    check(2)
