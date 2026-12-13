"""Recover selected numerical pairs from the clock and corner sectors alone."""

import sys
from collections import defaultdict

from verify_persistent_pure_page_disks import G, U, V, check


Q = 0


def components(graph):
    labels = {}
    for start in graph:
        if start in labels:
            continue
        labels[start] = start
        stack = [start]
        while stack:
            for neighbor in graph[stack.pop()]:
                if neighbor not in labels:
                    labels[neighbor] = start
                    stack.append(neighbor)
    return labels


def link_circle(tri, edge):
    return [em.simplex().triangle(em.vertices()[2]).index()
            for em in tri.edge(edge).embeddings()]


def decode(clock, charts):
    """Keys are material cells. Each numerical clock run has an origin and direction."""
    names = {role: {edge: i for i, edge in enumerate(run)} for role, run in clock.items()}
    result = defaultdict(dict)
    for role, chart in charts:
        for i, (kind, pointer) in enumerate(chart):
            if kind != 'corner':
                continue
            around = chart[i + 1:] + chart[:i]
            feet = [names[role][x] for tag, x in around if tag == 'foot']
            assert feet
            result[pointer][role] = {feet[0], feet[-1]}
    assert all(set(out) == {'source', 'target'} for out in result.values())
    return result


def orient_run(run, physical_origin, positive_neighbor):
    k = run.index(physical_origin)
    run = run[k:] + run[:k]
    if len(run) >= 2 and run[1] != positive_neighbor:
        run = run[:1] + run[:0:-1]
    return run


def inspect(tri, table, records, permutation):
    n = len(records)
    simplices = defaultdict(list)
    for f in tri.triangles():
        names = sorted(table.names[f.vertex(j).index()] for j in range(3))
        simplices[tuple(names)].append(f)

    def faces(*names):
        return simplices[tuple(sorted(names))]

    def edge(f, x, y):
        k, = [j for j in range(3) if table.names[f.vertex(j).index()] not in (x, y)]
        return f.edge(k).index()

    def native(tet, facet):
        return tri.tetrahedron(tet).triangle(facet)

    starts = [panels[0][0] for _, _, _, panels in records]
    stops = [start - 64 for start in starts[1:]] + [tri.size()]
    caps = {t for start, stop in zip(starts, stops) for t in range(start, stop)}
    base = {tet.triangle(i).index() for tet in tri.tetrahedra() if tet.index() not in caps
            for i in range(4)}
    qfaces = faces(Q, U, V)
    pages = defaultdict(list)
    for f in qfaces:
        pages[edge(f, U, V)].append(f)
    footprints = [f for f in faces(G, U, V) if f.index() in base and edge(f, U, V) in pages]
    graph = defaultdict(set)
    for f in footprints:
        left, right = edge(f, G, U), edge(f, G, V)
        graph[left].add(right)
        graph[right].add(left)
    component = components(graph)
    core = {f.index() for f in qfaces + footprints}
    qu, = {edge(f, Q, U) for f in qfaces}
    qring = link_circle(tri, qu)
    ports = defaultdict(dict)
    ranks = defaultdict(dict)
    slots = defaultdict(dict)
    truth = {}
    kept = []
    for i, (a, c, _, panels) in enumerate(records):
        start = panels[0][0] - 64
        m = [native(16*i + 3, 3), native(start + 45, 3)]
        x = [native(start + 44, 2), native(start + 59, 3)]
        mrail, = {edge(f, U, V) for f in m}
        xrail, = {edge(f, U, V) for f in x}
        assert xrail != mrail and xrail not in pages and mrail not in pages
        pivot = next((f for f in m if edge(f, G, U) in component and
                      component[edge(f, G, U)] == component.get(edge(f, G, V))), None)
        for role, rank, pole, path, foot in (
            ('source', i, V, x[0], native(16*i + 5, 3)),
            ('target', permutation[i], U, x[1], native(8*(2*n + permutation[i]) + 3, 3)),
        ):
            uv = edge(foot, U, V)
            qface, = pages[uv]
            assert foot.index() in core and uv not in ranks[role]
            ranks[role][uv] = rank
            ports[role][qface.index()] = uv
            direction = edge(foot, G, pole)
            assert edge(path, G, pole) == direction
            slots[role, direction][foot.index()] = ('foot', uv)
            if pivot is not None:
                slots[role, direction][path.index()] = ('corner', xrail)
        if pivot is None:
            continue
        kept.append(i)
        assert xrail not in truth
        truth[xrail] = i, permutation[i]
        uc_disks = [f for f in faces(U, V, c) if edge(f, U, V) in {xrail, mrail}]
        av_disks = faces(a, V, c)
        assert len(uc_disks) == len(av_disks) == 2
        assert {edge(f, U, V) for f in uc_disks} == {xrail, mrail}
        assert len({edge(f, U, c) for f in uc_disks}) == 1
        lower_rails = {edge(f, V, c) for f in uc_disks}
        assert len(lower_rails) == 2 and lower_rails == {edge(f, V, c) for f in av_disks}
        assert all(len({edge(f, a, z) for f in av_disks}) == 1 for z in (V, c))
        core.update(f.index() for f in [pivot] + uc_disks + av_disks)

    # A direct boundary matrix on the full retained two-faces, before the two corner expansions.
    verts, edges, pivots = set(), set(), {}
    for fid in core:
        f = tri.triangle(fid)
        verts.update(f.vertex(j).index() for j in range(3))
        row = 0
        for j in range(3):
            eid = f.edge(j).index()
            edges.add(eid)
            row ^= 1 << eid
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        if row:
            pivots[row.bit_length()] = row
    split_vertices = len(verts) + len(set(component.values())) - 1
    assert 1 + len(edges) - split_vertices - len(pivots) == 0

    # Build the decoder input using only rotations, marked incidence and the two run origins.
    clock = {}
    for role, records_by_uv in ranks.items():
        run = [ports[role][face] for face in qring if face in ports[role]]
        ordered = sorted(records_by_uv, key=records_by_uv.get)
        clock[role] = orient_run(run, ordered[0], ordered[1 % n])
        assert clock[role] == ordered
    charts = [(role, [tokens[f] for f in link_circle(tri, eid) if f in tokens])
              for (role, eid), tokens in slots.items()]
    readings = decode(clock, charts)
    assert set(readings) == set(truth)
    for uv, (i, j) in truth.items():
        assert i in readings[uv]['source'] and j in readings[uv]['target']
    print(f'Rooted rows {kept}; {len(core)} two-faces; split H1=0; '
          f'all {len(kept)} pairs recovered up to two side bits each.')


if __name__ == '__main__':
    cases = [tuple(map(int, sys.argv[1:]))] if len(sys.argv) > 1 else [(3, 0, 2, 1), (1, 4, 6, 2, 0, 3, 5)]
    for permutation in cases:
        if not permutation or sorted(permutation) != list(range(len(permutation))):
            raise ValueError('supply the images of a nonempty permutation of 0, ..., n-1')
        check(permutation, inspect_final=inspect)
