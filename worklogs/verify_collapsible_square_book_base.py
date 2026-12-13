"""Verify a chronological relative collapse of the square book's basal complex."""

import sys
from collections import defaultdict

from verify_persistent_pure_page_disks import G, U, V, check


Q = 0


def check_base(tri, table, records, permutation):
    by_type = defaultdict(list)
    for f in tri.triangles():
        by_type[tuple(sorted(table.names[f.vertex(j).index()] for j in range(3)))].append(f)

    def faces(*names):
        return by_type[tuple(sorted(names))]

    def edge(f, x, y):
        j, = [i for i in range(3) if table.names[f.vertex(i).index()] not in (x, y)]
        return f.edge(j).index()

    def subfaces(cell):
        dim, i = cell
        if dim == 2:
            return [(1, tri.triangle(i).edge(j).index()) for j in range(3)]
        return [(0, tri.edge(i).vertex(j).index()) for j in range(2)]

    qfaces = faces(Q, U, V)
    qu, = {edge(f, Q, U) for f in qfaces}
    qv, = {edge(f, Q, V) for f in qfaces}
    base = {(1, qu), (1, qv), *subfaces((1, qu)), *subfaces((1, qv))}
    assert len(base) == 5

    def expand(triangles):
        """Exhibit a collapse of the added flags relative to the previous base."""
        new_faces = {(2, f.index()) for f in triangles} - base
        new_edges = {e for f in new_faces for e in subfaces(f)} - base
        new_vertices = {v for e in new_edges for v in subfaces(e)} - base
        fresh = new_faces | new_edges | new_vertices
        live = set(fresh)
        above = defaultdict(set)
        for cell in fresh:
            if cell[0]:
                for lower in subfaces(cell):
                    above[lower].add(cell)
        while live:
            pair = next(((f, g) for f in live if len(above[f]) == 1
                         for g in above[f] if not above[g]), None)
            assert pair is not None, f'no free pair in {live}'
            for cell in reversed(pair):
                live.remove(cell)
                if cell[0]:
                    for lower in subfaces(cell):
                        above[lower].remove(cell)
        base.update(fresh)

    footprint = {}
    for f in qfaces:
        footprint.setdefault(edge(f, U, V), f)
    for f in footprint.values():
        expand([f])

    for i, (a, c, h, panels) in enumerate(records):
        head = panels[0][0]
        length = panels[1][0] - head
        d = 10002 + 4*i  # the dense book's original anchor station
        y = tri.tetrahedron(16*i + 11).triangle(3)
        ey = edge(y, U, V)
        patch, = [(fq, fr, fy) for fq in faces(Q, U, d) for fr in faces(Q, V, d)
                  for fy in faces(U, V, d) if edge(fy, U, V) == ey
                  and edge(fq, Q, d) == edge(fr, Q, d)
                  and edge(fq, U, d) == edge(fy, U, d) and edge(fr, V, d) == edge(fy, V, d)]
        expand(patch)
        em = edge(tri.tetrahedron(16*i + 3).triangle(3), U, V)
        ex = edge(tri.tetrahedron(head - 64 + 59).triangle(3), U, V)
        fan = []
        for slot in range(length):
            pair = []
            for bank in range(2):
                tetra = tri.tetrahedron(head + slot + bank*length)
                corner, = [j for j in range(4) if table.names[tetra.vertex(j).index()] == G]
                pair.append(tetra.triangle(corner))
            assert pair[0].index() == pair[1].index()
            fan.append(pair[0])
        labels = [edge(f, U, V) for f in fan]
        assert len({f.index() for f in fan}) == length
        assert labels.count(em) == 1 and (1, em) not in base
        assert all(k == em or (1, k) in base for k in labels)
        assert len({edge(f, h, z) for f in fan for z in (U, V)}) == length
        expand(fan)
        assert (1, ex) not in base
        comparison = [f for f in faces(U, V, c) if edge(f, U, V) in {ex, em}]
        assert len(comparison) == len(faces(a, V, c)) == 2
        expand(comparison + faces(a, V, c))

    pure_edges = {edge(f, U, V) for f in faces(G, U, V)}
    assert all((1, e) in base for e in pure_edges)
    assert all(table.names[i] != G for dim, i in base if dim == 0)
    print(f'Collapsed {sum(dim == 2 for dim, _ in base)} basal faces; '
          f'all {len(pure_edges)} pure-page edges covered.')


if __name__ == '__main__':
    runs = [tuple(map(int, sys.argv[1:]))] if len(sys.argv) > 1 else [(3, 0, 2, 1), (1, 4, 6, 2, 0, 3, 5)]
    for run in runs:
        if not run or sorted(run) != list(range(len(run))):
            raise ValueError('expected a nonempty permutation beginning with the image of zero')
        check(run, inspect_final=check_base)
