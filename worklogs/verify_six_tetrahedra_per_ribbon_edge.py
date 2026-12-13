"""Build the six-tetrahedron product per station and decode the orders from its bare boundary."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations

from verify_two_pool_coned_cut_handlebody import R
from verify_unfolded_station_links import ribbon_genus


def triangle_table(order):
    n = len(order)
    assert n and n % 2 == 0 and sorted(order) == list(range(1, n+1))
    # Corner 0 is the common vertex. Odd and even bands see their PB diagonal oppositely.
    table = {}
    for z in range(1, n+1, 2):
        table[z, 0] = (z+1, (0, 1, 2))
        table[z+1, 0] = (z, (0, 1, 2))
    for j, z in enumerate(order):
        w = order[(j+1) % n]
        out_corner = 2 if z % 2 else 1
        in_corner = 1 if w % 2 else 2
        perm = (0, 1, 2) if out_corner == in_corner else (0, 2, 1)
        table[z, 3-out_corner] = (w, perm)
        table[w, 3-in_corner] = (z, perm)
    return table


def product(order):
    table = triangle_table(order)
    t = R.Triangulation3()
    cells = {(z, k): t.newTetrahedron() for z in order for k in range(3)}
    corners = [tuple([(j, 0) for j in range(k+1)] + [(j, 1) for j in range(k, 3)])
               for k in range(3)]
    for (z, k), tet in cells.items():
        for face, (v, h) in enumerate(corners[k]):
            if tet.adjacentTetrahedron(face) is not None:
                continue
            facet = [p for p in corners[k] if p != (v, h)]
            if len({a[1] for a in facet}) == 1:
                continue
            if v == k:
                other_z, other_k = z, k + (1 if h else -1)
                perm = (0, 1, 2)
            else:
                other_z, perm = table[z, v]
                other_k = perm[k]
            other = corners[other_k]
            mapping = [None if i == face else other.index((perm[a], height))
                       for i, (a, height) in enumerate(corners[k])]
            mapping[face], = set(range(4))-set(mapping)
            tet.join(face, cells[other_z, other_k], R.Perm4(*mapping))
    return t


def read_orders(surface):
    """Try each directed corner as the beginning of the odd list of partners."""
    n = surface.size()
    r = n//2
    readings = set()
    for triangle in surface.triangles():
        for v, leave in permutations(range(3), 2):
            start = (triangle.index(), v, leave)
            i, apex, across = start
            edges = []
            while True:
                here = surface.triangle(i)
                edges.append(here.edge(apex).index())
                peer = here.adjacentTriangle(across)
                p = here.adjacentGluing(across)
                i, apex, across = peer.index(), p[apex], p[3-apex-across]
                if (i, apex, across) == start:
                    break
            first, second = edges[:r], edges[r:]
            if len(edges) == n and len(set(first)) == r and set(first) == set(second):
                number = {e: j+1 for j, e in enumerate(first)}
                readings.add(tuple(number[e] for e in second))
    return readings


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, default=4)
    args = parser.parse_args()
    r = args.rank
    hist = Counter()
    for p in permutations(range(1, r+1)):
        order = (*range(1, 2*r, 2), *(2*j for j in p))
        t = product(order)
        g = ribbon_genus(order)
        assert t.size() == 6*r and t.isValid() and t.isOrientable() and t.isConnected()
        assert t.countBoundaryComponents() == 2 and t.homology().rank() == 2*g
        for b in t.boundaryComponents():
            assert b.countTriangles() == 2*r and b.eulerChar() == 2-2*g
            assert p in read_orders(b.build())
        hist[g] += 1
    print(f'{6*r} tetrahedra per product; both unlabelled ends decoded all inputs:', dict(hist))
