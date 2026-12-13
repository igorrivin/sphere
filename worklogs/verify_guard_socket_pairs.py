"""Read both independently numbered ends of noncrossing socket attachments."""

import argparse

from verify_mixed_cyclic_guard import R, sheet, slot_order, subdivide_ear
from verify_two_writes_in_a_cyclic_receiver import (
    cross_pair, face_number, fold_bigon, nonpolar_components, reflect_quadrilateral, require, vertex,
)


def socket_star(n):
    center, _, center_ears, _, rail = sheet(1, n)
    satellite, banks, ears, cuts, _ = sheet(1, 2)
    tri = R.Triangulation3(center)
    guard = center_ears[1]
    stations, resets, socket_faces = [], [], []
    for pair in guard:
        shift = tri.size()
        tri.insertTriangulation(satellite)
        left = [(cell, (0, 1, 2, 3)) for cell in pair]
        if tri.tetrahedron(left[0][0]).orientation() < 0:
            left.reverse()
        c, cs = left[0]
        tri.tetrahedron(c).unjoin(cs[3])
        c, cs = banks[0]
        tri.tetrahedron(shift+c).unjoin(cs[3])
        for (c, p), (j, q) in zip(left, reversed(banks)):
            tri.tetrahedron(c).join(p[3], tri.tetrahedron(shift+j),
                                    R.Perm4(*(q[p.index(k)] for k in range(4))))
        v = tri.tetrahedron(pair[0])
        _, _, cp = subdivide_ear(tri, v.edge(0, 1).index(), v.vertex(0).index(), v.vertex(1).index(),
                                 expected_degree=7)
        socket_faces.append((cp[pair[0]], 3))
        stations.append([tuple(shift+c for c in group) for stock in ears for group in stock])
        data = [[], [], []]
        for j, (o, x, w, z) in cuts:
            lo, hi = shift+j, cp[shift+j]
            data[0].append((lo, z, (o, w, x)))
            data[1].append((hi, x, (w, z, o)))
            data[2].append((hi, o, (x, w, z)))
        resets.append(data)
    require(tri.size() == 1165*n+294, 'Socket star volume')
    return tri, stations, resets, guard, rail, socket_faces


def read(tri, stations, resets, guard, rail, socket_faces, receipts):
    slot_order(tri, guard, rail)
    blocked = {tri.tetrahedron(c).vertex(k).index() for row in stations for pair in row
               for c in pair for k in (0, 1, 2)}
    blocked.update(vertex(tri, f, 2) for row in resets for half in row[:2] for f in half)
    blocked.update(tri.tetrahedron(c).vertex(0).index() for c, _ in socket_faces)
    blocked.update(t.vertex(3).index() for t in tri.tetrahedra() if t.description().startswith('bigon-'))
    component = nonpolar_components(tri, blocked)
    inventory = {}
    for i, (c, f) in enumerate(socket_faces):
        tet = tri.tetrahedron(c)
        require(tet.vertex(f).index() == tri.tetrahedron(guard[i][0]).vertex(3).index(),
                'Ranked guard corner at the socket face')
        adj = tet.adjacentTetrahedron(f)
        a = component[adj.vertex(tet.adjacentGluing(f)[f]).index()]
        require(a not in inventory, 'Independently numbered body')
        inventory[a] = i
    found = []
    for c, f in receipts:
        te = tri.tetrahedron(c)
        adj = te.adjacentTetrahedron(f)
        names = [component[v] for v in (te.vertex(f).index(),
                                         adj.vertex(te.adjacentGluing(f)[f]).index())]
        found.append(tuple(inventory[a] for a in names))
    return found


def run(n, jobs, recognise):
    tri, stations, resets, guard, rail, socket_faces = socket_star(n)
    receipts = []
    for s, r in jobs:
        chosen = [stations[s][0], stations[r][1]]
        for p in (0, 1):
            require(len({tri.tetrahedron(c).edge(p, 2).index() for pair in chosen for c in pair}) == 1,
                    'Two native gate triangles sharing each wing')
        cross_pair(tri, chosen)
        outer, middle, _ = resets[r]
        require(len({vertex(tri, f, 1) for f in outer}) == 2, 'The chosen receiver straddles the cut')
        reflect_quadrilateral(tri, [outer])
        fold_bigon(tri, [face_number(tri, f) for f in middle],
                   vertex(tri, middle[0], 0), vertex(tri, middle[0], 1))
        receipts.extend((c, 3) for c in chosen[0])
    found = read(tri, stations, resets, guard, rail, socket_faces, receipts)
    require(found == [pair for pair in jobs for _ in range(2)], 'Final two-ended matching')
    require(tri.size() == 1165*n+294+8*len(jobs), 'Final volume')
    if recognise:
        small = R.Triangulation3(tri)
        small.simplify()
        require(small.isSphere(), 'Sphere recognition')
    print(f'{n} sockets, both faces read for {len(jobs)} pairs, {tri.size()} tetrahedra')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    run(4, [(0, 3), (2, 1)], args.recognise)
    run(6, [(0, 5), (1, 4), (2, 3)], args.recognise)
