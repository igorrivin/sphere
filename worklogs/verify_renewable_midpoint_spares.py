"""Select pairs of short ears and reuse each midpoint for the next restoration."""

import argparse
from itertools import combinations, permutations

from verify_double_folded_sensor_returns import ordered_root_code
from verify_simultaneous_wing_restoration import (
    FaceTable, R, edge, reflect_quadrilateral, require, spare_faces, sphere_books, vertex, vertex_refs,
)


def occurrence(tri, face):
    em = tri.triangle(face).embedding(0)
    return em.simplex().index(), em.face()


def corners(tri, flag):
    cell, opposite = flag
    tet = tri.tetrahedron(cell)
    return {tet.vertex(k).index(): k for k in range(4) if k != opposite}


def prepare_ear(tri, O, x, W, panel):
    """Isolate the numerical gate and replace the three-face disk by a two-tet pillow."""
    gate = panel[0]
    names = corners(tri, gate)
    G, = set(names) - {O, x}
    tet = tri.tetrahedron(gate[0])
    rail = tet.edge(names[O], names[x])
    circle = [(em.simplex().index(), em.vertices()[3]) for em in rail.embeddings()]
    gate_face = tet.triangle(gate[1]).index()
    position, = (k for k, (i, f) in enumerate(circle)
                 if tri.tetrahedron(i).triangle(f).index() == gate_face)
    table = FaceTable(tri, vertex_refs(tri))
    flanks = [circle[(position + offset) % len(circle)] for offset in (-1, 1)]
    sites = [table.site((*flag, corners(tri, flag)), O, x) for flag in flanks]
    require(tri.move02(*sites[0], *sites[1]), 'The two numerical flanks must admit the pillow')
    require(tet.edge(names[O], names[x]).degree() == 3, 'The isolated ear has degree three')

    roles = (O, x, W, G)
    shores = {-1: {}, 1: {}}
    for flag in panel:
        cell, face = flag
        local = corners(tri, flag)
        missing, = set(roles) - local.keys()
        chart = tuple(local.get(name, face) for name in roles)
        old = tri.tetrahedron(cell)
        gluing = old.adjacentGluing(face)
        for side, indices in ((old, chart), (old.adjacentTetrahedron(face), tuple(gluing[k] for k in chart))):
            sign = side.orientation() * R.Perm4(*indices).sign()
            shores[sign][roles.index(missing)] = (side.index(), indices)
    for cell, face in panel:
        tri.tetrahedron(cell).unjoin(face)
    halves = []
    for facedata in shores.values():
        require(set(facedata) == {0, 1, 2}, 'The three old faces must occur once on each shore')
        half = tri.newTetrahedron()
        halves.append(half)
        for k, (cell, indices) in facedata.items():
            half.join(k, tri.tetrahedron(cell), R.Perm4(*indices))
    halves[0].join(3, halves[1], R.Perm4())
    require(tri.isValid() and tri.isClosed(), 'Invalid triangular pillow')
    return tuple(half.index() for half in halves)


def cross_pair(tri, ears):
    """Pair the old A and B triangles separately on each shore of their common bigon."""
    banks = []
    for j, ear in enumerate(ears):
        normal = {(-1)**j * tri.tetrahedron(i).orientation(): i for i in ear}
        require(set(normal) == {-1, 1}, 'Each page must have two incident sides')
        banks.append(normal)
    for ear in ears:
        tri.tetrahedron(ear[0]).unjoin(3)
    for sign in (-1, 1):
        tri.tetrahedron(banks[0][sign]).join(3, tri.tetrahedron(banks[1][sign]), R.Perm4())
    require(tri.isValid() and tri.isClosed(), 'The two-face reflection must preserve the manifold')


def subdivide_ear(tri, axis, O, x, expected_degree=10):
    """Subdivide one true edge, retaining every other tetrahedron and its index."""
    incident = {}
    for em in tri.edge(axis).embeddings():
        tet = em.simplex()
        a, b = (em.vertices()[h] for h in (0, 1))
        if tet.vertex(a).index() != O:
            a, b = b, a
        require(tet.vertex(a).index() == O and tet.vertex(b).index() == x, 'Ear endpoints')
        incident[tet.index()] = (a, b)
    require(len(incident) == tri.edge(axis).degree() == expected_degree,
            'Expected edge degree with distinct incident tetrahedra')
    old = {}
    for cell in incident:
        tet = tri.tetrahedron(cell)
        for f in range(4):
            old[cell, f] = (tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f))
    for cell, f in old:
        if tri.tetrahedron(cell).adjacentTetrahedron(f) is not None:
            tri.tetrahedron(cell).unjoin(f)
    copies = {i: tri.newTetrahedron().index() for i in incident}
    for (i, f), (j, p) in old.items():
        if j in incident and (i, f) > (j, p[f]):
            continue
        a, b = incident[i]
        for copy, source in enumerate((i, copies[i])):
            if f == (a, b)[copy]:
                continue
            target = copies[j] if copy and j in incident else j
            tri.tetrahedron(source).join(f, tri.tetrahedron(target), p)
    for i, (a, b) in incident.items():
        tri.tetrahedron(i).join(a, tri.tetrahedron(copies[i]), R.Perm4(a, b))
    require(tri.isValid() and tri.isClosed(), 'Invalid edge subdivision')
    i = next(iter(incident))
    return i, incident[i][1], copies


def verify(order, recognise=False, certificate=False):
    n = len(order)
    require(n > 0 and sorted(order) == list(range(n)), 'Expected a permutation of 0 through n-1')
    tri, table, (O, x, W, Z), stations = sphere_books(n, n)
    panels = [[[occurrence(tri, f) for f in station[0]] for station in group] for group in stations]
    spare = spare_faces(table, (O, x, W, Z))
    ears = [[prepare_ear(tri, O, x, W, panel) for panel in group] for group in panels]
    require(tri.size() == 576*n + 6, 'Short-ear preparation cost')
    previous = None
    used_targets = set()
    for i, j in enumerate(order):
        chosen = (ears[0][i], ears[1][j])
        cross_pair(tri, chosen)
        first = tri.tetrahedron(chosen[0][0])
        midpoint_cell, midpoint_corner, copies = subdivide_ear(
            tri, first.edge(0, 1).index(), first.vertex(0).index(), first.vertex(1).index())
        shores = {k: vertex(tri, f, 1) for k, f in spare[0].items()}
        require(shores == {k: vertex(tri, f, 1) for k, f in spare[1].items()}, 'Compatible poles')
        choices = [pair for pair in combinations(shores, 2) if shores[pair[0]] != shores[pair[1]]]
        require(len(choices) == (2 if previous is None else 1), 'The spare must straddle the chosen pair')
        records = [[row[k] for k in choices[0]] for row in spare]
        reflect_quadrilateral(tri, records)
        if previous:
            for old in previous:
                for first, second in old:
                    tet = tri.tetrahedron(first)
                    require(tet.adjacentTetrahedron(3).index() == second
                            and tet.adjacentGluing(3) == R.Perm4(),
                            'The previous ear halves must rejoin inside their own book')
        previous = [[ear, tuple(copies[k] for k in ear)] for ear in chosen]
        O, x = (vertex(tri, row[0], 0) for row in records)
        W = vertex(tri, records[0][0], 1)
        V = tri.tetrahedron(midpoint_cell).vertex(midpoint_corner).index()
        table = FaceTable(tri, vertex_refs(tri))
        spare = []
        for pole in (O, x):
            faces = table.lookup((pole, W, V))
            edges = {table.edge_id(f, W, V): (f[0], f[1], (f[2][pole], f[2][W], f[2][V]))
                     for f in faces}
            require(len(faces) == len(edges) == 2, 'Two distinct true WV directions')
            require(len({table.edge_id(f, pole, V) for f in faces}) == 1, 'One pole-to-midpoint edge')
            spare.append(edges)
        require(spare[0].keys() == spare[1].keys(), 'The four midpoint faces must agree')
        used_targets.add(j)
        live = [*ears[0][i+1:], *(ear for k, ear in enumerate(ears[1]) if k not in used_targets)]
        for ear in live:
            tet = tri.tetrahedron(ear[0])
            for index, row in enumerate(records):
                require(tet.edge(index, 2).index() == edge(tri, row[0], 0, 1),
                        'Both active station wings must remain pooled')
    require(tri.size() == 586*n + 6, 'Ten extra tetrahedra per complete transaction')
    if recognise:
        smaller = R.Triangulation3(tri)
        smaller.simplify()
        require(smaller.isSphere(), 'Recognition of a completed sphere')
    return ordered_root_code(tri) if certificate else tri.size()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('order', type=int, nargs='*', default=[2, 0, 3, 1])
    parser.add_argument('--census', type=int, metavar='N')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    if args.census:
        last_target = {}
        for order in permutations(range(args.census)):
            code = verify(order, certificate=True)
            last_target.setdefault(order[-1], code)
            require(last_target[order[-1]] == code, 'Earlier pair history changed the rooted output')
        print(f'{len(set(last_target.values()))} rooted outputs at width {args.census}')
    else:
        print(f'{tuple(args.order)} gives {verify(args.order, args.recognise)} tetrahedra')
