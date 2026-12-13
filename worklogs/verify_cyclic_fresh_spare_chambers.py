"""Cyclic sphere covers with fresh spares and a cellwise isomorphism between all completed orders."""

import argparse
from itertools import combinations, permutations

from verify_renewable_midpoint_spares import cross_pair, occurrence, prepare_ear, subdivide_ear
from verify_simultaneous_wing_restoration import R, reflect_quadrilateral, require, spare_faces, sphere_books, vertex


def face_id(tri, flag):
    return tri.tetrahedron(flag[0]).triangle(flag[1]).index()


def chamber_mask(tri, ears, branch, quadrilateral):
    blocked = {face_id(tri, branch), *(face_id(tri, (e[0], 3)) for e in ears),
               *(face_id(tri, f) for row in quadrilateral for f in row)}
    chamber = {}
    for side, ear in enumerate(ears):
        stack = [ear[0]]
        while stack:
            cell = stack.pop()
            if cell not in chamber:
                chamber[cell] = side
                tet = tri.tetrahedron(cell)
                stack.extend(tet.adjacentTetrahedron(f).index() for f in range(4)
                             if tet.triangle(f).index() not in blocked)
    cut_tet = tri.tetrahedron(branch[0])
    cut_banks = (cut_tet.index(), cut_tet.adjacentTetrahedron(branch[1]).index())
    if len(chamber) != tri.size() or any(chamber.get(k) != 1 for k in cut_banks):
        return None
    if not all(chamber.get(k) == j for j, ear in enumerate(ears) for k in ear):
        return None
    for row in quadrilateral:
        for cell, f, _ in row:
            if chamber[cell] == chamber[tri.tetrahedron(cell).adjacentTetrahedron(f).index()]:
                return None
    return chamber


def prepare_base():
    tri, table, (O, x, W, Z), stations = sphere_books(1, 1)
    long_axes = {tri.tetrahedron(group[0][1]).edge(*group[0][3][:2]).index() for group in stations}
    branch, = (f for f in table.lookup((O, x, W)) if table.edge_id(f, O, x) not in long_axes)
    stock = spare_faces(table, (O, x, W, Z))
    panels = [[occurrence(tri, f) for f in group[0][0]] for group in stations]
    ears = [prepare_ear(tri, O, x, W, panel) for panel in panels]
    compatible = []
    for pair in combinations(stock[0], 2):
        faces = [[row[z] for z in pair] for row in stock]
        mask = chamber_mask(tri, ears, branch, faces)
        if mask is not None:
            compatible.append((faces, mask))
    (faces, mask), = compatible
    require([list(mask.values()).count(j) for j in (0, 1)] == [290, 292], 'Two pocket sizes')
    return tri, branch, ears, faces, mask


def cyclic_cover(base, branch, d):
    result = R.Triangulation3()
    size = base.size()
    result.newTetrahedra(size*d)
    for tet in base.tetrahedra():
        i = tet.index()
        for f in range(4):
            j, p = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)
            if (i, f) > (j, p[f]):
                continue
            shift = int((i, f) == branch[:2]) - int((j, p[f]) == branch[:2])
            for s in range(d):
                result.tetrahedron(s*size+i).join(f, result.tetrahedron(((s+shift) % d)*size+j), p)
    require(result.isValid() and result.isClosed() and result.isConnected() and result.isOrientable(),
            'Cyclic cover must be a manifold')
    return result


def complete(base_data, order, recognise=False):
    base, branch, ears, faces, mask = base_data
    n, d = base.size(), len(order)
    require(d > 0 and sorted(order) == list(range(d)), 'Expected a permutation')
    tri = cyclic_cover(base, branch, d)
    # A fixed final name is the sheet of the attached B site for A cells,
    # and the original sheet for B cells. The other entries are base cell and half.
    names = {s*n+k: (mask[k], order[s] if mask[k] == 0 else s, k, 0)
             for s in range(d) for k in range(n)}
    midpoint_corners = []
    for s, target in enumerate(order):
        chosen = [tuple(h*n+k for k in ear) for h, ear in zip((s, target), ears)]
        cross_pair(tri, chosen)
        tet = tri.tetrahedron(chosen[0][0])
        cell, corner, copies = subdivide_ear(tri, tet.edge(0, 1).index(),
                                             tet.vertex(0).index(), tet.vertex(1).index())
        for i, new in copies.items():
            names[new] = (*names[i][:3], 1)
        quad = [[(s*n+i, f, roles) for i, f, roles in row] for row in faces]
        for row in quad:
            require(len({vertex(tri, f, 1) for f in row}) == 2, 'The fresh Z must straddle the cut')
        reflect_quadrilateral(tri, quad)
        midpoint_corners.append((cell, corner, chosen, copies))
    vertices = set()
    for cell, corner, chosen, copies in midpoint_corners:
        v = tri.tetrahedron(cell).vertex(corner).index()
        vertices.add(v)
        for half in (0, 1):
            rows = [set(copies[k] if half else k for k in ear) for ear in chosen]
            for a in rows[0]:
                t = tri.tetrahedron(a)
                require(t.adjacentTetrahedron(3).index() in rows[1] and t.adjacentGluing(3) == R.Perm4(),
                        'The actual midpoint receipt must still pair A with its selected B')
                require(t.vertex(1-half).index() == v, 'Both halves must use the same material midpoint')
    require(len(vertices) == d and tri.size() == 592*d, 'Distinct retained midpoints and linear size')
    require(len(names) == len(set(names.values())) == tri.size(), 'Cell names must be a bijection')
    if recognise:
        simple = R.Triangulation3(tri)
        simple.simplify()
        require(simple.isSphere(), 'Recognition of the completed sphere')
    table = []
    for i in sorted(names, key=names.get):
        t = tri.tetrahedron(i)
        table.append(tuple((names[t.adjacentTetrahedron(f).index()], t.adjacentGluing(f).permCode1())
                           for f in range(4)))
    return tuple(table)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-degree', type=int, default=4)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    base_data = prepare_base()
    for d in range(1, args.max_degree+1):
        reference = None
        checked = 0
        for order in permutations(range(d)):
            table = complete(base_data, order, args.recognise and d == 1)
            if reference is None:
                reference = table
            require(table == reference, 'The sheet relabelling must respect every oriented facet map')
            checked += 1
        print(f'Degree {d}: {checked} complete orders realise one corner-preserving table on {len(reference)} tetrahedra',
              flush=True)
