"""Reflect the four real spare triangles after cutting a selected six-face disk."""

from itertools import combinations, product

from verify_folding_an_embedded_bigon import fold_bigon
from verify_private_poles_at_a_common_link_vertex import (
    FaceTable, R, fixed_pair, glue_complements, intrinsic_disk, join_ports,
    require, split_spare, station_panel, stream, vertex_refs,
)


def sphere_books(n, m):
    pair, ports, monitors = fixed_pair()
    books = [stream(pair, ports, monitors, k, True) for k in (n, m)]
    spares = [split_spare(tri, roles, axis, hub) for tri, roles, axis, hub, _ in books]
    joins = {}
    join_ports(joins, 0, spares[0][0], 1, spares[1][0])
    tri, cells = glue_complements([book[0] for book in books], joins)
    table = FaceTable(tri, vertex_refs(tri))
    stations = [[], []]
    for side, book in enumerate(books):
        for old_gate, old_wing, roles in book[-1]:
            gate = tri.tetrahedron(cells[side, old_gate])
            wing = tri.tetrahedron(cells[side, old_wing])
            faces, _ = station_panel(tri, table, gate, wing, roles)
            stations[side].append((faces, gate.index(), wing.index(), roles))
    cap, roles = spares[0][1]
    O, x, W, Z = [tri.tetrahedron(cells[0, cap]).vertex(i).index() for i in roles]
    return tri, table, (O, x, W, Z), stations


def spare_faces(table, roles):
    O, x, W, Z = roles
    records = []
    for pole in (O, x):
        wings = table.lookup((pole, W, Z))
        for a, b in ((pole, W), (pole, Z)):
            require(len({table.edge_id(f, a, b) for f in wings}) == 1,
                    'The three actual faces must use a common edge at the pole')
        by_wz = {table.edge_id(f, W, Z): (f[0], f[1], (f[2][pole], f[2][W], f[2][Z]))
                 for f in wings}
        require(len(by_wz) == len(wings) == 3, 'Expected three distinct WZ edges')
        records.append(by_wz)
    require(records[0].keys() == records[1].keys(), 'The pole stars must agree on WZ')
    return records


def vertex(tri, flag, i):
    cell, _, corners = flag
    return tri.tetrahedron(cell).vertex(corners[i]).index()


def edge(tri, flag, a, b):
    cell, _, corners = flag
    return tri.tetrahedron(cell).edge(corners[a], corners[b]).index()


def reflect_quadrilateral(tri, records):
    """The two rows correspond to O,x and the two columns to W+,W-."""
    charts = []
    for row, wings in enumerate(records):
        cut = []
        for col, (cell, opposite, names) in enumerate(wings):
            tet = tri.tetrahedron(cell)
            gluing = tet.adjacentGluing(opposite)
            base = (*names, opposite)
            adjacent = (tet.adjacentTetrahedron(opposite), tuple(gluing[i] for i in base))
            banks = {}
            for side, corners in ((tet, base), adjacent):
                # O,W+,Z and x,W-,Z have the indicated orientation on the disk.
                normal = (-1)**(row + col) * side.orientation() * R.Perm4(*corners).sign()
                banks[normal] = (side.index(), corners)
            require(set(banks) == {-1, 1}, 'Need both local normal directions')
            cut.append(banks)
        charts.append(cut)
    for wings in records:
        for cell, opposite, _ in wings:
            tri.tetrahedron(cell).unjoin(opposite)
    for left, right in charts:
        for normal in (-1, 1):
            i, a = left[normal]
            j, b = right[normal]
            perm = R.Perm4(*(b[a.index(k)] for k in range(4)))
            tri.tetrahedron(i).join(a[3], tri.tetrahedron(j), perm)
    require(tri.isClosed() and tri.isValid() and tri.isConnected() and tri.isOrientable(),
            'The direct reflection must yield a closed orientable connected manifold')
    for wings in records:
        require(len({edge(tri, f, 0, 1) for f in wings}) == 1,
                'Both actual pole-to-W edges must merge')
    require(len({vertex(tri, f, 1) for wings in records for f in wings}) == 1,
            'Both W vertices must merge')


def verify(n, m, recognise=False):
    base, table, roles, stations = sphere_books(n, m)
    O, x, _, _ = roles
    by_pole = spare_faces(table, roles)
    for a, b in product(stations[0], stations[1]):
        tri = R.Triangulation3(base)
        fold_bigon(tri, a[0] + b[0], O, x)
        banks = {}
        for wz in by_pole[0]:
            old_marks = [row[wz] for row in by_pole]
            ws = {vertex(tri, f, 1) for f in old_marks}
            require(len(ws) == 1, 'O and x must put each WZ on the same shore')
            banks[wz], = ws
        witnesses = [(p, q) for p, q in combinations(banks, 2) if banks[p] != banks[q]]
        require(len(witnesses) == 2, 'Exactly two of the three pairs straddle the cut')
        records = [[row[z] for z in witnesses[0]] for row in by_pole]
        faces = [tri.tetrahedron(f[0]).triangle(f[1]).index() for row in records for f in row]
        rim = [edge(tri, f, 0, 1) for row in records for f in row]
        intrinsic_disk(tri, faces, rim)
        before = tri.size()
        reflect_quadrilateral(tri, records)
        require(tri.size() == before, 'The second reflection uses no extra tetrahedra')
        qh, xh = (edge(tri, row[0], 0, 1) for row in records)
        table_after = FaceTable(tri, vertex_refs(tri))
        for s in stations[0] + stations[1]:
            if s is a or s is b:
                continue
            _, gate, wing, local = s
            qo, xo, wo, _ = local
            k = tri.tetrahedron(wing)
            require(k.edge(qo, wo).index() == qh, 'Unused OW must pool')
            _, actual_xw = station_panel(tri, table_after, tri.tetrahedron(gate), k, local)
            require(actual_xw == xh, 'Unused xW must pool')
        if recognise:
            simple = R.Triangulation3(tri)
            simple.simplify()
            require(simple.isSphere(), 'Recognise the first restored sphere')
            recognise = False
    print(f'{n} by {m}: all {n*m} choices restored both wings; two straddlers per choice')


if __name__ == '__main__':
    verify(1, 2, recognise=True)
    verify(2, 3)
    verify(4, 5)
