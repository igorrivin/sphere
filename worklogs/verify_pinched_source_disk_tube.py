"""Drill the core of a parameterised solid torus and verify the restoring slope."""

from verify_adjacent_connector_cusp import fold_source_pages
from verify_independent_book_page_cuts import FaceTable, R
from verify_spent_paths_direct_crossed_lunes import cap_fan
from verify_transport_packet_on_rank_carrier import glue
from verify_unknotted_crossed_lune import material_loops


def source_tube():
    disk = []
    for a in range(1, 5):
        b = a % 4 + 1
        disk.extend(((0, a, b), (a, b, b+4), (a, a+4, b+4)))

    tube = R.Triangulation3()
    pending, refs = {}, {}
    g, u, v, q = 0, 10, 11, 40
    gate = {g, u, v}
    for half in (0, 1):
        for triangle in disk:
            vertices = sorted(triangle)
            for k in range(3):
                # The same staircase from the end slice to the midpoint slice
                # on both longitudinal halves. Only horizontal faces glue across halves.
                raw = tuple(vertices[:k+1] + [9+x for x in vertices[k:]])
                if half == 0 and gate.issubset(raw):
                    # Subdivide the common triangular face in both incident tetrahedra.
                    rows = [tuple(q if y == a else y for y in raw) for a in (g, u, v)]
                else:
                    rows = [raw]
                for row in rows:
                    i = tube.newTetrahedron().index()
                    for f, name in enumerate(row):
                        refs[name] = i, f
                        corners = frozenset(row[:f]+row[f+1:])
                        horizontal = q not in corners and len({z//9 for z in corners}) == 1
                        key = (None if horizontal else half, corners)
                        if key in pending:
                            glue(tube, (i, f, row), pending.pop(key))
                        else:
                            pending[key] = i, f, row
    assert tube.isSolidTorus() and tube.size() == 76
    assert tube.countBoundaryTriangles() == len(pending) == 16

    table = FaceTable(tube, refs)
    faces = []
    for names in ((q, g, u), (q, g, v), (u, v, q), (u, v, g)):
        (i, f, _), = table.lookup(names)
        faces.append((i, f))
    i, f = faces[-1]
    te = tube.tetrahedron(i)
    shores = [(i, f), (te.adjacentTetrahedron(f).index(), te.adjacentFacet(f))]
    roles = {name: 100+name for name in refs}
    roles.update({q: 0, g: 1, u: 4, v: 5})
    return tube, {roles[a]: site for a, site in refs.items()}, faces, shores, list(pending.values())


def check():
    original, refs, faces, shores, outer = source_tube()
    drilled = R.Triangulation3(original)
    fold_source_pages(drilled, refs, faces)
    assert drilled.size() == 92 and drilled.isValid() and drilled.isOrientable()
    assert sum(v.isIdeal() for v in drilled.vertices()) == 1
    assert drilled.countBoundaryComponents() == 2 and drilled.isTxI()

    known = {drilled.tetrahedron(i).vertex(j).index() for i, j in refs.values()}
    for vertex in drilled.vertices():
        if vertex.index() not in known:
            em = vertex.embedding(0)
            refs[200+vertex.index()] = em.simplex().index(), em.face()
    table = FaceTable(drilled, refs)
    g, u, v = 1, 4, 5
    assert drilled.tetrahedron(refs[g][0]).vertex(refs[g][1]).isIdeal()
    doubled = {drilled.tetrahedron(i).triangle(f).index() for i, f in shores}
    assert len(doubled) == 2
    polygon = next(path for path in material_loops(table, g, (u, v))
                   if {drilled.tetrahedron(i).triangle(f).index() for i, f, _ in path} == doubled)
    cap_fan(drilled, refs, g, (u, v), polygon, -1)
    assert drilled.size() == 96 and drilled.isSolidTorus()
    assert drilled.countBoundaryTriangles() == len(outer)

    offset = drilled.size()
    drilled.insertTriangulation(original)
    for i, f, _ in outer:
        tet = drilled.tetrahedron(i)
        assert tet.adjacentTetrahedron(f) is None
        tet.join(f, drilled.tetrahedron(offset+i), R.Perm4())
    assert drilled.isClosed() and drilled.isOrientable() and drilled.isValid()
    homology = drilled.homology()
    assert homology.rank() == 1 and homology.countInvariantFactors() == 0


if __name__ == "__main__":
    check()
    print("The pinched tube is T² × I. Filling the two shores gives a solid torus "
          "whose identity double with the original has first homology Z.")
