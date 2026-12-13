"""Check the filled crossed lune and its meridian in a parameterized core tube."""

from verify_independent_book_page_cuts import FaceTable, R
from verify_off_axis_pair_writes import fill, old_return
from verify_spent_paths_direct_crossed_lunes import cap_fan, crossed
from verify_transport_packet_on_rank_carrier import glue
from verify_unknotted_crossed_lune import material_loops


def core_tube():
    """Triangulate a disk of two square rings times a two-edge circle."""
    disk = []
    for i in range(1, 5):
        j = i % 4 + 1
        disk.extend([(0, i, j), (i, j, j+4), (i, i+4, j+4)])
    tube = R.Triangulation3()
    pending, refs = {}, {}
    for half in (0, 1):
        for triangle in disk:
            vertices = sorted(triangle)
            for k in range(3):
                # Fixed vertex order on the disk. The second longitudinal prism
                # runs from the upper end of the first back to its lower end.
                row = tuple([half*9 + v for v in vertices[:k+1]]
                            + [(1-half)*9 + v for v in vertices[k:]])
                i = tube.newTetrahedron().index()
                for f in range(4):
                    refs[row[f]] = i, f
                    face = frozenset(row[:f] + row[f+1:])
                    horizontal = len({v//9 for v in face}) == 1
                    key = (None if horizontal else half, face)
                    if key in pending:
                        glue(tube, (i, f, row), pending.pop(key))
                    else:
                        pending[key] = i, f, row
    assert tube.isValid() and tube.isOrientable() and tube.isSolidTorus()
    assert tube.size() == 72 and tube.countBoundaryTriangles() == len(pending) == 16
    return tube, refs, tuple(pending.values())


def check_crossed_tube():
    original, refs, outer = core_tube()
    q, g, a, b = 0, 9, 10, 2
    old = FaceTable(original, refs)
    (first,), (second,) = old.lookup((q, g, a)), old.lookup((q, g, b))
    assert old.edge_id(first, q, g) != old.edge_id(second, q, g)
    tri = crossed(original, refs, q, g, a, b)
    bridge_tet = tri.size() - 1
    assert sum(v.isIdeal() for v in tri.vertices()) == 2

    # This rim in the old q-link bounds the four-triangle star of the
    # first core half. Its only cut is the gate radius terminating at a.
    tips = list(range(10, 14))
    (rim,) = material_loops(FaceTable(tri, refs), q, tips)
    cap_fan(tri, refs, q, tips, rim, -1)
    assert tri.isValid() and sum(v.isIdeal() for v in tri.vertices()) == 1

    # Close the new transverse bridge by the pre-existing parallel edge.
    # The q-cap omitted g, so its link and the gate slope there have survived.
    bridge = tri.tetrahedron(bridge_tet).triangle(0).index()
    tips, sides = old_return(FaceTable(tri, refs), g, q, a, b, bridge)
    assert tips == [a, b] and len(sides) == 2
    fill(tri, refs, g, tips, sides, -2)
    assert tri.isValid() and tri.isOrientable() and not tri.isIdeal()
    assert tri.countBoundaryComponents() == 1 and tri.isSolidTorus()
    assert tri.countBoundaryTriangles() == len(outer)
    size = tri.size()

    # Use exactly the old local coordinates on each untouched outer facet.
    tri.insertTriangulation(original)
    for i, f, _ in outer:
        assert tri.tetrahedron(i).adjacentTetrahedron(f) is None
        tri.tetrahedron(i).join(f, tri.tetrahedron(size+i), R.Perm4())
    assert tri.isValid() and tri.isOrientable() and tri.isClosed()
    homology = tri.homology()
    assert homology.rank() == 1 and homology.countInvariantFactors() == 0
    return size


def check_single_transverse_filling():
    original, refs, outer = core_tube()
    q, g, a, b = 0, 9, 10, 2
    tube = crossed(original, refs, q, g, a, b)
    bridge = tube.tetrahedron(tube.size() - 1).triangle(0).index()
    tips, sides = old_return(FaceTable(tube, refs), g, q, a, b, bridge)
    assert tips == [a, b] and len(sides) == 2
    fill(tube, refs, g, tips, sides, -1)
    assert tube.size() == 78 and tube.isValid() and tube.isOrientable()
    assert sum(vertex.isIdeal() for vertex in tube.vertices()) == 1
    assert tube.countBoundaryComponents() == 2
    assert all(tube.tetrahedron(i).adjacentTetrahedron(f) is None for i, f, _ in outer)
    assert tube.isTxI()
    return tube.size()


if __name__ == "__main__":
    print(f"The filled {check_crossed_tube()}-tetrahedron tube is a solid torus. "
          "The identity double with the old tube has first homology Z.")
    print(f"One transverse filling gives a {check_single_transverse_filling()}-tetrahedron torus product.")
