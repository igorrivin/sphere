"""Refill the registered tunnel, cut the two certified disks, and cap the ball."""
from collections import defaultdict

from verify_interleaved_comparisons_with_boundary_collapses import current_cells
from verify_meridians_after_a_moved_comparison_drill import checked_chart
from verify_short_disks_after_interleaved_comparisons import disk_coordinates
from verify_two_pool_coned_cut_handlebody import R


def fill_tube(t, annulus):
    """Cap both rims and cone this marked boundary annulus, preserving old chambers."""
    surface = R.Triangulation2()
    cells = current_cells(t)
    attachments = []
    edges = defaultdict(list)
    for name, opposite in annulus:
        cell = cells[name]
        assert cell.triangle(opposite).isBoundary()
        corners = [j for j in range(4) if j != opposite]
        face = surface.newTriangle()
        attachments.append((cell.index(), corners + [opposite]))
        for j in range(3):
            a, b = [corners[k] for k in range(3) if k != j]
            edge = R.Edge3.edgeNumber[a][b]
            perm = cell.edgeMapping(edge)
            ends = [corners.index(perm[k]) for k in range(2)]
            edges[cell.edge(edge).index()].append((face, j, ends))
    for sides in edges.values():
        if len(sides) == 1:
            continue
        (left, j, a), (right, k, b) = sides
        perm = [k if v == j else b[a.index(v)] for v in range(3)]
        left.join(j, right, R.Perm3(*perm))
    assert surface.isValid() and surface.isConnected() and surface.isOrientable()
    assert surface.eulerChar() == 0 and surface.countBoundaryComponents() == 2
    assert surface.makeIdeal()
    assert surface.isClosed() and surface.eulerChar() == 2

    cones = [t.newTetrahedron() for _ in surface.triangles()]
    for i, cone in enumerate(cones):
        cone.setDescription(f"tube-fill-{i}")
        face = surface.triangle(i)
        for j in range(3):
            other = face.adjacentTriangle(j).index()
            perm = face.adjacentGluing(j)
            if (i, j) < (other, perm[j]):
                cone.join(j, cones[other], R.Perm4(perm[0], perm[1], perm[2], 3))
    for cone, (index, perm) in zip(cones, attachments):
        cone.join(3, t.tetrahedron(index), R.Perm4(*perm))
    return len(cones)


def verify():
    t, potentials, annulus = checked_chart()
    rows = disk_coordinates(t, potentials, 2)
    weights = [sum(row) for row in rows]
    assert weights == [203, 28]
    original_size = t.size()
    original_signature = t.isoSig_EdgeDegrees()
    added = fill_tube(t, annulus)
    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    assert t.boundaryComponent(0).eulerChar() == -2 and t.homology().rank() == 2
    exterior = R.Triangulation3(t, False, False)
    for i in reversed(range(original_size, exterior.size())):
        exterior.removeTetrahedronAt(i)
    assert exterior.isoSig_EdgeDegrees() == original_signature

    coordinates = [sum(v) for v in zip(*rows)] + [0] * (7 * added)
    disks = R.NormalSurface(t, R.NormalCoords.Standard, coordinates)
    ball = disks.cutAlong()
    assert ball.isValid() and ball.isBall()
    cut_size = ball.size()
    assert ball.makeIdeal()
    assert ball.isClosed() and ball.isValid() and ball.isSphere()
    print(f"Drilled exterior {original_size}; tube fill {added}; disk weights {weights}; "
          f"cut ball {cut_size}; closed 3-sphere {ball.size()} tetrahedra.", flush=True)


if __name__ == "__main__":
    verify()
