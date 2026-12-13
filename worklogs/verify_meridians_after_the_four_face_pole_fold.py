"""Reconstruct both old meridians independently from the final local folded chart."""
from verify_interleaved_comparisons_with_boundary_collapses import current_cells
from verify_meridians_after_a_moved_comparison_drill import checked_weights, extend_over_pinch
from verify_short_disks_after_interleaved_comparisons import (
    disk_coordinates, initial_colours, normal_disks,
)
from verify_sphere_after_refilling_an_ordered_comparison_tunnel import fill_tube
from verify_two_pool_coned_cut_handlebody import R, build


def certify(t, annulus, order=(2, 4, 1, 3), recognise=False):
    """Check the final chart; fill/cut a copy, leaving the caller's exterior intact."""
    t = R.Triangulation3(t, False, False)
    initial, _, records = build(order, compression_data=True)
    for te in initial.tetrahedra():
        te.setDescription(str(te.index()))
    old = initial_colours(initial, records)
    potentials = {te.description(): old[te.description()] for te in t.tetrahedra()
                  if te.description() in old}
    extend_over_pinch(t, potentials)
    checked_weights(t, potentials)
    genus = len(order) // 2
    weights = normal_disks(t, potentials, genus, False)
    cells = current_cells(t)
    for name, opposite in annulus:
        assert cells[name].triangle(opposite).isBoundary()
        assert len({potentials[name][j] for j in range(4) if j != opposite}) == 1
    n = t.size()
    rows = disk_coordinates(t, potentials, genus)
    filled = fill_tube(t, annulus)
    levels = [sum(v) for v in zip(*rows)] + [0] * (7 * filled)
    ball = R.NormalSurface(t, R.NormalCoords.Standard, levels).cutAlong()
    assert ball.isValid() and ball.isConnected() and ball.isOrientable()
    assert ball.countBoundaryComponents() == 1 and ball.boundaryComponent(0).eulerChar() == 2
    if recognise:
        assert ball.isBall()
    cut = ball.size()
    assert ball.makeIdeal() and ball.isValid() and ball.isClosed()
    if recognise:
        assert ball.isSphere()
    return n, weights, len(annulus), cut, ball.size()


if __name__ == "__main__":
    from argparse import ArgumentParser
    from verify_local_y_finger_and_bigon import checked_local_chart

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    tri, annulus = checked_local_chart()
    n, weights, faces, cut, sphere = certify(tri, annulus, recognise=args.recognise)
    print(f"Exterior {n}, normal disk pieces {weights}, tube faces {faces}, "
          f"cut ball {cut}, capped sphere {sphere}")
