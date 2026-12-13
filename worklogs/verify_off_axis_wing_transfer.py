"""Check that an off-axis rejoining operation transfers a whole set of virgin stations."""

from verify_filtered_lookup_run_repairs import seed
from verify_independent_book_page_cuts import FaceTable, R
from verify_off_axis_pair_writes import fill, write
from verify_spent_paths_direct_crossed_lunes import crossed
from verify_unknotted_crossed_lune import material_loops


def partition(tri, refs, axis, stations):
    groups = {}
    table = FaceTable(tri, refs)
    for s in stations:
        (face,) = table.lookup((*axis, s))
        edge = table.edge_id(face, *axis)
        groups.setdefault(edge, set()).add(s)
    return {frozenset(group) for group in groups.values()}


def check(size, i, j):
    sphere, refs, sites = seed(size)
    q, g, w, x = range(4)
    u, a, v, b = sites[i - 1], sites[i], sites[i + 1], sites[j]
    live = set(sites) - {u, a, v, b}
    sphere, length, _ = write(sphere, refs, (u, v), a, b, -1, recognise=True)
    assert length == 2 and sphere.isSphere()
    wings = partition(sphere, refs, (w, g), live)
    assert len(wings) == 2
    rejoined = crossed(sphere, refs, w, g, u, v)
    assert rejoined.isTxI()
    successes = 0
    for first in material_loops(FaceTable(rejoined, refs), g, (u, v)):
        one = R.Triangulation3(rejoined)
        local = dict(refs)
        fill(one, local, g, (u, v), first, -2)
        if (
            not one.isValid()
            or one.countVertices() != len(local)
            or not one.isSolidTorus()
        ):
            continue
        for second in material_loops(FaceTable(one, local), w, (a, b, x)):
            result = R.Triangulation3(one)
            fill(result, local, w, (a, b, x), second, None)
            if not result.isValid() or not result.isSphere():
                continue
            assert partition(result, local, (q, g), live) == {frozenset(live)}
            assert partition(result, local, (w, g), live) == {frozenset(live)}
            assert partition(result, local, (q, x), live) == {frozenset(live)}
            assert partition(result, local, (w, x), live) == wings
            successes += 1
    assert successes
    print(
        f"{size} stations, wings {sorted(map(len, wings))}, {successes} sphere fillings"
    )


if __name__ == "__main__":
    for dimensions in ((12, 2, 8), (20, 3, 14), (29, 4, 25)):
        check(*dimensions)
