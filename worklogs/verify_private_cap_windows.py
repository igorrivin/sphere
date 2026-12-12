"""Check the relative cone split, shared old path, and two simultaneous cap mergers."""

from itertools import pairwise

from verify_independent_book_page_cuts import assemble_cells


def split_cap(depth, donor):
    def old(name):
        return donor, name

    path = [old(("cut", i)) for i in range(depth + 1)]
    anchor, threshold = path[0], path[-1]
    apices = ("left apex", "right apex")
    poles = ("left pole", "right pole")
    starts = ("left start", "right start")
    ends = ("left end", "right end")
    windows = []
    cells = []
    base = []
    cap_vertices = []
    for i in range(2):
        u, p, start, end = apices[i], poles[i], starts[i], ends[i]
        shore = [(old(("outer rail", i)), v, w) for v, w in pairwise(path)]
        base.extend(shore)
        cells.extend((u, *face) for face in shore)
        cells.extend(((u, p, anchor, start), (u, p, threshold, end)))
        windows.extend(((u, p, start), (u, p, end)))
        cap_vertices.append({u, p, start, end, old(("outer rail", i)), *path})

    bends = (apices[0], poles[0], poles[1], apices[1])
    cells.extend((u, v, x, y) for u, v in pairwise(bends) for x, y in pairwise(path))
    strip = [(starts[0], poles[0], anchor), (*poles, anchor), (poles[1], starts[1], anchor)]
    cells.extend(("guard", *face) for face in strip)
    new_strip = [("guard", p, q) for p, q in pairwise((starts[0], *poles, starts[1]))]
    interface = [*windows, *new_strip]
    for i, cap in enumerate(cap_vertices):
        intersection = {v for face in new_strip for v in face} & cap
        assert intersection == {poles[i], starts[i]}

    # The opaque cone witnesses every old base triangle on the untouched side.
    cells.extend((old("opaque"), *face) for face in base)
    tri, witness, boundary = assemble_cells(cells)
    assert tri.isBall() and tri.size() == 2 * len(base) + 3 * depth + 7
    for v in path:
        t, k = witness[v]
        actual = tri.tetrahedron(t).vertex(k).index()
        for tet, cell in enumerate(cells):
            if v in cell:
                assert tri.tetrahedron(tet).vertex(cell.index(v)).index() == actual
    assert all(frozenset(face) in boundary for face in interface)
    return cells, boundary, interface, base


def main():
    trials = 0
    for left_depth, right_depth in ((1, 2), (3, 7), (8, 2), (12, 11)):
        first, boundary_a, window, base_a = split_cap(left_depth, "A")
        second, boundary_b, window_b, base_b = split_cap(right_depth, "B")
        assert window_b == window
        expected = {frozenset(face) for face in window}
        assert boundary_a & boundary_b == expected
        merged, witnesses, boundary = assemble_cells([*first, *second])
        assert merged.isBall()
        assert boundary == (boundary_a | boundary_b) - expected
        for side in ("A", "B"):
            depth = left_depth if side == "A" else right_depth
            ids = set()
            for i in range(depth + 1):
                tet, at = witnesses[(side, ("cut", i))]
                ids.add(merged.tetrahedron(tet).vertex(at).index())
            assert len(ids) == depth + 1
        capped = [*first, *second, *(("closing apex", *face) for face in boundary)]
        closed, _, empty = assemble_cells(capped)
        assert not empty and closed.isSphere()
        trials += 1
    print(f"{trials} unequal-depth double-window mergers: intact old base vertices, balls and closed spheres")


if __name__ == "__main__":
    main()
