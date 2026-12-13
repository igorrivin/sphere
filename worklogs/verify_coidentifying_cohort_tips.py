"""Coidentify selected tips by a spherical book or by a transverse ideal book."""

from argparse import ArgumentParser

from verify_arbitrary_length_pole_routes import lift_banks, oriented
from verify_doubled_fan_pair_merger import from_cells
from verify_single_rail_path_writes import polygon_stock
from verify_two_choice_meridian_splice import R, at, chart, sum_disks, vertices


def between(tri, first, second):
    return [e for e in tri.edges() if set(vertices(e, 2)) == {first, second}]


def panel(tri, q, h, tip):
    entry, = chart(tri, dict(Q=q, H=h, B=tip), ["QHB"])
    return entry


def coidentified_donor(count):
    width = 2 * count
    cells = [(i, (i + 1) % 5, 5 + j, 5 + (j + 1) % width)
             for i in range(5) for j in range(width)]
    tri = from_cells(cells)
    for i, tet in enumerate(tri.tetrahedra()):
        tet.setDescription(str(i))

    def point(label):
        for tet in tri.tetrahedra():
            cell = cells[int(tet.description())]
            if label in cell:
                return tet.vertex(cell.index(label)).index()
        raise ValueError(label)

    for j in range(count):
        edge, = between(tri, point(3), point(5 + 2 * j))
        assert tri.collapseEdge(edge)
    assert tri.size() == 6 * count and tri.isSphere()
    q, h, tip = map(point, (0, 1, 5))
    remaining = {int(te.description()): te for te in tri.tetrahedra()}
    selected = [remaining[2 * j].triangle(3) for j in range(count)]
    assert all(set(vertices(f, 3)) == {q, h, tip} for f in selected)
    for opposite in (q, h):
        assert len({f.edge(vertices(f, 3).index(opposite)).index()
                    for f in selected}) == count
    return tri, [((q, h, tip), f.index()) for f in selected]


def check_sphere(count):
    tri = polygon_stock(2 * count + 1)
    q, h = (0, 0), (0, 2)
    chosen = [(2 * i, 3) for i in range(count)]
    other = [(2 * i + 1, 3) for i in range(count)] + [(2 * count, 3)]
    panels = [panel(tri, q, h, tip) for tip in chosen]
    donor, donor_panels = coidentified_donor(count)
    sum_disks(tri, donor, panels, list(reversed(donor_panels)))
    assert tri.isSphere()
    merged = {at(tri, f) for f in chosen}
    untouched = {at(tri, f) for f in other}
    assert len(merged) == 1 and len(untouched) == len(other)
    assert merged.isdisjoint(untouched)
    assert len(between(tri, at(tri, q), at(tri, h))) == count
    return tri.size()


def weld_transversely(tri, donor, panels, donor_panels):
    def banks(space, entries):
        return lift_banks(space, [oriented(space.triangle(f), roles) for roles, f in entries])

    first, second = banks(tri, panels), banks(donor, donor_panels)
    off = tri.size()
    tri.insertTriangulation(donor)
    for flags, shift in ((first, 0), (second, off)):
        for (tet, cs), _ in flags:
            tri.tetrahedron(tet + shift).unjoin(cs[3])
    for old, new in zip(first, second, strict=True):
        for (i, cs), (j, ds) in zip(old, reversed(new), strict=True):
            perm = R.Perm4(*(ds[cs.index(k)] for k in range(4)))
            tri.tetrahedron(i).join(cs[3], tri.tetrahedron(off + j), perm)


def check_transverse(width, groups, recognise):
    tri = polygon_stock(width)
    q, h = (0, 0), (0, 2)
    seen, expected_genus = [], 0
    for group in groups:
        count = len(group)
        donor = polygon_stock(2 * count)
        panels = [panel(tri, q, h, (i, 3)) for i in group]
        donor_panels = [panel(donor, (0, 2), (2 * j, 3), (0, 0)) for j in range(count)]
        weld_transversely(tri, donor, panels, donor_panels)
        seen.append(group)
        expected_genus += count - 1
        expected = seen + [[i] for i in range(width) if all(i not in g for g in seen)]
        classes = [{at(tri, (i, 3)) for i in g} for g in expected]
        assert all(len(g) == 1 for g in classes)
        assert len(set.union(*classes)) == len(classes)
        assert tri.isValid() and tri.isConnected() and tri.isOrientable()
        assert [v.index() for v in tri.vertices() if v.isIdeal()] == [at(tri, q)]
        assert tri.vertex(at(tri, q)).buildLink().eulerChar() == 2 - 2 * expected_genus
        assert len(between(tri, at(tri, q), at(tri, h))) == 1
        for i in range(width):
            # The old numerical circle's edges are the local sides 1--3
            # of the original tetrahedra, including loops after identification.
            tet = tri.tetrahedron(i)
            assert set(vertices(tet.edge(1, 3), 2)) == {
                at(tri, (i, 3)), at(tri, ((i + 1) % width, 3))
            }
        if recognise:
            assert tri.recogniseHandlebody() == expected_genus
    return tri.size(), expected_genus


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--max-tips", type=int, default=7)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    for size in range(2, args.max_tips + 1):
        print(f"{size} coidentified tips, spherical output size {check_sphere(size)}")
    for selection in [[[0, 2]], [[0, 2, 4]], [[0, 2], [1, 3]], [[0, 2, 4], [1, 3, 5]]]:
        size, genus = check_transverse(7, selection, args.recognise)
        print(f"transverse groups {selection}, {size} tetrahedra, link genus {genus}")
