"""Write a fresh finger edge, cross two donors, and recover every outgoing fan from one guard."""

from itertools import pairwise

from verify_renewable_outer_pole_disk import mate
from verify_staggered_two_lane_book import NamedBall, R, join
from verify_two_ended_socket_curtain import face


def guard_donor(n, f, b):
    cells = [(pole, "a", i, j) for pole in ("X", "Y") for i, j in pairwise(range(n + 1))]
    ball = NamedBall(cells)
    ball.layer(("X", "a", 0, n), [("X", "a", 0), ("X", "a", n)])
    ball.cap_boundary_star("a", "cap")
    tri = ball.tri
    old_cells = list(ball.cells)
    for i in range(len(old_cells)):
        tri.tetrahedron(i).setDescription(str(i))
    ref, _, names = face(ball, ("X", "a", f))
    carrier = tri.tetrahedron(ref).edge(names.index("X"), names.index("a"))
    assert not carrier.isBoundary()
    args = []
    for station in (f, b):
        i, j, _ = face(ball, ("X", "a", station))
        triangle = tri.tetrahedron(i).triangle(j)
        assert not triangle.isBoundary()
        args.extend((triangle, next(s for s in range(3) if triangle.edge(s) == carrier)))
    old_size = tri.size()
    assert tri.move02(*args) and tri.isBall()
    assert tri.size() == old_size + 2
    vertex = {z: tri.tetrahedron(i).vertex(p).index()
              for i, names in enumerate(old_cells) for p, z in enumerate(names)}
    tet = tri.tetrahedron(old_size)
    names = tuple(next(z for z, v in vertex.items() if v == tet.vertex(p).index())
                  for p in range(4))
    new_edge = tet.edge(names.index(f), names.index(b))
    assert not new_edge.isBoundary() and new_edge.degree() == 2
    assert not tet.vertex(names.index("a")).isBoundary()
    slit = (old_size, names.index("a"), names)
    return tri, (slit, mate(tri, slit)), old_cells


def source_cells(tri, old):
    for tet in tri.tetrahedra():
        label = tet.description()
        if label and ":" in label:
            donor, index = map(int, label.split(":"))
            yield donor, tet, old[index]


def inspect_fans(tri, old, n, f, b):
    all_cells = list(source_cells(tri, old))
    guards = {tet.vertex(names.index("a")).index() for _, tet, names in all_cells if "a" in names}
    assert len(guards) == 1 and not tri.vertex(guards.pop()).isBoundary()
    fans = {}
    for donor, tet, names in all_cells:
        if names[0] != "X" or names[1] != "a" or not isinstance(names[2], int):
            continue
        s, t = names[2:]
        if t != s + 1:
            continue
        x = tet.vertex(0).index()
        edges, intervals = fans.setdefault(x, (set(), set()))
        edges.add(tet.edge(0, 1).index())
        intervals.add((donor, s))
    assert len(fans) == 2
    assert all(len(edges) == 1 for edges, _ in fans.values())
    expected = [{(int(f <= j < b) ^ bank, j) for j in range(n)} for bank in (0, 1)]
    assert all(intervals in expected for _, intervals in fans.values())


def exercise(n, f, b):
    original, refs, old = guard_donor(n, f, b)
    tri = R.Triangulation3(original)
    size = tri.size()
    tri.insertTriangulation(original)
    for donor in range(2):
        for i in range(len(old)):
            tri.tetrahedron(donor * size + i).setDescription(f"{donor}:{i}")
    i, j, _ = refs[0]
    for offset in (0, size):
        tri.tetrahedron(offset + i).unjoin(j)
    for left, right in ((refs[0], refs[1]), (refs[1], refs[0])):
        i, j, roles = left
        s, t, names = right
        join((tri.tetrahedron(i), roles, j), (tri.tetrahedron(size + s), names, t))
    assert tri.isValid() and tri.isBall()
    i, _, names = refs[0]
    edge = tri.tetrahedron(i).edge(names.index(f), names.index(b))
    assert edge.degree() == 4
    for axis in range(2):
        new = R.Triangulation3(tri)
        assert new.move44(new.edge(edge.index()), axis)
        guards = {tet.vertex(names.index("a")).index() for _, tet, names in source_cells(new, old)
                  if "a" in names}
        assert len(guards) == 2
        bridges = [e for e in new.edges() if {e.vertex(k).index() for k in (0, 1)} == guards]
        if bridges:
            assert len(bridges) == 1 and bridges[0].degree() == 4
            assert new.collapseEdge(bridges[0])
            assert new.isValid() and new.isBall() and new.size() == 2 * len(old)
            inspect_fans(new, old, n, f, b)
            return
    raise AssertionError("the guard diagonal was missing")


if __name__ == "__main__":
    cases = [(n, f, b) for n in range(3, 12) for f in (0, 1) for b in range(f + 1, n)]
    for n, f, b in cases:
        exercise(n, f, b)
    print(f"{len(cases)} two-donor refreshes return balls and both exact mixed fans at one guard.")
