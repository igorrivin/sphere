"""Read the original station edges after two interleaved common-direction writes."""

from itertools import count

from verify_common_direction_crossed_writes import FaceTable, shared_write
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_folding_an_embedded_bigon import fold_bigon
from verify_independent_book_page_cuts import R
from verify_transport_packet_on_rank_carrier import glue


def two_direction_book(width):
    """Cone the sectors between alternate triangulations of one square page."""
    tri = R.Triangulation3()
    pages = (((0, 1, 4), (0, 1, 5)), ((4, 5, 0), (4, 5, 1)))
    refs, unpaired = {}, {}
    for j in range(2 * width):
        site = 10000 + j
        for page in (j, (j + 1) % (2 * width)):
            for chart in pages[page % 2]:
                row = (*chart, site)
                tet = tri.newTetrahedron().index()
                for face, name in enumerate(row):
                    refs[name] = tet, face
                    names = frozenset(row[:face] + row[face + 1:])
                    key = (page, names) if face == 3 else names
                    occurrence = tet, face, row
                    if key in unpaired:
                        glue(tri, unpaired.pop(key), occurrence)
                    else:
                        unpaired[key] = occurrence
    assert not unpaired and tri.isSphere() and tri.size() == 8 * width
    return tri, refs, [10000 + 2 * j for j in range(width)]


def fold_and_track(tri, refs, q, u, a, c, names):
    table = FaceTable(tri, refs)
    old_corners = {
        (tet.index(), corner): table.names[tet.vertex(corner).index()]
        for tet in tri.tetrahedra() for corner in range(4)
    }
    vertices = {name: index for index, name in table.names.items()}
    faces = [tri.tetrahedron(i).triangle(f).index() for tip in (u, a)
             for i, f, _ in table.lookup((q, c, tip))]
    assert len(set(faces)) == len(faces) == 4
    fold_bigon(tri, faces, vertices[q], vertices[u])
    vertices = {tri.tetrahedron(i).vertex(j).index(): name for name, (i, j) in refs.items()}
    assert len(vertices) == len(refs)
    for vertex in tri.vertices():
        if vertex.index() not in vertices:
            name = next(names)
            corner = vertex.embedding(0)
            refs[name] = corner.simplex().index(), corner.face()
            vertices[vertex.index()] = name
    children = {name: set() for name in old_corners.values()}
    for (i, j), old in old_corners.items():
        children[old].add(vertices[tri.tetrahedron(i).vertex(j).index()])
    assert {name for name, parts in children.items() if len(parts) != 1} == {a, c}
    other_a, = children[a] - {a}
    other_c, = children[c] - {c}
    return other_a, other_c


def edges_between(tri, table, a, b):
    return [edge for edge in tri.edges()
            if {table.names[edge.vertex(j).index()] for j in (0, 1)} == {a, b}]


def insert_between(tri, refs, p, q, x, y):
    table = FaceTable(tri, refs)
    candidates = [(left, right) for left in table.lookup((p, q, x))
                  for right in table.lookup((p, q, y))
                  if table.edge_id(left, p, q) == table.edge_id(right, p, q)]
    assert candidates
    left, right = candidates[0]
    assert tri.move02(*table.site(left, p, q), *table.site(right, p, q))


def weld(tri, refs, p, q, x, y):
    assert not edges_between(tri, FaceTable(tri, refs), x, y)
    before = tri.size()
    insert_between(tri, refs, p, q, x, y)
    edge, = edges_between(tri, FaceTable(tri, refs), x, y)
    assert edge.degree() == 2 and tri.hasCollapseEdge(edge)
    assert tri.collapseEdge(edge)
    del refs[y]
    assert tri.size() == before and tri.isValid()


def recovered_write(tri, refs, q, g, u, helper, a, b, c, names, *, gate_faces=None):
    before = tri.size()
    tri = shared_write(tri, refs, u, a, b, c, q=q, g=g, gate_faces=gate_faces)
    separate_a, separate_c = fold_and_track(tri, refs, q, u, a, c, names)
    if helper != u:
        for tip in (c, separate_c):
            insert_between(tri, refs, q, g, tip, helper)
    weld(tri, refs, g, helper, c, separate_c)
    weld(tri, refs, g, c, a, separate_a)
    assert tri.size() == before + (22 if u == helper else 26)
    assert tri.isSphere()
    return tri


def check(width, ops, numeric_rims):
    tri, refs, sites = two_direction_book(width)
    expected = set()
    names = count(-100, -1)
    for step, (q, g, u, helper, first, second) in enumerate(ops, 1):
        a, b = sites[first], sites[second]
        tri = recovered_write(tri, refs, q, g, u, helper, a, b, -step, names)
        table = FaceTable(tri, refs)
        expected.add(frozenset((a, b)))
        station_edges = []
        for edge in tri.edges():
            tips = frozenset(table.names[edge.vertex(i).index()] for i in (0, 1))
            if tips <= set(sites):
                assert edge.degree() == 2
                station_edges.append(tips)
        assert len(station_edges) == len(expected) and set(station_edges) == expected
        for pole, helper_direction in numeric_rims:
            rim, = rings(tri, refs, pole, helper_direction)
            assert cyclic_equal([name for name in rim if name in sites], sites)
        for s in set(sites) - set().union(*expected):
            assert len(table.lookup((q, g, s))) == 1
    return tri.size()


if __name__ == "__main__":
    # The chords (1, 5) and (2, 6) have interleaved ends on the same rim.
    for width in (7, 8, 12):
        for q, g in ((0, 1), (1, 0)):
            for u, v in ((4, 5), (5, 4)):
                writes = [(q, g, u, u, 1, 5), (q, g, u, v, 2, 6)]
                size = check(width, writes, [(q, u), (q, v)])
                print(f"{width} stations, q={q}, u={u}: two degree-two receipts, {size} tetrahedra")
    third = check(12, [(0, 1, 4, 4, 0, 6), (0, 1, 4, 5, 1, 7),
                       (4, 5, 0, 0, 2, 8)], [(0, 4)])
    print(f"Three pairwise interleaved chords in {third} tetrahedra.")
