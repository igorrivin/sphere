"""Transport a two-triangle-boundary packet with a 0-2 move and two face rewires."""

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_local_meridian_fan_edits import join


def side_data(tri, side):
    tet, facet, labels = side
    return tri.tetrahedron(tet), labels, facet


def glue(tri, first, second):
    join(side_data(tri, first), side_data(tri, second))


def mate(tri, side):
    tet, labels, facet = side_data(tri, side)
    gluing = tet.adjacentGluing(facet)
    other = tet.adjacentTetrahedron(facet)
    other_labels = [None] * 4
    for k in range(4):
        if k != facet:
            other_labels[gluing[k]] = labels[k]
    return other.index(), gluing[facet], tuple(other_labels)


def same_facet(first, second):
    return first[:2] == second[:2]


def insert_packet(tri, outer, labels):
    """Cone a two-triangle boundary sphere and return its tetrahedron numbers."""
    opposite = mate(tri, outer)
    tri.tetrahedron(outer[0]).unjoin(outer[1])
    numbers = []
    for side in (outer, opposite):
        tet = tri.newTetrahedron()
        numbers.append(tet.index())
        glue(tri, side, (tet.index(), 3, labels))
    a, b = numbers
    for k in range(3):
        glue(tri, (a, k, labels), (b, k, labels))
    return numbers


def edge_ids(tri, u, v):
    return [edge.index() for edge in tri.edges()
            if {edge.vertex(k).index() for k in range(2)} == {u, v}]


def check(width, x, y, depth):
    p, q, r = 0, 1, 2
    sites = tuple(range(3, 3 + width))
    cells = [(a, b, c, d) for a, b in rim_edges((p, q, r))
             for c, d in rim_edges(sites)]
    tri, poles, boundary = assemble_cells(cells)
    assert not boundary
    base_size = tri.size()
    table = FaceTable(tri, poles)
    (source_face,) = table.lookup((q, r, x))
    (target_face,) = table.lookup((q, r, y))
    i, f, _ = source_face
    source = i, f, cells[i]
    source_other = mate(tri, source)
    i, f, _ = target_face
    target = i, f, cells[i]
    target_other = mate(tri, target)
    original_gluings = [
        [(t.adjacentTetrahedron(k).index(), t.adjacentGluing(k)) for k in range(4)]
        for t in tri.tetrahedra()
    ]

    outer = source
    packet_labels = []
    for j in range(depth):
        new_tip = 100 + j
        labels = (q, r, x if j == 0 else new_tip - 1, new_tip)
        numbers = insert_packet(tri, outer, labels)
        poles[new_tip] = numbers[0], 3
        packet_labels.extend((labels, labels))
        outer = numbers[0], 2, labels

    assert tri.isSphere()
    old_size = tri.size()
    prewrite_count = tri.countVertices()
    # Original tetrahedron numbers and local facet numbers survive Regina's 0-2 move.
    selected_table = FaceTable(tri, poles)
    source_i, source_f, source_labels = source
    source_corners = {v: k for k, v in enumerate(source_labels) if k != source_f}
    start = source_i, source_f, source_corners
    (end,) = selected_table.lookup((q, r, y))
    assert tri.move02(*selected_table.site(start, q, r),
                      *selected_table.site(end, q, r))
    assert tri.size() == old_size + 2
    lune_at_source = mate(tri, source)
    far_packet_shore = mate(tri, source_other)
    assert lune_at_source[0] >= old_size
    assert base_size <= far_packet_shore[0] < old_size

    for tet, facet, _ in (source, source_other):
        tri.tetrahedron(tet).unjoin(facet)
    glue(tri, source, source_other)
    glue(tri, lune_at_source, far_packet_shore)

    assert tri.isValid() and tri.isClosed() and tri.isSphere()
    assert tri.countVertices() == prewrite_count + 1
    # Every gluing of an old tetrahedron is identical, except at the two target shores.
    target_shores = {target[:2], target_other[:2]}
    for i, row in enumerate(original_gluings):
        tet = tri.tetrahedron(i)
        for k, (j, perm) in enumerate(row):
            if (i, k) in target_shores:
                assert tet.adjacentTetrahedron(k).index() >= old_size
            else:
                assert tet.adjacentTetrahedron(k).index() == j
                assert tet.adjacentGluing(k) == perm

    true_ids = {name: tri.tetrahedron(i).vertex(k).index()
                for name, (i, k) in poles.items()}
    assert len(set(true_ids.values())) == len(true_ids)
    (private,) = set(range(tri.countVertices())) - set(true_ids.values())
    for i, labels in enumerate(packet_labels, start=base_size):
        tet = tri.tetrahedron(i)
        expected = [private if v == x else true_ids[v] for v in labels]
        assert [tet.vertex(k).index() for k in range(4)] == expected
    shell_corners = {true_ids[q], true_ids[r], true_ids[y], private}
    for i in (old_size, old_size + 1):
        tet = tri.tetrahedron(i)
        assert {tet.vertex(k).index() for k in range(4)} == shell_corners
    (receipt,) = edge_ids(tri, private, true_ids[y])
    assert tri.edge(receipt).degree() == 2
    assert edge_ids(tri, private, true_ids[100])
    assert not edge_ids(tri, true_ids[x], true_ids[100])

    site_ids = {true_ids[v] for v in sites}
    for a, b in ((p, q), (p, r), (q, r)):
        (index,) = edge_ids(tri, true_ids[a], true_ids[b])
        edge = tri.edge(index)
        word = [e.simplex().vertex(e.vertices()[2]).index() for e in edge.embeddings()]
        if a == p:
            assert len(word) == width and set(word) == site_ids
        else:
            assert site_ids <= set(word) and private in word


if __name__ == "__main__":
    examples = 0
    for width in (5, 7, 11):
        for x in range(3, width + 3):
            for y in range(3, width + 3):
                if x != y:
                    for depth in (1, 3):
                        check(width, x, y, depth)
                        examples += 1
    print(f"{examples} transfers preserve all original exterior facet pairings except at the target.")
