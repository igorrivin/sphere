"""Write literal matched edges with six tetrahedra and inspect the unique cusp."""

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_transport_packet_on_rank_carrier import glue, insert_packet

Q, RAIL, BACK = 0, 1, 2


def setup(site_count):
    sites = tuple(range(3, site_count + 3))
    cells = [(a, b, x, y) for a, b in rim_edges((Q, RAIL, BACK))
             for x, y in rim_edges(sites)]
    tri, refs, boundary = assemble_cells(cells)
    assert not boundary
    return tri, refs, sites


def insert_pair(tri, refs, x, y, marker, *, q=Q, r=RAIL, source_face=None):
    shells = []
    for z, h in ((x, marker), (y, -marker)):
        table = FaceTable(tri, refs)
        if z == x and source_face is not None:
            face = source_face
        else:
            (face,) = table.lookup((q, r, z))
        i, f, _ = face
        tet = tri.tetrahedron(i)
        old = tuple(table.names[tet.vertex(k).index()] for k in range(4))
        a, b = insert_packet(tri, (i, f, old), (q, r, z, h))
        refs[h] = a, 3
        # The bridge always uses the common name H for the two old pillow tips.
        tags = (q, r, z, marker)
        shells.append(((a, 1, tags), (b, 1, tags)))

    # Use coherent orientations of the four qHz shores. Exactly one relative
    # shore assignment extends the orientation through both bridge tetrahedra.
    (a, _, _), _ = shells[0]
    (b, _, _), _ = shells[1]
    if tri.tetrahedron(a).orientation() == tri.tetrahedron(b).orientation():
        shells[1] = shells[1][::-1]
    for (i, facet, _), _ in shells:
        tri.tetrahedron(i).unjoin(facet)
    tags = (q, marker, x, y)
    bridge = [tri.newTetrahedron().index() for _ in range(2)]
    for j, shores in enumerate(shells):
        for i, side in zip(bridge, shores):
            glue(tri, (i, 3-j, tags), side)
    for facet in (0, 1):
        glue(tri, (bridge[0], facet, tags), (bridge[1], facet, tags))
    del refs[-marker]
    assert tri.isValid() and tri.isOrientable()


def edge_labels(table, edge):
    return frozenset(table.names[edge.vertex(i).index()] for i in (0, 1))


def cyclically_equal(first, second):
    if not first:
        return not second
    return any(second == word[i:] + word[:i] for word in (first, first[::-1])
               for i in range(len(word)))


def check(pairing, sites_count):
    tri, refs, sites = setup(sites_count)
    original_size = tri.size()
    site_mark = {}
    for j, (a, b) in enumerate(pairing):
        x, y = sites[a], sites[b]
        marker = sites[-1] + j + 1
        insert_pair(tri, refs, x, y, marker)
        site_mark[x] = site_mark[y] = marker
    g = len(pairing)
    assert tri.size() == original_size + 6*g
    assert tri.countBoundaryComponents() == 1
    q = tri.tetrahedron(refs[Q][0]).vertex(refs[Q][1])
    assert q.isIdeal() and q.linkEulerChar() == 2-2*g
    assert all(v == q or not v.isIdeal() for v in tri.vertices())
    assert tri.homology().rank() == g
    assert tri.recogniseHandlebody() == g

    table = FaceTable(tri, refs)
    (rail,) = [e for e in tri.edges() if edge_labels(table, e) == {Q, RAIL}]
    assert rail.degree() == len(sites) + 4*g
    directions = [table.names[e.simplex().vertex(e.vertices()[2]).index()]
                  for e in rail.embeddings()]
    encountered = [v for v in directions if v in set(site_mark.values())]
    assert cyclically_equal(encountered, [site_mark[x] for x in sites if x in site_mark])

    for a, b in pairing:
        x, y = sites[a], sites[b]
        marker = site_mark[x]
        # Even adjacent original sites get their own new edge with the bridge role.
        (bridge_edge,) = [e for e in tri.edges() if edge_labels(table, e) == {x, y}
                          and e.degree() == 2 and all(
                              table.names[h.simplex().vertex(h.vertices()[2]).index()]
                              in {Q, marker} for h in e.embeddings())]
        assert bridge_edge.degree() == 2
        faces = table.lookup((Q, RAIL, marker))
        assert len(faces) == 2
        assert {table.edge_id(f, Q, RAIL) for f in faces} == {rail.index()}
        assert len({table.edge_id(f, Q, marker) for f in faces}) == 1
        assert len({table.edge_id(f, RAIL, marker) for f in faces}) == 2
        for mouth in (x, y):
            belt_faces = table.lookup((Q, marker, mouth))
            assert len(belt_faces) == 2
            for a, b in ((Q, marker), (Q, mouth), (marker, mouth)):
                assert len({table.edge_id(f, a, b) for f in belt_faces}) == 1
            # In the link circle of qH the two triangle germs qHx bound the
            # single r occurrence belonging to this hat. The qHy germs are outside.
            qh = tri.edge(table.edge_id(belt_faces[0], Q, marker))
            halo = [table.names[h.simplex().vertex(h.vertices()[2]).index()]
                    for h in qh.embeddings()]
            assert cyclically_equal(halo, [x, RAIL, x, y, RAIL, y])


def pairings(sites):
    if not sites:
        yield ()
        return
    a, rest = sites[0], sites[1:]
    for j, b in enumerate(rest):
        for suffix in pairings(rest[:j] + rest[j+1:]):
            yield ((a, b), *suffix)


if __name__ == "__main__":
    count = 0
    for used in (2, 4, 6, 8):
        for pairing in pairings(tuple(range(used))):
            check(pairing, max(5, used + 1))
            count += 1
    check(tuple((j, j+8) for j in range(8)), 17)
    print(f"{count+1} recognised handlebodies with exact matched edges and two-edge cusp generators.")
