"""Recognize the pair sphere and check the ordered readout before surgery."""

from itertools import permutations

if not __debug__:
    raise RuntimeError("Run this verifier with assertions enabled. Its packet constructors use them for Regina moves.")

from connector_four_station_replacement import FourStationPacket, G, Q, U, V
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_private_bridge_tree_fillings import cap_fan, physical_face
from verify_recovered_station_edges import FaceTable, R, two_direction_book
from verify_shared_class_carrier import tetra_roles


def vertex_refs(tri):
    return {v.index(): (v.embedding(0).simplex().index(), v.embedding(0).face())
            for v in tri.vertices()}


def ledger_book():
    tri, refs, sites = two_direction_book(11)
    ports = []
    for first, second in ((6, 7), (9, 10)):
        table = FaceTable(tri, refs)
        flags = [table.lookup((Q, V, sites[j]))[0] for j in (first, second)]
        ports.append(tri.size())
        assert tri.move02(*(item for f in flags for item in table.site(f, Q, V)))
    assert tri.size() == 92 and ports == [88, 90]
    return tri, tetra_roles(tri, refs), ports


def edge(tri, a, b):
    return [e for e in tri.edges() if {e.vertex(j).index() for j in (0, 1)} == {a, b}]


def port_order(tri, q, v, ports, signal):
    """Read two tetrahedral sectors and one radial face on the oriented qv link."""
    current = ports[0]
    visited, hits = set(), []
    while current not in visited:
        visited.add(current)
        tet = tri.tetrahedron(current)
        vertices = [tet.vertex(i).index() for i in range(4)]
        a, b = vertices.index(q), vertices.index(v)
        c, d = sorted(set(range(4)) - {a, b})
        if R.Perm4(a, b, c, d).sign() != tet.orientation():
            c, d = d, c
        if current in ports:
            hits.append(('in', 'out')[ports.index(current)])
        if vertices[d] == signal:
            hits.append('signal')
        current = tet.adjacentTetrahedron(c).index()
    assert current == ports[0]
    return hits


def build_pair():
    book, roles, ports = ledger_book()
    width = book.size()
    double = R.Triangulation3(book)
    double.insertTriangulation(book)
    packet = FourStationPacket(U)
    cells = [offset + 8*j + h for offset, j in ((0, 2), (0, 3), (width, 2), (0, 1))
             for h in range(4)]
    pair = packet.replace_cells(double, cells)
    refs = vertex_refs(pair)
    table = FaceTable(pair, refs)
    seam = [physical_face(pair, table, 16 + j, 3) for j in (3, 5)]
    names = {z: pair.tetrahedron(21).vertex(roles[21].index(z)).index() for z in (G, U, V)}
    for z in (U, V):
        assert table.edge_id(seam[0], names[G], names[z]) == table.edge_id(seam[1], names[G], names[z])
    cap_fan(pair, refs, names[G], (names[U], names[V]), seam, -1)
    assert pair.size() == 274 and pair.isClosed()
    recognition = R.Triangulation3(pair)
    recognition.simplify()
    assert recognition.isSphere()

    def name(offset, material):
        i = next(j for j in range(8) if material in roles[j])
        return pair.tetrahedron(offset + i).vertex(roles[i].index(material)).index()

    rows = []
    port_vertices = []
    orientations = []
    table = FaceTable(pair, vertex_refs(pair))
    for side, offset in enumerate((0, width)):
        q, v, g, u = [name(offset, z) for z in (Q, V, G, U)]
        # The signal is R of the source or B of the target.
        number = 1 if side == 0 else 2
        signal = pair.tetrahedron(offset + 8 * number).vertex(3).index()
        flag, = table.lookup((q, v, signal))
        main = table.edge_id(flag, q, v)
        seam_tets = [pair.tetrahedron(offset + p) for p in ports]
        vertices = [[t.vertex(k).index() for k in range(4)] for t in seam_tets]
        assert all(len(set(vv)) == 4 and {g, u}.isdisjoint(vv) for vv in vertices)
        assert set(vertices[0]) & set(vertices[1]) == {q, v}
        assert all(t.edge(vv.index(q), vv.index(v)).index() == main
                   for t, vv in zip(seam_tets, vertices))
        orientations.append(port_order(pair, q, v, [offset+p for p in ports], signal))
        port_vertices.append(set(vertices[0]) | set(vertices[1]))
        rows.append(dict(q=q, v=v, g=g, u=u, signal=signal, ports=tuple(offset+p for p in ports)))
    assert orientations[0] == orientations[1] and set(orientations[0]) == {'in', 'out', 'signal'}
    assert port_vertices[0].isdisjoint(port_vertices[1])
    assert all(rows[0][k] == rows[1][k] for k in ('g', 'u'))
    assert all(rows[0][k] != rows[1][k] for k in ('q', 'v'))
    centre = pair.tetrahedron(16).vertex(3).index()
    receipt_vertices = {centre, *(row['signal'] for row in rows)}
    assert len(receipt_vertices) == 3
    assert receipt_vertices.isdisjoint(port_vertices[0] | port_vertices[1])
    for row in rows:
        assert edge(pair, row['g'], row['q']) and edge(pair, row['g'], row['v'])
        receipt, = edge(pair, centre, row['signal'])
        assert receipt.degree() == 2
    return pair, rows, centre


def splice(pair, rows, order):
    n = len(order)
    signals = [(i, 0) for i in range(n)] + [(order.index(j), 1) for j in range(n)]
    links = {}
    for (i, s), (j, t) in zip(signals, signals[1:]):
        left, right = rows[s]['ports'][1], rows[t]['ports'][0]
        a, b = pair.tetrahedron(left), pair.tetrahedron(right)
        av = [a.vertex(k).index() for k in range(4)]
        bv = [b.vertex(k).index() for k in range(4)]
        map_to = {av.index(rows[s][k]): bv.index(rows[t][k]) for k in ('q', 'v')}
        spare = sorted(set(range(4)) - map_to.keys())
        targets = sorted(set(range(4)) - set(map_to.values()))
        for choice in (targets, targets[::-1]):
            perm = R.Perm4(*[map_to[k] if k in map_to else choice[spare.index(k)] for k in range(4)])
            if perm.sign() == -a.orientation()*b.orientation():
                break
        links[i, left] = j, right, perm
        links[j, right] = i, left, perm.inverse()

    tri = R.Triangulation3()
    cells = {(i, a.index()): tri.newTetrahedron().index() for i in range(n)
             for a in pair.tetrahedra() if (i, a.index()) not in links}
    for (i, k), index in cells.items():
        tet = pair.tetrahedron(k)
        for f in range(4):
            j, other, p = i, tet.adjacentTetrahedron(f), tet.adjacentGluing(f)
            if (j, other.index()) in links:
                j, port, crossing = links[j, other.index()]
                port_tet = pair.tetrahedron(port)
                opposite = crossing[p[f]]
                p = port_tet.adjacentGluing(opposite)*crossing*p
                other = port_tet.adjacentTetrahedron(opposite)
            target = cells[j, other.index()]
            if (index, f) < (target, p[f]):
                tri.tetrahedron(index).join(f, tri.tetrahedron(target), p)

    def carried(i, v):
        emb = next(em for em in pair.vertex(v).embeddings() if (i, em.simplex().index()) in cells)
        return tri.tetrahedron(cells[i, emb.simplex().index()]).vertex(emb.face()).index()

    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected()
    assert tri.size() == 270*n + 2
    ledger = [carried(i, rows[s]['signal']) for i, s in signals]
    q, v = [carried(0, rows[0][k]) for k in ('q', 'v')]
    assert all(carried(i, rows[s]['q']) == q and carried(i, rows[s]['v']) == v for i, s in signals)
    assert len(set(ledger)) == len(ledger)
    signals_on_edge = set(ledger)
    matching_axes = [ring for ring in rings(tri, vertex_refs(tri), q, v)
                     if cyclic_equal([z for z in ring if z in signals_on_edge], ledger)]
    assert len(matching_axes) == 1
    return tri, carried, ledger


def verify():
    pair, rows, centre = build_pair()
    print('Individual pair is a 274-tetrahedron sphere with four embedded seam tetrahedra.')
    for order in [(0,), (1, 0), *permutations(range(3)), (2, 0, 3, 1)]:
        tri, carried, ledger = splice(pair, rows, order)
        n = len(order)
        for i, j in enumerate(order):
            for end in (ledger[i], ledger[n+j]):
                receipt, = edge(tri, carried(i, centre), end)
                assert receipt.degree() == 2
        simple = R.Triangulation3(tri)
        simple.simplify()
        group = simple.homology()
        assert group.isFree(n)
        print(f'{order}: {tri.size()} tetrahedra, {n} paired receipts, free homology rank {n}')


if __name__ == '__main__':
    verify()
