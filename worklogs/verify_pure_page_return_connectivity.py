"""Verify the packet rotation and marked rail intervals for pure GUV returns."""

from collections import Counter
from itertools import count, product

from verify_private_bridge_tree_fillings import physical_face, triangle_id, verify_private_disk
from verify_three_packet_topology_by_rotations import (
    G, POSITIONS, Q, U, V, ConnectorPacket, FaceTable, insert_table, packet_indices,
    skin_model, two_direction_book,
)
from verify_two_transfers_at_a_paired_source import install


def check_intervals(stock, refs, sites, packet):
    """Follow the six open edge-link intervals inside the relative packet."""
    a, d, b = POSITIONS
    original = packet_indices(a, d, b)
    # A port is named in the old chart, a pair (station, offset).
    exterior = {}
    for i in original:
        tet = stock.tetrahedron(i)
        exterior[i // 8, i % 8] = (tet.adjacentTetrahedron(3).index(), tet.adjacentGluing(3)[3])
    tri, table, _, _, start = install(stock, refs, sites, POSITIONS, packet, count(-1, -1))
    cells = set(original) | set(range(start, start + 64))
    def index(i, f):
        return tri.tetrahedron(i).triangle(f).index()
    internal = {index(8 * a + 3, 3): 'M', index(start + 59, 3): 'X', index(8 * d + 3, 3): 'Y'}
    assert len(internal) == 3 and index(start + 44, 2) == index(start + 59, 3)
    assert index(start + 45, 3) == index(8 * a + 3, 3)
    all_pure = {index(i, f) for i in cells for f in range(4)
                if tri.tetrahedron(i).adjacentTetrahedron(f).index() in cells
                and set(physical_face(tri, table, i, f)[2]) == {G, U, V}}
    assert all_pure == set(internal)

    def walk(site, arm):
        initial = 0 if arm == U else 1
        outer, facet = exterior[site, initial]
        tet = tri.tetrahedron(outer)
        entry = tet.adjacentGluing(facet)[facet]
        tet = tet.adjacentTetrahedron(facet)
        crossed, occupied = [], set()
        while tet.index() in cells:
            i = tet.index()
            assert i not in occupied
            occupied.add(i)
            ends = [k for k in range(4) if table.names[tet.vertex(k).index()] not in (G, arm)]
            assert len(ends) == 2 and entry in ends
            exit_face, = set(ends) - {entry}
            face = index(i, exit_face)
            next_index = tet.adjacentTetrahedron(exit_face).index()
            if face in internal:
                crossed.append((internal[face], i, next_index))
            entry = tet.adjacentGluing(exit_face)[exit_face]
            tet = tri.tetrahedron(next_index)
        assert (tet.index(), entry) == exterior[site, 3]
        return crossed, occupied

    expected = {(U, a): '', (U, d): 'Y', (U, b): 'MX',
                (V, a): '', (V, d): 'YXM', (V, b): ''}
    for arm in (U, V):
        visited = set()
        for site in (a, d, b):
            crossings, traversed = walk(site, arm)
            assert not visited & traversed
            visited |= traversed
            assert ''.join(letter for letter, _, _ in crossings) == expected[arm, site]
            if (arm, site) == (U, b):
                assert crossings[0][2] == start + 45  # M -> X begins on this bank of M.
            if (arm, site) == (V, d):
                assert crossings[-1][1] == 8 * a + 3  # X -> M reaches the other bank.
        assert visited == {i for i in cells if {G, arm} <=
                           {table.names[tri.tetrahedron(i).vertex(k).index()] for k in range(4)}}


def check_topology():
    stock, refs, sites = two_direction_book(12)
    table = FaceTable(stock, refs)
    packet = ConnectorPacket()
    check_intervals(stock, dict(refs), sites, packet)
    cycles = ((1, 2, 0), (2, 0, 1))
    counts = Counter()
    for rotations in product(cycles, (*cycles, (1, 0, 2)), cycles, cycles):
        tri, names, mapping, exterior = skin_model(stock, table, rotations)
        if any(tri.tetrahedron(names[x][0]).vertex(names[x][1]).linkEulerChar() != 2
               for x in (Q, G, U, V)):
            counts['nonplanar'] += 1
            continue
        assert tri.isValid() and tri.isOrientable() and tri.isSphere()
        out, saved, cells = insert_table(packet, tri, names, mapping, exterior)
        assert out.isValid() and out.isOrientable() and out.isSolidTorus()
        ideal, = [v for v in out.vertices() if v.isIdeal()]
        assert ideal == out.tetrahedron(saved[G][0]).vertex(saved[G][1])
        assert all(out.tetrahedron(i).vertex(3).linkEulerChar() == 2 for i in exterior)
        assert len({tri.tetrahedron(i).orientation() * out.tetrahedron(i).orientation()
                    for i in exterior}) == 1
        nballs = len({tri.tetrahedron(i).vertex(3).index() for i in exterior})
        counts[nballs] += 1
        start = tri.size()
        s = POSITIONS[0]
        a = sites[s]
        t = FaceTable(out, saved)
        c = t.names[out.tetrahedron(start + 24).vertex(3).index()]
        sides = verify_private_disk(out, t, c, a)
        sheets = {triangle_id(out, f) for f in sides}
        rail = t.edge_id(sides[0], G, V)
        mu = [physical_face(out, t, mapping[8 * s + i], 3) for i in (3, 5)]
        assert all(t.edge_id(f, G, V) == rail for f in mu)
        ring = []
        for em in out.edge(rail).embeddings():
            tet = em.simplex()
            face = tet.triangle(em.vertices()[2])
            tip, = {t.names[face.vertex(i).index()] for i in range(3)} - {G, V}
            ring.append((tet.index(), face.index(), tip))
        l, r = [j for j, (_, f, _) in enumerate(ring) if f in sheets]
        source, = [arc for arc in (ring[l:r], ring[r:] + ring[:l]) if any(x == a for _, _, x in arc)]
        assert len(source) == 8 and all(i in cells for i, _, _ in source)
        assert len(({f for _, f, _ in source} - sheets) & {triangle_id(out, f) for f in mu}) == 1
    assert counts == Counter({'nonplanar': 20, 2: 2, 3: 2})
    print('Six packet rail intervals; three internal pure pages and opposite banks at M.')
    print('Four spherical rotation models give solid tori and one private-disk crossing.')


if __name__ == '__main__':
    check_topology()
