"""Close every exterior angular order of the three packets with cone vertices."""

from collections import Counter, defaultdict
from itertools import permutations, product

from connector_three_packet_replacement import ConnectorPacket, packet_indices
from verify_private_bridge_tree_fillings import (
    directions, physical_face, triangle_id, verify_private_disk,
)
from verify_recovered_station_edges import FaceTable, R, two_direction_book
from verify_spent_paths_direct_crossed_lunes import cap_fan
from verify_transport_packet_on_rank_carrier import glue


Q, G, U, V = 0, 1, 4, 5
POSITIONS = (2, 3, 9)  # source A, adjacent anchor D, remote target B
RIMS = ((Q, U), (G, U), (Q, V), (G, V))


def skin_model(stock, table, rotations, positions=POSITIONS):
    """An outside cone triangle per original port. Pair its sides along the outside arcs."""
    original = packet_indices(*positions)
    outside = {stock.tetrahedron(i).adjacentTetrahedron(3).index() for i in original}
    assert len(outside) == 4 * len(positions)
    tri = R.Triangulation3()
    cells = {i: tri.newTetrahedron() for i in sorted(set(original) | outside)}
    witnesses = {}
    for i in original:
        tet = stock.tetrahedron(i)
        for f in range(4):
            witnesses[table.names[tet.vertex(f).index()]] = cells[i].index(), f
            k = tet.adjacentTetrahedron(f).index()
            if i < k or k in outside:
                cells[i].join(f, cells[k], tet.adjacentGluing(f))

    sides = defaultdict(dict)
    for i in outside:
        tet = stock.tetrahedron(i)
        inside = tet.adjacentTetrahedron(3).index()
        site = positions.index(inside // 8)
        page = inside % 8
        row = [table.names[tet.vertex(f).index()] for f in range(3)] + [-1]
        for facet in range(3):
            edge = tuple(sorted(row[j] for j in range(3) if j != facet))
            sides[edge][site, page] = cells[i].index(), facet, row
    for edge, visits in sides.items():
        if edge in RIMS:
            rotation = rotations[RIMS.index(edge)]
            for site, successor in enumerate(rotation):
                left, = [visit for (s, face), visit in visits.items() if s == site and face < 2]
                right, = [visit for (s, face), visit in visits.items() if s == successor and face >= 2]
                glue(tri, left, right)
        else:
            for site in range(len(positions)):
                left, right = [visit for (s, _), visit in visits.items() if s == site]
                glue(tri, left, right)
    outside_cells = {cells[i].index() for i in outside}
    for i in outside_cells:
        apex = tri.tetrahedron(i).vertex(3)
        witnesses[-1 - apex.index()] = i, 3
    original_map = {i: tet.index() for i, tet in cells.items()}
    return tri, witnesses, original_map, outside_cells


def insert_table(template, tri, refs, mapping, outside, positions=POSITIONS):
    """Apply exactly the production list of face permutations, retaining the cone tets."""
    cells = [mapping[i] for i in packet_indices(*positions)]
    result = R.Triangulation3(tri)
    previous = FaceTable(tri, refs)
    saved = {}
    for i in outside:
        tet = tri.tetrahedron(i)
        for j in range(4):
            saved[previous.names[tet.vertex(j).index()]] = i, j
    for i in cells[::4]:
        saved[previous.names[tri.tetrahedron(i).vertex(3).index()]] = i, 3
    assert saved.keys() == refs.keys()

    banks = {}
    for i in cells:
        tet = result.tetrahedron(i)
        for f in range(4):
            other = tet.adjacentTetrahedron(f)
            if other is None:
                continue
            if other.index() in outside:
                banks[i, f] = other.index(), tet.adjacentGluing(f)
            tet.unjoin(f)
    assert len(banks) == len(template.exterior)
    cells.extend(result.newTetrahedron().index() for _ in range(template.extra))
    for i, f, j, perm in template.interior:
        result.tetrahedron(cells[i]).join(f, result.tetrahedron(cells[j]), perm)
    for i, f, k, h, transition in template.exterior:
        j, perm = banks[cells[k], h]
        result.tetrahedron(cells[i]).join(f, result.tetrahedron(j), perm * transition)
    named = {result.tetrahedron(i).vertex(j).index() for i, j in saved.values()}
    for vertex in result.vertices():
        if vertex.index() not in named:
            em = vertex.embedding(0)
            saved[100000 + vertex.index()] = em.simplex().index(), em.face()
    return result, saved, set(cells)


def certify(template, tri, refs, mapping, outside, a, b):
    assert tri.isValid() and tri.isOrientable() and tri.isSphere()
    result, saved, packet = insert_table(template, tri, refs, mapping, outside)
    assert result.isValid() and result.isOrientable() and result.isSolidTorus()
    assert len({tri.tetrahedron(i).orientation() * result.tetrahedron(i).orientation()
                for i in outside}) == 1
    ideal, = [vertex for vertex in result.vertices() if vertex.isIdeal()]
    assert ideal == result.tetrahedron(saved[G][0]).vertex(saved[G][1])
    assert all(result.tetrahedron(i).vertex(3).linkEulerChar() == 2 for i in outside)

    tab = FaceTable(result, saved)
    s, _, t = POSITIONS
    start = tri.size()
    c = tab.names[result.tetrahedron(start + 24).vertex(3).index()]
    sides = verify_private_disk(result, tab, c, a)
    head = [physical_face(result, tab, i, f) for i, f in
            ((mapping[8*t + 1], 3), (start + 1, 3), (mapping[8*s + 1], 0))]
    (vb, q1), (q2, a1), (a2, va) = [directions(tab, face, x, y) for face, (x, y) in
                                      zip(head, ((V, Q), (Q, a), (a, V)))]
    assert q1 == q2 and a1 == a2 and va == tab.edge_id(sides[0], G, V)
    assert b != a
    cuts = {triangle_id(result, f) for f in sides}
    cycle = []
    for em in result.edge(va).embeddings():
        tet = em.simplex()
        face = tet.triangle(em.vertices()[2])
        tip, = {tab.names[face.vertex(i).index()] for i in range(3)} - {G, V}
        cycle.append((tet.index(), face.index(), tip))
    left, right = [j for j, (_, face, _) in enumerate(cycle) if face in cuts]
    sectors = (cycle[left:right], cycle[right:] + cycle[:left])
    sector, = [arc for arc in sectors if any(role == a for _, _, role in arc)]
    assert len(sector) == 8 and all(i in packet for i, _, _ in sector)
    assert all(tip != Q for _, _, tip in sector)
    inner_faces = {f for _, f, _ in sector} - cuts
    assert inner_faces & {triangle_id(result, f) for f in head} == {triangle_id(result, head[-1])}
    meridian = [physical_face(result, tab, mapping[8*s + offset], 3) for offset in (3, 5)]
    assert len(inner_faces & {triangle_id(result, f) for f in meridian}) == 1
    assert all(tab.edge_id(meridian[0], G, x) == tab.edge_id(meridian[1], G, x) for x in (U, V))
    cap_fan(result, saved, G, (U, V), meridian, -7000)
    assert result.isSphere()
    return len({tri.tetrahedron(i).vertex(3).index() for i in outside})


def main():
    stock, refs, sites = two_direction_book(12)
    tab = FaceTable(stock, refs)
    template = ConnectorPacket()
    three_cycles = ((1, 2, 0), (2, 0, 1))
    same_ad = [p for p in permutations(range(3)) if p[0] == 1 or p[1] == 0]
    cases = Counter()
    for rotations in product(three_cycles, three_cycles, three_cycles, same_ad):
        tri, names, mapping, outside = skin_model(stock, tab, rotations)
        if any(tri.tetrahedron(names[x][0]).vertex(names[x][1]).linkEulerChar() != 2
               for x in (Q, G, U, V)):
            cases['nonplanar'] += 1
            continue
        caps = certify(template, tri, names, mapping, outside, sites[POSITIONS[0]], sites[POSITIONS[2]])
        cases[caps] += 1
    assert cases == Counter({'nonplanar': 20, 2: 2, 3: 2})
    print('24 angular orders: 20 nonplanar; 2 with two exterior balls and 2 with three.')
    print('All four sphere inputs give a solid torus, the local eight-sector and a restoring sphere filling.')


if __name__ == '__main__':
    main()
