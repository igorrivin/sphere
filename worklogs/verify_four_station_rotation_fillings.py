"""Check four-station rotation models and the parity of slopes preserving both outside arcs."""

from collections import Counter, defaultdict
from itertools import permutations, product

from connector_four_station_replacement import G, Q, U, V, POSITIONS, FourStationPacket
from verify_private_bridge_tree_fillings import triangle_id
from verify_recovered_station_edges import FaceTable, two_direction_book
from verify_short_caps_on_the_connector_cusp import link_graph
from verify_three_packet_topology_by_rotations import insert_table, skin_model


def four_cycle(tail):
    order = (0, *tail)
    successor = [None] * 4
    for a, b in zip(order, order[1:] + order[:1]):
        successor[a] = b
    return tuple(successor)


def cut_direction(tri, direction, protected_sectors):
    """Classify incident triangle germs by the two sides of the protected sectors."""
    neighbours = defaultdict(set)
    for em in tri.edge(direction).embeddings():
        tet = em.simplex()
        a, b = [tet.triangle(em.vertices()[j]).index() for j in (2, 3)]
        neighbours[a]
        neighbours[b]
        if tet.index() not in protected_sectors:
            neighbours[a].add(b)
            neighbours[b].add(a)
    bank = {}
    for face in neighbours:
        if face in bank:
            continue
        todo = [face]
        bank[face] = face
        while todo:
            x = todo.pop()
            for y in neighbours[x]:
                if y not in bank:
                    bank[y] = face
                    todo.append(y)
    assert len(set(bank.values())) == 2
    return bank


def check_parity(stock, old, names, mapping, cusp, refs, packet_cells):
    target = POSITIONS[2]
    table = FaceTable(old, names)
    protected, rails = set(), set()
    for offset in (1, 3):
        original = stock.tetrahedron(8 * target + offset)
        i = mapping[original.adjacentTetrahedron(3).index()]
        protected.add(i)
        tet = old.tetrahedron(i)
        material = [table.names[tet.vertex(j).index()] for j in range(4)]
        rails.add(cusp.tetrahedron(i).edge(material.index(G), material.index(V)).index())
    main, = rails
    bank = cut_direction(cusp, main, protected)
    ambient, _ = link_graph(cusp, FaceTable(cusp, refs), G)
    graph = defaultdict(list)
    for x, neighbours in ambient.items():
        for y, parity, face in neighbours:
            f = triangle_id(cusp, face)
            if any(em.simplex().index() in packet_cells for em in cusp.triangle(f).embeddings()):
                a = x, bank[f] if x == main else -1
                b = y, bank[f] if y == main else -1
                graph[a].append((b, parity))
    # A potential on every component proves that the total parity is zero on every walk that closes.
    potential = {}
    for start in graph:
        if start in potential:
            continue
        todo = [start]
        potential[start] = 0
        while todo:
            x = todo.pop()
            for y, parity in graph[x]:
                value = potential[x] ^ parity
                if y in potential:
                    assert potential[y] == value
                else:
                    todo.append(y)
                    potential[y] = value


def main():
    stock, refs, _ = two_direction_book(10)
    tab = FaceTable(stock, refs)
    packets = {aux: FourStationPacket(aux) for aux in (U, V)}
    full = tuple(four_cycle(p) for p in permutations((1, 2, 3)))
    split = ((1, 3, 2, 0), (3, 0, 2, 1))
    counts = Counter()
    for rotations in product(full, full + split, full, full):
        old, names, mapping, exterior = skin_model(stock, tab, rotations, POSITIONS)
        if any(old.tetrahedron(names[x][0]).vertex(names[x][1]).linkEulerChar() != 2
               for x in (Q, G, U, V)):
            continue
        assert old.isValid() and old.isOrientable() and old.isSphere()
        same = rotations[1] in full
        for aux, packet in packets.items():
            cusp, saved, cells = insert_table(packet, old, names, mapping, exterior, POSITIONS)
            assert cusp.isValid() and cusp.isOrientable()
            if not same and aux == U:
                assert sorted(v.linkEulerChar() for v in cusp.vertices() if v.isIdeal()) == [-2, 0]
            else:
                assert cusp.isSolidTorus()
                if not same:
                    check_parity(stock, old, names, mapping, cusp, saved, cells)
            counts[aux, same] += 1
    assert counts == {(aux, same): 6 for aux in packets for same in (True, False)}
    print('12 spherical exterior models. Both four-station replacements checked in all 12.')
    print('Relative parity is zero on every local closed walk in all six split-Gu models of the v replacement.')


if __name__ == '__main__':
    main()
