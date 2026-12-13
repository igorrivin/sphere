"""Check the two forbidden pages and the six-face disks on the restricted pure returns."""

from collections import defaultdict
from itertools import count

from verify_private_bridge_tree_fillings import cap_fan, physical_face, triangle_id
from verify_pure_page_return_connectivity import (
    G, U, V, ConnectorPacket, FaceTable, install, two_direction_book,
)
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_two_transfers_at_a_paired_source import cut_link, path


def angular_intervals(tri, rail, first, last):
    circle = [em.simplex().triangle(em.vertices()[2]).index() for em in tri.edge(rail).embeddings()]
    i = circle.index(first)
    circle = circle[i:] + circle[:i]
    j = circle.index(last)
    return set(circle[1:j]), set(circle[j + 1:])


def check_disks(tri, table, records):
    boundary_vertices = set()
    all_rails = []
    for a, c, h, panels in records:
        upper = [physical_face(tri, table, *p) for p in panels]
        middle = table.lookup((G, V, c))
        lower = table.lookup((a, V, c))
        assert len(middle) == len(lower) == 2
        assert len({table.edge_id(f, V, h) for f in upper}) == 1
        assert len({table.edge_id(f, G, h) for f in upper}) == 2
        rails = {table.edge_id(f, G, V) for f in upper}
        assert len(rails) == 2 and rails == {table.edge_id(f, G, V) for f in middle}
        all_rails.append(rails)
        spokes = {table.edge_id(f, V, c) for f in middle}
        assert len(spokes) == 2 and spokes == {table.edge_id(f, V, c) for f in lower}
        assert len({table.edge_id(f, G, c) for f in middle}) == 1
        assert all(len({table.edge_id(f, a, z) for f in lower}) == 1 for z in (V, c))
        assert not {a, c, h} & boundary_vertices
        boundary_vertices.update((a, c, h))
    if len(all_rails) > 1:
        assert len(set.intersection(*all_rails)) == 1
        assert len(set.union(*all_rails)) == len(all_rails) + 1


def check(permutation, inspect_final=None):
    n = len(permutation)
    tri, refs, sites = two_direction_book(3 * n)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    forbidden, records = [], []
    lengths, matched = [], []
    for i, j in enumerate(permutation):
        pos, dest = 2 * i, 2 * n + j
        a, d, b = [sites[k] for k in (pos, pos + 1, dest)]
        tri, t, c, _, _ = install(tri, refs, sites, (pos, pos + 1, dest), packet, fresh)
        source = [physical_face(tri, t, 8 * pos + off, 3) for off in (3, 5)]
        major = t.edge_id(source[0], G, V)
        assert major == t.edge_id(source[1], G, V)
        blocked = {tri.tetrahedron(k).triangle(f).index() for k, f in forbidden}
        graph = defaultdict(list)
        for face in t.lookup((G, U, V)):
            v, u = [t.edge_id(face, G, name) for name in (V, U)]
            if v != major and triangle_id(tri, face) not in blocked:
                graph[v].append((u, face))
                graph[u].append((v, face))
        p0, p1 = [t.edge_id(f, G, U) for f in source]
        _, suffix = path(graph, p1, p0)
        circle = source + suffix
        length = len(circle)
        lengths.append(length)
        first, h = tri.size(), next(fresh)
        cap_fan(tri, refs, G, (U, V) * (length // 2), circle, h)
        t = FaceTable(tri, refs)
        panel_sites = [(first + bank * length, 1) for bank in range(2)]
        records.append((a, c, h, panel_sites))

        forbidden.extend(((8 * (pos + 1) + 3, 3), (8 * pos + 5, 3)))
        forbidden_here = {tri.tetrahedron(k).triangle(f).index() for k, f in forbidden[-2:]}
        pure = {triangle_id(tri, f) for f in t.lookup((G, U, V))}
        local = t.edge_id(physical_face(tri, t, 8 * pos + 5, 3), G, V)
        for site in panel_sites:
            face = physical_face(tri, t, *site)
            rail = t.edge_id(face, G, V)
            other, = [f for f in t.lookup((G, V, c)) if t.edge_id(f, G, V) == rail]
            sides = angular_intervals(tri, rail, triangle_id(tri, face), triangle_id(tri, other))
            if rail == local:
                assert forbidden_here in [arc & pure for arc in sides]
            else:
                assert min(len(arc) for arc in sides) == 1
        cuts = {triangle_id(tri, f) for f in t.lookup((a, V, c))}
        _, sides = cut_link(tri, t, refs[a], cuts, (d, b))
        assert sides[d] != sides[b]
        check_disks(tri, t, records)
        matched.append((a, d, b))
        sources = {x for x, _, _ in matched}
        endpoints = {x for _, d, b in matched for x in (d, b)}
        prescribed = {frozenset((a, x)) for a, d, b in matched for x in (d, b)}
        actual = set()
        for edge in tri.edges():
            names = {t.names[edge.vertex(j).index()] for j in (0, 1)}
            if names & sources and names & endpoints:
                actual.add(frozenset(names))
        assert actual == prescribed
        assert any(cyclic_equal([x for x in ring if x in endpoints], sorted(endpoints))
                   for ring in rings(tri, refs, 0, U))
    assert tri.isValid() and tri.isClosed()
    assert tri.size() == 88*n + 2*sum(lengths)
    if inspect_final is not None:
        inspect_final(tri, t, records, permutation)
    tri.simplify()
    assert tri.isSphere()
    print(f'{permutation}: {len(records)} persistent six-face disks; filling lengths {lengths}')


if __name__ == '__main__':
    check((3, 0, 2, 1))
    check((1, 4, 6, 2, 0, 3, 5))
