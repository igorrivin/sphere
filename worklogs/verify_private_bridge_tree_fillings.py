"""Return through the tree of private G-v-c triangles, using no previous cap centre."""

from collections import defaultdict, deque
from itertools import count, permutations

from verify_adjacent_connector_cusp import before_fill
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_recovered_station_edges import FaceTable, edges_between, two_direction_book
from verify_spent_paths_direct_crossed_lunes import cap_fan


def physical_face(tri, table, cell, opposite):
    tet = tri.tetrahedron(cell)
    return cell, opposite, {table.names[tet.vertex(k).index()]: k for k in range(4) if k != opposite}


def triangle_id(tri, face):
    return tri.tetrahedron(face[0]).triangle(face[1]).index()


def directions(table, face, x, y):
    return tuple(table.edge_id(face, 1, z) for z in (x, y))


def bridge_graph(tri, table, centres):
    """Suppress each degree-two Gc direction and keep its two physical triangular faces."""
    vertices = {e.index() for e in edges_between(tri, table, 1, 5)}
    graph = {v: [] for v in vertices}
    edges = 0
    for c in centres:
        by_direction = defaultdict(list)
        for face in table.lookup((1, 5, c)):
            v, private = directions(table, face, 5, c)
            by_direction[private].append((v, face))
        for sides in by_direction.values():
            (v, a), (w, b) = sides
            graph[v].append((w, c, a, b))
            graph[w].append((v, c, b, a))
            edges += 1
    assert edges == len(vertices) - 1
    root = next(iter(vertices))
    seen, queue = {root}, deque([root])
    while queue:
        for w, *_ in graph[queue.popleft()]:
            if w not in seen:
                seen.add(w)
                queue.append(w)
    assert seen == vertices
    return graph


def return_path(graph, start, end):
    previous, queue = {start: None}, deque([start])
    while queue and end not in previous:
        here = queue.popleft()
        for other, c, first, second in graph[here]:
            if other not in previous:
                previous[other] = here, c, first, second
                queue.append(other)
    path, here = [], end
    while here != start:
        here, c, first, second = previous[here]
        path.append((c, first, second))
    return path[::-1]


def verify_private_disk(tri, table, c, a):
    sides = table.lookup((1, 5, c))
    foot = table.lookup((a, 5, c))
    assert len(sides) == len(foot) == 2
    rim = {table.edge_id(f, 5, c) for f in sides}
    assert len(rim) == 2 and {table.edge_id(f, 5, c) for f in foot} == rim
    for pole, group in ((1, sides), (a, foot)):
        for tip in (5, c):
            assert len({table.edge_id(f, pole, tip) for f in group}) == 1
    return sides


def verify_source_sector(tri, table, private_sides, polygon, a, position, start, older):
    pivot = table.edge_id(private_sides[0], 1, 5)
    cuts = {triangle_id(tri, f) for f in private_sides}
    around = []
    for em in tri.edge(pivot).embeddings():
        tet = em.simplex()
        face = tet.triangle(em.vertices()[2])
        name, = {table.names[face.vertex(i).index()] for i in range(3)} - {1, 5}
        around.append((tet.index(), face.index(), name))
    left, right = [j for j, (_, f, _) in enumerate(around) if f in cuts]
    sectors = (around[left:right], around[right:] + around[:left])
    source, = [sector for sector in sectors if any(x == a for _, _, x in sector)]
    assert len(source) == 8
    allowed = {8 * position + 1, 8 * position + 3} | {start + i for i in (44, 45, 46, 47, 57, 59, 61, 62)}
    assert all(i in allowed and x != 0 and x not in older for i, _, x in source)
    source_faces = {f for _, f, _ in source}
    longitude = {triangle_id(tri, f) for f in polygon} - cuts
    assert len((source_faces - cuts) & longitude) == 1
    # The two banks of the original source uvG face form the ambient-restoring meridian.
    meridian = {tri.tetrahedron(8 * position + offset).triangle(3).index() for offset in (3, 5)}
    assert len((source_faces - cuts) & meridian) == 1


def build(matching, recognise=True, prepare=before_fill):
    n = len(matching)
    assert sorted(matching) == list(range(n))
    tri, refs, sites = two_direction_book(3 * n)
    fresh, private, peeled, contacts, lengths = count(-1, -1), [], set(), set(), []
    for i, j in enumerate(matching):
        ac, bc = 2 * i, 2 * n + j
        a, d, b = sites[ac], sites[ac + 1], sites[bc]
        peeled.add(a)
        start = tri.size()
        tri, _ = prepare(tri, refs, sites, a, b, d, peeled, fresh)
        table = FaceTable(tri, refs)
        c = table.names[tri.tetrahedron(start + 24).vertex(3).index()]
        private_sides = verify_private_disk(tri, table, c, a)
        graph = bridge_graph(tri, table, private)
        head = [physical_face(tri, table, cell, face) for cell, face in
                ((8 * bc + 1, 3), (start + 1, 3), (8 * ac + 1, 0))]
        (vb, q1), (q2, a1), (a2, va) = [directions(table, f, x, y) for f, (x, y) in
                                          zip(head, ((5, 0), (0, a), (a, 5)))]
        assert q1 == q2 and a1 == a2 and va == table.edge_id(private_sides[0], 1, 5)
        tips, polygon = [5, 0, a], list(head)
        for old_c, first, second in return_path(graph, va, vb):
            tips.extend((5, old_c))
            polygon.extend((first, second))
        assert len({table.edge_id(f, 1, x) for f, x in zip(polygon, tips)}) == len(tips)
        verify_source_sector(tri, table, private_sides, polygon, a, ac, start, set(private))
        if recognise:
            assert tri.isSolidTorus()
        cap_fan(tri, refs, 1, tips, polygon, next(fresh))
        assert tri.isValid() and tri.isClosed() and tri.homology().isTrivial()
        if recognise:
            assert tri.isSphere()
        private.append(c)
        out = FaceTable(tri, refs)
        bridge_graph(tri, out, private)
        contacts.update((frozenset((a, b)), frozenset((a, d))))
        actual = []
        for e in tri.edges():
            pair = frozenset(out.names[e.vertex(j).index()] for j in (0, 1))
            if pair <= set(sites):
                assert e.degree() == 2
                actual.append(pair)
        assert len(actual) == len(contacts) and set(actual) == contacts
        rim, = rings(tri, refs, 0, 4)
        assert cyclic_equal([x for x in rim if x in sites], [x for x in sites if x not in peeled])
        lengths.append(len(tips))
    assert tri.size() == 88 * n + 2 * sum(lengths)
    return tri, lengths


if __name__ == '__main__':
    for matching in [*permutations(range(3)), (0, 4, 2, 1, 3)]:
        tri, lengths = build(matching)
        print(f'{matching} gives a sphere in {tri.size()} tetrahedra with rooted caps {lengths}', flush=True)
