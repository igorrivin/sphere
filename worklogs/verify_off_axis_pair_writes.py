"""A two-lune station writer with both fillings away from its working edge."""

from collections import defaultdict, deque

from verify_filtered_lookup_run_repairs import cyclic_equal, rings, seed
from verify_independent_book_page_cuts import FaceTable
from verify_opposite_triangle_slope import triangle_cap
from verify_spent_paths_direct_crossed_lunes import cap_fan, crossed
from verify_unknotted_crossed_lune import material_loops


def old_return(table, apex, excluded, a, b, new_face):
    """Shortest old link path between the actual ends of the new bridge."""
    graph = defaultdict(list)
    bridge = None
    for names, faces in table.faces.items():
        if apex not in names or excluded in names:
            continue
        x, y = sorted(names - {apex})
        for face in faces:
            number = table.tri.tetrahedron(face[0]).triangle(face[1]).index()
            if number == new_face:
                bridge = face
                continue
            p, r = (table.edge_id(face, apex, role) for role in (x, y))
            graph[p].append((r, y, face))
            graph[r].append((p, x, face))
    assert bridge is not None
    start, end = (table.edge_id(bridge, apex, role) for role in (a, b))
    queue, previous = deque([start]), {start: None}
    while queue and end not in previous:
        last = queue.popleft()
        for successor, name, face in graph[last]:
            if successor not in previous:
                previous[successor] = last, name, face
                queue.append(successor)
    steps, tips = [], []
    node = end
    while node != start:
        node, name, face = previous[node]
        steps.append(face)
        tips.append(name)
    return [a, *reversed(tips)], [*reversed(steps), bridge]


def fill(tri, refs, apex, tips, sides, fresh):
    if len(tips) == 3:
        triangle_cap(tri, refs, apex, tips, [sides[1], sides[2], sides[0]])
        return 2
    cap_fan(tri, refs, apex, tips, sides, fresh)
    return 2 * len(tips)


def write(tri, refs, guards, a, b, fresh, recognise=False):
    q, g = 0, 1
    u, v = guards
    table = FaceTable(tri, refs)
    (left,), (right,) = (table.lookup((q, g, s)) for s in guards)
    assert tri.move02(*table.site(left, q, g), *table.site(right, q, g))
    assert sorted(map(len, rings(tri, refs, q, g)))[0] == 3
    marked = crossed(tri, refs, q, g, a, b)
    if recognise:
        assert marked.isTxI()
    bridge_tet = marked.size() - 1
    local = u, a, v
    (meridian,) = material_loops(FaceTable(marked, refs), q, local)
    fill(marked, refs, q, local, meridian, None)
    if recognise:
        assert marked.isSolidTorus()
    # The crossed tetrahedron has q in corner 0. Its Gab facet survives.
    bridge = marked.tetrahedron(bridge_tet).triangle(0).index()
    tips, sides = old_return(FaceTable(marked, refs), g, q, a, b, bridge)
    path_length = len(tips) - 1
    fill_cost = fill(marked, refs, g, tips, sides, fresh)
    return marked, path_length, 6 + fill_cost


def run(permutation, order=None, recognise=True):
    n = len(permutation)
    tri, refs, sites = seed(4 * n + 2)
    q, g, w, x = range(4)
    sources = sites[1 : 3 * n : 3]
    targets = sites[3 * n + 1 : -1]
    receipt = set()
    lengths = []
    for j in (range(n) if order is None else order):
        a, b = sources[j], targets[permutation[j]]
        before = tri.size()
        tri, h, cost = write(tri, refs, (a - 1, a + 1), a, b, -1 - j, recognise)
        lengths.append(h)
        receipt.add((a, b))
        table = FaceTable(tri, refs)
        assert tri.size() == before + cost and tri.isClosed() and tri.isValid()
        if recognise:
            assert tri.isSphere()
        assert len(rings(tri, refs, q, g)) == 1
        for axis in ((q, x), (w, x)):
            (rim,) = rings(tri, refs, *axis)
            assert cyclic_equal(rim, list(sites))
        observed = set()
        for edge in tri.edges():
            left, right = sorted(table.names[edge.vertex(i).index()] for i in (0, 1))
            if left in sources and right in targets:
                observed.add((left, right))
        assert observed == receipt
    return lengths, tri.size()


if __name__ == "__main__":
    for perm, order in [
        ((0, 1, 2, 3, 4, 5), None),
        ((5, 4, 3, 2, 1, 0), None),
        ((2, 5, 3, 0, 4, 1), (3, 0, 5, 2, 4, 1)),
    ]:
        print(perm, run(perm, order), flush=True)
