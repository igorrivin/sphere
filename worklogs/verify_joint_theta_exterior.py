"""Separate the two auxiliary spines and identify the group of their joint exterior."""

from collections import deque
from itertools import permutations

from verify_two_end_block_switches import R, between, switched_blocks


# Barycentric vertices, faces and gluings use simplex dimensions as local labels.
ORDERS = tuple(permutations(range(4)))
ORDER_INDEX = {order: i for i, order in enumerate(ORDERS)}


def child_index(tet, order):
    return 24*tet + ORDER_INDEX[tuple(order)]


def subdivide(tri):
    out = R.Triangulation3()
    out.newTetrahedra(24*tri.size())
    identity = R.Perm4()
    for tet in tri.tetrahedra():
        for order in ORDERS:
            i = child_index(tet.index(), order)
            for dimension in range(4):
                if dimension == 3:
                    face = order[3]
                    gluing = tet.adjacentGluing(face)
                    neighbour = tet.adjacentTetrahedron(face)
                    j = child_index(neighbour.index(), [gluing[c] for c in order])
                else:
                    moved = list(order)
                    moved[dimension], moved[dimension+1] = moved[dimension+1], moved[dimension]
                    j = child_index(tet.index(), moved)
                if i < j:
                    out.tetrahedron(i).join(dimension, out.tetrahedron(j), identity)
    assert out.isValid() and out.isClosed() and out.isConnected()
    return out


def half_edges(subdivision, edge):
    em = edge.front()
    tet, p = em.simplex(), em.vertices()
    result = {}
    for a, b in ((p[0], p[1]), (p[1], p[0])):
        order = (a, b, *[s for s in range(4) if s not in (a, b)])
        cell = subdivision.tetrahedron(child_index(tet.index(), order))
        result[tet.vertex(a).index()] = (cell.index(), R.Edge3.edgeNumber[0][1], cell.vertex(1).index())
    return result


def separating_tree(tri, subdivision, q, terminals, forbidden):
    # The frontier of the barycentric vertex-star is an embedded link sphere:
    # in these fixtures no old tetrahedron has two occurrences of q.
    adjacent = {}
    for tet in tri.tetrahedra():
        occurrences = [v for v in range(4) if tet.vertex(v).index() == q]
        assert len(occurrences) <= 1
        for order in ORDERS:
            if order[0] not in occurrences:
                continue
            cell = subdivision.tetrahedron(child_index(tet.index(), order))
            for a, b in ((1, 2), (2, 3), (1, 3)):
                v, w = (cell.vertex(c).index() for c in (a, b))
                if v in forbidden or w in forbidden:
                    continue
                flag = cell.index(), R.Edge3.edgeNumber[a][b]
                adjacent.setdefault(v, {})[w] = flag
                adjacent.setdefault(w, {})[v] = flag
    root = terminals[0]
    parent = {root: None}
    queue = deque([root])
    while queue:
        v = queue.popleft()
        for w in adjacent[v]:
            if w not in parent:
                parent[w] = v
                queue.append(w)
    used, edges = {root}, []
    for v in terminals[1:]:
        while v not in used:
            used.add(v)
            w = parent[v]
            edges.append(adjacent[v][w])
            v = w
    return edges


def drill(tri, tree_edges, cycle_edges):
    for want_loop, flags in ((False, tree_edges), (True, cycle_edges)):
        for cell, local in flags:
            edge = tri.tetrahedron(cell).edge(local)
            assert (edge.vertex(0) == edge.vertex(1)) == want_loop
            tri.pinchEdge(edge)


def surface_presentation(group, genus, free_rank=0):
    """A quadratic polygon relator, with identified polygon vertices and unused generators."""
    assert group.countGenerators() == 2*genus+free_rank and group.countRelations() == 1
    rel = group.relation(0)
    darts = [(r.generator, r.exponent) for r in rel.terms()]
    generators = sorted({i for i, _ in darts})
    assert sorted(darts) == [(i, sign) for i in generators for sign in (-1, 1)]
    index = {d: i for i, d in enumerate(darts)}
    seen, corners = set(), 0
    for j in range(len(darts)):
        if j in seen:
            continue
        corners += 1
        i = j
        while i not in seen:
            seen.add(i)
            letter, sign = darts[i]
            i = (index[letter, -sign] + 1) % len(darts)
    assert corners-len(generators)+1 == 2-2*genus
    assert corners-1 + group.countGenerators()-len(generators) == free_rank


def verify(block_order, matched_ports):
    tri, _, _, perm, copies, hubs = switched_blocks(block_order)
    genus = len(block_order)
    red, blue = hubs
    q = max(copies, key=lambda v: len(between(tri, v, red)))
    sub = subdivide(tri)

    def halves(hub):
        edges = sorted(between(tri, q, hub), key=lambda e: -e.degree())
        assert len(edges) == genus+1
        return [half_edges(sub, e) for e in edges]

    red_halves, blue_halves = halves(red), halves(blue)
    terminals = [pair[q][2] for pair in red_halves]
    forbidden = {pair[q][2] for pair in blue_halves}
    tree = separating_tree(tri, sub, q, terminals, forbidden)
    assert sorted(matched_ports) == list(range(genus+1))
    for red_omitted, blue_omitted in [(None, None), *enumerate(matched_ports)]:
        cut = R.Triangulation3(sub)
        left = [p for i, p in enumerate(red_halves) if i != red_omitted]
        right = [p for i, p in enumerate(blue_halves) if i != blue_omitted]
        # On the red side use the displaced link tree. On the blue side
        # retain the original q endpoint and both halves of every chosen edge.
        drill(cut, [left[0][red][:2], *tree], [p[red][:2] for p in left[1:]])
        assert cut.isValid() and cut.countBoundaryComponents() == 1
        drill(cut, [*[p[q][:2] for p in right], right[0][blue][:2]],
              [p[blue][:2] for p in right[1:]])
        assert cut.isValid() and cut.isConnected() and cut.isOrientable()
        boundary_genus = len(left)-1
        assert [v.linkEulerChar() for v in cut.vertices() if v.isIdeal()] == [2-2*boundary_genus]*2
        cut.simplify()
        extra = int(red_omitted is not None)
        surface_presentation(cut.group(), boundary_genus, extra)
        assert cut.homology().rank() == 2*boundary_genus+extra
    print(f'{len(perm)} letters; product with two genus-{genus} ends and '
          f'all {genus+1} matched meridian classes.')


if __name__ == '__main__':
    verify([0, 1, 2], [0, 3, 2, 1])
    verify([0, 1, 3, 4, 2], [0, 3, 5, 4, 2, 1])
