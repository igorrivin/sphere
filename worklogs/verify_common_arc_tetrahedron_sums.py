"""Check both end links after sewing two already processed receiver hosts."""

from verify_mixed_cyclic_guard import (
    R, cross_pair, face_number, fold_bigon, prepare_mixed,
    reflect_quadrilateral, vertex,
)


def processed_host(receivers):
    n = len(receivers)
    tri, ears, rows, _ = prepare_mixed([(1, 3)] * n + [(1, max(2, n))])
    for raw, receiver in enumerate(receivers):
        own = ears[receiver]
        cross_pair(tri, (ears[-1][1 + raw], own[1]))
        outer, middle, inner = rows[receiver]
        reflect_quadrilateral(tri, [outer])
        for pair in (middle, inner):
            fold_bigon(tri, [face_number(tri, flag) for flag in pair],
                       vertex(tri, pair[0], 0), vertex(tri, pair[0], 1))
        cross_pair(tri, (own[0], own[2]))

    stock_size = 288 * 4 + 6
    seams = [stock_size * i + 34 for i in range(n)]
    # Corners 0, 2, 3, 1 are O, x, W, Y. Check whole closed simplex intersections.
    for i, index in enumerate(seams):
        cell = tri.tetrahedron(index)
        assert len({cell.vertex(k).index() for k in range(4)}) == 4
        for other in seams[:i]:
            peer = tri.tetrahedron(other)
            peer_vertices = {peer.vertex(h).index() for h in range(4)}
            peer_edges = {peer.edge(h).index() for h in range(6)}
            shared_vertices = {k for k in range(4) if cell.vertex(k).index() in peer_vertices}
            shared_edges = {(k, h) for k in range(4) for h in range(k+1, 4)
                            if cell.edge(k, h).index() in peer_edges}
            assert shared_vertices == {0, 2, 3}
            assert shared_edges == {(0, 3), (2, 3)}

    # Orient the circular list consistently by the x and Y sides of the seam.
    sectors = []
    for emb in tri.tetrahedron(seams[0]).edge(0, 3).embeddings():
        index = emb.simplex().index()
        if index in seams:
            sectors.append((seams.index(index), emb.vertices()[2]))
    assert len(sectors) == n and len({side for _, side in sectors}) == 1
    order = [i for i, _ in sectors]
    if sectors[0][1] == 2:
        order.reverse()
    return tri, seams, order


def cycle_count(perm):
    unused = set(perm)
    count = 0
    while unused:
        k = next(iter(unused))
        count += 1
        while k in unused:
            unused.remove(k)
            k = perm[k]
    return count


def polygon_genus(a, b, sewing):
    def successor(order):
        return dict(zip(order, order[1:] + order[:1], strict=True))
    left = successor(a)
    back = successor(b[::-1])
    inverse = {j: i for i, j in enumerate(sewing)}
    orbit = {i: left[inverse[back[sewing[i]]]] for i in range(len(sewing))}
    corners = cycle_count(orbit)
    assert (len(sewing) - corners) % 2 == 0
    return (len(sewing) - corners) // 2


def check(host_a, host_b, sewing):
    left, seams_a, a = host_a
    right, seams_b, b = host_b
    tri = R.Triangulation3(left)
    offset = tri.size()
    tri.insertTriangulation(right)
    removed = set(seams_a) | {offset + c for c in seams_b}
    joins = []
    for i, j in enumerate(sewing):
        c = tri.tetrahedron(seams_a[i])
        d = tri.tetrahedron(offset + seams_b[j])
        for facet in range(4):
            u, v = c.adjacentTetrahedron(facet), d.adjacentTetrahedron(facet)
            p, q = c.adjacentGluing(facet), d.adjacentGluing(facet)
            assert u.index() not in removed and v.index() not in removed
            joins.append((u.index(), p[facet], v.index(), q * p.inverse()))
    for index in removed:
        c = tri.tetrahedron(index)
        for f in range(4):
            c.unjoin(f)
    for i, f, j, p in joins:
        tri.tetrahedron(i).join(f, tri.tetrahedron(j), p)
    for i in sorted(removed, reverse=True):
        tri.removeTetrahedronAt(i)

    genus = polygon_genus(a, b, sewing)
    links = sorted(v.linkEulerChar() for v in tri.vertices() if v.isIdeal())
    assert tri.isValid() and tri.isOrientable() and tri.countComponents() == 1
    assert links == ([] if genus == 0 else [2 - 2*genus] * 2)
    return genus


if __name__ == '__main__':
    first = processed_host([1, 0, 2])
    second = processed_host([2, 0, 1])
    for sewing in ([0, 1, 2], [0, 2, 1]):
        print(f'{sewing} gives genus {check(first, second, sewing)}')
