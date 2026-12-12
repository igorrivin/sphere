"""Every archived pair has a length-four dual loop before any cap is installed."""

from collections import defaultdict

from verify_marked_ball_packet_transport import (
    ACTIVE,
    INTERIOR,
    R,
    assemble_cells,
    attach_support,
    equator,
    front_corner,
    link_chart,
    tetra_roles,
    vertex_id,
)


def intersection_rank(order):
    """Binary intersection form of the ordered-source chord bouquet."""
    rows = []
    for i, j in enumerate(order):
        rows.append(sum(1 << k for k, l in enumerate(order) if (k - i) * (l - j) > 0))
    rank = 0
    for bit in range(len(rows)):
        pivot = next((k for k in range(rank, len(rows)) if rows[k] & (1 << bit)), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for k in range(rank + 1, len(rows)):
            if rows[k] & (1 << bit):
                rows[k] ^= rows[rank]
        rank += 1
    return rank


def cap_graph(tri, link, cuts, origin):
    """Cut every radial facet once; cap every oriented boundary walk of the graph."""
    inc = tri.tetrahedron(origin[0]).vertex(origin[1]).buildLinkInclusion()
    orientation = {0: 1}
    todo = [0]
    while todo:
        i = todo.pop()
        triangle = link.triangle(i)
        for k in range(3):
            other = triangle.adjacentTriangle(k)
            if other and other.index() not in orientation:
                orientation[other.index()] = (
                    -triangle.adjacentGluing(k).sign() * orientation[i]
                )
                todo.append(other.index())
    opened = R.Triangulation2(link)
    darts = []
    for i, f in cuts:
        triangle = link.triangle(i)
        j = triangle.adjacentTriangle(f).index()
        k = triangle.adjacentGluing(f)[f]
        for t, side in ((i, f), (j, k)):
            left, right = sorted(set(range(3)) - {side})
            if R.Perm3(left, right, side).sign() * orientation[t] < 0:
                left, right = right, left
            darts.append((t, side, left, right))
        opened.triangle(i).unjoin(f)

    rows = []
    outgoing = defaultdict(dict)
    for i, f, a, b in darts:
        t = opened.triangle(i)
        walk = t.edge(f).boundaryComponent().index()
        x, y = t.vertex(a).index(), t.vertex(b).index()
        assert x not in outgoing[walk]
        outgoing[walk][x] = len(rows)
        p = inc.facePerm(i)
        rows.append((inc.tetImage(i), p[f], p[3], p[a], p[b], walk, y))
    result = R.Triangulation3(tri)
    for i, f, *_ in rows[::2]:
        result.tetrahedron(i).unjoin(f)
    base = result.size()
    for _ in range(2 * len(rows)):
        result.newTetrahedron()
    straight = R.Perm4(0, 1, 2, 3)
    reverse = R.Perm4(0, 1, 3, 2)
    for k, (i, f, g, a, b, walk, y) in enumerate(rows):
        fan = result.tetrahedron(base + 2 * k)
        fill = result.tetrahedron(base + 2 * k + 1)
        fan.join(1, result.tetrahedron(i), R.Perm4(g, f, a, b))
        fan.join(0, fill, straight)
        for j, cell in enumerate((fan, fill)):
            cell.join(2, result.tetrahedron(base + 2 * outgoing[walk][y] + j), reverse)
        if k % 2 == 0:
            fill.join(1, result.tetrahedron(base + 2 * (k + 1) + 1), reverse)
    return result


def check(order):
    m = len(order)
    sites = list(range(100000, 100000 + 12 * m + 3))
    sources = [sites[9 * i : 9 * i + 9] for i in range(m)]
    targets = [sites[9 * m + 3 * i : 9 * m + 3 * i + 3] for i in range(m)]
    old = equator(sources, targets, sites[-3:], ())
    ball, refs, _ = assemble_cells([(INTERIOR, *sorted(f)) for f in old])
    front = {
        frozenset(row) - {INTERIOR}: (i, row.index(INTERIOR), row)
        for i, row in tetra_roles(ball, refs).items()
    }
    centres = []
    for i in range(m):
        new = equator(sources, targets, sites[-3:], order[: i + 1])
        front, centre = attach_support(ball, front, old, new, 9000 + i)
        centres.append(centre)
        old = new
    link, _, graph, physical = link_chart(ball, front_corner(front, ACTIVE))
    old_h = vertex_id(ball, refs[INTERIOR])
    (h,) = [v for v in physical if physical[v] == old_h]
    assert link.eulerChar() == 1 - 2 * m and link.countBoundaryComponents() == 1
    directions = set()
    cuts = []
    for i, j in enumerate(order):
        source = vertex_id(ball, refs[sources[i][4]])
        target = vertex_id(ball, refs[targets[j][1]])
        cone = vertex_id(ball, centres[i])
        ((s, es),) = [(v, e) for v, e in graph[h] if physical[v] == source]
        ((t, et),) = [(v, e) for v, e in graph[h] if physical[v] == target]
        ((c, ec),) = [
            (v, e)
            for v, e in graph[s]
            if physical[v] == cone and any(w == t for w, _ in graph[v])
        ]
        (last,) = [e for w, e in graph[t] if w == c]
        assert not any(link.vertex(v).isBoundary() for v in (s, t, c, h))
        assert not directions.intersection((s, t, c))
        directions.update((s, t, c))
        for edge in (es, et, ec, last):
            occ = link.edge(edge).embedding(0)
            cuts.append((occ.simplex().index(), occ.face()))
    cut = R.Triangulation2(link)
    for i, f in cuts:
        cut.triangle(i).unjoin(f)
    assert cut.isConnected() and cut.isOrientable() and cut.eulerChar() == -m
    rank = intersection_rank(order)
    assert cut.countBoundaryComponents() == 2 + m - rank
    filled = cap_graph(ball, link, cuts, front_corner(front, ACTIVE))
    assert filled.size() == ball.size() + 4 * len(cuts)
    bad = sorted(
        (v.linkEulerChar(), v.buildLink().countBoundaryComponents())
        for v in filled.vertices()
        if not v.isValid() or v.isIdeal()
    )
    if rank:
        assert bad == [(1 - rank, 1), (2 - rank, 0)]
    else:
        assert not bad and filled.isBall()
    return rank // 2, cut.countBoundaryComponents()


if __name__ == "__main__":
    for order in ((0, 1, 2, 3), (3, 2, 1, 0), (1, 3, 2, 0), (3, 0, 4, 1, 2)):
        print(order, check(order))
