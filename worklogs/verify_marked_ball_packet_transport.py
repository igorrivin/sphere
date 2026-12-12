"""Transport original station pairs in a ball by compressing one boundary link."""

from collections import defaultdict, deque
from itertools import pairwise, permutations

from verify_independent_book_page_cuts import R, assemble_cells
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue

ACTIVE, FAR, INTERIOR = 1, 3, 400001


def equator(sources, targets, spare, order):
    """The explicit equatorial fan cycles, retaining the original station names."""
    fans = []
    matched = {}
    for i, j in enumerate(order):
        b = sources[i]
        fans.extend([(5000 + 2 * i, (*b[3:6], *targets[j])), (5001 + 2 * i, b[2:7])])
        matched[j] = b
    exterior = []
    for i, packet in enumerate(sources):
        exterior.extend((*packet[:2], *packet[7:]) if i < len(order) else packet)
    far = [*exterior, *(v for row in targets for v in row), *spare]
    active = exterior.copy()
    for j, (p, y, r) in enumerate(targets):
        if j in matched:
            b = matched[j]
            active.extend((p, b[5], b[6], b[2], b[3], r))
        else:
            active.extend((p, y, r))
    active.extend(spare)
    fans.extend([(ACTIVE, active), (FAR, far)])
    return {
        frozenset((h, row[k - 1], row[k])) for h, row in fans for k in range(len(row))
    }


def support_surface(incoming, outgoing):
    """Double the two changed regions across their exposed boundary edges."""
    result = R.Triangulation2()
    sides = [{}, {}]
    rows = []
    for index, faces in enumerate((incoming, outgoing)):
        for row in sorted(tuple(sorted(f)) for f in faces):
            triangle = result.newTriangle().index()
            rows.append(row)
            for k in range(3):
                edge = frozenset(row) - {row[k]}
                sides[index].setdefault(edge, []).append((triangle, k))

    def join(one, other):
        i, k = one
        j, l = other
        perm = R.Perm3(
            *(l if a == k else rows[j].index(v) for a, v in enumerate(rows[i]))
        )
        result.triangle(i).join(k, result.triangle(j), perm)

    for index, edges in enumerate(sides):
        for edge, occurrences in edges.items():
            if len(occurrences) == 2:
                join(*occurrences)
            elif index == 0:
                assert len(occurrences) == len(sides[1][edge]) == 1
                join(occurrences[0], sides[1][edge][0])
    assert result.size() == 28 and result.isSphere()
    return result, rows


def front_corner(front, name):
    i, _, row = next(frame for face, frame in front.items() if name in face)
    return i, row.index(name)


def vertex_id(tri, ref):
    return tri.tetrahedron(ref[0]).vertex(ref[1]).index()


def attach_support(tri, front, before, after, cone):
    incoming, outgoing = before - after, after - before
    surface, rows = support_surface(incoming, outgoing)
    base = tri.size()
    result = dict(front)
    for _ in rows:
        tri.newTetrahedron()
    for triangle in surface.triangles():
        i = triangle.index()
        for f in range(3):
            j = triangle.adjacentTriangle(f).index()
            p = triangle.adjacentGluing(f)
            if (i, f) < (j, p[f]):
                tri.tetrahedron(base + i).join(
                    f, tri.tetrahedron(base + j), R.Perm4(p[0], p[1], p[2], 3)
                )
        face = frozenset(rows[i])
        frame = base + i, 3, (*rows[i], cone)
        if face in incoming:
            glue(tri, result.pop(face), frame)
        else:
            result[face] = frame
    return result, (base, 3)


def link_chart(tri, ref):
    vertex = tri.tetrahedron(ref[0]).vertex(ref[1])
    link = vertex.buildLink()
    inclusion = vertex.buildLinkInclusion()
    adjacency = defaultdict(list)
    for edge in link.edges():
        if edge.isBoundary():
            continue
        a, b = [edge.vertex(k).index() for k in (0, 1)]
        adjacency[a].append((b, edge.index()))
        adjacency[b].append((a, edge.index()))
    physical = {}
    for t in link.triangles():
        cells = tri.tetrahedron(inclusion.tetImage(t.index()))
        p = inclusion.facePerm(t.index())
        for k in range(3):
            physical[t.vertex(k).index()] = cells.vertex(p[k]).index()
    return link, inclusion, adjacency, physical


def old_arcs(tri, front, source, target):
    link, inc, graph, physical = link_chart(tri, front_corner(front, ACTIVE))
    assert link.isBall()
    sites = {v: vertex_id(tri, front_corner(front, v)) for v in (*source, *target)}
    boundary = {v.index() for v in link.vertices() if v.isBoundary()}
    arcs = []
    for left in source:
        (a,) = [v for v in boundary if physical[v] == sites[left]]
        for right in target:
            (b,) = [v for v in boundary if physical[v] == sites[right]]
            parents = {a: None}
            queue = deque([a])
            while queue and b not in parents:
                u = queue.popleft()
                for v, edge in graph[u]:
                    if v not in parents:
                        parents[v] = u, edge
                        queue.append(v)
            if b not in parents:
                continue
            steps = []
            v = b
            while parents[v] is not None:
                u, edge = parents[v]
                occurrence = link.edge(edge).embedding(0)
                t = occurrence.simplex()
                p = inc.facePerm(t.index())
                k = next(i for i in range(3) if t.vertex(i).index() == u)
                l = next(i for i in range(3) if t.vertex(i).index() == v)
                steps.append((inc.tetImage(t.index()), p[k], p[l]))
                v = u
            arcs.append(steps[::-1])
    return sorted(arcs, key=len)


def compress_link(tri, link, inc, vertices, edges):
    """Split the coned cycle and attach three tetrahedra per edge of the loop."""
    result = R.Triangulation3(tri)
    orient = {0: 1}
    todo = [0]
    while todo:
        i = todo.pop()
        triangle = link.triangle(i)
        for k in range(3):
            other = triangle.adjacentTriangle(k)
            if other:
                j = other.index()
                sign = -triangle.adjacentGluing(k).sign() * orient[i]
                if j not in orient:
                    orient[j] = sign
                    todo.append(j)
                assert sign == orient[j]
    banks = []
    for j, edge in enumerate(edges):
        a, b = vertices[j], vertices[(j + 1) % len(vertices)]
        sides = [None, None]
        for occ in link.edge(edge).embeddings():
            t = occ.simplex()
            i = t.index()
            (k,) = [s for s in range(3) if t.vertex(s).index() == a]
            (l,) = [s for s in range(3) if t.vertex(s).index() == b]
            opposite = 3 - k - l
            p = inc.facePerm(i)
            side = R.Perm3(k, l, opposite).sign() * orient[i]
            sides[int(side < 0)] = inc.tetImage(i), p[opposite], p[3], p[k], p[l]
        assert all(sides)
        banks.append(sides)
    for (i, f, *_), _ in banks:
        result.tetrahedron(i).unjoin(f)
    base = result.size()
    for _ in range(3 * len(banks)):
        result.newTetrahedron()
    for i, pair in enumerate(banks):
        a, b, bridge = [result.tetrahedron(base + 3 * i + j) for j in range(3)]
        for t, (k, f, g, z, y) in zip((a, b), pair, strict=True):
            t.join(1, result.tetrahedron(k), R.Perm4(g, f, z, y))
        a.join(0, bridge, R.Perm4(1, 0, 2, 3))
        b.join(0, bridge, R.Perm4(0, 1, 2, 3))
        for j, t in enumerate((a, b, bridge)):
            following = result.tetrahedron(base + 3 * ((i + 1) % len(banks)) + j)
            t.join(2, following, R.Perm4(0, 1, 3, 2))
    return result


def append_receipt(tri, front, before, after, source, target, cone):
    arcs = old_arcs(tri, front, source, target)
    front, centre = attach_support(tri, front, before, after, cone)
    link, inc, graph, physical = link_chart(tri, front_corner(front, ACTIVE))
    assert (
        link.isOrientable()
        and link.eulerChar() == -1
        and link.countBoundaryComponents() == 1
    )
    occurrence = {inc.tetImage(t.index()): t.index() for t in link.triangles()}
    centre_id = vertex_id(tri, centre)
    for arc in arcs:
        vertices, edges = [], []
        for i, k, l in arc:
            t = link.triangle(occurrence[i])
            p = inc.facePerm(t.index()).inverse()
            a, b = t.vertex(p[k]).index(), t.vertex(p[l]).index()
            if not vertices:
                vertices.append(a)
            assert vertices[-1] == a
            vertices.append(b)
            edges.append(t.edge(3 - p[k] - p[l]).index())
        for c, left_edge in graph[vertices[0]]:
            if physical[c] != centre_id:
                continue
            for tail, right_edge in graph[c]:
                if tail != vertices[-1]:
                    continue
                rim = [c, *vertices]
                assert len(rim) == len(set(rim))
                out = compress_link(
                    tri, link, inc, rim, [left_edge, *edges, right_edge]
                )
                if out.isValid() and out.isBall():
                    return out, front, len(rim)
    raise ValueError("No compressing loop for the selected material stations")


def check(order):
    m = len(order)
    assert sorted(order) == list(range(m))
    sites = list(range(100000, 100000 + 12 * m + 3))
    sources = [sites[9 * i : 9 * i + 9] for i in range(m)]
    targets = [sites[9 * m + 3 * i : 9 * m + 3 * i + 3] for i in range(m)]
    before = equator(sources, targets, sites[-3:], ())
    tri, refs, _ = assemble_cells([(INTERIOR, *sorted(face)) for face in before])
    front = {
        frozenset(row) - {INTERIOR}: (i, row.index(INTERIOR), row)
        for i, row in tetra_roles(tri, refs).items()
    }
    lengths = []
    initial = tri.size()
    for i, j in enumerate(order):
        after = equator(sources, targets, sites[-3:], order[: i + 1])
        tri, front, length = append_receipt(
            tri, front, before, after, sources[i][3:6:2], targets[j][::2], 6000 + i
        )
        lengths.append(length)
        before = after
        originals = {v: vertex_id(tri, refs[v]) for v in sites}
        assert len(set(originals.values())) == len(sites)
        edges = {frozenset(e.vertex(k).index() for k in range(2)) for e in tri.edges()}

        assert all(
            frozenset((originals[a], originals[b])) in edges
            for a, b in pairwise([*sites, sites[0]])
        )
        for n, j in enumerate(order[: i + 1]):
            a, t = sources[n], targets[j]
            assert frozenset((originals[a[3]], originals[t[2]])) in edges
            assert frozenset((originals[a[5]], originals[t[0]])) in edges
        assert tri.countBoundaryTriangles() == len(front) == len(after)
        for face, (tet, f, row) in front.items():
            assert tri.tetrahedron(tet).adjacentTetrahedron(f) is None
            assert frozenset(row) - {row[f]} == face
    assert tri.size() == initial + 28 * m + 3 * sum(lengths)
    return lengths, tri.size()


if __name__ == "__main__":
    for order in permutations(range(3)):
        print(order, check(order))
    print("Five pairs", check((3, 0, 4, 1, 2)))
