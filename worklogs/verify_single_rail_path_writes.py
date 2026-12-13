"""Write pairs on a single working edge by splitting its endpoint along a link path."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from itertools import combinations

from verify_folding_an_embedded_bigon import R, disk_sides
from verify_padded_crossing_receiver_pairs import insert_pillow


def other(f):
    return [i for i in range(4) if i != f]


def link_edges(tri, vertex):
    """A cell has at most one corner here. Each true link edge is one flagged face."""
    joins = defaultdict(list)
    radial = {}
    for em in tri.vertex(vertex).embeddings():
        tet, w = em.simplex(), em.vertex()
        assert tet.index() not in radial
        radial[tet.index()] = w
        for f in other(w):
            pair = sorted(tet.edge(w, j).index() for j in range(4) if j not in (w, f))
            joins[tet.triangle(f).index()].append((tet.index(), f, w, tuple(pair)))
    assert all(len(sides) == 2 and sides[0][3] == sides[1][3] for sides in joins.values())
    return joins, radial


def shortest_path(joins, avoid_vertices, omitted_edge, start, end):
    graph = defaultdict(list)
    for face, sides in joins.items():
        a, b = sides[0][3]
        if face != omitted_edge and a not in avoid_vertices and b not in avoid_vertices:
            graph[a].append((b, face))
            graph[b].append((a, face))
    tree = {start: None}
    queue = deque([start])
    while queue and end not in tree:
        current = queue.popleft()
        for child, face in graph[current]:
            if child not in tree:
                tree[child] = current, face
                queue.append(child)
    assert end in tree, 'No complementary path between the two pillow directions'
    points, edges = [end], []
    while points[-1] != start:
        prev, edge = tree[points[-1]]
        points.append(prev)
        edges.append(edge)
    return points[::-1], edges[::-1]


def split_vertex(tri, joins, radial, points, wall, first, second):
    """Replace the split by the join of a subdivided interval with its circular link."""
    # Locate the two disks of the old vertex link before changing any face pairing.
    walls = set(wall)
    assert len(walls) == len(set(points)) == len(wall) == len(points)
    seen, pending = {first}, [first]
    while pending:
        k = pending.pop()
        tet = tri.tetrahedron(k)
        for f in other(radial[k]):
            if tet.triangle(f).index() in walls:
                continue
            l = tet.adjacentTetrahedron(f).index()
            if l not in seen:
                seen.add(l)
                pending.append(l)
    assert second not in seen
    stitches = []
    for i, face in enumerate(wall):
        ends = points[i], points[(i + 1) % len(points)]
        assert {k in seen for k, _, _, _ in joins[face]} == {False, True}
        for k, f, w, _ in joins[face]:
            tet = tri.tetrahedron(k)
            corners = [next(j for j in other(w) if tet.edge(w, j).index() == e) for e in ends]
            stitches.append((i, int(k not in seen), k, f, R.Perm4(w, f, *corners)))
    # Corners 0,1 are the shore vertex and the private midpoint, respectively.
    strips = [[tri.newTetrahedron() for _ in wall] for _ in range(2)]
    for row in strips:
        for i, tet in enumerate(row):
            tet.join(2, row[(i+1) % len(row)], R.Perm4(2, 3))
    for a, b in zip(*strips):
        a.join(0, b, R.Perm4())
    for i, side, k, f, p in stitches:
        if side == 0:
            tri.tetrahedron(k).unjoin(f)
    for i, side, k, f, p in stitches:
        strips[side][i].join(1, tri.tetrahedron(k), p)
    assert tri.isValid() and tri.isClosed()
    return [row[0].index() for row in strips]


def fold_wings(tri, flags):
    """Two triangles O,U,W_i have common OU. Fold O-W_i-U, matching O,U."""
    cuts = {}
    sides, by_edge = [], defaultdict(list)
    for z, (k, roles) in enumerate(flags):
        tet = tri.tetrahedron(k)
        o, u, w, f = roles
        assert len(set(roles)) == 4
        near, perm = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)
        sides.append([(k, roles), (near, [perm[a] for a in roles])])
        for side, (cell, pts) in enumerate(sides[-1]):
            cuts[cell, pts[3]] = z, side
        for a, b in combinations(range(3), 2):
            edge = tet.edge(roles[a], roles[b]).index()
            by_edge[edge].append((z, 0, None, [a, b]))
    a, b = ((tri.tetrahedron(k), roles) for k, roles in flags)
    for j in (0, 1):
        assert a[0].vertex(a[1][j]) == b[0].vertex(b[1][j])
    assert a[0].vertex(a[1][2]) != b[0].vertex(b[1][2])
    assert sorted(len(x) for x in by_edge.values()) == [1, 1, 1, 1, 2]
    halves = disk_sides(tri, by_edge, cuts, sides)
    for k, (_, _, _, f) in flags:
        tri.tetrahedron(k).unjoin(f)
    for positions in halves:
        near0, near1, far0, far1 = [tri.newTetrahedron() for _ in range(4)]
        near0.join(2, near1, R.Perm4())
        far0.join(2, far1, R.Perm4())
        for inside, outside in ((near0, far0), (near1, far1)):
            for f in (0, 1):
                inside.join(f, outside, R.Perm4())
        for z, inside in enumerate((near0, near1)):
            k, roles = sides[z][positions[z]]
            inside.join(3, tri.tetrahedron(k), R.Perm4(*roles))
        far0.join(3, far1, R.Perm4())
    assert tri.isValid() and tri.isClosed()


def pillow_wings(tri, src, dst):
    tc, td = tri.tetrahedron(src), tri.tetrahedron(dst)
    assert tc.edge(0, 2) == td.edge(0, 2)
    old_vertices = [tc.vertex(j).index() for j in (0, 2, 3)] + [td.vertex(3).index()]
    assert len(set(old_vertices)) == 4
    first = insert_pillow(tri, (src, 1, (0, 2, 3)), (dst, 1, (0, 2, 3)))
    rims, wings = [], []
    for k in (first, first + 1):
        tet = tri.tetrahedron(k)
        o, w, u, g = [next(j for j in range(4) if tet.vertex(j) == tri.tetrahedron(cell).vertex(corner))
                      for cell, corner in ((src, 0), (src, 2), (src, 3), (dst, 3))]
        rims.append(tet.edge(w, o).index())
        wings.append((k, [o, u, w, g]))
    assert len(set(rims)) == 2
    return wings


def split_pillow_tip(tri, wings, hub, start, end, avoid, closing, via=None):
    """Local indices here refer to columns O,U,W,G in each ordered wing."""
    first, p = wings[0]
    tet = tri.tetrahedron(first)
    rim = {tri.tetrahedron(k).edge(r[hub], r[avoid]).index() for k, r in wings}
    assert len(rim) == 2
    a, b = [tet.edge(p[hub], p[i]).index() for i in (start, end)]
    finish = tet.triangle(p[closing]).index()
    joins, radial = link_edges(tri, tet.vertex(p[hub]).index())
    if via is None:
        points, path = shortest_path(joins, rim, finish, a, b)
    else:
        # Force passage through a direction pointing to the designated material vertex.
        adj = defaultdict(dict)
        for face, sides in joins.items():
            i, j = sides[0][3]
            if face != finish and i not in rim and j not in rim:
                adj[i][j] = face
                adj[j][i] = face
        middle = next(x for x in adj[a].keys() & adj[b].keys()
                      if any(tri.edge(x).vertex(z).index() == via for z in (0, 1)))
        points, path = [a, middle, b], [adj[a][middle], adj[b][middle]]
    midpoint = split_vertex(tri, joins, radial, points, [*path, finish], first, wings[1][0])
    return len(path), midpoint


def write(tri, src, dst):
    start = tri.size()
    wings = pillow_wings(tri, src, dst)
    first, (_, u, _, g) = wings[0]
    steps, midpoint_flags = split_pillow_tip(tri, wings, 2, 1, 3, 0, 0)
    fold_wings(tri, wings)
    r0, r1 = (tri.tetrahedron(k).edge(pos[0], pos[2]) for k, pos in wings)
    assert r0 == r1
    mid0, mid1 = (tri.tetrahedron(k) for k in midpoint_flags)
    assert mid0.vertex(0) == mid1.vertex(0) and mid0.vertex(1) == mid1.vertex(1)
    assert mid0.edge(0, 1) != mid1.edge(0, 1)
    assert tri.size() == start + 2*steps + 12
    return (first, u, g), steps


def polygon_stock(size):
    """Join two simplicial circles. A directed edge on the long circle fixes its order."""
    assert size >= 3
    tri = R.Triangulation3()
    tri.newTetrahedra(4 * size)
    open_faces = {}
    for a in range(4):
        for i in range(size):
            k = a * size + i
            labels = (a, 4 + (i+1) % size, (a+1) % 4, 4+i)
            for f in range(4):
                face = tuple(labels[j] for j in other(f))
                key = frozenset(face)
                if key not in open_faces:
                    open_faces[key] = k, f, face
                    continue
                cell, g, peer = open_faces.pop(key)
                by_label = dict(zip(peer, other(g)))
                p = [g]*4
                for j, v in zip(other(f), face):
                    p[j] = by_label[v]
                tri.tetrahedron(k).join(f, tri.tetrahedron(cell), R.Perm4(*p))
    assert not open_faces and tri.isValid() and tri.isClosed() and tri.isOrientable()
    return tri


def read_chords(tri, root):
    """A single ordered tetrahedron at the untouched opposite rail fixes every station."""
    tetra = tri.tetrahedron(root)
    rail = tetra.edge(0, 2)
    tips = [em.simplex().vertex(em.vertices()[2]).index() for em in rail.embeddings()]
    assert len(tips) == len(set(tips))
    start = tips.index(tetra.vertex(3).index())
    tips = tips[start:] + tips[:start]
    if tips[1] != tetra.vertex(1).index():
        tips = tips[:1] + tips[:0:-1]
    assert tips[1] == tetra.vertex(1).index()
    positions = {tip: i for i, tip in enumerate(tips)}
    counts = Counter()
    for edge in tri.edges():
        a, b = (edge.vertex(j).index() for j in (0, 1))
        if a in positions and b in positions:
            counts[tuple(sorted((positions[a], positions[b])))] += 1
    for i in range(len(tips)):
        pair = tuple(sorted((i, (i+1) % len(tips))))
        assert counts[pair] >= 1
        counts[pair] -= 1
    return +counts


def verify(pairs, width, recognise=False):
    assert width >= 1
    count = max(3, 2*width)
    tri = polygon_stock(count)
    gates = list(range(count))
    lengths = []
    used = set()
    for s, d in pairs:
        assert 0 <= s < len(gates) and 0 <= d < len(gates) and s != d and not {s, d} & used
        _, length = write(tri, gates[s], gates[d])
        used.update((s, d))
        lengths.append(length)
        remaining = [tri.tetrahedron(k).edge(0, 2).index() for i, k in enumerate(gates) if i not in used]
        assert len(set(remaining)) <= 1
    assert read_chords(tri, 3*count) == Counter(tuple(sorted(p)) for p in pairs)
    assert tri.size() == 4*count+12*len(pairs)+2*sum(lengths)
    assert tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable()
    if recognise:
        copy = R.Triangulation3(tri)
        copy.simplify()
        assert copy.isSphere()
    return tri.size(), lengths


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=4)
    parser.add_argument('--pairs', nargs='+', help='Ordered jobs such as 0:4 1:5 2:6 3:7')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    pairs = ([tuple(map(int, p.split(':'))) for p in args.pairs] if args.pairs else
             [(i, i + args.width) for i in range(args.width)])
    size, lengths = verify(pairs, args.width, args.recognise)
    print(f'{size} tetrahedra, path lengths {lengths}')
