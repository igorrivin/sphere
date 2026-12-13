"""Use only the x halves to restore the shared wing, then reflect actual OW bridge paths."""

from collections import defaultdict, deque
from itertools import combinations

from verify_renewable_midpoint_spares import occurrence, prepare_ear, subdivide_ear
from verify_simultaneous_wing_restoration import (
    R, edge, intrinsic_disk, reflect_quadrilateral, require, spare_faces, sphere_books, vertex,
)


def face_number(tri, flag):
    return tri.tetrahedron(flag[0]).triangle(flag[1]).index()


def mates(tri, flag):
    cell, face, corners = flag
    tet = tri.tetrahedron(cell)
    p = tet.adjacentGluing(face)
    return flag, (tet.adjacentTetrahedron(face).index(), p[face], tuple(p[k] for k in corners))


def strip_reflection(tri, pairs):
    """Each pair uses the same ordered roles and opposite intrinsic orientations."""
    prepared = []
    for left, right in pairs:
        two = []
        for sign, flag in ((1, left), (-1, right)):
            banks = {}
            for cell, face, corners in mates(tri, flag):
                chart = (*corners, face)
                side = tri.tetrahedron(cell).orientation() * R.Perm4(*chart).sign() * sign
                banks[side] = (cell, chart)
            require(set(banks) == {-1, 1}, 'Two normal directions per triangle')
            two.append(banks)
        prepared.append(two)
    for pair in pairs:
        for cell, face, _ in pair:
            tri.tetrahedron(cell).unjoin(face)
    for left, right in prepared:
        for sign in (-1, 1):
            i, a = left[sign]
            j, b = right[sign]
            tri.tetrahedron(i).join(a[3], tri.tetrahedron(j), R.Perm4(*(b[a.index(k)] for k in range(4))))
    require(tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable(), 'Strip reflection')


def edge_tree(tri, flags, active_nodes):
    """Recognise just the actual two-face bridges amongst tracked O-side original triangles."""
    by_radii = defaultdict(dict)
    for f in flags:
        by_radii[edge(tri, f, 0, 2), edge(tri, f, 1, 2)][face_number(tri, f)] = f
    graph = defaultdict(dict)
    for fs in by_radii.values():
        if len(fs) != 2:
            continue
        left, right = fs.values()
        a, b = (edge(tri, f, 0, 1) for f in (left, right))
        if a == b:
            continue
        require(b not in graph[a], 'Parallel material bridges in the usable tree')
        require(vertex(tri, left, 2) == vertex(tri, right, 2), 'One physical bridge centre')
        graph[a][b], graph[b][a] = (left, right), (right, left)
    for u in active_nodes:
        graph[u]
    nodes = set(graph)
    seen = set()
    todo = [next(iter(nodes))]
    while todo:
        u = todo.pop()
        if u not in seen:
            seen.add(u)
            todo.extend(graph[u])
    require(seen == nodes and sum(map(len, graph.values())) == 2*(len(nodes)-1), 'The usable OW tree')
    return graph


def bridge_path(graph, a, b):
    near = {a: None}
    queue = deque([a])
    while b not in near:
        u = queue.popleft()
        for v in graph[u]:
            if v not in near:
                near[v] = u
                queue.append(v)
    backward = []
    while b != a:
        u = near[b]
        backward.append(graph[u][b])
        b = u
    return list(reversed(backward))


def cyclic_stars(tri, marked):
    stars = []
    for cell, a, b in marked:
        axis = tri.tetrahedron(cell).edge(a, b)
        cycle = [em.simplex().index() for em in axis.embeddings()]
        require(len(set(cycle)) == len(cycle), 'Distinct tetrahedra around each original rail')
        start = cycle.index(min(cycle))
        cycle = cycle[start:] + cycle[:start]
        stars.append(min(cycle, [cycle[0], *reversed(cycle[1:])]))
    return stars


def run(targets, recognise=False, sources=None):
    n = len(targets)
    require(n and sorted(targets) == list(range(n)), 'Expected a permutation')
    tri, table, (O, x, W, Z), stations = sphere_books(n, n)
    initial = spare_faces(table, (O, x, W, Z))
    sources = list(range(n)) if sources is None else sources
    require(sorted(sources) == list(range(n)), 'Expected a source permutation')
    marked = []
    for group in stations:
        _, cell, _, (q, v, _, _) = group[0]
        axis = tri.tetrahedron(cell).edge(q, v).index()
        flag = next(f for f in table.lookup((O, x, Z)) if table.edge_id(f, O, x) == axis)
        marked.append((flag[0], flag[2][O], flag[2][x]))
    panels = [[[occurrence(tri, f) for f in s[0]] for s in group] for group in stations]
    ears = [[prepare_ear(tri, O, x, W, panel) for panel in group] for group in panels]
    numerical_stars = cyclic_stars(tri, marked)
    pending_x = None
    outer = []
    previous_x = None
    paths = []
    for i, (a, j) in enumerate(zip(sources, targets)):
        chosen = ears[0][a], ears[1][j]
        gates = [(ear[0], 3, (0, 1, 2)) for ear in chosen]
        u, v = (edge(tri, f, 0, 2) for f in gates)
        graph = edge_tree(tri, outer, (u, v))
        path = bridge_path(graph, u, v)
        paths.append(len(path))
        all_faces = gates + [f for pair in path for f in pair]
        rims = [edge(tri, f, 0, 1) for f in gates]
        require(len({vertex(tri, a, 2) for a, _ in path}) == len(path), 'Distinct intermediate centres')
        intrinsic_disk(tri, [face_number(tri, f) for f in all_faces], rims)
        pairs = [gates, *((a[0], b[1]) for a, b in zip(path, reversed(path)))]
        strip_reflection(tri, pairs)
        first = tri.tetrahedron(chosen[0][0])
        _, _, copies = subdivide_ear(tri, first.edge(0, 1).index(),
                                     first.vertex(0).index(), first.vertex(1).index())
        if pending_x is None:
            banks = {z: vertex(tri, f, 1) for z, f in initial[1].items()}
            keys = next(ab for ab in combinations(banks, 2) if banks[ab[0]] != banks[ab[1]])
            pending_x = [initial[1][z] for z in keys]
            outer.extend(initial[0][z] for z in keys)
        require(vertex(tri, pending_x[0], 1) != vertex(tri, pending_x[1], 1), 'Old x spare straddles')
        old_mates = [mates(tri, f)[1][:2] for f in outer]
        reflect_quadrilateral(tri, [pending_x])
        require(all(mates(tri, f)[1][:2] == mate for f, mate in zip(outer, old_mates)),
                'One-wing restoration must preserve every old O-side face pairing')
        if previous_x:
            for first, second in previous_x:
                tt = tri.tetrahedron(first)
                require(tt.adjacentTetrahedron(3).index() == second and tt.adjacentGluing(3) == R.Perm4(),
                        'The previous x halves must return to their own stations')
        previous_x = [tuple(copies[k] for k in ear) for ear in chosen]
        pending_x = [(k, 3, (1, 2, 0)) for k in previous_x[0]]
        outer.extend((k, 3, (0, 2, 1)) for ear in chosen for k in ear)
        live = [ear for group, order in zip(ears, (sources, targets))
                for k, ear in enumerate(group) if k not in order[:i+1]]
        xw = {tri.tetrahedron(ear[0]).edge(1, 2).index() for ear in live}
        require(len(xw) <= 1, 'All live stations must share xW')
        require(tri.size() == 576*n + 6 + 10*(i+1), 'Ten tetrahedra per transaction at every distance')
    require(cyclic_stars(tri, marked) == numerical_stars,
            'The two original numerical rails must retain their entire tetrahedral orders')
    if recognise:
        simple = R.Triangulation3(tri)
        simple.simplify()
        require(simple.isSphere(), 'Independent sphere recognition')
    return paths, tri.size()


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets', nargs='*', type=int, default=[3, 1, 5, 2, 0, 6, 4])
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--sources', type=int, nargs='+')
    args = parser.parse_args()
    lengths, volume = run(args.targets, args.recognise, args.sources)
    print(f'Bridge lengths {lengths}; {volume} tetrahedra')
