"""Build the full 3D sphere and decode its permutation after every path compression."""

from argparse import ArgumentParser
from collections import defaultdict, deque
from itertools import permutations
from random import Random

from verify_bulk_permutation_edge_registers import R, at, bulk, cells, read
from verify_single_cone_slit import insert_cone


def face_flag(tri, face_id, roles):
    emb = tri.triangle(face_id).embedding(0)
    tet, facet = emb.simplex(), emb.face()
    corners = {tet.vertex(c).index(): c for c in range(4) if c != facet}
    return tet.index(), facet, tuple(corners[v] for v in roles)


def ends(tri, flag):
    k, _, (q, a, b) = flag
    tet = tri.tetrahedron(k)
    return tet.edge(q, a).index(), tet.edge(q, b).index()


def reverse(flag):
    k, facet, (q, a, b) = flag
    return k, facet, (q, b, a)


def route(tri, reference, start, goal):
    graph = defaultdict(list)
    for flag in reference:
        a, b = ends(tri, flag)
        graph[a].append((b, flag))
        graph[b].append((a, reverse(flag)))
    parent, queue = {start: None}, deque([start])
    while goal not in parent:
        a = queue.popleft()
        for b, flag in graph[a]:
            if b not in parent:
                parent[b] = a, flag
                queue.append(b)
    path, b = [], goal
    while b != start:
        b, flag = parent[b]
        path.append(flag)
    return path[::-1]


def cap(tri, cycle, keep_rims, keep_shortcuts):
    """Detour through a new vertex in each selected face, then cone the doubled disk."""
    n = len(cycle)
    assert n >= 2 and len({ends(tri, f)[0] for f in cycle}) == n
    assert all(ends(tri, f)[1] == ends(tri, cycle[(j+1) % n])[0] for j, f in enumerate(cycle))
    fan, shortcuts = [], []
    for flag in cycle:
        k, _ = insert_cone(tri, [('q', 'v', 'w')], [flag], check_closed=False)
        # Each private tetrahedron has corners B,Q,V,W. These two facets
        # parametrize the true v-B and B-w edges of the ideal vertex link.
        shortcuts.extend((k+shore, 0, (1, 2, 3)) for shore in range(2))
        fan.extend(((k, 3, (1, 2, 0)), (k, 2, (1, 0, 3))))
    rim = len(fan)
    panels = [('q', i, (i+1) % rim) for i in range(rim)]
    off, _ = insert_cone(tri, panels, fan, check_closed=False)
    # The cap tetrahedra have corners Z,Q,V_i,V_{i+1}. Keep a true
    # Z-to-V_i link spoke on each shore for each old direction.
    spokes = [(off+2*i+shore, 3, (1, 0, 2)) for i in range(rim)
              if keep_rims or i % 2 == 0 for shore in range(2)]
    rim_flags = [(off+2*i+shore, 0, (1, 2, 3)) for i in range(rim) for shore in range(2)]
    return spokes + (rim_flags if keep_rims else []) + (shortcuts if keep_shortcuts else [])


def verify(permutation, seed, keep_rims, keep_shortcuts, recognise):
    n = len(permutation)
    tri = bulk(permutation)
    q, h, d = [at(tri, f) for f in ((0, 0), (0, 2), (0, 3))]
    initial, = cells(tri, q, h, d, read(tri, permutation)).values()
    banks = {i: tuple(face_flag(tri, f, (q, h, d)) for f in faces) for i, faces in initial.items()}
    reference = list(banks.pop(0))
    rng = Random(seed)
    order = list(range(1, n))
    rng.shuffle(order)
    lengths = []
    for step, i in enumerate(order, 1):
        left, right = banks.pop(i)
        if rng.randrange(2):
            left, right = right, left
        a, b = ends(tri, left)
        assert ends(tri, right) == (a, b)
        path = route(tri, reference, b, a)
        used = {tri.tetrahedron(k).triangle(f).index() for k, f, _ in path}
        retained = [flag for flag in reference
                    if tri.tetrahedron(flag[0]).triangle(flag[1]).index() not in used]
        cycle = [left, *path]
        reference = retained + [right] + cap(tri, cycle, keep_rims, keep_shortcuts)
        lengths.append(len(cycle))
        q = at(tri, (0, 0))
        assert tri.vertex(q).buildLink().eulerChar() == 2 - 2*(n-1-step)
        assert all(ends(tri, first) == ends(tri, second) for first, second in banks.values())
        assert tri.size() == 8*n + 6*sum(lengths)
        read(tri, permutation)
    assert tri.isClosed() and tri.homology().rank() == 0
    if recognise:
        check = R.Triangulation3(tri)
        check.simplify()
        assert check.isSphere()
    return tri, lengths


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=8)
    parser.add_argument('--seed', type=int, default=217)
    parser.add_argument('--keep-rims', action='store_true')
    parser.add_argument('--keep-shortcuts', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--all-orders', action='store_true')
    args = parser.parse_args()
    assert args.width >= 3
    sample = list(range(args.width))
    Random(args.seed).shuffle(sample)
    inputs = permutations(range(args.width)) if args.all_orders else [sample]
    signatures = set()
    count = max_size = max_length = 0
    for perm in inputs:
        tri, lengths = verify(perm, args.seed, args.keep_rims, args.keep_shortcuts, args.recognise)
        if args.all_orders:
            signatures.add(tri.isoSig())
        count += 1
        size = tri.size()
        max_size, max_length = max(max_size, size), max(max_length, max(lengths))
    if args.all_orders:
        print(f'{len(signatures)} distinct unmarked isomorphism signatures.')
    print(f'Built and decoded {count} full sphere tables. Maximum size {max_size}, longest cycle {max_length}.')
