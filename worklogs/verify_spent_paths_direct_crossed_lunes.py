"""Direct station-pair writes with a spent path and a new fan centre on every crossover."""

from collections import defaultdict, deque

from verify_filtered_lookup_run_repairs import cyclic_equal, rings, seed
from verify_independent_book_page_cuts import FaceTable, R
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue
from verify_unknotted_crossed_lune import cap_square, material_loops


def spent_path(table, q, g, a, b, spent):
    (aa,) = table.lookup((q, g, a))
    (bb,) = table.lookup((q, g, b))
    start, end = (table.edge_id(f, q, g) for f in (aa, bb))
    if start == end:
        return [aa, bb], []
    edges = defaultdict(list)
    allowed = spent | {g}
    for names, occurrences in table.faces.items():
        if q not in names or not names - {q} <= allowed:
            continue
        left, right = sorted(names - {q})
        for face in occurrences:
            lnode = table.edge_id(face, q, left)
            rnode = table.edge_id(face, q, right)
            edges[lnode].append((rnode, face, right))
            edges[rnode].append((lnode, face, left))
    previous = {start: None}
    queue = deque([start])
    while queue and end not in previous:
        node = queue.popleft()
        for nxt, f, role in edges[node]:
            if nxt not in previous:
                previous[nxt] = node, f, role
                queue.append(nxt)
    if end not in previous:
        raise ValueError("No spent path connects the two gate directions")
    role_path, faces = [], []
    curr = end
    while curr != start:
        curr, f, role = previous[curr]
        faces.append(f)
        role_path.append(role)
    return faces[::-1], [g, *role_path[:0:-1]]


def crossed(tri, refs, q, g, a, b, *, gate_faces=None):
    roles = tetra_roles(tri, refs)
    tab = FaceTable(tri, refs)
    if gate_faces is None:
        left, = tab.lookup((q, g, a))
        right, = tab.lookup((q, g, b))
        gate_faces = (left, right)
    assert len(gate_faces) == 2
    for tip, face in zip((a, b), gate_faces):
        assert set(face[2]) == {q, g, tip}
    for swap in (False, True):
        out = R.Triangulation3(tri)
        shell = [(out.newTetrahedron().index(), (q, g, a, b)) for _ in range(2)]
        for k in (0, 1):
            glue(out, (shell[0][0], k, shell[0][1]), (shell[1][0], k, shell[1][1]))
        for (v, f), side in zip(((a, 3), (b, 2)), gate_faces):
            i, old_f = side[:2]
            tet = out.tetrahedron(i)
            j, h = (
                tet.adjacentTetrahedron(old_f).index(),
                tet.adjacentGluing(old_f)[old_f],
            )
            tet.unjoin(old_f)
            banks = ((i, old_f, roles[i]), (j, h, roles[j]))
            if v == b and swap:
                banks = banks[::-1]
            for (n, named), bank in zip(shell, banks):
                glue(out, (n, f, named), bank)
        if out.isOrientable():
            assert out.isValid() and sum(v.isIdeal() for v in out.vertices()) == 2
            return out
    raise ValueError("Missing oriented pillow")


def cap_fan(tri, refs, apex, tips, polygon, fresh):
    roles = tetra_roles(tri, refs)
    banks = []
    for j, (i, f, corners) in enumerate(polygon):
        left, right = tips[j], tips[(j + 1) % len(tips)]
        tet = tri.tetrahedron(i)
        h, k = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)[f]
        pair = (i, f, roles[i]), (h, k, roles[h])
        sign = R.Perm4(corners[apex], corners[left], corners[right], f).sign()
        banks.append(pair if tet.orientation() * sign == 1 else pair[::-1])
    for pair in banks:
        i, f, _ = pair[0]
        tri.tetrahedron(i).unjoin(f)
    layers = []
    for _ in range(2):
        cells = []
        for j, a in enumerate(tips):
            row = (apex, a, tips[(j + 1) % len(tips)], fresh)
            cells.append((tri.newTetrahedron().index(), row))
        for j, (i, row) in enumerate(cells):
            other, named = cells[(j + 1) % len(cells)]
            glue(tri, (i, 1, row), (other, 2, named))
        layers.append(cells)
    for pair, left, right in zip(banks, *layers):
        glue(tri, (left[0], 0, left[1]), (right[0], 0, right[1]))
        glue(tri, (left[0], 3, left[1]), pair[0])
        glue(tri, (right[0], 3, right[1]), pair[1])
    refs[fresh] = layers[0][0][0], 3


def run(width, pairs, *, recognise=True):
    tri, refs, sites = seed(width)
    q, g, w, x = range(4)
    spent, archive = set(), []
    old_cost = tri.size()
    registry = set(sites)
    original_pairs = {
        frozenset((a, sites[(i + 1) % width])) for i, a in enumerate(sites)
    }
    for j, (i, k) in enumerate(pairs):
        a, b = sites[i], sites[k]
        assert a != b and not {a, b} & spent
        tab = FaceTable(tri, refs)
        polygon, tips = spent_path(tab, q, g, a, b, spent)
        if not tips:
            aa, bb = polygon
            assert tri.move02(*tab.site(aa, q, g), *tab.site(bb, q, g))
            old_cost += 2
        else:
            marked = crossed(tri, refs, q, g, a, b)
            if recognise:
                assert marked.isTxI()
            fresh = 1000 + j
            cap_fan(marked, refs, q, tips, polygon, fresh)
            if recognise:
                assert marked.isSolidTorus()
            second = (q, fresh, q, a)
            paths = list(material_loops(FaceTable(marked, refs), g, second))
            assert paths
            cap_square(marked, refs, g, second, paths[0])
            tri = marked
            spent.add(fresh)
            old_cost += 2 + 2 * len(tips) + 4
        archive.append((a, b))
        spent.update((a, b))
        assert tri.isValid() and tri.isOrientable() and tri.isClosed()
        if recognise:
            assert tri.isSphere()
        assert tri.size() == old_cost
        table = FaceTable(tri, refs)
        station_pairs = set()
        for edge in tri.edges():
            pair = frozenset(table.names[edge.vertex(k).index()] for k in (0, 1))
            if pair <= registry:
                station_pairs.add(pair)
        assert station_pairs == original_pairs | {frozenset(key) for key in archive}
        for aa, bb in ((q, x), (w, g), (w, x)):
            (rim,) = rings(tri, refs, aa, bb)
            assert cyclic_equal(rim, list(sites))
        for s in set(sites) - spent:
            assert len(table.lookup((q, g, s))) == 1
        print(
            f"write {j} = {i},{k}, old spent-path length {len(tips)}, total {tri.size()}",
            flush=True,
        )
    return tri, refs, sites


if __name__ == "__main__":
    run(20, [(0, 10), (5, 15), (3, 17), (1, 14), (9, 12), (4, 11), (6, 18)])
