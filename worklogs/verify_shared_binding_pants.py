"""Check slit disk pages, relative caps, and the angular sector carrying each print."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from random import Random

from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_single_rail_path_writes import R, other


RAILS = (((2, 2), (3, 2)), ((2, 4), (3, 4)))
TIPS = (((3, 3), (2, 1)), ((2, 3), (3, 5)))


class DiskBook:
    def __init__(self, count, second_gap=None, crossbars=False, central_patch=None):
        # The last page supplies a gap in both rectangles and the initial open ball.
        self.count = count
        rails = (((2, 2), (3, 2)), ((3, 3), (2, 3))) if crossbars else RAILS
        tips = (((2, 1), (2.5, 2.5)), ((3, 4), (2.5, 2.5))) if crossbars else TIPS
        if central_patch is not None:
            rails, tips, patch_faces = central_patch
        second_gap = count if second_gap is None else second_gap

        def name(sheet, point):
            if min(point) == 0 or max(point) == 6:
                return 'binding', point
            if (point in rails[0] and sheet != count) or (point in rails[1] and sheet != second_gap):
                return 'rail', point
            return sheet, point

        page = []
        for i in range(6):
            for j in range(6):
                a, b = (i, j), (i + 1, j)
                c, d = (i + 1, j + 1), (i, j + 1)
                if central_patch is not None and (i, j) == (2, 2):
                    page.extend(patch_faces)
                elif crossbars and (i, j) == (2, 2):
                    centre = (2.5, 2.5)
                    page.extend(((a, b, centre), (b, c, centre), (c, d, centre), (d, a, centre)))
                elif (i, j) in {(5, 0), (0, 5)}:
                    page.extend(((a, b, d), (b, c, d)))
                else:
                    page.extend(((a, b, c), (a, c, d)))

        cells = []
        for sheet in range(count + 1):
            following = (sheet + 1) % (count + 1)
            for triangle in page:
                triangle = sorted(triangle)
                for corner in range(3):
                    row = [name(sheet, p) for p in triangle[:corner + 1]]
                    row.extend(name(following, p) for p in triangle[corner:])
                    if len(set(row)) == 4:
                        cells.append(row)

        tri = R.Triangulation3()
        tri.newTetrahedra(len(cells))
        pairs = {}
        for k, row in enumerate(cells):
            for f in range(4):
                tags = [row[c] for c in other(f)]
                key = frozenset(tags)
                if key in pairs:
                    q, g, match = pairs.pop(key)
                    perm = [g if c == f else match[row[c]] for c in range(4)]
                    tri.tetrahedron(k).join(f, tri.tetrahedron(q), R.Perm4(*perm))
                else:
                    pairs[key] = k, f, dict(zip(tags, other(f)))
        assert not pairs and tri.isClosed() and tri.isConnected() and tri.isOrientable()
        assert tri.isValid()

        flags = defaultdict(dict)
        for k, row in enumerate(cells):
            for f in range(4):
                key = frozenset(row[c] for c in other(f))
                flags[key][tri.tetrahedron(k).triangle(f).index()] = k, f

        def oriented(sheet, coords):
            tags = [name(sheet, p) for p in coords]
            (k, f), = flags[frozenset(tags)].values()
            return k, f, [cells[k].index(v) for v in tags]

        self.tri = tri
        self.grid = page
        self.pages = [[oriented(s, triangle) for triangle in page] for s in range(count + 1)]
        self.gates = {(s, h, flank): oriented(s, [*rails[h], tips[h][flank]])
                      for s in range(count) for h in (0, 1) for flank in (0, 1)}

    def open_gap(self):
        cap_banks(self.tri, self.pages[-1])
        assert boundaries(self.tri) == [2]

    def write(self, source, target, flanks):
        tri = self.tri
        page = self.pages[source].copy()
        signs = []
        prints = []
        for rail in (0, 1):
            start = self.gates[source, rail, flanks[0]]
            end = self.gates[target, rail, flanks[1]]
            k, f, roles = start
            a, b = tri.tetrahedron(k), tri.tetrahedron(end[0])
            assert a.edge(*roles[:2]) == b.edge(*end[2][:2])
            first = insert_pillow(tri, start, end)
            index, = [i for i, item in enumerate(page) if item[:2] == (k, f)]
            order = [a.vertex(c).index() for c in page[index][2]]
            ends = [a.vertex(c).index() for c in roles]
            goal = b.vertex(end[2][2]).index()
            fixed = set(ends[:2])
            opposite = []
            for q, g, cs in page:
                if (q, g) == (k, f):
                    continue
                tet = tri.tetrahedron(q)
                radial = [c for c in cs if tet.vertex(c).index() in fixed]
                if len(radial) == 2:
                    opposite.append(tet.edge(*radial).index())
            (opposite,) = opposite
            for cell in (first, first + 1):
                tet = tri.tetrahedron(cell)
                vertices = [tet.vertex(c).index() for c in range(4)]
                rs = [vertices.index(v) for v in ends]
                if tet.edge(*rs[:2]).index() == opposite:
                    continue
                cs = [vertices.index(v) for v in order]
                missing, = set(range(4)) - set(cs)
                page[index] = cell, missing, cs
                signs.append(tet.orientation() * R.Perm4(*cs, missing).sign())
                prints.append((cell, vertices.index(ends[2]), vertices.index(goal)))
                break
            else:
                raise AssertionError('The two slit banks need different true rails.')

        caps = cap_banks(tri, page)
        self.last_receipts = []
        self.last_cones = caps
        for (cell, u, g), sign in zip(prints, signs):
            cut = next(i for i, (k, _, _) in enumerate(page) if k == cell)
            cone = tri.tetrahedron(caps[0 if sign == 1 else 1][cut])
            pillow = tri.tetrahedron(cell)
            # The print is on the bank carrying the predicted cone apex.
            corner, = [c for c in (1, 2, 3) if pillow.vertex(u) == cone.vertex(c)]
            self.last_receipts.append(((cell, u, g), (cone.index(), corner, 0)))
            assert pillow.edge(u, g).degree() > 0
        return signs


def boundaries(tri):
    return sorted(comp.eulerChar() for comp in tri.boundaryComponents())


def cap_banks(tri, flags, binding_edges=24):
    """Fold just the parallel inner rims and leave the binding disks exposed."""
    surface = []
    edge_counts = defaultdict(int)
    links = defaultdict(lambda: defaultdict(list))
    adjacent = defaultdict(list)
    for k, f, cs in flags:
        tet = tri.tetrahedron(k)
        peer, perm = tet.adjacentTetrahedron(f), tet.adjacentGluing(f)
        banks = [(k, f, cs), (peer.index(), perm[f], [perm[c] for c in cs])]
        if tet.orientation() * R.Perm4(*cs, f).sign() < 0:
            banks.reverse()
        vs = [tet.vertex(c).index() for c in cs]
        for i, c in enumerate(cs):
            edges = [tet.edge(c, z).index() for z in cs if z != c]
            links[vs[i]][edges[0]].append(edges[1])
            links[vs[i]][edges[1]].append(edges[0])
        for a, b in combinations(cs, 2):
            ed = tet.edge(a, b).index()
            edge_counts[ed] += 1
            adjacent[ed].append(len(surface))
        surface.append((banks, vs))
    assert all(d in (1, 2) for d in edge_counts.values())
    face_graph = defaultdict(set)
    for row in adjacent.values():
        if len(row) == 2:
            a, b = row
            face_graph[a].add(b)
            face_graph[b].add(a)
    assert len(connected(face_graph, 0)) == len(surface)
    chi = len(links) - len(edge_counts) + len(surface)
    assert chi in ((-1, 1) if binding_edges else (0,))
    for link in links.values():
        assert len(connected(link, next(iter(link)))) == len(link)
        assert all(len(row) in (1, 2) for row in link.values())
        assert sum(len(row) == 1 for row in link.values()) in (0, 2)

    for banks, _ in surface:
        k, f, _ = banks[0]
        tri.tetrahedron(k).unjoin(f)
    cones = [[], []]
    for side in (0, 1):
        waiting = {}
        for banks, vs in surface:
            k, f, cs = banks[side]
            cone = tri.newTetrahedron()
            cone.join(0, tri.tetrahedron(k), R.Perm4(f, *cs))
            cones[side].append(cone.index())
            v = [-1, *vs]
            for h in (1, 2, 3):
                cols = other(h)
                key = frozenset(v[c] for c in cols)
                if key in waiting:
                    q, g, match = waiting.pop(key)
                    perm = [g if c == h else match[v[c]] for c in range(4)]
                    cone.join(h, tri.tetrahedron(q), R.Perm4(*perm))
                else:
                    waiting[key] = cone.index(), h, {v[c]: c for c in cols}
        assert len(waiting) == binding_edges
    assert tri.isValid() and tri.isOrientable()
    return cones


def connected(graph, start):
    reached = {start}
    queue = [start]
    for node in queue:
        for child in graph[node]:
            if child not in reached:
                reached.add(child)
                queue.append(child)
    return reached


def cap_sphere(tri, component):
    cells = []
    for face in component.triangles():
        em = face.embedding(0)
        tet, f = em.simplex(), em.face()
        cs = other(f)
        vs = [tet.vertex(c).index() for c in cs]
        edges = [tet.edge(*[z for z in cs if z != c]).index() for c in cs]
        cells.append((tet.index(), f, cs, vs, edges))
    waiting = {}
    for k, f, cs, vs, edges in cells:
        cone = tri.newTetrahedron()
        cone.join(0, tri.tetrahedron(k), R.Perm4(f, *cs))
        v = [-1, *vs]
        for i, edge in enumerate(edges):
            h = i + 1
            if edge in waiting:
                q, g, match = waiting.pop(edge)
                perm = [g if c == h else match[v[c]] for c in range(4)]
                cone.join(h, tri.tetrahedron(q), R.Perm4(*perm))
            else:
                waiting[edge] = cone.index(), h, {v[c]: c for c in other(h)}
    assert not waiting and tri.isValid()


def verify(jobs, seed):
    rng = Random(seed)
    shuffled = list(range(2 * jobs))
    rng.shuffle(shuffled)
    sources = sorted(shuffled[:jobs])
    targets = shuffled[jobs:]
    order = sources.copy()
    rng.shuffle(order)
    book = DiskBook(2 * jobs)
    book.open_gap()
    regions = list(range(jobs + 1))
    live = set(range(jobs))
    for step, (source, target) in enumerate(zip(order, targets)):
        i = sources.index(source)
        target_region = regions[sum(s < target for s in sources)]
        tree = defaultdict(set)
        for remaining in live - {i}:
            a, b = regions[remaining:remaining + 2]
            tree[a].add(b)
            tree[b].add(a)
        near = connected(tree, target_region)
        left, right = regions[i:i + 2]
        assert (left in near) != (right in near)
        far = right if left in near else left
        expected = 1 if right == far else -1
        flanks = (rng.randrange(2), rng.randrange(2))
        assert book.write(source, target, flanks) == [expected, expected]
        assert boundaries(book.tri) == [2] * (step + 2)
        regions = [target_region if region == far else region for region in regions]
        live.remove(i)
    before = book.tri.size()
    while book.tri.countBoundaryComponents():
        cap_sphere(book.tri, book.tri.boundaryComponent(0))
    assert book.tri.isClosed() and book.tri.isConnected()
    assert book.tri.size() - before == 48 * (jobs + 1)
    return book.tri


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=5)
    parser.add_argument('--seeds', type=int, default=7)
    args = parser.parse_args()
    assert args.jobs > 0 and args.seeds > 0
    for seed in range(args.seeds):
        result = verify(args.jobs, seed)
    print(f'{args.jobs * args.seeds} two-rail writes, both physical signs agreed on every job. '
          f'{result.size()} tetrahedra after all boundary spheres were capped.')
