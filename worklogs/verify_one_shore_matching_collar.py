"""Rebuild every row star of a circle join with two compatible hemisphere prisms."""

from collections import defaultdict
from itertools import combinations, pairwise, permutations

from verify_independent_book_page_cuts import assemble_cells


def bary(*names):
    return ('bary', *sorted(names))


def fan(polygon, apex):
    return [(apex, a, b) for a, b in pairwise(polygon + polygon[:1])]


def hemisphere(equator, arcs, key):
    regions = [equator]
    marked = []
    for j, (a, b) in enumerate(arcs):
        pos = next(i for i, p in enumerate(regions) if a in p and b in p)
        poly = regions.pop(pos)
        m, n = sorted((poly.index(a), poly.index(b)))
        middle = ('chord', key, j)
        regions.extend((poly[m:n + 1] + [middle], poly[n:] + poly[:m + 1] + [middle]))
        marked.extend(((a, middle), (middle, b)))
    return ([tri for j, p in enumerate(regions) for tri in fan(p, ('region', key, j))],
            marked)


def build(k):
    assert k in (4, 6)
    rows, cols = [f'r{i}' for i in range(k)], [f'c{i}' for i in range(k)]
    cells = []
    # First barycentric subdivision. Only the open stars of original row
    # vertices are removed; each physical outer boundary face keeps its names.
    outer = {(i, s): [] for i in range(k) for s in (0, 1)}
    for i in range(k):
        a, b = rows[i], rows[(i + 1) % k]
        for j in range(k):
            c, d = cols[j], cols[(j + 1) % k]
            for order in permutations((a, b, c, d)):
                cell = tuple(bary(*order[:p]) for p in (1, 2, 3, 4))
                if order[0] == a:
                    outer[i, 1].append(cell[1:])
                elif order[0] == b:
                    outer[(i + 1) % k, 0].append(cell[1:])
                else:
                    cells.append(cell)
    predictions = []
    for i, row in enumerate(rows):
        q = [('inner', i, j) for j in range(k)]
        d = [bary(row, target) for target in cols]
        mid = [bary(row, cols[j], cols[(j + 1) % k]) for j in range(k)]
        # Odd rows recross in the first gap. The other rows require both
        # hemisphere pages to realize alternating pairs of named exits.
        crossing = ('cross', i)
        a, b, c, dcol = ((i + t) % k for t in range(4))
        equator, annulus = [], []
        for j in range(k):
            n = (j + 1) % k
            extra = [crossing] if j == a and i % 2 else []
            equator += [q[j], *extra]
            polygon = [d[j], mid[j], d[n], q[n], *extra, q[j]]
            annulus += fan(polygon, ('annulus', i, j))
        if i % 2:
            arcs = ([(q[a], crossing), (q[b], q[dcol])], [(crossing, q[c])])
        else:
            arcs = ([(q[a], q[c])], [(q[b], q[dcol])])
        marked = []
        for side, local in enumerate(arcs):
            new, strokes = hemisphere(equator, local, (i, side))
            marked.extend(strokes)
            for tri in outer[i, side] + new + annulus:
                cells.append((('prism', i, side), *tri))
            for tri in new:
                cells.append((bary(row), *tri))
        for j in range(k):
            marked.extend(((q[j], d[j]), (d[j], bary(cols[j]))))
        predictions.append((q, marked, [(a, c), (b, dcol)]))
    tri, _, _ = assemble_cells(cells)
    assert tri.isValid() and tri.isClosed() and tri.isSphere()
    physical = {}
    for z, cell in enumerate(cells):
        tet = tri.tetrahedron(z)
        for a, b in combinations(range(4), 2):
            edge = frozenset((cell[a], cell[b]))
            number = tet.edge(a, b).index()
            assert physical.setdefault(edge, number) == number
    for i, (exits, marked, pairs) in enumerate(predictions):
        graph = defaultdict(set)
        for a, b in marked:
            assert frozenset((a, b)) in physical
            graph[a].add(b)
            graph[b].add(a)
        for j, wanted in pairs:
            current, previous = bary(cols[j]), None
            while current != bary(cols[wanted]):
                (nxt,) = graph[current] - {previous}
                previous, current = current, nxt
            assert frozenset((bary(rows[i]), exits[j])) in physical
    return tri.size()


if __name__ == '__main__':
    for size in (4, 6):
        print(f'{size} simultaneous row replacements: both marked pairs in {build(size)} sphere tetrahedra.')
