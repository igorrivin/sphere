"""Read two equality partitions simultaneously along subdivided edges of a circle join."""

from itertools import combinations, pairwise, permutations

from verify_independent_book_page_cuts import assemble_cells


def bary(*labels):
    return ('bary', *sorted(labels))


def verify(q):
    rows = [f'r{i}' for i in range(q)]
    cols = [f'c{j}' for j in range(q)]
    count = {(a, b): (i * j + i + 2*j) % 5
             for i, a in enumerate(rows) for j, b in enumerate(cols)}
    paths = {(a, b): [bary(a), *(('site', a, b, s) for s in range(m)), bary(a, b), bary(b)]
             for (a, b), m in count.items()}
    cells = []
    for i in range(q):
        for j in range(q):
            tetra = (rows[i], rows[(i + 1) % q], cols[j], cols[(j + 1) % q])
            for a, b, c, d in permutations(tetra):
                first = paths[(a, b)][:-1] if (a, b) in paths else [bary(a), bary(a,b)]
                for lo, hi in pairwise(first):
                    cells.append((lo, hi, bary(a,b,c), bary(a,b,c,d)))
    tri, _, _ = assemble_cells(cells)
    assert tri.isValid() and tri.isSphere()
    total = sum(count.values())
    assert tri.size() == 24*q*q + 8*total
    edges = {}
    for z, cell in enumerate(cells):
        t = tri.tetrahedron(z)
        for i, j in combinations(range(4), 2):
            pair = frozenset((cell[i], cell[j]))
            e = t.edge(i, j).index()
            assert edges.setdefault(pair, e) == e
    used = set()
    for key, path in paths.items():
        route = {edges[frozenset(pair)] for pair in pairwise(path)}
        assert len(route) == len(path)-1 and used.isdisjoint(route)
        used.update(route)
        assert len(path)-3 == count[key]
    return total, tri.size()


if __name__ == '__main__':
    for q in (3, 5):
        total, volume = verify(q)
        print(f'{q} classes per window, {total} genuine row stations, {volume} sphere tetrahedra.')
