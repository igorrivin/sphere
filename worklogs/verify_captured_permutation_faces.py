"""Check signed guard rotations and complete physical reference-class schedules."""

from argparse import ArgumentParser
from itertools import permutations

from verify_bulk_permutation_edge_registers import R, between, cells, compress, cyclic, reference_bulk, reference_read


def circle(word):
    if not word:
        return ()
    i = word.index(min(word))
    return tuple(word[i:] + word[:i])


def seed(permutation):
    p = len(permutation)
    order = [0, *range(p - 1, 0, -1)]

    def rotation(names, local, remote):
        word = [4 * p]
        for j, name in enumerate(names):
            word.extend((2 * name, 2 * name + 1))
            if j < p - 1:
                word.append(local + j)
        word.append(4 * p + 1)
        word.extend(range(remote + p - 2, remote - 1, -1))
        return (circle(word),)

    return (rotation(order, 2 * p, 3 * p),
            rotation([permutation.index(i) for i in order], 3 * p, 2 * p))


def cells_in(rows, columns, p):
    locations = {a: i for i, row in enumerate(rows) for a in row}
    result = {}
    for j, column in enumerate(columns):
        for a in column:
            cell = result.setdefault((locations[a], j), ([], []))
            cell[a >= 2 * p].append(a)
    return result


def normalize(rows, columns, p):
    keep = set()
    for unused, guards in cells_in(rows, columns, p).values():
        if unused and not guards:
            return None
        if unused:
            keep.update(unused)
            keep.update(guards)

    def project(axis):
        words = [circle(tuple(a for a in w if a in keep)) for w in axis]
        return tuple(sorted(w for w in words if w))

    return project(rows), project(columns)


def arcs(w, f, g):
    i = w.index(f)
    w = w[i + 1:] + w[:i]
    j = w.index(g)
    return w[:j], w[j + 1:]


def successors(state, p, retain_captured):
    rows, cols = state
    new = max(a for row in rows for a in row) + 1
    for (i, j), (unused, guards) in cells_in(rows, cols, p).items():
        for f in unused:
            for g in guards:
                a, b = arcs(rows[i], f, g)
                c, d = arcs(cols[j], f, g)
                mate = f ^ 1

                def relabel(w):
                    if retain_captured:
                        return tuple(new + 3 if x == mate else x for x in w)
                    return tuple(x for x in w if x != mate)

                fp, fm = ((new,), (new + 1,)) if retain_captured else ((), ())
                gm = (new + 2,)
                r = rows[:i] + rows[i + 1:] + (fp + relabel(a) + (g,), gm + relabel(b) + fm)
                s = cols[:j] + cols[j + 1:] + (fm + relabel(c) + gm, (g,) + relabel(d) + fp)
                out = normalize(r, s, p)
                if out is not None:
                    yield out


def admits(permutation, retain_captured):
    p = len(permutation)
    seen = set()

    def search(state):
        if not state[0]:
            return True
        if state in seen:
            return False
        seen.add(state)
        return any(search(child) for child in successors(state, p, retain_captured))

    return search(seed(permutation))


def check_initial_rotations(tri, permutation):
    p = len(permutation)
    q, h, d, ref, _, _ = reference_read(tri, p)
    ids = [tri.tetrahedron(12 * i + 1).edge(2, 3).index() for i in range(p)]
    group, = cells(tri, q, h, d, ids + [ref]).values()
    label = {f: data for data, fs in group.items() for f in fs}

    def rotation(axis, terminal):
        e, = between(tri, q, axis)
        word = []
        for em in e.embeddings():
            tet, pm = em.simplex(), em.vertices()
            if tet.vertex(pm[2]).index() == terminal:
                word.append(tet.triangle(pm[3]).index())
        forward = tet.orientation() * pm.sign() * (1 if tet.vertex(pm[0]).index() == q else -1)
        return word if forward == 1 else word[::-1]

    first = rotation(h, d)
    start, = [i for i, f in enumerate(first)
              if label[f] == p and label[first[(i + 1) % len(first)]] == 0]
    actual = first[start:] + first[:start]
    (a,), (b,) = seed(permutation)
    pivot = a.index(4 * p)
    mapping = dict(zip(a[pivot:] + a[:pivot], actual, strict=True))
    for symbol, face in mapping.items():
        assert label[face] == (symbol // 2 if symbol < 2 * p else p)
    assert circle(tuple(mapping[k] for k in b)) == circle(tuple(rotation(d, h)))


def check_native(permutation, schedule):
    tri = reference_bulk(permutation)
    check_initial_rotations(tri, permutation)
    p = len(permutation)
    consumed = {p}
    for i, j, ibank, jbank in schedule:
        q, h, d, ref, _, _ = reference_read(tri, p)
        ids = [tri.tetrahedron(12 * k + 1).edge(2, 3).index() for k in range(p)]
        groups = cells(tri, q, h, d, ids + [ref])
        group, = [v for v in groups.values() if i in v]
        assert i not in consumed and j in consumed
        compress(tri, q, h, d, group[i][ibank], group[j][jbank])
        consumed.add(i)
        q, h, d, _, host, donor = reference_read(tri, p)
        labels = [tri.tetrahedron(12 * k + 1).edge(2, 3).index() for k in range(p)]
        assert cyclic([labels.index(e) for e in host]) == cyclic(list(range(p)))
        assert cyclic([labels.index(e) for e in donor]) == cyclic([permutation.index(k) for k in range(p)])
        assert tri.vertex(q).buildLink().eulerChar() == 2 - 2 * (p + 1 - len(consumed))
    assert tri.size() == 28 * p and len(consumed) == p + 1
    tri.simplify()
    assert tri.isSphere()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--all-six', action='store_true')
    args = parser.parse_args()
    first = (1, 0, 3, 5, 2, 4)
    assert not admits(first, False)
    assert admits(first, True)
    check_native(first, ((5, 6, 0, 2), (2, 5, 1, 0), (4, 5, 1, 0), (3, 6, 1, 1),
                         (1, 6, 1, 1), (0, 6, 1, 1)))
    check_native((3, 7, 0, 4, 1, 2, 5, 6),
                 ((3, 8, 1, 1), (7, 3, 0, 0), (4, 8, 0, 0), (2, 3, 0, 0),
                  (6, 7, 1, 0), (5, 8, 1, 1), (1, 2, 1, 0), (0, 8, 1, 1)))
    if args.all_six:
        orders = list(permutations(range(6)))
        assert sum(admits(order, False) for order in orders) == 711
        assert all(admits(order, True) for order in orders)
    print('Verified both sphere schedules and their permutation readings.')
