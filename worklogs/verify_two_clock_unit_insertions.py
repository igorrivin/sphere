"""Check the fixed one-step clock, its inverse, and an actual annular strand register."""

from collections import Counter
from itertools import pairwise, product
from math import factorial

from verify_staggered_two_lane_book import NamedBall, join


def rotated(row):
    return row[1:] + row[:1]


def insert(row, slot, item):
    return row[:slot] + [item] + row[slot:]


def run(initial, ranks, paired_seed=False):
    left = [('left blank', j) for j in range(initial)]
    right = [('right blank', j) for j in range(initial)]
    if paired_seed:
        assert initial == 1
        left[0] = right[0] = 1
    last = {1: 1} if paired_seed else {}
    aligned = len(last)
    for born, slot in enumerate(ranks, start=initial + 1):
        left = insert(left, slot, born)
        right = insert(rotated(right), slot, born)
        for x, y in zip(left, right):
            if x == y:
                assert x not in last or born >= 2 * last[x]
                last[x] = born
                aligned += 1
    assert aligned < 2 * len(left)
    return left, right


def matching(left, right):
    locations = {item: i for i, item in enumerate(right)}
    return tuple(locations.get(x, -1) for x in left)


def candidates(perm):
    return [i for i, target in enumerate(perm) if i and i == target]


def undo(perm, site):
    n = len(perm) - 1
    return tuple((target - (target > site) + 1) % n if target >= 0 else -1
                 for i, target in enumerate(perm) if i != site)


def enumerate_initial(seed, steps, paired_seed=False):
    counts = Counter()
    for ranks in product(*(range(1, t + 1) for t in range(seed, seed + steps))):
        left, right = run(seed, ranks, paired_seed)
        perm = matching(left, right)
        counts[perm] += 1
        bits = 0
        for site in reversed(ranks):
            options = candidates(perm)
            assert site in options
            if steps <= seed and not paired_seed:
                assert options == [site]
            bits += (len(options) - 1).bit_length()
            perm = undo(perm, site)
        initial_perm = (0,) if paired_seed else (-1,) * seed
        assert bits < seed + steps and perm == initial_perm
    assert sum(counts.values()) == factorial(seed + steps - 1) // factorial(seed - 1)
    return len(counts)


def cycle(row):
    return list(pairwise(row + row[:1]))


def quads(a, b, c, d):
    # The forward diagonal goes from the first left to the next right.
    return [(a, b, d), (a, d, c)]


def weld_block(ball, cells, seam):
    patch = NamedBall(cells)
    old = {face: (i, side) for i, side, face in ball.facets(boundary_only=True)}
    new = {face: (i, side) for i, side, face in patch.facets(boundary_only=True)}
    start = ball.tri.size()
    ball.tri.insertTriangulation(patch.tri)
    ball.cells.extend(cells)
    for triangle in seam:
        i, side = old[frozenset(triangle)]
        j, other = new[frozenset(triangle)]
        join((ball.tri.tetrahedron(i), ball.cells[i], side),
             (ball.tri.tetrahedron(start + j), cells[j], other))


def mesh(seed, ranks):
    left = [('left', j) for j in range(seed)]
    right = [('right', j) for j in range(seed)]
    outer = [('left cap', a, b) for a, b in cycle(left)]
    outer += [('right cap', c, d) for c, d in cycle(right)]
    for (a, b), (c, d) in zip(cycle(left), cycle(right)):
        outer.extend(quads(a, b, c, d))
    ball = NamedBall([('centre', *face) for face in outer])
    for born, slot in enumerate(ranks, start=seed):
        t = len(left)
        start = ball.tri.size()
        for i in range(t):
            l, back = left[i], left[i - 1]
            r, ahead = right[i], right[(i + 1) % t]
            ball.layer((l, r, back, ahead), [(back, l, r), (l, r, ahead)])
        right = rotated(right)
        a, b = left[slot - 1], left[slot % t]
        c, d = right[slot - 1], right[slot % t]
        x, y, z = ('left', born), ('right', born), ('arc centre', born)
        seam = quads(a, b, c, d)
        boundary = [*seam, (a, x, b), (c, y, d), *quads(a, x, c, y), *quads(x, b, y, d)]
        weld_block(ball, [(z, *f) for f in boundary], seam)
        left, right = insert(left, slot, x), insert(right, slot, y)
        assert ball.tri.size() - start == t + 8 and ball.tri.isBall()
    boundary = [tuple(ball.cells[i][k] for k in range(4) if k != face)
                for i, face, _ in ball.facets(boundary_only=True)]
    weld_block(ball, [('outside', *f) for f in boundary], boundary)
    assert ball.tri.isValid() and ball.tri.isClosed() and ball.tri.isSphere()
    for row in (left, right):
        assert all(ball.edge_ids(a, b) for a, b in cycle(row))
    for born in range(seed, seed + len(ranks)):
        z = ('arc centre', born)
        for shore in ('left', 'right'):
            assert len(ball.edge_ids(z, (shore, born))) == 1
    native = tuple(right.index(('right', i)) if i >= seed else -1 for _, i in left)
    assert native == matching(*run(seed, ranks))
    return ball.tri.size()


if __name__ == '__main__':
    paired_count = enumerate_initial(1, 7, paired_seed=True)
    print(f'{paired_count} full matchings after seven writes from one matched seed.')
    blank_count = enumerate_initial(5, 5)
    print(f'{blank_count} distinct records after five writes from five blank sites.')
    print(f'The annular construction closed to a {mesh(5, [1, 5, 2, 7, 4, 1])}-tetrahedron sphere.')
