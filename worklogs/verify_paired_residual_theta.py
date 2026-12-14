"""Check facial orientations, puncture classes and polygon parity of the residual theta chart."""

from itertools import permutations
from math import factorial
from verify_short_pivot_dipoles import cycle


def band_rotation(first_face, second_face):
    def successors(row):
        return {a: b for a, b in zip(row, row[1:] + row[:1])}

    a, b = successors(first_face), successors(second_face)
    vertex = {(i, 0): (b[i], 1) for i in first_face}
    vertex.update({(i, 1): (a[i], 0) for i in first_face})
    return a, b, vertex


def check_deletions(blocks, edge, second, vertex):
    guard = edge[0]
    for mask in range(1 << len(blocks)):
        deleted = {band for band in edge if band != guard and mask >> band[1] & 1}
        # On the boundary of the swallowed subsurface, cross each included
        # band to its far end before taking the next vertex-disk interval.
        successor = {(band, side): vertex[band, side ^ (band in deleted)]
                     for band, side in vertex}
        boundary = cycle(successor, (guard, 0))
        assert len(boundary) == len(successor)
        surviving = [dart for dart in boundary if dart[0] not in deleted]
        first = [band for band in edge if band not in deleted]
        second_remaining = [band for band in second if band not in deleted]
        _, _, expected = band_rotation(first, second_remaining)
        assert surviving == cycle(expected, (guard, 0))


def verify(blocks):
    g = len(blocks)
    n = 2*g+1
    guard = ('r', 0)
    edge = [guard]+[e for i in range(g) for e in [('x', i), ('y', i)]]
    second = [guard]+[e for i in blocks for e in [('x', i), ('y', i)]]
    a, b, vertex = band_rotation(edge, second)
    composed = {i: a[b[i]] for i in edge}
    expected = [guard]+[('y', i) for i in blocks]+[('x', i) for i in range(g)]
    assert cycle(composed, guard) == expected

    # At a paired band its positively oriented dart lies on the first face.
    rotation = cycle(vertex, (guard, 0))
    assert len(rotation) == 2*n
    for i in range(g):
        assert vertex[('x', i), 1] == (('y', i), 0)
        assert vertex[('x', i), 0] == (('y', i), 1)

    # The quotient r=1, y_i=x_i^{-1} kills both oriented old face words
    # and identifies neither of the g surviving free generators.
    def reduce(path):
        stack = []
        for gen, power in path:
            if gen == guard:
                continue
            label, i = gen
            sign = power if label == 'x' else -power
            if stack and stack[-1] == (i, -sign):
                stack.pop()
            else:
                stack.append((i, sign))
        return stack
    assert not reduce([(gen, 1) for gen in edge])
    assert not reduce([(gen, -1) for gen in second])
    assert all(not reduce([(('x', i), 1), (('y', i), 1)]) for i in range(g))

    # Convert the unrooted residual to the fixed-index admissible cycle.
    position = {band: i for i, band in enumerate(expected)}
    b_numeric = [position[b[i]] for i in expected]
    lam = [b_numeric.index(i) for i in range(n)]
    assert len(cycle(lam)) == len(cycle([(i+1) % n for i in lam])) == n
    if g <= 6:
        check_deletions(blocks, edge, second, vertex)
    return tuple(lam)


if __name__ == '__main__':
    for size in range(1, 8):
        values = {verify(p) for p in permutations(range(size))}
        # The displayed root, orientation and x/y colours recover the two block rows.
        assert len(values) == factorial(size)
        print(f'{size} blocks: checked every paired residual chart and its free quotient.')
        if size <= 6:
            print(f'  Checked all {factorial(size) * 2**size:,} chart/subset deletions.')
