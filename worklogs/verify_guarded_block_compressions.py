"""Compress intervals of labels while retaining a common pair of directions for the survivors."""

from argparse import ArgumentParser
from itertools import permutations
from random import Random

from verify_bulk_permutation_edge_registers import R, at, cells, compress
from verify_single_edge_bulk_register import guarded_permutation, read_marked_edge


def inflate(block_order, width):
    """Root the two numerical lists at index 1, just after the distinguished guard."""
    p = len(block_order) * width
    result = [None] * p
    for source, destination in enumerate(block_order):
        for j in range(width):
            slot = width - 1 - j
            result[(1 + source * width + j) % p] = (1 + destination * width + slot) % p
    return result


def verify(block_order, width):
    perm = inflate(block_order, width)
    tri, host, guard, source, target = guarded_permutation(perm)
    p = len(perm)
    nblocks = len(block_order)
    # Numbers 0,...,p-1 represent real labels, and p represents the guard.
    flags = [*source, guard]

    def state(space):
        q, h, d = [at(space, host[z]) for z in ('q', 'h', 'g')]
        labels = [space.tetrahedron(k).edge(a, b).index() for k, a, b in flags]
        return q, h, d, cells(space, q, h, d, labels)

    def merge_neighbours(space, old, new):
        q, h, d, slots = state(space)
        for group in slots.values():
            if not all_labels.issubset(group):
                continue
            for f in group[old]:
                for g in group[new]:
                    out = R.Triangulation3(space)
                    compress(out, q, h, d, f, g)
                    if any(all_labels.issubset(loc) for loc in state(out)[3].values()):
                        return out
        return None

    all_labels = set(range(p + 1))
    for b in range(nblocks):
        for j in range(1, width):
            old = (b * width + j) % p
            tri = merge_neighbours(tri, old, (old + 1) % p)
            if tri is None:
                return False
    q, _, _, slots = state(tri)
    assert any(all_labels.issubset(loc) for loc in slots.values())
    assert tri.size() == 10 * p - 4 * nblocks + 2
    assert tri.vertex(q).buildLink().eulerChar() == 2 - 2 * nblocks
    assert tri.homology().rank() == nblocks
    actual = read_marked_edge(tri, guard)
    for word, refs in zip(actual, (source, target)):
        expected = [tri.tetrahedron(k).edge(a, b).index() for k, a, b in refs]
        rooted = expected[1:] + expected[:1]
        assert word == rooted or word == rooted[::-1]
    return True


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=4)
    parser.add_argument('--blocks', type=int, default=4)
    parser.add_argument('--all-orders', action='store_true')
    args = parser.parse_args()
    assert args.blocks >= 2 and args.width >= 2
    order = list(range(args.blocks))
    Random(17).shuffle(order)
    orders = permutations(range(args.blocks)) if args.all_orders else [order]
    count = 0
    for test in orders:
        assert verify(test, args.width), test
        count += 1
    print(f'Compressed all within-block relations in {count} orders with {args.blocks} surviving blocks.')
