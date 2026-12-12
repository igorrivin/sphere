"""Check the geometric list growth, anonymous inverse, residue fibres and collision law."""

from collections import Counter
from itertools import product
from math import ceil, factorial, prod
from random import Random

from verify_asymmetric_curtain_transfer_forest import (
    R,
    all_balls,
    new_bank,
    split,
    weld,
)


def pairs(depth, stage):
    step = 1 << stage
    return [(left, left + step) for left in range(1 << depth) if not left & step]


def reverse_ages(rows, depth):
    rows = rows.copy()
    ranks = []
    for stage in reversed(range(depth)):
        restored = []
        for left, right in pairs(depth, stage):
            a, b = rows[left], rows[right]
            rank = a.index(stage)
            assert a.count(stage) == b.count(stage) == 1 and b[rank] == stage
            rows[left] = a[:rank] + b[rank + 1:]
            rows[right] = b[:rank] + a[rank + 1:]
            restored.append(rank)
        ranks.append(tuple(restored))
    assert not any(rows)
    return tuple(reversed(ranks))


def exhaustive(depth):
    pair_count = 1 << (depth - 1)
    modulus = 2
    residues = Counter()
    rank_layers = [list(product(range(stage + 1), repeat=pair_count))
                   for stage in range(depth)]
    for history in product(*rank_layers):
        rows = [()] * (1 << depth)
        for stage, ranks in enumerate(history):
            for (left, right), rank in zip(pairs(depth, stage), ranks):
                a, b = rows[left], rows[right]
                rows[left] = a[:rank] + (stage,) + b[rank:]
                rows[right] = b[:rank] + (stage,) + a[rank:]
        assert reverse_ages(rows, depth) == history
        key = tuple(tuple(age % modulus for age in row) for row in rows)
        residues[key] += 1
    assert sum(residues.values()) == factorial(depth) ** pair_count
    upper = prod(ceil(s / modulus) for s in range(1, depth + 1)) ** pair_count
    assert max(residues.values()) <= upper
    return sum(residues.values()), len(residues)


def actual_banks(depth):
    tri = R.Triangulation3()
    stocks = [weld(tri, [new_bank(tri, 1)], [new_bank(tri, 1)])
              for _ in range(1 << depth)]
    near = [row[0].lo for row in stocks]
    sisters = {}
    history = []
    rng = Random(93)
    for stage in range(depth):
        ranks = []
        for left, right in pairs(depth, stage):
            rank = rng.randrange(stage + 1)
            ranks.append(rank)
            before = tri.size()
            a, b, _ = split(tri, stocks[left], rank + 1)
            c, d, _ = split(tri, stocks[right], rank + 1)
            new, other = new_bank(tri, 1), new_bank(tri, 1)
            sisters[new.lo] = other.lo
            sisters[other.lo] = new.lo
            stocks[left] = weld(tri, weld(tri, a, [new]), d)
            stocks[right] = weld(tri, weld(tri, c, [other]), b)
            assert tri.size() == before + 8
        history.append(tuple(ranks))
        all_balls(tri, len(stocks))
    # Read the ordered token occurrences from the near flags in the actual face tables.
    # The abstract sister relation is supplied here, separately from the bare balls.
    ends = []
    for flag in near:
        cap = tri.tetrahedron(flag)
        row = []
        while cap is not None:
            row.append(cap.index())
            far = cap.adjacentTetrahedron(3)
            cap = far.adjacentTetrahedron(1)
        assert len(row) == depth + 2
        ends.append(row[1:-1])
    owners = {end: i for i, row in enumerate(ends) for end in row}
    ages = []
    for address, row in enumerate(ends):
        values = []
        for end in row:
            difference = address ^ owners[sisters[end]]
            assert difference
            values.append((difference & -difference).bit_length() - 1)
        ages.append(tuple(values))
    assert reverse_ages(ages, depth) == tuple(history)
    return tri.size()


def profile_law(width, rounds):
    # All pairs of donor masks are independent at each fresh subtree meeting.
    distribution = Counter({0: 1})
    full = (1 << width) - 1
    for _ in range(rounds):
        total = sum(distribution.values())
        marginal = sum(v for mask, v in distribution.items() if mask & 1)
        new = Counter()
        for first, i in distribution.items():
            for second, j in distribution.items():
                for address in range(width):
                    bit = 1 << address
                    if (first | second) & bit:
                        outputs = first, second
                    else:
                        prefix = bit - 1
                        suffix = full ^ (prefix | bit)
                        outputs = (first & prefix | bit | second & suffix,
                                   second & prefix | bit | first & suffix)
                        assert outputs[0] & outputs[1] == (first & second) | bit
                    for mask in outputs:
                        new[mask] += i * j
        assert sum(new.values()) == 2 * width * total**2
        expected = 2 * (width * total * marginal + (total - marginal)**2)
        for x in range(width):
            assert sum(v for mask, v in new.items() if mask & (1 << x)) == expected
        distribution = new


if __name__ == "__main__":
    schedules, readings = exhaustive(3)
    print(f"{schedules} histories recovered; {readings} different residue-two readings.")
    print(f"Five actual levels on 32 balls used {actual_banks(5)} tetrahedra with their sentinels.")
    for width in range(2, 6):
        profile_law(width, 4)
    print("The exact joint-profile recurrence holds for four rounds at widths 2 through 5.")
