"""Verify the one-bank clock archive and its exact residence-time identity."""

from collections import Counter
from itertools import permutations, product
from math import factorial, prod
from random import Random


def terminal_left(width, ranks):
    live = [0] * (width + 1)
    emitted = []
    residence = 0
    for birth, rank in enumerate(ranks, 1):
        live.insert(rank, birth)
        emitted.append(live.pop())
        if birth < len(ranks):
            residence += sum(x != 0 for x in live)
    return live + emitted[::-1], residence


def format_width(width, block):
    # Smallest A=2**k such that A >= 1+(w+1)/b.
    return ((width + block) // block).bit_length()


def archive(row, width, steps, block):
    field = format_width(width, block)
    divisor = 1 << field
    mask = [bool(birth) for birth in row]
    bits = []
    lags = []
    for position, birth in enumerate(row):
        if not birth:
            continue
        end = steps - max(0, position - (width + 1))
        lag = (end - 1) // block - (birth - 1) // block
        quotient, rem = divmod(lag, divisor)
        bits.extend([1] * quotient + [0])
        bits.extend((rem >> j) & 1 for j in reversed(range(field)))
        lags.append(end - birth)
    assert sum(lags) <= (width + 1) * steps
    assert len(bits) <= steps * (2 + field)
    stream = iter(bits)
    record = []
    for position, real in enumerate(mask):
        if not real:
            record.append(-1)
            continue
        quotient = 0
        while next(stream):
            quotient += 1
        rem = 0
        for _ in range(field):
            rem = 2 * rem + next(stream)
        end = steps - max(0, position - (width + 1))
        record.append((end - 1) // block - divisor * quotient - rem)
    assert next(stream, None) is None
    assert record == [(s - 1) // block if s else -1 for s in row]
    return tuple(record), sum(lags)


def verify(width, steps, block):
    fibres = Counter()
    for ranks in product(range(1, width + 1), repeat=steps):
        row, total = terminal_left(width, ranks)
        record, lag_sum = archive(row, width, steps, block)
        assert total == lag_sum
        fibres[record] += 1
    max_fibre = prod(factorial(min(block, steps - j)) for j in range(0, steps, block))
    assert max(fibres.values()) <= max_fibre
    assert sum(fibres.values()) == width**steps
    print(f"Width {width}, {steps} writes, block {block}: {len(fibres)} one-bank records.")


def partner_order(ranks):
    width = len(ranks)
    left, _ = terminal_left(width, ranks)
    right = [0] * (width + 1)
    for birth, rank in enumerate(ranks, 1):
        right.append(right.pop(0))
        right.insert(rank, birth)
    right_order = {s: j for j, s in enumerate(x for x in right if x)}
    return tuple(right_order[s] for s in left if s)


def compatible_orders(record, width, block):
    # Inside a named cohort every possible birth order must be considered.
    names = [permutations(range(i + 1, min(i + block, width) + 1))
             for i in range(0, width, block)]
    for refinement in product(*names):
        groups = list(map(iter, refinement))
        row = [0 if code == -1 else next(groups[code]) for code in record]
        reverse = []
        for birth in range(width, 0, -1):
            rank = row.index(birth)
            if not 1 <= rank <= width:
                break
            row.pop(rank)
            reverse.append(rank)
        else:
            yield partner_order(tuple(reversed(reverse)))


def verify_all_translates(width, block):
    permutations_all = set(permutations(range(width)))
    catalogue = {}
    for ranks in product(range(1, width + 1), repeat=width):
        partner = partner_order(ranks)
        if partner not in catalogue:
            row, _ = terminal_left(width, ranks)
            catalogue[partner], _ = archive(row, width, width, block)
    translates = {g: {tuple(g[i] for i in p): p for p in catalogue}
                  for g in permutations_all}
    uncovered = permutations_all.copy()
    count = 0
    while uncovered:
        g, members = max(translates.items(), key=lambda item: len(uncovered.intersection(item[1])))
        new = uncovered.intersection(members)
        assert new
        for p in new:
            allowed = set(compatible_orders(catalogue[members[p]], width, block))
            assert p in {tuple(g[i] for i in z) for z in allowed}
            assert len(allowed) <= prod(factorial(min(block, width - j))
                                        for j in range(0, width, block))
        uncovered.difference_update(new)
        count += 1
    print(f"All {factorial(width)} permutations listed using {count} translates "
          f"of a {len(catalogue)}-permutation catalogue.")


if __name__ == "__main__":
    for dimensions in ((1, 15, 1), (2, 9, 2), (3, 7, 2), (4, 6, 3), (5, 5, 1)):
        verify(*dimensions)
    for width in (4, 5):
        verify_all_translates(width, 2)
    rng = Random(27)
    for width, block in ((7, 3), (32, 1), (64, 17), (76, 76)):
        for ranks in ([1] * 2000, [width] * 2000,
                      [rng.randint(1, width) for _ in range(2000)]):
            row, total = terminal_left(width, ranks)
            _, lag_sum = archive(row, width, len(ranks), block)
            assert total == lag_sum
    print("All twelve 2,000-write runs satisfy the exact residence identity and prefix budget.")
