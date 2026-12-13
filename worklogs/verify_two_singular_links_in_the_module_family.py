"""Compare permutation genus, full link topology and fixed-support counts."""

from collections import Counter
from itertools import combinations, permutations
from math import comb, factorial

from verify_sphere_permutations_on_mixed_circuits import (
    check,
    components,
    designated_chain,
    shuffled_table,
)


def ring(p):
    table = {}
    for i in range(p):
        black, white = 2 * i, 2 * i + 1
        other_white = 2 * ((i - 1) % p) + 1
        other_black = 2 * ((i + 1) % p)
        table[black] = [white, white, other_white, other_white]
        table[white] = [black, black, other_black, other_black]
    return table, list(range(0, 2 * p, 2))


def mixed_order(table, selected):
    start = selected[0]
    current = start
    positions = {v: i for i, v in enumerate(selected)}
    order = []
    while True:
        if current in positions:
            order.append(positions[current])
        current = table[table[current][0]][2]
        if current == start:
            break
    check(len(order) == len(selected), "Mixed circuit missed positions")
    successor = dict(zip(order, order[1:] + order[:1]))
    return [successor[i] for i in range(len(order))]


def cycle_lengths(permutation):
    remaining = set(range(len(permutation)))
    lengths = []
    while remaining:
        length = 0
        i = next(iter(remaining))
        while i in remaining:
            remaining.remove(i)
            length += 1
            i = permutation[i]
        lengths.append(length)
    return lengths


def link_characteristics(table):
    pairs = {pair: components(table, pair)[0] for pair in combinations(range(4), 2)}
    result = {}
    for triple in combinations(range(4), 3):
        _, parts = components(table, triple)
        values = []
        for part in parts:
            nodes = sum(
                len({pairs[pair][v] for v in part})
                for pair in combinations(triple, 2)
            )
            check(len(part) % 2 == 0, "Odd number of surface flags")
            values.append(nodes - len(part) // 2)
        result[triple] = values
    return result


def verify(table, selected):
    p = len(selected)
    alpha = mixed_order(table, selected)
    single_cycle_counts = Counter()
    genus_counts = Counter()
    for sigma in permutations(range(p)):
        lengths = cycle_lengths(sigma)
        mixed_cycles = len(cycle_lengths([alpha[i] for i in sigma]))
        twice_genus = p + 1 - len(lengths) - mixed_cycles
        check(twice_genus >= 0 and twice_genus % 2 == 0, "Invalid genus")
        actual = link_characteristics(shuffled_table(table, selected, sigma))
        for j in (2, 3):
            check(actual[0, 1, j] == [2 - twice_genus], (sigma, actual))
        check(actual[0, 2, 3] == [2] * mixed_cycles, (sigma, actual))
        check(actual[1, 2, 3] == [2], (sigma, actual))
        genus_counts[twice_genus // 2] += 1
        nontrivial = [length for length in lengths if length > 1]
        if len(nontrivial) == 1 and mixed_cycles == 1:
            single_cycle_counts[nontrivial[0]] += 1

    expected = {
        q: comb(p, q) * 2 * factorial(q - 1) // (q + 1)
        for q in range(3, p + 1, 2)
    }
    check(single_cycle_counts == expected, single_cycle_counts)
    return dict(sorted(genus_counts.items()))


if __name__ == "__main__":
    chain_table, _, chosen, _ = designated_chain(2)
    chain = verify(chain_table, chosen)
    ring_counts = verify(*ring(6))
    check(chain == ring_counts, "The two carriers have different genus counts")
    print(f"All 720 permutations on each of two carriers, counts by genus {chain}")
