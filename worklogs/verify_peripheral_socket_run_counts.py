"""Check the socket-run inventory and the cost of masking false comparisons."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial


def partitions(size):
    """Unlabelled partitions in first-occurrence labelling."""
    if size == 0:
        yield ()
        return
    for prefix in partitions(size - 1):
        for label in range(max(prefix, default=-1) + 2):
            yield prefix + (label,)


@lru_cache(maxsize=None)
def stirling(size, blocks):
    if size == 0:
        return int(blocks == 0)
    if blocks <= 0 or blocks > size:
        return 0
    return blocks * stirling(size - 1, blocks) + stirling(size - 1, blocks - 1)


def width_count(multiplicities, total, limit):
    """Evaluate the coefficient by multiplying one width polynomial per block."""
    coefficients = [1] + [0] * total
    for runs in multiplicities:
        next_coefficients = [0] * (total + 1)
        for degree, count in enumerate(coefficients):
            for width in range(runs, min(limit, total - degree) + 1):
                next_coefficients[degree + width] += count * comb(width - 1, runs - 1)
        coefficients = next_coefficients
    return coefficients[total]


def run_counts():
    checks = 0
    for size in range(1, 9):
        words = list(partitions(size))
        proper_profiles = {
            runs: [tuple(Counter(w).values()) for w in partitions(runs)
                   if all(left != right for left, right in zip(w, w[1:]))]
            for runs in range(1, size + 1)
        }
        for limit in range(1, size + 1):
            counts = Counter()
            for word in words:
                mult = Counter(word)
                if max(mult.values()) <= limit:
                    runs = 1 + sum(a != b for a, b in zip(word, word[1:]))
                    counts[len(mult), runs] += 1
            for runs, profiles in proper_profiles.items():
                expected = Counter()
                for mult in profiles:
                    expected[len(mult)] += width_count(mult, size, limit)
                for blocks in range(1, runs + 1):
                    got = counts[blocks, runs]
                    assert got == expected[blocks]
                    if limit == size:
                        assert got == comb(size - 1, runs - 1) * stirling(runs - 1, blocks - 1)
                    checks += 1
    return checks


def connected_components(size, edges):
    parent = list(range(size))

    def root(site):
        while parent[site] != site:
            site = parent[site]
        return site

    for a, b in edges:
        left, right = root(a), root(b)
        if left != right:
            parent[left] = right
    return len({root(site) for site in range(size)})


def candidate_forest_counts():
    size = 6
    checks = 0
    for blocks, width in ((2, 3), (3, 2)):
        sources = [w for w in partitions(size) if sorted(Counter(w).values()) == [width] * blocks]
        assert len(sources) * factorial(blocks) == factorial(size) // (factorial(width) ** blocks)
        for edges in (list(combinations(range(size), 2)), [(0, 1), (1, 2), (0, 2), (3, 4)],
                      [(0, 5), (1, 4), (2, 3)], [(0, i) for i in range(1, size)]):
            ranks = []
            for w in sources:
                true_edges = [(a, b) for a, b in edges if w[a] == w[b]]
                ranks.append(size - connected_components(size, true_edges))
            for rank in range(min(size, len(edges)) + 1):
                compatible = sum(r >= rank for r in ranks) * factorial(blocks)
                assert compatible <= comb(len(edges), rank) * blocks ** (size - rank)
                checks += 1
    return checks


def full_cycle_lifts():
    checks = 0
    for size in range(1, 9):
        for width in range(1, size + 1):
            if size % width:
                continue
            blocks = size // width
            fibres = Counter()
            for tail in permutations(range(1, size)):
                orbit = (0,) + tail
                parts = [tuple(sorted(orbit[i::blocks])) for i in range(blocks)]
                fibres[tuple(sorted(parts))] += 1
            assert len(fibres) == factorial(size) // (factorial(width) ** blocks * factorial(blocks))
            expected = factorial(blocks - 1) * factorial(width) ** (blocks - 1) * factorial(width - 1)
            assert all(count == expected for count in fibres.values())
            checks += len(fibres)
    return checks


if __name__ == "__main__":
    print(f"{run_counts()} bounded socket inventories, {candidate_forest_counts()} list-and-forest counts, "
          f"and {full_cycle_lifts()} full-cycle partition fibres")
