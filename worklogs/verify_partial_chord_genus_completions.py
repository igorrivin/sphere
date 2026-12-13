"""Compare boundary-circle completion counts with independently enumerated matchings."""

import argparse
from collections import Counter
from functools import cache
from math import comb, factorial


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical_profile(sizes):
    return tuple(sorted(size for size in sizes if size))


@cache
def completions(profile):
    """The coefficient at index d counts completions which add d handles."""
    if not profile:
        return (1,)
    first, *others = profile
    counts = [0] * (sum(profile) // 2 + 1)

    def add(smaller, increase, choices):
        for genus, count in enumerate(completions(canonical_profile(smaller))):
            counts[genus + increase] += choices * count

    for left in range(first - 1):
        add((left, first - 2 - left, *others), 0, 1)
    for index, other in enumerate(others):
        add((first + other - 2, *others[:index], *others[index + 1:]), 1, other)
    return tuple(counts)


def matchings(points):
    if not points:
        yield ()
        return
    first = points[0]
    for index, mate in enumerate(points[1:], 1):
        remaining = points[1:index] + points[index + 1:]
        for rest in matchings(remaining):
            yield ((first, mate), *rest)


def ribbon_data(site_count, pairs):
    """Read boundary cycles as successor after applying the partial involution."""
    mates = list(range(site_count))
    for left, right in pairs:
        mates[left], mates[right] = right, left
    face = [-1] * site_count
    sizes = []
    for site in range(site_count):
        if face[site] >= 0:
            continue
        cursor = site
        free = 0
        while face[cursor] < 0:
            face[cursor] = len(sizes)
            free += mates[cursor] == cursor
            cursor = (mates[cursor] + 1) % site_count
        sizes.append(free)
    numerator = 1 + len(pairs) - len(sizes)
    require(numerator % 2 == 0, "Nonintegral ribbon genus")
    return numerator // 2, face, canonical_profile(sizes)


def forest_rank(face, missing_pairs):
    parents = list(range(max(face) + 1))

    def component(site):
        root = face[site]
        while parents[root] != root:
            root = parents[root]
        return root

    rank = 0
    for left, right in missing_pairs:
        a, b = component(left), component(right)
        if a != b:
            parents[a] = b
            rank += 1
    return rank


def check(pair_count):
    site_count = 2 * pair_count
    points = tuple(range(site_count))
    observed = {}
    partial_data = {}
    complete_count = 0
    for complete in matchings(points):
        complete_count += 1
        genus, _, _ = ribbon_data(site_count, complete)
        for mask in range(1 << pair_count):
            kept = tuple(pair for i, pair in enumerate(complete) if mask & (1 << i))
            lost = tuple(pair for i, pair in enumerate(complete) if not mask & (1 << i))
            if kept not in partial_data:
                partial_data[kept] = ribbon_data(site_count, kept)
            h, face, profile = partial_data[kept]
            rank = forest_rank(face, lost)
            require(sum(x % 2 for x in profile) <= 2 * rank <= 2 * (genus - h),
                    "Boundary forest violates the genus or parity bound")
            observed.setdefault(kept, Counter())[genus - h] += 1

    for kept, distribution in observed.items():
        profile = partial_data[kept][2]
        theoretical = Counter({i: count for i, count in enumerate(completions(profile)) if count})
        require(distribution == theoretical, "Recurrence disagrees with complete pairing enumeration")
    require(complete_count == comb(site_count, pair_count) *
            factorial(pair_count) // (1 << pair_count), "Complete pairing total")
    print(f"{pair_count} pairs, {complete_count} completions, {len(observed)} partial matchings")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--max-pairs", type=int, default=5)
    opts = cli.parse_args()
    require(opts.max_pairs >= 1, "Positive bound required")
    for size in range(1, opts.max_pairs + 1):
        check(size)
