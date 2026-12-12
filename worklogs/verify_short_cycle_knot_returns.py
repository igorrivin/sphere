"""Test short-cycle returns, optimal corrections, and the original knot contact register."""

from collections import deque
from itertools import combinations, permutations
from math import prod
from random import Random

from verify_forward_path_cuts_in_knot_covers import (
    native_path,
    old_forward_cuts,
    read_comb,
    rename,
    unweld,
)
from verify_inverse_census_comb_register import DIGITS, INDEX


def cycles(permutation):
    seen = set()
    result = []
    for point in range(len(permutation)):
        if point not in seen:
            cycle = []
            while point not in seen:
                seen.add(point)
                cycle.append(point)
                point = permutation[point]
            result.append(cycle)
    return result


def residual(assignment, return_map):
    inverse = list(range(len(return_map)))
    for point, image in enumerate(return_map):
        inverse[image] = point
    return tuple(inverse[image] for image in assignment)


def short_return(assignment, length):
    result = list(range(len(assignment)))
    for cycle in cycles(assignment):
        if len(cycle) > length:
            roots = cycle[::length]
            for previous, following in zip(roots, roots[1:] + roots[:1]):
                result[previous] = following
    return tuple(result)


def hamming(first, second):
    return sum(a != b for a, b in zip(first, second))


def verify_minima(size, length, group):
    distances = {p: 0 for p in group if all(len(c) <= length for c in cycles(p))}
    good = frozenset(distances)
    queue = deque(good)
    swaps = tuple(combinations(range(size), 2))
    while queue:
        old = queue.popleft()
        for a, b in swaps:
            adjacent = list(old)
            adjacent[a], adjacent[b] = adjacent[b], adjacent[a]
            new = tuple(adjacent)
            if new not in distances:
                distances[new] = distances[old] + 1
                queue.append(new)
    representatives = {}
    for assignment in group:
        old_lengths = tuple(sorted(map(len, cycles(assignment))))
        representatives.setdefault(old_lengths, assignment)
        move = short_return(assignment, length)
        assert residual(assignment, move) in good
        exact_distance = sum((h - 1) // length for h in old_lengths)
        assert distances[assignment] == size - len(cycles(move)) == exact_distance
        exact_support = sum((h + length - 1) // length for h in old_lengths if h > length)
        assert hamming(range(size), move) == exact_support
    for lengths, p in representatives.items():
        assert min(hamming(p, q) for q in good) == sum(
            (h + length - 1) // length for h in lengths if h > length
        )
        candidate_type = sorted(map(len, cycles(short_return(p, length))))
        compatible = sum(
            sorted(map(len, cycles(move))) == candidate_type and residual(p, move) in good
            for move in group
        )
        long = [h for h in lengths if h > length]
        chunks = [(h + length - 1) // length for h in long]
        assert compatible * prod(chunks) >= prod(long)
    return len(representatives)


def stirling_table(size, limit):
    counts = [[0] * (limit + 1) for _ in range(size + 1)]
    counts[0][0] = 1
    for n in range(1, size + 1):
        counts[n][0] = 1
        for d in range(1, min(limit, n - 1) + 1):
            counts[n][d] = counts[n - 1][d] + (n - 1) * counts[n - 1][d - 1]
    return counts


def rank_move(p, counts):
    """Use the cycle containing n-1 to rank a member of a transposition ball."""
    p = list(p)
    size = len(p)
    predecessors = []
    distance = size - len(cycles(p))
    for point in reversed(range(size)):
        image = p[point]
        if image == point:
            predecessors.append(None)
        else:
            predecessor = p.index(point)
            predecessors.append(predecessor)
            p[predecessor] = image
        p.pop()
    ordinal = 0
    d = 0
    for point, predecessor in enumerate(reversed(predecessors)):
        if predecessor is not None:
            ordinal += counts[point][d + 1] + predecessor * counts[point][d]
            d += 1
    assert d == distance
    return sum(counts[size][:distance]) + ordinal


def unrank_move(size, ordinal, counts):
    d = 0
    while ordinal >= counts[size][d]:
        ordinal -= counts[size][d]
        d += 1
    predecessors = []
    for point in reversed(range(size)):
        singleton = counts[point][d]
        if ordinal < singleton:
            predecessors.append(None)
        else:
            predecessor, ordinal = divmod(ordinal - singleton, counts[point][d - 1])
            predecessors.append(predecessor)
            d -= 1
    assert ordinal == d == 0
    p = []
    for point, predecessor in enumerate(reversed(predecessors)):
        if predecessor is None:
            p.append(point)
        else:
            p.append(p[predecessor])
            p[predecessor] = point
    return tuple(p)


def native_round_trip(assignment, length, rng):
    size = len(assignment)
    counts = stirling_table(size, size // length)
    assert sum(counts[size]) <= len(DIGITS) ** size
    move = short_return(assignment, length)
    ordinal = rank_move(move, counts)
    native_digits = []
    for _ in range(size):
        ordinal, digit = divmod(ordinal, len(DIGITS))
        native_digits.append(DIGITS[digit])
    assert ordinal == 0

    modules = 4 * size + 4
    slots = [native_digits[target] for target in assignment]
    initial = rename(native_path(modules, assignment, slots, True), rng)
    cuts, _, contacts = old_forward_cuts(initial, modules, size, True)
    capped = unweld(initial, cuts)
    assert len(capped[0]) == 104 * size + 108
    assert all(capped[2][source] == target for source, target in contacts)
    first_target, grafts, reading = read_comb(rename(capped, rng))
    assert first_target == assignment[0] and not grafts
    decoded = 0
    for triple in reversed(reading):
        decoded = len(DIGITS) * decoded + INDEX[triple]
    recovered = unrank_move(size, decoded, counts)
    assert recovered == move
    assert max(map(len, cycles(residual(assignment, recovered)))) <= length


def main():
    rng = Random(20261212)
    conjugacy_tests = distance_tests = native_tests = 0
    for size in range(1, 7):
        group = tuple(permutations(range(size)))
        counts = stirling_table(size, size)
        assert {rank_move(p, counts) for p in group} == set(range(len(group)))
        assert all(unrank_move(size, rank_move(p, counts), counts) == p for p in group)
        for length in range(1, size + 1):
            conjugacy_tests += verify_minima(size, length, group)
            distance_tests += len(group)
            for assignment in rng.sample(group, min(len(group), 3)):
                native_round_trip(assignment, length, rng)
                native_tests += 1
    for size, length in ((32, 4), (127, 7), (768, 8)):
        assignment = list(range(size))
        rng.shuffle(assignment)
        native_round_trip(assignment, length, rng)
        native_tests += 1
    print(f"{conjugacy_tests} conjugacy-type minima and sparse-class volume checks, "
          f"{distance_tests} full Cayley distances, {native_tests} native register "
          f"round trips through 768 contacts")


if __name__ == "__main__":
    main()
