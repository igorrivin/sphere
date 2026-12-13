"""Check the fixed-bank dihedral family and its two sector decoders."""

from collections import Counter
from itertools import permutations, product
from random import Random

from verify_calibrated_dihedral_sphere_covers import (
    action,
    decode_groups,
    run_grouped_braid,
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def describe(k, targets):
    m = 80 * k + 1
    rows = []
    for j, u in enumerate(targets):
        b = 15 * k + j
        i, v = u - b, u - 2 * b
        require(20 * k <= u < 24 * k and 4 * k < i < 9 * k, "positive bank or phase")
        require(-12 * k < v < -6 * k, "negative bank")
        require(15 * k <= b <= u <= 24 * k and -16 * k <= -b <= v <= -6 * k,
                "access left its sector")
        require((2 * i - u) % m == v % m, "reflected mate")
        require((u - v) * pow(2, -1, m) % m == b, "anonymous pair inverse")
        require(u == v + 2 * b and i == v + b, "negative sector inverse")
        rows.append((b, u, v, i))
    for column in zip(*rows):
        require(len(set(column)) == len(rows), "reused anchor")
    return rows


def possible(k, targets):
    used_u = set(targets)
    used_i = {u - (15 * k + j) for j, u in enumerate(targets)}
    used_v = {u - 2 * (15 * k + j) for j, u in enumerate(targets)}
    b = 15 * k + len(targets)
    choices = [u for u in range(20 * k, 24 * k)
               if u not in used_u and u - b not in used_i and u - 2 * b not in used_v]
    require(len(choices) >= 4 * k - 3 * len(targets), "greedy lower bound")
    return choices


def anchors(rows):
    return tuple(tuple(sorted(column)) for column in zip(*rows))


def exhaust(k):
    fibres = Counter()

    def visit(targets):
        if len(targets) == k:
            rows = describe(k, targets)
            fibres[anchors(rows)] += 1
            return
        for u in possible(k, targets):
            visit((*targets, u))

    visit(())
    total = sum(fibres.values())
    require(total >= k**k and len(fibres) <= 2**(15 * k), "stock estimate")
    require(max(fibres.values()) * len(fibres) >= total, "pigeonhole")
    return total


def switching_pair():
    # Toggling one summand preserves one of the four projections.
    steps = ((2, 0), (0, 11), (1, 1), (4, 8))
    parities = [[], []]
    for bits in product(range(2), repeat=4):
        x = sum(bit * dx for bit, (dx, _) in zip(bits, steps))
        y = sum(bit * dy for bit, (_, dy) in zip(bits, steps))
        parities[sum(bits) % 2].append((x, 160 + y))
    rows_by_parity = []
    for points in parities:
        points.sort()
        require([x for x, _ in points] == list(range(8)), "row coverage")
        rows_by_parity.append(describe(8, [u for _, u in points]))
    left, right = rows_by_parity
    require(anchors(left) == anchors(right), "four anchor sets changed")
    require(left != right, "missing switching partner")
    return [[u for _, u, _, _ in rows] for rows in rows_by_parity]


def universal_phases(perm):
    k = len(perm)
    groups = {i: [(14 * k + i, -14 * k + i)] for i in range(4 * k + 1, 6 * k)}
    for j, target in enumerate(perm):
        b = 15 * k + j
        u = 20 * k + target
        groups[u - b].append((u, u - 2 * b))

    decoded = {}
    for phase, pairs in groups.items():
        endpoints = set()
        for u, v in pairs:
            require(u + v == 2 * phase, "grouped reflection")
            require(u not in endpoints and v not in endpoints, "overlapping grouped tests")
            endpoints.update((u, v))
            if 20 * k <= u < 21 * k:
                b = (u - v) // 2
                decoded[b - 15 * k] = u - 20 * k
    require(sum(map(len, groups.values())) == 3 * k - 1, "universal degree")
    require(tuple(decoded[j] for j in range(k)) == perm, "universal bank permutation")
    return groups


def replay(k, rng):
    targets = []
    for _ in range(k):
        targets.append(rng.choice(possible(k, targets)))
    rows = describe(k, targets)
    m = 80 * k + 1
    # The Artin checker uses the sheet path order. Convert the cycle coordinates
    # based at A's unique fixed point before running its anonymous inverse.
    a = action(m, [(j, j + 1) for j in range(0, m - 1, 2)])
    b = action(m, [(j, j + 1) for j in range(1, m - 1, 2)])
    sheets = [m - 1]
    for _ in range(m - 1):
        sheets.append(a[b[sheets[-1]]])
    require(len(set(sheets)) == m and a[sheets[0]] == sheets[0], "cycle coordinates")
    groups = [[] for _ in range(m)]
    for _, u, v, i in rows:
        groups[i].append(tuple(sorted((sheets[u % m], sheets[v % m]))))
    groups = tuple(tuple(group) for group in groups)
    matrix, crossings = run_grouped_braid(m, groups)
    for _ in range(3):
        require(decode_groups(matrix, m, rng) == groups, "anonymous Artin inverse")
    return crossings


def main():
    rng = Random(20261213)
    for k in range(1, 5):
        print(f"k={k}, {exhaust(k)} admissible placements")
    print("two distinct placements with all four sets fixed:", switching_pair())
    for k in range(1, 8):
        for perm in permutations(range(k)):
            universal_phases(perm)
    print("all universal bank permutations through width seven decoded")
    for k in (1, 2):
        print(f"k={k}, {replay(k, rng)} checked crossings with idle phases included")


if __name__ == "__main__":
    main()
