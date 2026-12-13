"""Check the two bank conventions and the shortest one-face prefix."""

from collections import Counter
from itertools import permutations
from math import comb, factorial


def face_walks(rim, mates):
    successor = dict(zip(rim, rim[1:] + rim[:1], strict=True))
    unseen = set(rim)
    walks = []
    for start in rim:
        if start not in unseen:
            continue
        walk = []
        site = start
        while site in unseen:
            unseen.remove(site)
            walk.append(site)
            site = successor[mates[site]]
        assert site == start
        walks.append(walk)
    return walks


def add_pairs(mates, pairs):
    for a, b in pairs:
        mates[a] = b
        mates[b] = a


def check(perm):
    n = len(perm)
    sources = list(range(n))
    targets = list(range(n, 2 * n))
    mates = {}
    add_pairs(mates, ((i, targets[j]) for i, j in enumerate(perm)))
    walks = face_walks(sources + targets, mates)
    chosen = {min(walk) for walk in walks if targets[0] not in walk}
    assert chosen <= set(sources) and len(chosen) == len(walks) - 1

    first_bank = []
    new_targets = []
    extended = mates.copy()
    for i in sources:
        if i in chosen:
            new_source, new_target = 2 * n + i, 3 * n + i
            add_pairs(extended, [(new_source, new_target)])
            first_bank.append(new_source)
            new_targets.append(new_target)
        first_bank.append(i)
    assert len(face_walks(first_bank + new_targets[::-1] + targets, extended)) == 1

    before = [2 * n + i for i in sources]
    after = [3 * n + i for i in sources]
    enclosed = mates.copy()
    add_pairs(enclosed, zip(before, after, strict=True))
    rim = [x for i in sources for x in (before[i], i, after[i])] + targets
    (dual_rim,) = face_walks(rim, enclosed)
    expected = before.copy()
    for j in targets:
        i = mates[j]
        expected.extend([j, after[i], i])
    assert dual_rim == expected
    sentinel_mates = mates.copy()
    add_pairs(sentinel_mates, [(2 * n, 2 * n + 1)])
    sentinel_rim = [2 * n] + sources + [2 * n + 1] + targets
    return len(walks), len(face_walks(sentinel_rim, sentinel_mates))


def stirling_counts(n):
    counts = [1]
    for m in range(1, n + 1):
        counts = [
            (counts[k - 1] if k > 0 else 0) + ((m - 1) * counts[k] if k < m else 0)
            for k in range(m + 1)
        ]
    return counts


def check_relative_orbits(n):
    p = n // 2
    for mask in range(1, 1 << p):
        parity = Counter()
        for perm in permutations(range(n)):
            first_bank = list(range(n))
            mates = {}
            add_pairs(mates, ((i, n + j) for i, j in enumerate(perm)))
            full = face_walks(first_bank + list(range(n, 2 * n)), mates)
            orbit = list(perm)
            for j in range(p):
                if mask & (1 << j):
                    i = 2 * j
                    orbit[i:i + 2] = sorted(orbit[i:i + 2])
            parity[tuple(orbit)] ^= int(len(full) == 1)
        for perm, odd in parity.items():
            seed = [i for i in range(n) if not mask & (1 << (i // 2))]
            mates = {}
            add_pairs(mates, ((i, n + perm[i]) for i in seed))
            targets = sorted(n + perm[i] for i in seed)
            assert odd == (not seed or len(face_walks(seed + targets, mates)) == 1)


if __name__ == "__main__":
    total = 0
    for n in range(1, 9):
        census = Counter()
        sentinel_accepted = 0
        successful_masks = Counter()
        for perm in permutations(range(n)):
            faces, sentinel_faces = check(perm)
            census[faces] += 1
            sentinel_accepted += sentinel_faces == 1
            if n % 2 == 0:
                orbit = tuple(tuple(sorted(perm[i:i + 2])) for i in range(0, n, 2))
                successful_masks[orbit] += faces == 1
        coefficients = stirling_counts(n + 2)
        for k in range(n + 2):
            numerator = coefficients[k] if k % 2 == (n + 1) % 2 else 0
            assert census[k] * comb(n + 2, 2) == numerator
        assert sum(census.values()) == factorial(n)
        if n % 2:
            assert sentinel_accepted * (n + 1) == 2 * factorial(n)
        else:
            assert census[1] * (n + 2) == 2 * factorial(n)
            assert len(successful_masks) * 2 ** (n // 2) == factorial(n)
            assert all(count % 2 == 1 for count in successful_masks.values())
            if n <= 6:
                check_relative_orbits(n)
        total += sum(census.values())
    print(f"Verified prefixes, dual orders, face counts and adjacent-swap orbits through {total} permutations.")
