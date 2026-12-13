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
    return len(walks)


def stirling_counts(n):
    counts = [1]
    for m in range(1, n + 1):
        counts = [
            (counts[k - 1] if k > 0 else 0) + ((m - 1) * counts[k] if k < m else 0)
            for k in range(m + 1)
        ]
    return counts


if __name__ == "__main__":
    total = 0
    for n in range(1, 9):
        census = Counter(check(perm) for perm in permutations(range(n)))
        coefficients = stirling_counts(n + 2)
        for k in range(n + 2):
            numerator = coefficients[k] if k % 2 == (n + 1) % 2 else 0
            assert census[k] * comb(n + 2, 2) == numerator
        assert sum(census.values()) == factorial(n)
        total += sum(census.values())
    print(f"Verified prefixes, dual orders and the face-count distribution on {total} permutations.")
