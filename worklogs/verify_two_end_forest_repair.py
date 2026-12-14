"""Check the forest repair on all pairs of small permutations."""

from itertools import permutations
from math import factorial


def cycles(perm):
    seen = set()
    result = []
    for index in range(len(perm)):
        if index in seen:
            continue
        cycle = []
        while index not in seen:
            seen.add(index)
            cycle.append(index)
            index = perm[index]
        result.append(cycle)
    return result


def nontree_edges(left, right):
    left_cycles, right_cycles = cycles(left), cycles(right)
    left_at = {i: k for k, cycle in enumerate(left_cycles) for i in cycle}
    right_at = {i: len(left_cycles) + k for k, cycle in enumerate(right_cycles) for i in cycle}
    parent = list(range(len(left_cycles) + len(right_cycles)))

    def root(k):
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    rejected = set()
    for i in range(len(left)):
        first, second = root(left_at[i]), root(right_at[i])
        if first == second:
            rejected.add(i)
        else:
            parent[first] = second
    return rejected


def repair(left, right):
    dropped = nontree_edges(left, right)
    fixed = list(range(len(right)))
    for cycle in cycles(right):
        kept = [i for i in cycle if i not in dropped]
        assert kept
        for i, j in zip(kept, kept[1:] + kept[:1]):
            fixed[i] = j
    assert not nontree_edges(left, fixed)
    assert sum(a != b for a, b in zip(right, fixed)) <= 2 * len(dropped)


def near_matchings(sites, singles):
    if not sites:
        if singles == 0:
            yield []
        return
    first, *tail = sites
    if singles:
        for part in near_matchings(tail, singles - 1):
            yield [(first,)] + part
    for index, second in enumerate(tail):
        rest = tail[:index] + tail[index + 1:]
        for part in near_matchings(rest, singles):
            yield [(first, second)] + part


if __name__ == '__main__':
    for n in range(1, 6):
        perms = list(permutations(range(n)))
        for left in perms:
            for right in perms:
                repair(left, right)
        print(f'{n} data holes: all {len(perms)**2} permutation pairs repaired.')

    for r in range(1, 6):
        n = 2 * r
        left = [i ^ 1 for i in range(n)]
        total = successes = 0
        for partition in near_matchings(list(range(n)), 2):
            right = list(range(n))
            for part in partition:
                if len(part) == 2:
                    a, b = part
                    right[a], right[b] = b, a
            total += 1
            successes += not nontree_edges(left, right)
        assert successes == 2**(r-1) * factorial(r)
        assert total == factorial(n) // (2**r * factorial(r-1))
        print(f'{n} data holes: {successes}/{total} second matchings form a path.')
