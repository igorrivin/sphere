"""Check lifetime ordering, birth-port routing and integration of binary columns."""

from itertools import combinations, permutations, product
from math import perm
from random import Random


def relative_order(values):
    return tuple(sorted(range(len(values)), key=values.__getitem__))


def common_pattern(first, second, rng):
    for size in range(min(len(first), len(second)), -1, -1):
        candidates = {}
        for positions in combinations(range(len(first)), size):
            order = relative_order([first[i] for i in positions])
            candidates.setdefault(order, []).append(positions)
        right = list(combinations(range(len(second)), size))
        rng.shuffle(right)
        for positions in right:
            order = relative_order([second[i] for i in positions])
            if order in candidates:
                return tuple(zip(rng.choice(candidates[order]), positions))
    raise AssertionError("The empty pattern must be available")


def master_order(rows):
    precedes = {v: set() for row in rows for v in row}
    for row in rows:
        for x, y in zip(row, row[1:]):
            precedes[y].add(x)
    remaining = set(precedes)
    out = []
    while remaining:
        fresh = [v for v in remaining if not (precedes[v] & remaining)]
        assert fresh
        v = min(fresh)
        out.append(v)
        remaining.remove(v)
    for row in rows:
        assert sorted(row, key=out.index) == row
    return out


def check_arrays(perms, rng):
    source = []
    target = []
    birth_time = {}
    for u, permutation in enumerate(perms):
        items = [None] * len(permutation)
        if u:
            for a, b in common_pattern(perms[u-1], permutation, rng):
                items[b] = source[-1][a]
        for i in range(len(items)):
            if items[i] is None:
                items[i] = len(birth_time)
                birth_time[items[i]] = u
        source.append(items)
        target.append([items[i] for i in relative_order(permutation)])
    # The two total extensions can use very different column orders.
    master_order(source)
    master_order(target)
    birth_ports = []
    input_gather = []
    output_gather = []
    for u in range(len(perms)):
        incoming = [v for v in source[u] if birth_time[v] == u]
        outgoing = [v for v in target[u] if birth_time[v] == u]
        birth_ports.append(tuple(outgoing.index(v) for v in incoming))
        for bank, births, other in ((source, incoming, input_gather),
                                    (target, outgoing, output_gather)):
            other.extend([[(row, bank[row].index(v)) for row in range(len(bank)) if v in bank[row]]
                          for v in births])
    n = 0
    for port in birth_ports:
        for i, k in enumerate(port):
            a = input_gather[n + i]
            b = output_gather[n + k]
            assert len(a) == len(b)
            for (u, x), (v, y) in zip(a, b):
                assert u == v and perms[u][x] == y
        n += len(port)
    assert sum(map(len, input_gather)) == sum(map(len, perms))


def check_derivative(mask, u, m):
    cell = lambda row, col: 0 <= row < u and bool(mask & (1 << (row*m + col)))
    # A rail has its two tips at successive changes in its column.
    updates = [(i, c) for i in range(u+1) for c in range(m) if cell(i-1, c) != cell(i, c)]
    ends = sorted(updates, key=lambda updated: updated[::-1])
    stations = []
    for (a, c), (b, d) in zip(ends[::2], ends[1::2]):
        assert c == d and a < b
        stations.extend((i, c) for i in range(a, b))
    assert stations == [(i, c) for c in range(m) for i in range(u) if cell(i, c)]


def main():
    rng = Random(20261212)
    cases = 0
    for widths in ((2, 3, 2), (3, 3, 3), (4, 3), (3, 4)):
        for array in product(*(permutations(range(b)) for b in widths)):
            check_arrays(array, rng)
            cases += 1
    for _ in range(180):
        widths = [rng.randrange(2, 8) for _ in range(rng.randrange(3, 11))]
        check_arrays([rng.sample(range(b), b) for b in widths], rng)
        cases += 1
    for b in range(1, 7):
        for r in range(1, b+1):
            old = rng.sample(range(b), b)
            survivors = relative_order(old[:b-r])
            options = [p for p in permutations(range(b)) if relative_order(p[:b-r]) == survivors]
            assert len(options) == perm(b, r)
    for mask in range(2**12):
        check_derivative(mask, 4, 3)
    print(f"{cases} arrays recovered from their birth packets, all widths through 6 "
          "for the insertion count, and 4096 integrated supports.")


if __name__ == "__main__":
    main()
