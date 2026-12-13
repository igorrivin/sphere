"""Check the layer equalities directly on the actual cyclic banks and their lifted graphs."""

from collections import defaultdict
from itertools import permutations, product
from math import gcd
from random import Random


def require(value, description):
    if not value:
        raise AssertionError(description)


def inverse(row):
    result = [0] * len(row)
    for x, y in enumerate(row):
        result[y] = x
    return tuple(result)


def fold(rows, size):
    result = tuple(range(size))
    for row in rows:
        result = tuple(row[x] for x in result)
    return result


def number_of_cycles(row):
    visited = bytearray(len(row))
    cycles = 0
    for x in range(len(row)):
        if not visited[x]:
            cycles += 1
            while not visited[x]:
                visited[x] = 1
                x = row[x]
    return cycles


def sheet_action(rows):
    h = len(rows)
    return tuple(h * rows[i][x] + (i + 1) % h
                 for x in range(len(rows[0])) for i in range(h))


def words_by_products(letters, length):
    size = len(letters[0])
    buckets = defaultdict(list)
    for word in product(letters, repeat=length):
        odd = fold(word[::2], size)
        even = fold(word[1::2], size)
        if odd == even:
            buckets[even, fold(word, size)].append(word)
    return buckets


def check_pair(first, second):
    fibre_size = len(first[0])
    h = len(first) * 2 + 1
    rows = first + tuple(inverse(r) for r in reversed(second)) + (
        tuple((x + 3) % fibre_size for x in range(fibre_size)),)
    pi = sheet_action(rows)
    tau_pi = tuple((x + 1) % len(pi) for x in pi)
    for action, step in ((pi, 3), (tau_pi, 4)):
        for x in range(fibre_size):
            state = h * x + h - 1
            for _ in range(h):
                state = action[state]
            require(state == h * ((x + step) % fibre_size) + h - 1, "wrong fibre return")
        require(number_of_cycles(action) == 1, "bank action has extra cycles")
    return pi


def graph_from_clock(period, blocks, offsets):
    """Construct the phase translates of the original reflection, retaining integer endpoints."""
    total = period * blocks
    residues = {d % period for d in offsets}
    require(len(residues) == len(offsets), "repeated clock edge")
    require(not any(a != c and (a + c - 2*b) % period == 0
                    for a in residues for b in residues for c in residues), "progression")
    rows = [set() for _ in range(total)]
    for u in range(period):
        v = (-u) % period
        if (v - u) % period not in residues:
            continue
        for block in range(blocks):
            for phase in range(period):
                x = (block * period + u + phase) % total
                y = (block * period + v + phase) % total
                rows[x].add(y)
    for x, row in enumerate(rows):
        require(row == {(x + d) % total for d in offsets}, "wrong physical displacement")
    return rows


def random_matching(size, offsets, rng):
    """Find a matching in the displacement graph by a randomized augmenting path algorithm."""
    owners = [-1] * size
    seeds = list(range(size))
    rng.shuffle(seeds)

    def augment(x, seen):
        steps = rng.sample(offsets, len(offsets))
        for step in steps:
            y = (x + step) % size
            if y in seen:
                continue
            seen.add(y)
            if owners[y] == -1 or augment(owners[y], seen):
                owners[y] = x
                return True
        return False

    for x in seeds:
        require(augment(x, set()), "regular graph lacks a matching")
    return inverse(owners)


def exhaustive_product_check():
    choices = tuple(permutations(range(5)))[:8]
    pairs = 0
    unequal = 0
    for words in words_by_products(choices, 4).values():
        for first in words:
            for second in words:
                check_pair(first, second)
                pairs += 1
                unequal += first != second
    require(unequal > 0, "only checked identical words")
    return pairs, unequal


def physical_check(n, p, offsets, rng):
    L = n * p
    h = 9
    bounds = {1 + 2*h} | {1 + sign*h*a for a in offsets for sign in (1, -1)}
    require(gcd(L, 12) == 1, "wrong parity of cycle lengths")
    rows = graph_from_clock(h*n, p, bounds)
    letters = [tuple((x+a) % L for x in range(L)) for a in offsets]
    if L < 300:
        for _ in range(6):
            new = random_matching(L, offsets, rng)
            if new not in letters:
                letters.append(new)
        require(any(len({(v-u) % L for u, v in enumerate(row)}) > 1 for row in letters),
                "missing nontranslation matching")
    samples = [(r, r, s, s) for r in letters for s in letters]
    for i in range(12):
        first = samples[i % len(samples)]
        pi = check_pair(first, first)
        require(all(y in rows[x] for x, y in enumerate(pi)), "illegal large-bank edge")
    return sum(map(len, rows))


if __name__ == "__main__":
    pairs, unequal = exhaustive_product_check()
    rng = Random(2112)
    physical = sum(physical_check(25, p, (6, 20, 22), rng) for p in (1, 5, 7))
    # Long signed displacements in distinct residue classes, with a genuine block crossing.
    physical += physical_check(3535, 5, (10, 212, 616), rng)
    print(f"{pairs} product pairs ({unequal} unequal), {physical} literal lifted edges checked")
