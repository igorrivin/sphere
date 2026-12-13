"""Check the two-window surgery orbits and the quotient lattice modulo two."""

from collections import Counter
from itertools import product
from math import prod


def perfect_matchings(points):
    if not points:
        yield {}
        return
    first = points[0]
    for i, partner in enumerate(points[1:], 1):
        for rest in perfect_matchings(points[1:i] + points[i + 1:]):
            yield {first: partner, partner: first, **rest}


def cycles(permutation):
    seen = set()
    for i in range(len(permutation)):
        if i in seen:
            continue
        cycle = []
        while i not in seen:
            cycle.append(i)
            seen.add(i)
            i = permutation[i]
        yield cycle


def good_matchings(size):
    infinity = size
    for matching in perfect_matchings(list(range(size + 1))):
        reflection = [matching[i] if matching[i] != infinity else i for i in range(size)]
        permutation = [-r % size for r in reflection]
        shifted = [(p + 1) % size for p in permutation]
        if len(next(cycles(permutation))) == size and len(next(cycles(shifted))) == size:
            yield reflection


def mod_two_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def freely_trivial(word):
    reduced = []
    for letter in word:
        if not letter:
            continue
        if reduced and reduced[-1] == -letter:
            reduced.pop()
        else:
            reduced.append(letter)
    return not reduced


def check_words(reflection, shift):
    size = len(reflection)
    n = 15 * size
    permutation = [-r % size for r in reflection]
    assert len(next(cycles(permutation))) == size
    assert len(next(cycles([(p + 1) % size for p in permutation]))) == size
    inverse = {p: u for u, p in enumerate(permutation)}
    other = [(inverse[u] - 1) % size for u in range(size)]
    names = [0] * size
    for u, partner in enumerate(reflection):
        if u < partner:
            names[u] = u + 1
            names[partner] = -(u + 1)
    assert freely_trivial(names[u] for u in next(cycles(permutation)))
    assert freely_trivial(-names[inverse[z]] for z in next(cycles(other)))

    # Number L_j=2j, R_j=2j+1 around the central clock disk.
    x = list(range(2*n))
    for u in range(size):
        for lane in range(15):
            dest = permutation[u] if lane < 3 else other[u] if 6 <= lane < 9 else u
            left = 2 * (15*u + lane)
            right = 2 * ((15*dest + lane + 1) % n) + 1
            x[left], x[right] = right, left
    w = []
    for u in range(size):
        slot = (x[30*u] - 3) % (2*n)
        slot = (1 - slot) % (2*n)  # A
        slot = (slot - 1) % (2*n)  # C^{-1}
        assert slot % 30 == 0
        w.append(slot // 30)
    assert w == reflection
    shifted = [(p + shift) % size for p in w]
    assert all(shifted[shifted[u]] == u for u in range(size))
    rows = [(1 << size) - 1]  # The one relation in B.
    for orbit in cycles(w):
        if len(orbit) == 2:
            rows.append(sum(1 << u for u in orbit))
    assert size - mod_two_rank(rows) == (size - 1) // 2
    for involution in (w, shifted):
        for orbit in cycles(involution):
            rows.append(sum(1 << u for u in orbit))
    assert size - mod_two_rank(rows) == (shift - 1) // 2


def check_lifts(coarse, degree):
    g = len(coarse)
    representatives = [u for u, v in enumerate(coarse) if u < v]
    fixed = next(u for u, v in enumerate(coarse) if u == v)
    for values in product(range(degree), repeat=len(representatives)):
        s = [0] * g
        for u, value in zip(representatives, values):
            s[u] = s[coarse[u]] = value
        s[fixed] = (-g - sum(s)) % degree
        reflection = [
            coarse[q] + g * ((s[q] - k) % degree)
            for k in range(degree) for q in range(g)
        ]
        check_words(reflection, g)
        check_deferred_edges(coarse, reflection)
        yield 1


def check_deferred_edges(coarse, reflection):
    """Check every local choice without imposing the second singleton relation."""
    g = len(coarse)
    size = len(reflection)
    shifted = [(v + g) % size for v in reflection]
    for residues in cycles(coarse):
        sites = {u for u in range(size) if u % g in residues}
        first = [(u, reflection[u]) for u in sites if u < reflection[u]]
        second = [(u, shifted[u]) for u in sites if u < shifted[u]]
        fixed = [u for u in sites if reflection[u] == u]
        if len(residues) == 1:
            assert len(fixed) == 1
            choices = [None]
        else:
            assert not fixed and len(second) == size // g
            choices = second
        for deferred in choices:
            neighbours = {u: [] for u in sites}
            for u, v in first + [edge for edge in second if edge != deferred]:
                neighbours[u].append(v)
                neighbours[v].append(u)
            assert sum(map(len, neighbours.values())) == 2 * (len(sites) - 1)
            start = fixed[0] if fixed else min(sites)
            signs = {start: 0 if fixed else 1}
            stack = [start]
            while stack:
                u = stack.pop()
                for v in neighbours[u]:
                    if v not in signs:
                        signs[v] = -signs[u]
                        stack.append(v)
                    assert signs[v] == -signs[u]
            assert signs.keys() == sites
            if deferred:
                u, v = deferred
                assert signs[u] == -signs[v] != 0
            else:
                assert all(value == 0 for value in signs.values())


if __name__ == "__main__":
    fixed_counts = Counter()
    for size in (3, 5, 7, 9, 11):
        for reflection in good_matchings(size):
            check_words(reflection, size)
            fixed_counts[size] += 1
        assert fixed_counts[size] >= prod(range(1, size - 1, 2))
    lift_counts = {}
    for g, degree in ((3, 3), (3, 7), (5, 3), (7, 3)):
        lift_counts[g, degree] = sum(
            item for coarse in good_matchings(g) for item in check_lifts(coarse, degree)
        )
        assert lift_counts[g, degree] == fixed_counts[g] * degree**((g - 1)//2)
    print("Fixed-word counts", dict(fixed_counts))
    print("Two-family counts", lift_counts)
