"""Check three free bases of a reflected dessin and the white-disk sphere test."""

from collections import Counter
from functools import cache
from math import comb


def inverse(word):
    return tuple(-letter for letter in reversed(word))


def product(*words):
    result = []
    for word in words:
        for letter in word:
            if result and result[-1] == -letter:
                result.pop()
            else:
                result.append(letter)
    return tuple(result)


def cycles(permutation):
    unseen = set(range(len(permutation)))
    result = []
    while unseen:
        site = min(unseen)
        cycle = []
        while site in unseen:
            cycle.append(site)
            unseen.remove(site)
            site = permutation[site]
        result.append(cycle)
    return result


def perfect_matchings(sites):
    if not sites:
        yield ()
        return
    first = sites[0]
    for i in range(1, len(sites)):
        for rest in perfect_matchings(sites[1:i] + sites[i + 1 :]):
            yield ((first, sites[i]),) + rest


def full_reflected_inputs(n):
    for fixed in range(n):
        other = tuple(u for u in range(n) if u != fixed)
        for pairs in perfect_matchings(other):
            r = list(range(n))
            for a, b in pairs:
                r[a], r[b] = b, a
            p = [(-z) % n for z in r]
            k = [0] * n
            for u, v in enumerate(p):
                k[(v + 1) % n] = u
            if len(cycles(p)) == len(cycles(k)) == 1:
                yield r, p, k


def verify_chart(p_letters, rotation, root, increments, step, partner, reflection):
    """Transport actual words in the p basis, then reconstruct the original basis."""
    n = len(p_letters)
    potentials = {root: ()}
    u = root
    for _ in range(n):
        v = rotation[u]
        new_word = product(potentials[u], increments[u])
        if v in potentials:
            assert potentials[v] == new_word
        potentials[v] = new_word
        u = v
    assert len(potentials) == n
    assert all(potentials[u] == potentials[reflection[u]] for u in range(n))

    crossings = [product(potentials[u], inverse(potentials[(u + step) % n]))
                 for u in range(n)]
    symbols = [() for _ in range(n)]
    basis = {}
    for u, v in enumerate(partner):
        assert crossings[v] == inverse(crossings[u])
        if u < v:
            letter = len(basis) + 1
            basis[letter] = crossings[u]
            symbols[u], symbols[v] = (letter,), (-letter,)
        if u == v:
            assert not crossings[u]
    assert len(basis) == (n - 1) // 2

    symbolic_potential = {root: ()}
    u = root
    for _ in range(n):
        v = (u + step) % n
        new_word = product(inverse(symbols[u]), symbolic_potential[u])
        if v in symbolic_potential:
            assert symbolic_potential[v] == new_word
        symbolic_potential[v] = new_word
        u = v
    for u, v in enumerate(rotation):
        symbolic_increment = product(inverse(symbolic_potential[u]), symbolic_potential[v])
        evaluated = product(*(basis[l] if l > 0 else inverse(basis[-l])
                              for l in symbolic_increment))
        assert evaluated == increments[u]


@cache
def noncrossing_pairs(slots):
    if not slots:
        return ((),)
    result = []
    for j in range(1, len(slots), 2):
        for inside in noncrossing_pairs(slots[1:j]):
            for outside in noncrossing_pairs(slots[j + 1:]):
                result.append(((slots[0], slots[j]),) + inside + outside)
    return tuple(result)


def white_chart_count(k, s):
    n = len(k)
    g = (n - 1) // 2
    order = cycles(k)[0]
    # Even physical slots carry plus signs, odd slots carry minus signs.
    slot_sites = [label for u in order for label in (u, (u - 1) % n)]
    matchings = noncrossing_pairs(tuple(range(2 * n)))
    assert len(matchings) == comb(2 * n, n) // (n + 1)
    spheres = 0
    for matching in matchings:
        l = [None] * n
        d = [None] * n
        for a, b in matching:
            left, right = (a, b) if a % 2 else (b, a)
            assert left % 2 and not right % 2
            l[slot_sites[left]] = slot_sites[right]
            d[order[left // 2]] = order[right // 2]
        assert all(d[(u + 1) % n] == l[u] for u in range(n))
        right_cycles = cycles(l)
        if len(right_cycles) != g + 1:
            continue
        # Test the actual tree by leaf deletion, independently of the long-cycle test.
        vertex_sets = [set(c) for c in cycles(s) + right_cycles]
        active = set(range(n))
        while True:
            leaves = [next(iter(c)) for c in vertex_sets if len(c) == 1]
            if not leaves:
                break
            active.difference_update(leaves)
            for c in vertex_sets:
                c.difference_update(leaves)
        full_return = len(cycles([l[s[u]] for u in range(n)])) == 1
        assert (not active) == full_return
        spheres += full_return
    return spheres


def main():
    for n in (1, 3, 5, 7, 9):
        s = [(-u) % n for u in range(n)]
        reflected = [(1 - u) % n for u in range(n)]
        results = Counter()
        for r, p, k in full_reflected_inputs(n):
            results["inputs"] += 1
            letters = [() for _ in range(n)]
            for u, v in enumerate(r):
                if u < v:
                    letters[u], letters[v] = (u + 1,), (-u - 1,)
            black_root = next(u for u in range(n) if s[u] == u)
            white_root = next(u for u in range(n) if reflected[u] == u)
            verify_chart(letters, k, white_root, [inverse(letters[v]) for v in k],
                         1, s, reflected)
            verify_chart(letters, p, black_root, letters, -1, reflected, s)
            if n <= 7:
                hits = white_chart_count(k, s)
                results["accepted inputs"] += hits > 0
                results["sphere charts"] += hits
        print(n, dict(results))


if __name__ == "__main__":
    main()
