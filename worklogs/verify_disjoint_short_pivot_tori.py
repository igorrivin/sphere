"""Verify the two face cycles, disjoint torus pairs and residual disk for reversed tails."""

from itertools import combinations, permutations
from verify_short_pivot_dipoles import cycle, rotate_to


def verify(mapping):
    n = len(mapping)
    reverse = tuple(reversed(range(n)))
    target = [mapping[j] for j in reverse]
    ncycle = lambda p: len(cycle(p)) == n
    shifted = [(v+1) % n for v in mapping]
    assert ncycle(mapping) and ncycle(shifted)

    # Work with the alphabet (band type, original index, endpoint).
    word = [(kind, i, end) for i in range(n)
            for kind, end in (('a', 0), ('b', 0), ('c', 0), ('a', 1))]
    word += [dart for t in range(n)
             for dart in [('b', reverse[t], 1), ('c', target.index(t), 1)]]

    def faces(row):
        positions = {d: i for i, d in enumerate(row)}
        next_face = [(positions[(name, i, 1-end)]+1) % len(row) for name, i, end in row]
        remaining = set(range(len(row)))
        runs = []
        while remaining:
            walk = cycle(next_face, next(iter(remaining)))
            runs.append([row[i] for i in walk])
            remaining.difference_update(walk)
        return runs

    even, odd = sorted(faces(word), key=lambda f: ('a', 0, 0) not in f)
    assert len(even) == len(odd) == 3*n
    assert rotate_to([i for role, i, _ in even if role == 'a'], 0) == list(range(n))
    donor_b = rotate_to([i for role, i, _ in odd if role == 'b'], 0)
    inverse = [mapping.index(i) for i in range(n)]
    assert donor_b == cycle([reverse[inverse[reverse[i]]] for i in range(n)])

    subword = [d for d in word if d[0] in ('a', 'b')]
    pairs = {(kind, i): sorted([subword.index((kind, i, j)) for j in (0, 1)])
             for kind in ('a', 'b') for i in range(n)}
    for x, y in combinations(pairs, 2):
        l, r = pairs[x]
        hits = sum(l < mark < r for mark in pairs[y])
        assert (hits == 1) == (x[1] == y[1] and x[0] != y[0])
    assert len(faces(subword)) == 1


if __name__ == '__main__':
    for size in (1, 3, 5, 7):
        accepted = 0
        for p in permutations(range(size)):
            if len(cycle(p)) == len(cycle([(v+1) % size for v in p])) == size:
                verify(p)
                accepted += 1
        print(f'{size} torus pairs: verified both marked orders on {accepted} admissible cycles.')
