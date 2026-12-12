"""Recover anonymous block records from unordered integer linking spectra."""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb, gcd
from random import Random


def vectors(size):
    # Applying a new shear on the left lists all products of the next length.
    layer = [(1, 1)]
    while len(layer) < size:
        layer = [(x + y, y) for x, y in layer] + [(x, x + y) for x, y in layer]
    assert len(set(layer)) == len(layer)
    return sorted(layer[:size])


def windings(rounds, letters):
    if not rounds:
        return []
    catalogue = vectors(letters)
    step = (letters - 1).bit_length() + 5
    r, s = 0, 1
    seen = {1, 2}
    weights = []
    for _ in range(rounds):
        for _ in range(step):
            r, s = 2 * r + s, r + s
        labels = [r * x + s * y for x, y in catalogue]
        assert len(set(labels)) == letters and min(labels) > max(seen)
        weights.append(labels)
        seen.update(labels)
    return weights


def read_spectra(radial, choices, letters, rng):
    q = len(radial)
    slopes = vectors(q)
    ranks = {j: k for k, j in enumerate(radial)}
    rounds = windings(len(choices), letters)
    sites = [(j, w) for j in range(q) for w in (1, 2)]
    for choices_at_time, labels in zip(choices, rounds):
        sites.extend((j, labels[letter]) for j, letter in enumerate(choices_at_time))
    rng.shuffle(sites)
    coordinates = []
    for j, w in sites:
        a, b = slopes[j]
        coordinates.append((w * a, w * b))

    # Within-branch entries are deliberately blank: the decoder cannot use them.
    linking = {}
    for i, j in combinations(range(len(sites)), 2):
        left, w = sites[i]
        right, v = sites[j]
        if left != right:
            inner, outer = sorted((left, right), key=ranks.get)
            linking[i, j] = w * v * slopes[inner][1] * slopes[outer][0]

    observed = []
    for x, y in coordinates:
        w = gcd(x, y)
        observed.append((slopes.index((x // w, y // w)), w))
    first_sites = [i for i, (_, w) in enumerate(observed) if w == 1]
    from_inner = Counter()
    for u, v in combinations(sorted(first_sites), 2):
        j, k = observed[u][0], observed[v][0]
        if linking[u, v] == slopes[j][1] * slopes[k][0]:
            from_inner[k] += 1
        else:
            assert linking[u, v] == slopes[k][1] * slopes[j][0]
            from_inner[j] += 1
    recovered_order = tuple(sorted(range(q), key=lambda j: from_inner[j]))
    assert recovered_order == tuple(radial)
    code = list(recovered_order) + list(range(q))
    for labels, assignment in zip(rounds, choices):
        row = sorted((labels.index(w), j) for j, w in observed if w in labels)
        assert [letter for letter, _ in row] == [k for k in range(letters) for _ in range(q // letters)]
        assert tuple(k for k, _ in sorted(row, key=lambda item: item[1])) == tuple(assignment)
        code.extend(j for _, j in row)
    assert 1 + sum(j != k for j, k in zip(code, code[1:])) >= len(code) - len(choices) - 1
    return tuple(code)


if __name__ == "__main__":
    rng = Random(20261212)
    q = 4
    patterns = []
    for subset in combinations(range(q), q // 2):
        patterns.append(tuple(int(j not in subset) for j in range(q)))
    reports = {
        read_spectra(order, choices, 2, rng)
        for order in permutations(range(q)) for choices in product(patterns, repeat=2)
    }
    assert len(reports) == 24 * comb(4, 2) ** 2
    larger = 0
    for q, letters, rounds in ((12, 3, 4), (20, 5, 6), (32, 8, 5)):
        for _ in range(8):
            choices = []
            for t in range(rounds):
                row = [j % letters for j in range(q)]
                rng.shuffle(row)
                choices.append(row)
            read_spectra(rng.sample(range(q), q), choices, letters, rng)
            larger += 1
    print(f"{len(reports)} distinct small partitions from shuffled spectra; {larger} larger radial and winding checks")
