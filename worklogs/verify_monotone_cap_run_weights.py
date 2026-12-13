"""Compare the chronological formula for cap runs to the boundary-chord update."""

import argparse
from collections import Counter
from itertools import permutations

from cap_region_chords import Components, construct_bands


def chronological_weights(permutation):
    size = len(permutation)
    times = [0] * size
    for time, rank in enumerate(permutation):
        times[rank] = time
    weights = Counter()
    for left in range(size):
        last_between = -1
        for right in range(left + 1, size):
            until = min(times[left], times[right])
            weight = sum(rank < left for rank in permutation[last_between + 1:until])
            if weight:
                weights[left, right] = weight
            last_between = max(last_between, times[right])
    return weights


def chord_weights(permutation, order):
    bands, _ = construct_bands(permutation, order)
    weights = Counter()
    for band in bands:
        if band.first_bank is None or band.second_bank is None:
            continue
        endpoints = sorted((permutation[band.first_bank // 2], permutation[band.second_bank // 2]))
        for bank, rank in ((band.first_bank, permutation[band.first_bank // 2]),
                           (band.second_bank, permutation[band.second_bank // 2])):
            assert bank % 2 == int(rank == endpoints[1])
        weights[tuple(endpoints)] += 1
    return weights


def colour_units(permutation):
    units = {}
    for i, rank in enumerate(permutation):
        active = sorted(j for j in permutation[i + 1:] if j > rank)
        units[rank] = set(zip(active, active[1:]))
    return units


def projected_forest(permutation, guard, forest, units):
    short = tuple(x for x in permutation if x != guard)
    simplified = colour_units(short)
    parts = Components(len(permutation))
    edges = set()
    for rank, pairs in simplified.items():
        for x, y in pairs:
            path = {(x, y)} if (x, y) in units[rank] else {(x, guard), (guard, y)}
            assert path <= units[rank]
            if path <= forest and (x, y) not in edges:
                assert parts.join(x, y)
                edges.add((x, y))
    for rank in short:
        assert len(simplified[rank] - edges) <= len(units[rank] - forest)


def threshold_pattern(k):
    m = 2 * k + 1
    triples = [tuple(range(2 + 3 * j, 5 + 3 * j)) for j in range(m)]
    pattern = [0, *(b for a, b, c in triples), 1]
    pattern.extend(rank for a, b, c in triples for rank in (a, c))
    units = colour_units(pattern)
    for a, b, c in triples:
        assert {(a, b), (b, c)} <= units[0] and (a, c) in units[1]
    return pattern


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=7)
    limit = parser.parse_args().through
    checked = projections = 0
    for k in range(10):
        assert len(threshold_pattern(k)) == 6 * k + 5
    for n in range(1, limit + 1):
        for p in permutations(range(n)):
            weights = chronological_weights(p)
            assert weights == chord_weights(p, range(n))
            assert weights == chord_weights(p, sorted(range(n), key=p.__getitem__))
            guarded = tuple(x for i, y in enumerate(p) for x in (2 * n - 1 - i, y))
            guarded_low = {edge: w for edge, w in chronological_weights(guarded).items()
                           if edge[1] < n}
            assert guarded_low == weights
            units = colour_units(p)
            assert Counter(edge for elements in units.values() for edge in elements) == weights
            for backwards in (False, True):
                forest = set()
                components = Components(n)
                for edge in sorted(weights, key=lambda e: (weights[e], e), reverse=backwards):
                    if components.join(*edge):
                        forest.add(edge)
                for guard in p:
                    projected_forest(p, guard, forest, units)
                    projections += 1
            checked += 1
    print(f'Checked {checked} permutations in both increasing schedules, bank labels, and guarded low weights.')
    print(f'Checked {projections} colourwise forest projections and 10 threshold patterns.')


if __name__ == '__main__':
    main()
