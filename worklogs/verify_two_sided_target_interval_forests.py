"""Check the signed source thresholds and forest projections for interval growth."""

import argparse
from collections import Counter
from itertools import permutations, product

from cap_region_chords import Components, construct_bands


def target_order(sides):
    lo = hi = sum(side == -1 for side in sides)
    targets = [lo]
    for side in sides:
        if side == -1:
            lo -= 1
            targets.append(lo)
        else:
            hi += 1
            targets.append(hi)
    return tuple(targets)


def edge_set(path):
    return list(zip(path, path[1:]))


def trial(sources, sides, native=False):
    n = len(sources)
    targets = target_order(sides)
    signs = (1, *sides)
    matching = [None] * n
    for source, target in zip(sources, targets):
        matching[source] = target
    bands, _ = construct_bands(matching, sources)
    time = {s: i for i, s in enumerate(sources)}
    chord_count = Counter()
    for chord in bands:
        if chord.first_bank is not None and chord.second_bank is not None:
            edge = sorted((time[chord.first_bank // 2], time[chord.second_bank // 2]))
            chord_count[tuple(edge)] += 1
    paths = [
        [j for j in range(i + 1, n) if signs[j] * (sources[j] - sources[i]) > 0]
        for i in range(n)
    ]
    weights = Counter(edge for path in paths for edge in edge_set(path))
    assert chord_count == weights

    for reverse in (False, True):
        parts = Components(n)
        forest = {edge for edge in sorted(weights, key=lambda e: (weights[e], e), reverse=reverse)
                  if parts.join(*edge)}
        for side in (-1, 1):
            proof = Components(n)
            good = set()
            for i in range(n):
                if signs[i] != side:
                    continue
                path = paths[i]
                kept = [k for k, j in enumerate(path) if signs[j] == side]
                for a, b in edge_set(kept):
                    x, y = path[a], path[b]
                    if (x, y) not in good and all(e in forest for e in edge_set(path[a:b + 1])):
                        assert proof.join(x, y)
                        good.add((x, y))
            for i in range(n):
                if signs[i] != side:
                    continue
                path = [j for j in paths[i] if signs[j] == side]
                assert sum(e not in good for e in edge_set(path)) <= sum(
                    e not in forest for e in edge_set(paths[i]))

    if native:
        from verify_pairing_loops_on_the_gu_rim import registered_sphere
        mesh, lengths = registered_sphere(tuple(matching), sources, recognise=False)
        assert mesh.isSphere()
        offset = 24 * n
        owner = {}
        for i, length in enumerate(lengths):
            offset += 64
            owner.update({t: i for t in range(offset, offset + 2 * length)})
            offset += 2 * length + 4
        assert offset == mesh.size()
        counts = Counter()
        for tetrahedron, i in owner.items():
            other = mesh.tetrahedron(tetrahedron).adjacentTetrahedron(3).index()
            if other in owner and i < owner[other]:
                counts[i, owner[other]] += 1
        assert counts == Counter({edge: 4 * w for edge, w in weights.items()})
        return mesh.size()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=6)
    parser.add_argument('--native', action='store_true')
    options = parser.parse_args()
    checked = 0
    for n in range(1, options.through + 1):
        for sources in permutations(range(n)):
            for sides in product((-1, 1), repeat=n - 1):
                trial(sources, sides)
                checked += 1
    print(f'Checked {checked} interval schedules and both sign projections.')
    if options.native:
        fixtures = [
            ((4, 0, 3, 1, 2), (1, -1, 1, -1)),
            ((2, 0, 4, 1, 3), (-1, 1, 1, -1)),
            ((0, 3, 1, 2), (1, -1, -1)),
        ]
        for sources, sides in fixtures:
            print(f'Native shared-face counts verified on {trial(sources, sides, True)} tetrahedra.')


if __name__ == '__main__':
    main()
