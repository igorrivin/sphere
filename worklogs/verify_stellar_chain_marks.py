"""Recover colours and an extended padding chain after forgetting vertex numbers."""

from itertools import combinations, permutations
from random import Random


def boundary_subdivision():
    """Barycentric subdivision of the boundary of a four-simplex."""
    return {frozenset(sum(1 << v for v in order[:i]) for i in range(1, 5))
            for order in permutations(range(5))}


def encode(base, lengths):
    tets = set(base)
    fresh = max(max(tet) for tet in tets) + 1
    for original, length in lengths.items():
        current = original
        for _ in range(length):
            tets.remove(current)
            children = [frozenset((current - {v}) | {fresh}) for v in sorted(current)]
            tets.update(children)
            current = children[0]
            fresh += 1
    return tets


def decode(tets):
    weights = dict.fromkeys(tets, 0)
    while True:
        neighbours = {}
        incident = {}
        for tet in weights:
            for v in tet:
                neighbours.setdefault(v, set()).update(tet - {v})
                incident.setdefault(v, []).append(tet)
        tips = [v for v, adjacent in neighbours.items() if len(adjacent) == 4]
        if not tips:
            return weights
        for v in tips:
            old = frozenset(neighbours[v])
            assert old not in weights
            assert {tet - {v} for tet in incident[v]} == {
                frozenset(face) for face in combinations(old, 3)}
            weights[old] = 1 + sum(weights.pop(tet) for tet in incident[v])


def rename(tet, mapping):
    return frozenset(mapping[v] for v in tet)


if __name__ == '__main__':
    rng = Random(17)
    base = boundary_subdivision()
    ordered = sorted(base, key=lambda tet: sorted(tet))
    assert decode(base) == dict.fromkeys(base, 0)
    pad = ordered[-1]
    cases = [{tet: rng.randint(1, 4) for tet in ordered} for _ in range(3)]
    old_totals = [sum(lengths.values()) for lengths in cases]
    target = max(old_totals) + 5
    for lengths, total in zip(cases, old_totals):
        lengths[pad] += target - total
        encoded = encode(base, lengths)
        assert len(encoded) == len(base) + 3 * target
        ids = sorted({v for tet in encoded for v in tet})
        shuffled = ids.copy()
        rng.shuffle(shuffled)
        ids = dict(zip(ids, shuffled))
        recovered = decode({rename(tet, ids) for tet in encoded})
        assert recovered == {rename(tet, ids): w for tet, w in lengths.items()}
        assert sum(w > 4 for w in recovered.values()) == 1
    print(f'All three unlabelled replays recover {len(base)} chamber colours '
          f'and the padding chamber at a common {len(base) + 3 * target} tetrahedra.')
