"""Check multi-bank guard faces, the leaf eliminations and the unknot readout."""

from collections import Counter
from itertools import pairwise, permutations, product
from math import factorial
from random import Random

from verify_short_cycle_knot_returns import cycles


def guard_pairing(blocks):
    variable_count = sum(map(len, blocks))
    size = 2 * variable_count
    order = list(range(size))
    for block in blocks:
        selected = {2 * site for site in block}
        ordered = [dart for dart in order if dart in selected]
        rotation = dict(zip(ordered, ordered[1:] + ordered[:1]))
        # Cut just before each selected variable; reconnect arrivals via the rotation.
        successor = {a: rotation.get(b, b) for a, b in pairwise(order + order[:1])}
        full, = cycles([successor[i] for i in range(size)])
        order = list(full)
    pairing = {}
    for i, dart in enumerate(order):
        if dart % 2 == 0:
            guard = order[i - 1]
            assert guard % 2 == 1
            pairing[dart] = guard
            pairing[guard] = dart
    return [pairing[i] for i in range(size)]


def inspect_marking(rows):
    row_count = len(rows)
    width = len(rows[0])
    blocks = [[k, *((row + 1) * width + perm[k] for row, perm in enumerate(rows))]
              for k in range(width)]
    mate = guard_pairing(blocks)
    all_faces = cycles([(guard + 1) % len(mate) for guard in mate])
    guard_faces = [face for face in all_faces if face[0] % 2 == 1]
    assert len(guard_faces) == 1 and len(guard_faces[0]) == (row_count + 1) * width
    faces = [[dart // 2 for dart in face] for face in all_faces if face[0] % 2 == 0]
    assert {frozenset(f) for f in faces} == {frozenset(b) for b in blocks}

    radix = 1 << width.bit_length()
    recovered = [[None] * width for _ in rows]
    for face in faces:
        c, = [v for v in face if v < width]
        # The face lists consecutive destinations of the old contacts.
        pos = face.index(c)
        path = face[pos + 1:] + face[:pos + 1]
        arcs = list(pairwise(path))
        for start, end in arcs:
            assert (mate[2 * start] + 1) % len(mate) == 2 * end
        incidences = Counter(v for edge in arcs for v in edge)
        for leaf, neighbour in arcs:
            assert incidences[leaf] == 1
            incidences[leaf] -= 1
            incidences[neighbour] -= 1
        assert not any(incidences.values())

        reading = 0
        for v in path:
            bank, offset = divmod(v, width)
            if bank:
                reading += (offset + 1) * radix ** (bank - 1)
        for bank in range(row_count):
            reading, digit = divmod(reading, radix)
            assert 1 <= digit <= width
            recovered[bank][c] = digit - 1
        assert reading == 0
    assert tuple(map(tuple, recovered)) == tuple(map(tuple, rows))
    return tuple(map(tuple, recovered))


def main():
    total = 0
    for width, row_count in [(3, 2), (4, 2), (2, 4), (3, 4), (2, 6)]:
        all_rows = permutations(range(width))
        outputs = {inspect_marking(rows) for rows in product(all_rows, repeat=row_count)}
        assert len(outputs) == factorial(width) ** row_count
        total += len(outputs)

    rng = Random(362404)
    for width, row_count in [(5, 6), (7, 8), (13, 10), (8, 14)]:
        for _ in range(12):
            rows = [rng.sample(range(width), width) for _ in range(row_count)]
            inspect_marking(rows)
    print(f"{total} exhaustive many-bank inputs; 48 larger guard, "
          "leaf-pruning and mixed-radix checks through 14 partner banks")


if __name__ == "__main__":
    main()
