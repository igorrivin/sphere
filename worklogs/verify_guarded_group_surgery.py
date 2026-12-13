"""Check the original rim, face order and surgery incidence of the guarded groups."""

from itertools import permutations
from math import factorial


def paired(mates, x, y):
    assert x not in mates and y not in mates and x != y
    mates[x] = y
    mates[y] = x


def check(order, width):
    groups = len(order)
    labels = [(g, j) for g in range(groups) for j in range(width)]
    first_label = (0, width - 1)
    rim_successor = {x: (x[0], (x[1] + 1) % width) for x in labels}
    rim_predecessor = {y: x for x, y in rim_successor.items()}
    group_next = dict(zip(order, order[1:] + order[:1]))
    anchor_cycle = {x: (group_next[x[0]], x[1]) if x[1] == width - 1 else x for x in labels}
    p = {x: anchor_cycle[rim_predecessor[x]] for x in labels}
    chronology = [first_label]
    while p[chronology[-1]] != first_label:
        chronology.append(p[chronology[-1]])
        assert len(chronology) <= len(labels)
    assert len(chronology) == len(labels)

    order_a = [("A", i, side) for i in range(len(labels)) for side in (0, 1)]
    original = order_a[:]
    reference, recorded = {}, {}
    for i, x in enumerate(chronology):
        paired(reference, ("A", i, 0), ("A", i, 1))
        paired(reference, ("B", x, 0), ("B", x, 1))
        for side in (0, 1):
            paired(recorded, ("A", i, side), ("B", x, side))
    for g in range(groups):
        for side in (0, 1):
            left, right = ("l", g, side), ("r", g, side)
            original.extend([left, *(("B", (g, j), side) for j in range(width)), right])
            paired(reference, left, right)
            paired(recorded, left, right)
    successor = dict(zip(original, original[1:] + original[:1]))
    face = {x: successor[recorded[x]] for x in original}
    face_order = [original[0]]
    while face[face_order[-1]] != face_order[0]:
        face_order.append(face[face_order[-1]])
        assert len(face_order) <= len(original)
    assert len(face_order) == len(original)

    positions = {x: i for i, x in enumerate(chronology)}
    expected = []
    for g in order:
        for j in range(width):
            x = (g, j)
            expected.extend([
                ("A", positions[rim_predecessor[x]], 0),
                ("B", x, 0),
                ("A", positions[x], 1),
                ("B", rim_successor[x], 1),
            ])
    first = face_order.index(expected[0])
    face_order = face_order[first:] + face_order[:first]
    assert [x for x in face_order if x[0] in ("A", "B")] == expected

    covered = set()
    for x in labels:
        if x[1] == width - 1:
            continue
        start = face_order.index(("B", x, 0))
        end = face_order.index(("A", positions[x], 0))
        assert start < end
        interval = face_order[start + 1:end]
        assert covered.isdisjoint(interval)
        covered.update(interval)
        assert [v for v in interval if v[0] in ("A", "B")] == [
            ("A", positions[x], 1), ("B", rim_successor[x], 1)
        ]

    # Trace alternating components on the original sites.
    remaining = set(original)
    sizes = []
    while remaining:
        v = next(iter(remaining))
        start = v
        count = 0
        while v in remaining:
            w = recorded[v]
            remaining.remove(v)
            remaining.remove(w)
            count += 1
            v = reference[w]
        assert v == start
        sizes.append(count)
    assert sizes.count(2) == len(labels) and sizes.count(1) == 2 * groups
    return tuple(chronology)


if __name__ == "__main__":
    for width in (2, 3):
        for groups in range(2, 8):
            stocks = {
                check((0,) + rest, width)
                for rest in permutations(range(1, groups))
            }
            assert len(stocks) == factorial(groups - 1)
        print(f"width {width}: all rooted cyclic orders of two through seven groups passed")
