"""Check the original rim, face order and surgery incidence of the guarded groups."""

from itertools import permutations
from math import factorial


def paired(mates, x, y):
    assert x not in mates and y not in mates and x != y
    mates[x] = y
    mates[y] = x


def check_end_guards(order, face_order, recorded, successor, positions):
    """Read both proposed guard closures directly in the full width-two face."""
    expected = []
    for g in order:
        def a(k, side):
            return ("A", positions[g, k], side)

        def b(k, side):
            return ("B", (g, k), side)

        expected.extend([
            a(1, 0), ("r", g, 0), b(0, 0), a(0, 1), b(1, 1),
            a(0, 0), b(1, 0), a(1, 1), ("r", g, 1), b(0, 1),
        ])
    expected.extend(("l", g, side) for g in range(len(order)) for side in (0, 1))
    assert face_order == expected
    index = {x: i for i, x in enumerate(face_order)}
    rows = {("A", i, side): j for j, i in positions.items() for side in (0, 1)}
    rows.update({("B", j, side): j for j in positions for side in (0, 1)})
    # Each group boundary used to cut the face is an actual old rim gap.
    for g in order:
        i = index["A", positions[g, 1], 0]
        assert successor[recorded[face_order[i - 1]]] == face_order[i]
        assert face_order[i][0] == "A"
        assert recorded[face_order[i - 1]][0] in ("r", "A")
    for rank, g in enumerate(order):
        # In the disk cut on the co-cores, the sector between face letters
        # x and y reaches the *original* rim edge recorded[x] -> y.
        numerical = ("l", g, 1)
        first = ("A", positions[g, 1], 0)
        final = ("B", (g, 0), 1)
        previous = face_order[(index[first] - 1) % len(face_order)]
        following = face_order[(index[final] + 1) % len(face_order)]
        assert face_order[index[numerical] - 1] == ("l", g, 0)
        assert successor[("r", g, 0)] == numerical
        expected_start = ("r", len(order) - 1, 1) if rank == 0 else ("A", positions[g, 1] - 1, 1)
        expected_end = ("l", 0, 0) if rank == len(order) - 1 else ("A", positions[g, 0] + 1, 0)
        assert recorded[previous] == expected_start and successor[expected_start] == first
        assert recorded[final] == ("A", positions[g, 0], 1)
        assert following == expected_end and successor[recorded[final]] == following
        for prefix in (True, False):
            side = 0 if prefix else 1
            left, right = ("l", g, side), ("r", g, side)
            assert recorded[left] == right
            start, end = (left, right) if prefix else (right, left)
            i, j = index[start], index[end]
            interior = face_order[i + 1:j] if i < j else face_order[i + 1:] + face_order[:j]
            ordinary = [x for x in interior if x in rows]
            own = [x for x in ordinary if rows[x][0] == g]
            assert own == ([("A", positions[g, 1], 0)] if prefix else [("B", (g, 0), 1)])
            whole_groups = set(order[:rank] if prefix else order[rank + 1:])
            for label in positions:
                if label[0] != g:
                    assert sum(rows[x] == label for x in ordinary) == (4 if label[0] in whole_groups else 0)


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
    if width == 2:
        check_end_guards(order, face_order, recorded, successor, positions)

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
