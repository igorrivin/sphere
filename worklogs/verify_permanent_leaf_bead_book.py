"""Transport named rail beads through independent cuts and arbitrary socket permutations."""

import random
from dataclasses import dataclass
from itertools import pairwise

from verify_renewable_outer_pole_disk import (
    Donor,
    Slot,
    attach_disk_product,
    components,
    labels_in,
    mate,
    rename,
    shift,
    verify_disk,
)
from verify_staggered_two_lane_book import NamedBall, R, join


@dataclass
class BeadSlot(Slot):
    stocks: tuple
    bead_tet: int
    bead_name: int


def seed(a, middle, b, name):
    left = [("a", i) for i in range(a)]
    core = [("d", i) for i in range(middle)]
    right = [("b", i) for i in range(b)]
    rails = ["left", *left, "C", "support C", *core, "F", "support F", *right, "right"]
    cells = [
        (u, v, x, y) for u, v in [("A", "U"), ("U", "V")] for x, y in pairwise(rails)
    ]
    ball = NamedBall(cells)
    ball.layer(("V", "C", "support C", "D"), [("V", "C", "support C")])
    bead = ball.layer(("V", "F", "support F", "tag"), [("V", "F", "support F")])
    all_faces = list(ball.facets())

    def lookup(key):
        i, j = next((i, j) for i, j, f in all_faces if f == set(key))
        return i, j, ball.cells[i]

    def page(x):
        return [
            rename(lookup((u, v, x)), {x: "p"}) for u, v in [("A", "U"), ("U", "V")]
        ]

    banks = tuple([page(x) for x in group] for group in (left, core, right))
    slot = BeadSlot(
        1,
        [page("left"), page("right")],
        [page for group in banks for page in group],
        0,
        lookup("UVC"),
        banks,
        bead,
        name,
    )
    disk = [rename(lookup("CVD"), {"C": 0, "V": 1, "D": 2})]
    state = Donor(ball.tri, disk, [0, 1, 2], [slot])
    verify_disk(state)
    return state


def reflected(a, b, permutation, ranks):
    assert a.rim == b.rim
    states = (a, b)
    shifts = (0, a.tri.size())
    tri = R.Triangulation3(a.tri)
    tri.insertTriangulation(b.tri)
    h = len(a.slots)
    assert sorted(permutation) == list(range(h)) and len(b.slots) == h
    ends = {}
    for side, donor in enumerate(states):
        for n, (slot, rank) in enumerate(zip(donor.slots, ranks[side], strict=True)):
            core = slot.stocks[1]
            ends[side, n] = [
                [
                    shift(occurrence, shifts[side])
                    for occurrence in (f, mate(donor.tri, f))
                ]
                for f in core[rank]
            ]
            for i, j, _ in core[rank]:
                tri.tetrahedron(i + shifts[side]).unjoin(j)
    assert tri.countComponents() == 2 * (h + 1)
    for side, state in enumerate(states):
        (root,) = components(tri, [shift(f, shifts[side]) for f in state.disk])
        leaves = set()
        for slot in state.slots:
            (left,) = components(tri, [shift(f, shifts[side]) for f in slot.halves[0]])
            (right,) = components(tri, [shift(f, shifts[side]) for f in slot.halves[1]])
            bead = tri.tetrahedron(slot.bead_tet + shifts[side]).component().index()
            assert left == root and right == bead and right != root
            leaves.add(bead)
        assert len(leaves) == h
    pairs = list(enumerate(permutation))
    for first, second in pairs:
        for half, rows in enumerate(a.slots[first].halves):
            targets = {labels_in(f): f for f in b.slots[second].halves[1 - half]}
            for f in rows:
                i, j, aa = f
                k, l, bb = targets[labels_in(f)]
                join(
                    (tri.tetrahedron(i), aa, j), (tri.tetrahedron(shifts[1] + k), bb, l)
                )
    parts = tri.triangulateComponents()
    assert tri.isValid() and len(parts) == 2 and all(part.isBall() for part in parts)
    roots = [
        next(iter(components(tri, [shift(f, shifts[s]) for f in d.disk])))
        for s, d in enumerate(states)
    ]
    assert roots[0] != roots[1]
    daughters = {}
    for pair in pairs:
        for side, root in enumerate(roots):
            other = 1 - side
            i, j = pair[side], pair[other]
            current, foreign = states[side].slots[i], states[other].slots[j]
            us, vs = ranks[side][i], ranks[other][j]
            before, alpha, _ = current.stocks
            _, beta, after = foreign.stocks

            def carry(pages, source):
                return [
                    [shift(f, shifts[source]) for f in page] for page in reversed(pages)
                ]

            left = carry(alpha[:us], side)
            seam = [shift(f, shifts[side]) for f in current.halves[0]]
            middle = carry(before, side) + [seam] + carry(after, other)
            right = carry(beta[vs + 1 :], other)
            stocks = (left, middle, right)
            assert all(
                components(tri, page) == {root} for group in stocks for page in group
            )
            tag = foreign.bead_tet + shifts[other]
            assert tri.tetrahedron(tag).component().index() == root
            halves = []
            for source, k in [(side, i), (other, j)]:
                faces = [
                    next(f for f in occurrences if components(tri, [f]) == {root})
                    for occurrences in ends[source, k]
                ]
                assert len(faces) == 2
                halves.append(faces)
            anchor = shift(current.anchor_face, shifts[side])
            daughters[side, current.pole] = (
                halves,
                stocks,
                (side, current.anchor_corner),
                anchor,
                tag,
                foreign.bead_name,
            )
    disk, rim, numbering = attach_disk_product(tri, a.disk, a.rim, shifts[1], b.disk)
    assert tri.isValid() and tri.isBall()
    slots = [
        BeadSlot(
            numbering[key],
            halves,
            [page for group in stocks for page in group],
            numbering[corner],
            anchor,
            stocks,
            tag,
            name,
        )
        for key, (halves, stocks, corner, anchor, tag, name) in sorted(
            daughters.items()
        )
    ]
    result = Donor(tri, disk, rim, slots)
    verify_disk(result)
    assert len({slot.bead_name for slot in slots}) == 2 * h
    assert len({slot.bead_tet for slot in slots}) == 2 * h
    assert sum(len(s.pages) for x in states for s in x.slots) == sum(
        len(s.pages) for s in slots
    )
    return result


if __name__ == "__main__":
    for run in range(3):
        rng = random.Random(100 + run)
        donors = [
            seed(rng.randrange(5), rng.randrange(1, 9), rng.randrange(5), name)
            for name in range(16)
        ]
        count = 0
        while len(donors) > 1:
            outputs = []
            for a, b in zip(donors[::2], donors[1::2], strict=True):
                order = list(range(len(a.slots)))
                rng.shuffle(order)
                ranks = [
                    [rng.randrange(len(slot.stocks[1])) for slot in donor.slots]
                    for donor in (a, b)
                ]
                outputs.append(reflected(a, b, order, ranks))
                count += 2 * len(order)
            donors = outputs
        (result,) = donors
        print(
            f"run {run}: {count} independent cuts, {len(result.slots)} distinct beads, {result.tri.size()} tetrahedra"
        )
