"""Verify the four-spoke wheel, four parallel paths and two loops in register 01.

Run on the JSON emitted by verify_three_edge_permutation_register.py 0 1.
This certificate needs only Python and uses no planarity decision library.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from syncplan_link_rotations import link_edges


FACES = (
    58, 60, 70, 71, 73, 78, 85, 87, 88, 89, 92, 131, 132, 137, 138, 139, 140,
    143, 174, 176, 185, 187, 189, 190, 191, 220, 221, 226, 227, 228, 229, 230,
    231, 232, 233,
)


def suppress_link_paths(mesh, material_vertex):
    corners = link_edges({**mesh, "faces": [mesh["faces"][i] for i in FACES]})
    incidence, twin = defaultdict(set), {}
    for a, side_a, b, side_b in corners:
        if mesh["edges"][a // 2][a % 2] == material_vertex:
            incidence[a].add(side_a)
            incidence[b].add(side_b)
            twin[a, side_a], twin[b, side_b] = (b, side_b), (a, side_a)
    used, paths = set(), []
    for first, ports in incidence.items():
        if len(ports) == 2:
            continue
        for side in ports:
            if (first, side) in used:
                continue
            dart = first, side
            while True:
                used.add(dart)
                vertex, incoming = twin[dart]
                used.add((vertex, incoming))
                if len(incidence[vertex]) != 2:
                    break
                next_side, = incidence[vertex] - {incoming}
                dart = vertex, next_side
            paths.append(((first, FACES[side // 3]), (vertex, FACES[incoming // 3])))
    return paths


def check(mesh):
    if mesh["edges"][8] != [1, 4] or mesh["edges"][10] != [3, 4]:
        raise ValueError("the input uses different edge numbering")
    wheel = suppress_link_paths(mesh, 1)
    tips, contacts = {}, set()
    for left, right in wheel:
        if left[0] == 16 or right[0] == 16:
            hub, tip = (left, right) if left[0] == 16 else (right, left)
            tips[hub[1]] = tip[0]
        else:
            contacts.add(frozenset((left[0], right[0])))
    ring = (71, 140, 85, 174)
    assert set(tips) == set(ring) and len(set(tips.values())) == 4
    assert all(frozenset((tips[r], tips[ring[i - 1]])) in contacts for i, r in enumerate(ring))

    middle = suppress_link_paths(mesh, 4)
    transfer = {}
    for left, right in middle:
        if left[0] == 21:
            left, right = right, left
        assert (left[0], right[0]) == (17, 21)
        transfer[left[1]] = right[1]
    assert transfer == {71: 228, 85: 87, 140: 229, 174: 176}

    far = suppress_link_paths(mesh, 3)
    loops = {frozenset((left[1], right[1])) for left, right in far if left[0] == right[0] == 20}
    assert loops == {frozenset((87, 228)), frozenset((176, 229))}
    opposite = frozenset((transfer[ring[0]], transfer[ring[2]]))
    assert opposite in loops
    print("The four-spoke wheel forces the two ends of a loop to alternate with the other loop.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to check the certificate.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    check(json.loads(parser.parse_args().input.read_text()))
