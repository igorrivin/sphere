"""Carry a real boundary disk and all its vertical socket wires across repeated equal-rank cuts."""

import random
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, pairwise

from verify_staggered_two_lane_book import R, build_and_check, join, socket_faces


@dataclass
class Slot:
    pole: int
    halves: list
    pages: list
    anchor_corner: int
    anchor_face: tuple


@dataclass
class Donor:
    tri: object
    disk: list
    rim: list
    slots: list


def labels_in(face):
    _, j, names = face
    return frozenset(v for k, v in enumerate(names) if k != j)


def shift(face, offset):
    i, j, names = face
    return i + offset, j, names


def rename(face, mapping):
    i, j, names = face
    return i, j, tuple(mapping.get(v, v) for v in names)


def actual_vertices(tri, faces):
    return {
        tri.tetrahedron(i).vertex(k).index()
        for i, j, _ in faces
        for k in range(4)
        if k != j
    }


def components(tri, faces):
    return {tri.tetrahedron(i).component().index() for i, _, _ in faces}


def mate(tri, face):
    i, j, names = face
    tet = tri.tetrahedron(i)
    adj = tet.adjacentTetrahedron(j)
    perm = tet.adjacentGluing(j)
    back = [None] * 4
    for k in range(4):
        back[perm[k]] = names[k]
    return adj.index(), perm[j], tuple(back)


def init(length):
    ball = build_and_check(length)
    sides = socket_faces(ball)
    rules = [
        (("UVz", "UzL", "AUL"), {"z": "p", "L": "q"}),
        (("UVQ", "UtQ", "UAt"), {"Q": "p", "t": "q"}),
    ]
    halves = [
        [rename(sides[frozenset(key)], mapping) for key in keys]
        for keys, mapping in rules
    ]
    all_faces = list(ball.facets())
    pages = []
    for x in range(length):
        page = []
        for a, b in [("A", "U"), ("U", "V")]:
            i, j = next((i, j) for i, j, f in all_faces if f == {a, b, x})
            page.append(rename((i, j, ball.cells[i]), {x: "p"}))
        pages.append(page)
    ((i, j),) = [(i, j) for i, j, f in ball.facets(True) if f == set("CDV")]
    disk = [rename((i, j, ball.cells[i]), {"C": 0, "V": 1, "D": 2})]
    ai, aj = next((i, j) for i, j, f in all_faces if f == set("UVC"))
    return Donor(
        ball.tri, disk, [0, 1, 2], [Slot(1, halves, pages, 0, (ai, aj, ball.cells[ai]))]
    )


def verify_disk(donor):
    tri = donor.tri
    chart = {}
    incidence = defaultdict(int)
    for i, j, names in donor.disk:
        tet = tri.tetrahedron(i)
        assert tet.adjacentTetrahedron(j) is None
        corners = [k for k in range(4) if k != j]
        for k in corners:
            assert (
                chart.setdefault(names[k], tet.vertex(k).index())
                == tet.vertex(k).index()
            )
        for a, b in combinations(corners, 2):
            incidence[frozenset((names[a], names[b]))] += 1
    assert len(set(chart.values())) == len(chart)
    perimeter = {frozenset(p) for p in pairwise([*donor.rim, donor.rim[0]])}
    assert {edge for edge, count in incidence.items() if count == 1} == perimeter
    assert set(incidence.values()) <= {1, 2}
    assert len(chart) - len(incidence) + len(donor.disk) == 1
    assert donor.rim[0] not in {s.pole for s in donor.slots}
    assert donor.rim[-1] not in {s.pole for s in donor.slots}
    assert len({s.pole for s in donor.slots}) == len(donor.slots)
    for slot in donor.slots:
        for faces in slot.halves + slot.pages:
            assert actual_vertices(tri, faces) & set(chart.values()) == {
                chart[slot.pole]
            }
            for i, j, names in faces:
                if "V" in labels_in((i, j, names)):
                    assert (
                        tri.tetrahedron(i).vertex(names.index("V")).index()
                        == chart[slot.pole]
                    )
        i, j, names = slot.anchor_face
        tet = tri.tetrahedron(i)
        assert labels_in(slot.anchor_face) == set("UVC")
        assert tet.vertex(names.index("C")).index() == chart[slot.anchor_corner]
        assert tet.vertex(names.index("V")).index() == chart[slot.pole]
        anchor_vc = tet.edge(names.index("V"), names.index("C")).index()
        anchor_uv = tet.edge(names.index("U"), names.index("V")).index()
        disk_vc = set()
        selected_rim = frozenset((slot.pole, slot.anchor_corner))
        assert selected_rim in perimeter
        for fi, fj, f_names in donor.disk:
            if selected_rim <= labels_in((fi, fj, f_names)):
                disk_vc.add(
                    tri.tetrahedron(fi)
                    .edge(f_names.index(slot.pole), f_names.index(slot.anchor_corner))
                    .index()
                )
        assert disk_vc == {anchor_vc}
        for faces in slot.pages + slot.halves:
            matching = set()
            for k, t, local in faces:
                if {"U", "V"} <= labels_in((k, t, local)):
                    matching.add(
                        tri.tetrahedron(k)
                        .edge(local.index("U"), local.index("V"))
                        .index()
                    )
            assert matching == {anchor_uv}
    return chart


def attach_disk_product(tri, disk, rim, offset, other_disk=None):
    facets = defaultdict(list)
    for level, end in enumerate((disk, disk if other_disk is None else other_disk)):
        for face in end:
            mapped = rename(
                shift(face, level * offset), {v: (level, v) for v in labels_in(face)}
            )
            facets[labels_in(mapped)].append(mapped)
    for face in disk:
        a, b, c = sorted(labels_in(face))
        lo = tuple((0, s) for s in (a, b, c))
        hi = tuple((1, s) for s in (a, b, c))
        for cell in [(*lo, hi[2]), (lo[0], lo[1], hi[1], hi[2]), (lo[0], *hi)]:
            tet = tri.newTetrahedron()
            for j in range(4):
                f = tet.index(), j, cell
                facets[labels_in(f)].append(f)
    side = []
    for key, refs in facets.items():
        if len(refs) == 2:
            (i, j, left), (k, t, right) = refs
            join((tri.tetrahedron(i), left, j), (tri.tetrahedron(k), right, t))
        else:
            assert len(refs) == 1
            if {v for _, v in key} != {rim[0], rim[-1]}:
                side.append(refs[0])
    # E' is the side of the prism along the long interval of the old rim.
    # Its new spare edge is the vertical at the first endpoint of that interval.
    rim_pairs = [(0, v) for v in rim] + [(1, v) for v in reversed(rim)]
    numbering = {v: i for i, v in enumerate(rim_pairs)}
    return [rename(f, numbering) for f in side], list(range(len(rim_pairs))), numbering


def step(donor, ranks):
    old = donor.tri
    offset = old.size()
    tri = R.Triangulation3(old)
    tri.insertTriangulation(old)
    h = len(donor.slots)
    for slot, r in zip(donor.slots, ranks, strict=True):
        for i, j, _ in slot.pages[r]:
            for side in (0, offset):
                tri.tetrahedron(i + side).unjoin(j)
    assert tri.isValid() and tri.countComponents() == 2 * (h + 1)
    for slot in donor.slots:
        for half_index, half in enumerate(slot.halves):
            other = {labels_in(f): f for f in slot.halves[1 - half_index]}
            for f in half:
                i, j, left = f
                k, t, right = other[labels_in(f)]
                join(
                    (tri.tetrahedron(i), left, j),
                    (tri.tetrahedron(k + offset), right, t),
                )
    pieces = tri.triangulateComponents()
    assert (
        tri.isValid() and len(pieces) == 2 and all(piece.isBall() for piece in pieces)
    )
    roots = []
    for side in (0, offset):
        (comp,) = components(tri, [shift(f, side) for f in donor.disk])
        roots.append(comp)
    assert len(set(roots)) == 2
    daughters = {}
    for slot, r in zip(donor.slots, ranks, strict=True):
        halves = defaultdict(dict)
        shelves = defaultdict(list)
        for side in (0, 1):
            for rank, page in enumerate(slot.pages):
                faces = [shift(f, side * offset) for f in page]
                if rank != r:
                    (comp,) = components(tri, faces)
                    shelves[comp].append(faces)
                    continue
                for f in page:
                    for occurrence in [f, mate(old, f)]:
                        cut = shift(occurrence, side * offset)
                        (comp,) = components(tri, [cut])
                        halves[comp].setdefault(side, []).append(cut)
        for level, comp in enumerate(roots):
            group = halves[comp]
            assert set(group) == {0, 1} and all(
                len(half) == 2 for half in group.values()
            )
            assert len(shelves[comp]) == len(slot.pages) - 1
            anchor = shift(slot.anchor_face, level * offset)
            assert components(tri, [anchor]) == {comp}
            daughters[level, slot.pole] = (
                [group[0], group[1]],
                shelves[comp],
                (level, slot.anchor_corner),
                anchor,
            )
    before = tri.size()
    disk, rim, numbering = attach_disk_product(tri, donor.disk, donor.rim, offset)
    assert tri.size() - before == 3 * len(donor.disk)
    assert tri.isValid() and tri.isBall()
    slots = [
        Slot(numbering[key], halves, pages, numbering[corner], anchor)
        for key, (halves, pages, corner, anchor) in daughters.items()
    ]
    new = Donor(tri, disk, rim, slots)
    chart = verify_disk(new)
    # The material vertical at every old pole is an interior chord of the new disk.
    for slot in donor.slots:
        v, w = (chart[numbering[lvl, slot.pole]] for lvl in (0, 1))
        genuine = set()
        for i, j, names in disk:
            if not {numbering[0, slot.pole], numbering[1, slot.pole]} <= labels_in(
                (i, j, names)
            ):
                continue
            tet = tri.tetrahedron(i)
            k, t = (names.index(numbering[lvl, slot.pole]) for lvl in (0, 1))
            edge = tet.edge(k, t)
            assert {edge.vertex(s).index() for s in (0, 1)} == {
                v,
                w,
            } and edge.isBoundary()
            genuine.add(edge.index())
        assert len(genuine) == 1
    return new


if __name__ == "__main__":
    trials = 0
    for seed in range(4):
        rng = random.Random(seed)
        donor = init(9)
        verify_disk(donor)
        for level in range(4):
            ranks = [rng.randrange(len(s.pages)) for s in donor.slots]
            donor = step(donor, ranks)
            trials += len(ranks)
        assert len(donor.slots) == 16
        print(
            f"seed {seed}: {donor.tri.size()} tetrahedra, {len(donor.disk)} disk triangles, {len(donor.slots)} sockets"
        )
    print(f"{trials} paired rank cuts checked")
