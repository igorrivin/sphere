"""Check physical cap ears and a second split through the old interior pole."""

from collections import defaultdict
from itertools import combinations, pairwise

from verify_independent_book_page_cuts import FaceTable, assemble_cells


def edge(a, b):
    return frozenset((a, b))


def disk_edges(faces):
    incident = defaultdict(list)
    for i, triangle in enumerate(faces):
        for a, b in combinations(triangle, 2):
            incident[edge(a, b)].append(i)
    return incident


def disk_boundary(faces):
    return {e for e, ids in disk_edges(faces).items() if len(ids) == 1}


def shores(faces, path):
    incident = disk_edges(faces)
    barrier = {edge(a, b) for a, b in pairwise(path)}
    assert all(len(incident[e]) == 2 for e in barrier)
    unseen = set(range(len(faces)))
    out = []
    while unseen:
        todo = [unseen.pop()]
        shore = []
        while todo:
            i = todo.pop()
            shore.append(faces[i])
            for a, b in combinations(faces[i], 2):
                e = edge(a, b)
                if e not in barrier:
                    for other in incident[e]:
                        if other in unseen:
                            unseen.remove(other)
                            todo.append(other)
        out.append(shore)
    assert len(out) == 2
    return out


def native_vertex_links(tri, witnesses, apex):
    table = FaceTable(tri, witnesses)
    links = set()
    for tet in tri.tetrahedra():
        ids = [table.names[tet.vertex(i).index()] for i in range(4)]
        if apex in ids:
            links.add(frozenset(x for x in ids if x != apex))
    return links


def prepare_side(tag, n, shoulder, subdivisions):
    bank = [(tag, i) for i in range(n)]
    p, b, z = "p", "b", (tag, "center")
    tail = bank[shoulder:]
    faces = [(p, a, c) for a, c in pairwise(bank[:shoulder + 1])]
    faces.extend((z, a, c) for a, c in pairwise([*tail, b]))
    spine = [p, *((tag, "hub", i) for i in range(subdivisions)), z]
    faces.extend((a, c, rim) for a, c in pairwise(spine) for rim in (tail[0], b))
    return faces, bank, spine


def cap_split(cells, opaque, base, path, prefix, both, add_buffers=True):
    initial, _, _ = assemble_cells(cells)
    assert initial.isBall()
    old_boundary = disk_boundary(base)
    transit = set(path[1:-1])
    assert all(transit.isdisjoint(e) for e in old_boundary)

    out = list(opaque)
    caps = []
    exchanges = []
    division = shores(base, path)
    poles = [(prefix, s, "pole") for s in range(2)]
    out.extend((*poles, a, b) for a, b in pairwise(path))
    for s, shore in enumerate(division):
        apex, root = (prefix, s, "apex"), poles[s]
        start, end = (prefix, s, "start"), (prefix, s, "end")
        cap = [*shore, *((root, a, b) for a, b in pairwise(path)),
               (root, path[0], start), (root, path[-1], end)]
        targets = [(start, path[0])]
        if both:
            targets.append((end, path[-1]))
        for neutral, former in targets:
            rim = disk_boundary(cap)
            neighbour, = [next(iter(e - {former})) for e in rim
                          if former in e and neutral not in e]
            assert neighbour not in (root, *path)
            exchanges.append((apex, former, neutral, neighbour))
            cap.append((neutral, former, neighbour))
            assert all(former not in e for e in disk_boundary(cap))
        cone = [(apex, *f) for f in cap]
        buffer = (apex, root, end, (prefix, s, "buffer"))
        out.extend(cone)
        if add_buffers:
            out.append(buffer)
        caps.append((apex, root, start, end, cap, cone, buffer))

    ear_cells = {frozenset(ear) for ear in exchanges}
    state = [tet for tet in out if frozenset(tet) not in ear_cells]
    for apex, former, neutral, neighbour in exchanges:
        before, _, boundary = assemble_cells(state)
        assert before.isBall()
        assert all(frozenset((apex, former, v)) in boundary for v in (neutral, neighbour))
        state.append((apex, former, neutral, neighbour))
    tri, witnesses, exterior = assemble_cells(out)
    assert tri.isBall() and len(state) == len(out)
    for apex, root, start, end, cap, _, buffer in caps:
        assert {frozenset(f) for f in cap} == native_vertex_links(
            tri, witnesses, apex) - ({frozenset(buffer[1:])} if add_buffers else set())
        assert all(edge(root, v) in disk_edges(cap) for v in path)
        assert frozenset((apex, root, start)) in exterior
        if add_buffers:
            assert frozenset(buffer[1:]) in exterior
        interior = set(path if both else path[:-1])
        assert all(interior.isdisjoint(e) for e in disk_boundary(cap))
    return out, caps


def check(n, m, shoulder, subdivisions, threshold, both):
    left, bank, spine = prepare_side("A", n, shoulder, subdivisions)
    right, _, _ = prepare_side("B", m, 1, 0)
    base = left + right
    buffers = [(tag, "p", "b", "socket") for tag in ("upper A", "upper B")]
    opaque = [(tag, *face) for tag, side in (("lower A", left), ("lower B", right))
              for face in side]
    old = [*opaque, *buffers,
           *((tag, *face) for tag, side in (("upper A", left), ("upper B", right))
             for face in side)]
    path = [*spine, bank[threshold]]
    cells, caps = cap_split(old, opaque, base, path, "first", both)
    # Two old buffers are replaced by two new ones.
    assert len(cells) - len(old) == 3 * (len(path) - 1) + 4 + 2 * (1 + both)
    apex, root, _, _, cap, cone, buffer = next(c for c in caps
                                               if edge("p", bank[1]) in disk_edges(c[4]))
    assert edge("p", bank[1]) in disk_edges(cap)
    second = [root, "p", bank[1]]
    # Remove only this upper cap and its buffer. Keep its sister and every
    # old base incidence while actually splitting it through the old pole.
    remaining = [tet for tet in cells if tet not in cone and tet != buffer]
    out, _ = cap_split([*remaining, *cone], remaining, cap, second, "second", True)
    exterior = assemble_cells(out)[2]
    closed, _, left_over = assemble_cells([*out, *(("close", *f) for f in exterior)])
    assert not left_over and closed.isSphere()


def proxy_fan(length, branch_size):
    line = [("head", i) for i in range(length + 1)]
    patch = [("v", a, b) for a, b in pairwise(line)]
    outside = [("v", line[-1], "back"), ("v", "back", line[0])]
    for j, (a, b) in enumerate(pairwise(line)):
        # These attached triangles do not belong to the purchased fan sector.
        far = b
        for i in range(branch_size):
            tip = ("leaf", j, i)
            outside.append((a, far, tip))
            far = tip
    opaque = [("opaque", *f) for f in [*patch, *outside]]
    old = [*opaque, *(("u", *f) for f in [*patch, *outside])]
    boundary = [*patch, *(("u", a, b) for a, b in pairwise(line)),
                ("u", "v", line[0]), ("u", "v", line[-1])]
    upper = [("u", *f) for f in outside]
    new = [*opaque, *upper, *(("x", *f) for f in boundary)]
    initial, _, original_rim = assemble_cells(old)
    tri, witnesses, rim = assemble_cells(new)
    assert initial.isBall() and tri.isBall() and rim == original_rim
    assert tri.size() - initial.size() == length + 2
    proxy_link = native_vertex_links(tri, witnesses, "x")
    assert proxy_link == {frozenset(f) for f in boundary}
    disk = [*outside, *(("x", a, b) for a, b in pairwise(line)),
            ("x", "v", line[0]), ("x", "v", line[-1])]
    assert native_vertex_links(tri, witnesses, "u") == {frozenset(f) for f in disk}
    if length >= 3:
        degrees = defaultdict(int)
        for endpoints in disk_edges([tuple(f) for f in proxy_link]):
            for a in endpoints:
                degrees[a] += 1
        assert {a for a, deg in degrees.items() if deg == length + 2} == {"u", "v"}
    restored, _, _ = assemble_cells([*opaque, *upper, *(("u", *f) for f in patch)])
    assert restored.isoSig() == initial.isoSig()


if __name__ == "__main__":
    count = 0
    for n, m, shoulder, subdivisions in ((7, 6, 2, 0), (10, 9, 3, 1), (13, 8, 4, 3)):
        for t in range(shoulder + 1, n - 1):
            for both in (False, True):
                check(n, m, shoulder, subdivisions, t, both)
                count += 1
    print(f"{count} first splits and {count} second splits through the recovered interior pole.")
    for length in (1, 2, 3, 8, 12):
        for branch_size in (0, 4, 27):
            proxy_fan(length, branch_size)
    print("15 proxy replacements restored their original opaque-backed balls.")
