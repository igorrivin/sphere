"""Check the triangular input window, saved chord and recovered input disks."""

from collections import defaultdict
from itertools import combinations, pairwise

from verify_independent_book_page_cuts import assemble_cells


def donor(label, length):
    rail = [(label, i) for i in range(length + 1)]
    rim = ["p", *rail, "b", "p"]
    center, apex, opaque = [(label, s) for s in ("center", "cap", "opaque")]
    base = [(center, v, w) for v, w in pairwise(rim)]
    upper = [(apex, *t) for t in base] + [(apex, "p", "b", "s")]
    lower = [(opaque, *t) for t in base]
    return rail, center, base, upper, lower


def recover_shores(base, seam):
    by_edge = defaultdict(list)
    for index, triangle in enumerate(base):
        for pair in combinations(triangle, 2):
            by_edge[frozenset(pair)].append(index)
    assert len(by_edge[seam]) == 2
    unseen = set(range(len(base)))
    shores = []
    while unseen:
        reached = {unseen.pop()}
        pending = list(reached)
        while pending:
            index = pending.pop()
            for pair in combinations(base[index], 2):
                edge = frozenset(pair)
                if edge == seam:
                    continue
                for other in by_edge[edge]:
                    if other in unseen:
                        unseen.remove(other)
                        reached.add(other)
                        pending.append(other)
        shores.append({frozenset(base[i]) for i in reached})
    return shores


def check(n, m, t):
    ra, center, left, cap_a, lower_a = donor("A", n)
    _, _, right, cap_b, lower_b = donor("B", m)
    initial = [*cap_a, *lower_a, *cap_b, *lower_b]
    joined, _, exposed = assemble_cells(initial)
    assert joined.isBall() and frozenset(("p", "b", "s")) not in exposed

    path = ["p", center, ra[t]]
    # The first interval on the A rim stops at its t-th site.
    parts = [left[:t+1], [*left[t+1:], *right]]
    u = ("uL", "uR")
    p = ("pL", "pR")
    cells = [*lower_a, *lower_b]
    for i in range(2):
        start, end, buffer = [(i, name) for name in ("start", "end", "buffer")]
        cells.extend((u[i], *tri) for tri in parts[i])
        cells.extend(((u[i], p[i], path[0], start), (u[i], p[i], path[-1], end)))
        cells.append((u[i], p[i], start, buffer))
    for a, b in pairwise((u[0], p[0], p[1], u[1])):
        cells.extend((a, b, v, w) for v, w in pairwise(path))
    tri, witnesses, boundary = assemble_cells(cells)
    assert tri.isBall() and tri.size() - joined.size() == 3*(len(path)-1) + 4
    for i in range(2):
        assert frozenset((p[i], (i, "start"), (i, "buffer"))) in boundary

    # Read the actual link of the middle edge from its incident tetrahedra.
    tet_id, local = witnesses["pR"]
    # The recorded pR appearance need not have pL in the same tetrahedron.
    actual_r = tri.tetrahedron(tet_id).vertex(local).index()
    ids = {}
    for label, (index, slot) in witnesses.items():
        ids[tri.tetrahedron(index).vertex(slot).index()] = label
    assert ids[actual_r] == "pR" and len(ids) == len(witnesses)
    edges = []
    for tet in tri.tetrahedra():
        names = [ids[tet.vertex(k).index()] for k in range(4)]
        if {"pL", "pR"} <= set(names):
            edges.append(frozenset(set(names) - {"pL", "pR"}))
    assert set(edges) == {frozenset(pair) for pair in pairwise(path)}
    role_edges = {frozenset(("p", "b")), frozenset((center, ra[0])),
                  frozenset(("pL", (0, "start"))), frozenset(("pR", (1, "start")))}
    seam, = (edge for edge in role_edges if "p" in edge)
    recovered = recover_shores([*left, *right], seam)
    assert len(recovered) == 2 and all({frozenset(f) for f in s} in recovered for s in (left, right))
    closed, _, exterior = assemble_cells([*cells, *(("closing", *face) for face in boundary)])
    assert not exterior and closed.isSphere()


if __name__ == "__main__":
    checked = 0
    for n, m in ((3, 6), (7, 4), (10, 11)):
        for t in range(1, n):
            check(n, m, t)
            checked += 1
    print(f"{checked} recovered triangular seams with physical middle links, exact input disks and sphere closures.")
