"""Check two ways to reopen a compressed interval while retaining its receipt."""

from collections import Counter

from verify_independent_book_page_cuts import FaceTable, assemble_cells, rim_edges
from verify_pushed_chord_link_paths import link_arcs, passage
from verify_single_carrier_receipt_reset import replace

Q, R, P = -3, -2, -1


def edges_named(tri, refs, a, b):
    names = FaceTable(tri, refs).names
    return [
        edge
        for edge in tri.edges()
        if {names[edge.vertex(j).index()] for j in (0, 1)} == {a, b}
    ]


def active_rim_edge(tri, refs, a, b):
    graph, roles = link_arcs(tri, refs, Q)
    (left,) = (e for e, name in roles.items() if name == a)
    (right,) = (e for e, name in roles.items() if name == b)
    (arc,) = (arc for j, arc in graph[left] if j == right)
    tet, _, _, i, j = arc
    return tri.tetrahedron(tet).edge(i, j)


def fan_sites(tri, refs, pole):
    graph, roles = link_arcs(tri, refs, Q)
    return {
        edge: {roles[n] for n, _ in graph[edge] if roles[n] >= 0}
        for edge, name in roles.items()
        if name == pole
    }


def retire(tri, refs, receipts, start, x):
    (axis,) = edges_named(tri, refs, Q, x)
    (fan,) = edges_named(tri, refs, Q, start)
    degree = axis.degree()
    return (*replace(tri, refs, Q, x, axis.index(), fan.index(), receipts), degree)


def reopen(tri, refs, receipts, start, x, end, use_apex):
    axis = active_rim_edge(tri, refs, start, end)
    degree = axis.degree()
    centre = Q if use_apex and degree > 4 else x
    incident = {emb.simplex().index() for emb in axis.embeddings()}
    (fan,) = (
        e
        for e in edges_named(tri, refs, start, centre)
        if any(emb.simplex().index() in incident for emb in e.embeddings())
    )
    return (
        *replace(tri, refs, start, end, axis.index(), fan.index(), receipts),
        degree,
    )


def park(tri, refs, w, g, y):
    graph, names = link_arcs(tri, refs, g)
    inv = {name: germ for germ, name in names.items()}
    gate = next(arc for j, arc in graph[inv[w]] if j == inv[P])
    leg = next(arc for j, arc in graph[inv[P]] if j == inv[y])
    old = tri.size()
    passage(tri, gate, leg)
    table = FaceTable(tri, refs)
    tet = tri.tetrahedron(old)
    (far,) = (i for i in range(4) if table.names[tet.vertex(i).index()] == P)
    assert tri.pachner(tet.triangle(far))
    table = FaceTable(tri, refs)
    receipts = []
    for i in range(old, tri.size()):
        tet = tri.tetrahedron(i)
        roles = [table.names[tet.vertex(c).index()] for c in range(4)]
        if g not in roles:
            assert roles.count(P) == 2
            receipts.append((w, y, i, roles.index(w), roles.index(y)))
    assert len(receipts) == 1
    return receipts


def pop_idle_pole(tri, refs, receipts, sentinel):
    data = fan_sites(tri, refs, P)
    (idx,) = (e for e, sites in data.items() if sites == {sentinel})
    edge = tri.edge(idx)
    assert edge.degree() == 2 and tri.has20(edge)
    removed = {emb.simplex().index() for emb in edge.embeddings()}
    names = FaceTable(tri, refs).names
    safe = {}
    for tet in tri.tetrahedra():
        if tet.index() not in removed:
            for c in range(4):
                safe[names[tet.vertex(c).index()]] = (tet.index(), c)

    def remap(i):
        assert i not in removed
        return i - sum(j < i for j in removed)

    refs = {name: (remap(i), c) for name, (i, c) in safe.items()}
    receipts = [(w, y, remap(i), a, b) for w, y, i, a, b in receipts]
    assert tri.move20(edge)
    return refs, receipts


def check(tri, refs, receipts, active):
    assert list(fan_sites(tri, refs, R).values()) == [set(active)]
    assert set().union(*fan_sites(tri, refs, P).values()) == set(active)
    for _, _, i, a, b in receipts:
        assert tri.tetrahedron(i).edge(a, b).degree() == 1
    assert tri.isValid() and tri.isSphere()


def pristine_pole(tri, refs, order):
    table = FaceTable(tri, refs)
    actual = Counter()
    for tet in tri.tetrahedra():
        names = tuple(sorted(table.names[tet.vertex(c).index()] for c in range(4)))
        if R in names:
            actual[names] += 1
    expected = Counter(
        tuple(sorted((R, apex, a, b))) for apex in (Q, P) for a, b in rim_edges(order)
    )
    assert actual == expected
    graph, roles = link_arcs(tri, refs, R)
    assert len(roles) == len(order) + 2 and set(roles.values()) == {Q, P, *order}
    for edge, name in roles.items():
        neighbours = [roles[n] for n, _ in graph[edge]]
        if name in (Q, P):
            assert sorted(neighbours) == sorted(order)
        else:
            i = order.index(name)
            assert sorted(neighbours) == sorted(
                (Q, P, order[i - 1], order[(i + 1) % len(order)])
            )


def run(n, w, y, fast, sweep=False):
    order = list(range(n))
    cells = [(a, b, i, j) for a, b in rim_edges((Q, R, P)) for i, j in rim_edges(order)]
    tri, refs, _ = assemble_cells(cells)
    g = y - 1
    active, receipts = set(order), []
    for x in range(w + 1, g):
        tri, refs, receipts, degree = retire(tri, refs, receipts, w, x)
        assert degree == 4
        active.remove(x)
    receipts = park(tri, refs, w, g, y)
    check(tri, refs, receipts, active)
    for x in reversed(range(w + 1, g)):
        tri, refs, receipts, degree = reopen(tri, refs, receipts, w, x, x + 1, fast)
        assert degree == (5 if x == g - 1 or not fast else 4)
        active.add(x)
        check(tri, refs, receipts, active)
    interval = set(range(w, g + 1))
    if fast:
        assert list(fan_sites(tri, refs, P).values()).count(interval) == 1
        assert set(order) - (interval - {w, g}) in fan_sites(tri, refs, P).values()
    else:
        assert list(fan_sites(tri, refs, P).values()) == [set(order)]
    pristine_pole(tri, refs, order)
    first_size = tri.size()
    assert first_size == 3 * n + 3 + (1 if fast else g - w - 1)
    if sweep:
        sentinel, end = 0, y + 1
        for x in range(sentinel + 1, end):
            tri, refs, receipts, degree = retire(tri, refs, receipts, sentinel, x)
            assert degree == (5 if x in (w, g) else 4)
            active.remove(x)
        refs, receipts = pop_idle_pole(tri, refs, receipts, sentinel)
        assert list(fan_sites(tri, refs, P).values()) == [active]
        check(tri, refs, receipts, active)
        for x in reversed(range(sentinel + 1, end)):
            tri, refs, receipts, degree = reopen(
                tri, refs, receipts, sentinel, x, x + 1, True
            )
            assert degree == (5 if x + 1 in (w, g) else 4)
            active.add(x)
            check(tri, refs, receipts, active)
        pristine_pole(tri, refs, order)
        p_sets = list(fan_sites(tri, refs, P).values())
        assert len(p_sets) == 3 and all(sentinel in sites for sites in p_sets)
        assert set(order) not in p_sets and tri.size() == first_size + 2
    print(f"n={n}, interval={w}..{y}, fast={fast}, sweep={sweep}, size={tri.size()}")


if __name__ == "__main__":
    for width, w, y in ((10, 2, 6), (14, 3, 10), (18, 2, 15)):
        run(width, w, y, False)
        run(width, w, y, True, sweep=True)
