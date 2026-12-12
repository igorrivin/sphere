"""A two-ended opening puts both pole-sector breaks at one fixed separator."""

from verify_independent_book_page_cuts import assemble_cells, rim_edges
from verify_pentagon_reopening import (
    P,
    Q,
    R,
    check,
    fan_sites,
    park,
    pristine_pole,
    reopen,
    retire,
)
from verify_pushed_chord_link_paths import link_arcs, passage


def expose(tri, refs, g, station):
    graph, roles = link_arcs(tri, refs, Q)
    (s,) = (i for i, name in roles.items() if name == station)
    (root,) = (i for i, name in roles.items() if name == g)
    p_germs = set(fan_sites(tri, refs, P))
    if any(i == root for i, _ in graph[s]):
        return
    pole, gate = next((i, arc) for i, arc in graph[s] if i in p_germs)
    leg = next(arc for i, arc in graph[pole] if i == root)
    passage(tri, gate, leg)


def run(n, w, g, y, probe):
    order = list(range(n))
    cells = [(a, b, i, j) for a, b in rim_edges((Q, R, P)) for i, j in rim_edges(order)]
    tri, refs, _ = assemble_cells(cells)
    active = set(order)
    receipts = []
    for start, interior in ((w, range(w + 1, g)), (y, range(y - 1, g, -1))):
        for x in interior:
            tri, refs, receipts, d = retire(tri, refs, receipts, start, x)
            assert d == 4
            active.remove(x)
    receipts = park(tri, refs, w, g, y)
    for start, path in ((w, range(g - 1, w, -1)), (y, range(g + 1, y))):
        for x in path:
            end = x + 1 if start == w else x - 1
            tri, refs, receipts, degree = reopen(
                tri, refs, receipts, start, x, end, True
            )
            assert degree == (5 if end == g else 4)
            active.add(x)
            check(tri, refs, receipts, active)
    assert tri.size() == 3 * n + 5
    pristine_pole(tri, refs, order)
    lookup = list(fan_sites(tri, refs, P).values())
    assert len(lookup) == 3
    assert set(range(w, g + 1)) in lookup and set(range(g, y + 1)) in lookup
    assert (set(order) - set(range(w + 1, y))) | {g} in lookup
    graph, roles = link_arcs(tri, refs, Q)
    (sg,) = (i for i, name in roles.items() if name == g)
    assert set(fan_sites(tri, refs, P)) <= {i for i, _ in graph[sg]}
    size = tri.size()
    for s in probe:
        expose(tri, refs, g, s)
    graph, roles = link_arcs(tri, refs, Q)
    (sg,) = (i for i, name in roles.items() if name == g)
    assert set(probe) <= {roles[i] for i, _ in graph[sg]}
    assert set(fan_sites(tri, refs, P)) <= {i for i, _ in graph[sg]}
    check(tri, refs, receipts, active)
    print(
        f"width {n}: five tetrahedra for {w}--{y} across {g}, "
        f"{tri.size() - size} for {len(probe)} extra pages"
    )


if __name__ == "__main__":
    run(12, 1, 5, 9, (2, 8, 11))
    run(20, 2, 9, 17, (5, 13, 19, 3, 18))
