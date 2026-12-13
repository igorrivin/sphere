"""Refill the tunnel transversely to the punctured disk and cut to a sphere."""
from argparse import ArgumentParser
from collections import Counter, defaultdict

from verify_interleaved_comparisons_with_boundary_collapses import current_cells
from verify_meridians_after_a_moved_comparison_drill import GALLERIES, checked_chart, checked_weights
from verify_short_disks_after_interleaved_comparisons import disk_coordinates
from verify_sphere_after_refilling_an_ordered_comparison_tunnel import fill_tube
from verify_two_pool_coned_cut_handlebody import R


def tube_heights(t, potentials, annulus):
    weights = checked_weights(t, potentials)
    cells = current_cells(t)
    crossed, neighbours, count = defaultdict(list), defaultdict(list), Counter()
    for name, j in annulus:
        face = cells[name].triangle(j)
        edges = [face.edge(k).index() for k in range(3)]
        ends = [e for e in edges if weights[e]]
        if ends:
            a, b = ends
            crossed[a].append(b)
            crossed[b].append(a)
        for e in edges:
            assert weights[e] in (0, 1)
            count[e] += 1
            a, b = [t.edge(e).vertex(k).index() for k in (0, 1)]
            neighbours[a].append((b, weights[e]))
            neighbours[b].append((a, weights[e]))
    assert all(len(adj) == 2 for adj in crossed.values())
    todo, seen = [next(iter(crossed))], set()
    while todo:
        v = todo.pop()
        if v not in seen:
            seen.add(v)
            todo.extend(crossed[v])
    assert seen == set(crossed)
    start = next(iter(neighbours))
    h, todo = {start: 0}, [start]
    while todo:
        u = todo.pop()
        for v, change in neighbours[u]:
            value = h[u] ^ change
            if v in h:
                assert h[v] == value
            else:
                h[v] = value
                todo.append(v)
    assert set(h) == set(neighbours)
    rim = [e for e, n in count.items() if n == 1]
    assert all(weights[e] == 0 for e in rim)
    assert {h[t.edge(e).vertex(0).index()] for e in rim} == {0, 1}
    return h, len(crossed)


def check(order, recognise=False):
    t, potentials, annulus = checked_chart(order, punctured=True)
    genus = len(order) // 2
    old = disk_coordinates(t, potentials, genus)
    for i, vector in enumerate(old):
        surface = R.NormalSurface(t, R.NormalCoords.Standard, vector)
        assert surface.isConnected() and surface.isOrientable()
        assert surface.eulerChar() == (0 if i == 0 else 1)
        assert surface.countBoundaries() == (2 if i == 0 else 1)
    colours, section = tube_heights(t, potentials, annulus)
    assert section == 3
    # Preserve the original vertex names when the refill rebuilds the skeleton.
    anchor = {}
    cells = current_cells(t)
    for n, face in annulus:
        cell = cells[n]
        for k in range(4):
            if k != face:
                anchor[n, k] = colours[cell.vertex(k).index()]
    old_size = t.size()
    added = fill_tube(t, annulus)
    cells = current_cells(t)
    colours = {cells[n].vertex(j).index(): v for (n, j), v in anchor.items()}
    for te in t.tetrahedra():
        if not te.description().startswith("tube-fill-"):
            continue
        base = [te.vertex(j).index() for j in range(3)]
        for v in base:
            if v not in colours:
                # New cap apex joins only the vertices of a single rim.
                colours[v], = {colours[u] for u in base if u in colours}
        potentials[te.description()] = [colours[v] for v in base] + [0]
    checked_weights(t, potentials)
    rows = disk_coordinates(t, potentials, genus)
    for vector in rows:
        disk = R.NormalSurface(t, R.NormalCoords.Standard, vector)
        assert disk.isConnected() and disk.isOrientable()
        assert disk.eulerChar() == 1 and disk.countBoundaries() == 1
    total = [sum(values) for values in zip(*rows)]
    assert max(total) == 1
    ball = R.NormalSurface(t, R.NormalCoords.Standard, total).cutAlong()
    # The filled manifold is the original handlebody. Disjoint disks in a
    # handlebody cut it into handlebodies. A connected genus-zero cut is a ball.
    assert ball.isConnected() and ball.isValid() and ball.isOrientable()
    assert ball.countBoundaryComponents() == 1 and ball.boundaryComponent(0).eulerChar() == 2
    if recognise:
        assert ball.isBall()
    cut = ball.size()
    assert ball.makeIdeal() and ball.isClosed() and ball.isValid()
    if recognise:
        assert ball.isSphere()
    return old_size, added, [sum(row) for row in old], cut, ball.size()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    for order in GALLERIES:
        ext, cap, pieces, ball, sphere = check(order, args.recognise)
        print(f"{order}: exterior {ext}, tube fill {cap}, exterior pieces {pieces}, "
              f"cut ball {ball}, closed sphere {sphere}", flush=True)
