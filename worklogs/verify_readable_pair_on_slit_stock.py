"""Recover two chosen numerical targets and their three-edge assignment from the slit stock."""

from argparse import ArgumentParser

from verify_dividing_the_alphabet_direction import directions, vertices
from verify_evacuated_pole_receipts import replace_ball
from verify_healed_clock_writes import get_path
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_renewable_midpoint_spares import subdivide_ear
from verify_slit_gap_stocks import all_targets, make_stock, panels, root_axes
from verify_socket_hopf_band import R, fold
from verify_two_pole_payload_sweep import vertex, write_gates


def at(tri, flag):
    return vertex(tri.tetrahedron(flag[0]), flag[1])


def exterior(tri, v, cells):
    em = next(e for e in tri.vertex(v).embeddings() if e.simplex().index() not in cells)
    return em.simplex().index(), em.vertex()


def fresh_write(tri, edge, first_end, u, g, local, remote, target):
    """Create two stations inside a true degree-four root and print its far endpoint to target."""
    support = {em.simplex().index() for em in tri.edge(edge).embeddings()}
    a, b = vertices(tri.edge(edge), 2)
    if a != first_end:
        a, b = b, a
    assert a == first_end
    a, b, u, g, local, remote, target = [exterior(tri, v, support)
                                          for v in (a, b, u, g, local, remote, target)]
    c, j, _ = subdivide_ear(tri, edge, at(tri, a), at(tri, b), 4)
    s = (c, j)
    half, = directions(tri, at(tri, s), at(tri, b))
    c, j, _ = subdivide_ear(tri, half, at(tri, s), at(tri, b), 4)
    t = (c, j)
    middle, = directions(tri, at(tri, s), at(tri, t))
    cells = {em.simplex().index() for em in tri.edge(middle).embeddings()}
    assert len(cells) == 4
    s, t = [exterior(tri, at(tri, flag), cells) for flag in (s, t)]
    flags = dict(zip('LRUGst', (local, remote, u, g, s, t)))
    names = {p: at(tri, f) for p, f in flags.items()}
    k = next(k for k in cells if set(vertices(tri.tetrahedron(k), 4)) == {names[p] for p in 'LUst'})
    coords = {p: vertices(tri.tetrahedron(k), 4).index(names[p]) for p in 'LUst'}
    wing = insert_pillow(tri, (k, coords['t'], tuple(coords[p] for p in 'LUs')),
                         (k, coords['s'], tuple(coords[p] for p in 'LUt')))
    opposite = vertices(tri.tetrahedron(wing+1), 4).index(at(tri, local))
    assert tri.pachner(tri.tetrahedron(wing))
    assert tri.pachner(tri.tetrahedron(wing).triangle(opposite))
    names = {p: at(tri, f) for p, f in flags.items()}
    old = {k: vertices(tri.tetrahedron(k), 4) for k in sorted(cells)}
    rows = [tuple(names[p] for p in word) for word in ('LRUs', 'LRsG', 'LRGt', 'LRtU')]
    ids = replace_ball(tri, old, rows)
    low, high = [tri.tetrahedron(k) for k in (ids[0], ids[2])]
    walks = []
    for side, path in enumerate(([at(tri, t), at(tri, b), at(tri, g)],
                                 [at(tri, target), at(tri, g)])):
        walk = get_path(tri, vertex(low, side), low.edge(side, 2).index(),
                        high.edge(side, 2).index(), path)
        assert walk
        walks.append(walk)
    mids = write_gates(tri, (ids[0], (0, 1, 2, 3)), (ids[2], (0, 1, 2, 3)), walks)
    return (a, s, t, b), (b, *mids, target)


def fixture():
    n, first = 24, 12
    tri = make_stock(n)
    u, g = [vertex(tri.tetrahedron(i*n-1), 2) for i in (1, 3)]
    target = vertex(tri.tetrahedron(first), 3)
    # Select the rich shore of the slit edge between old 0 and 1.
    e = tri.tetrahedron(0).edge(1, 3).index()
    axes = root_axes(tri, e, u, g)
    remote, = [p for p, rays in axes.items() if all_targets(tri, p, rays, u, g, [target])]
    local, = set(axes)-{remote}
    external = {em.simplex().index() for em in tri.edge(e).embeddings()}
    old = {j: exterior(tri, vertex(tri.tetrahedron(j), 3), external) for j in (0, 5, *range(18, 24))}
    arc, _ = fresh_write(tri, e, at(tri, old[0]), u, g, local, remote, target)
    _, s, t, _ = arc
    spare, = directions(tri, at(tri, s), at(tri, t))
    k, c, _ = subdivide_ear(tri, spare, at(tri, s), at(tri, t), 2)
    v = vertex(tri.tetrahedron(k), c)
    u, g = [vertex(tri.tetrahedron(i*n-1), 2) for i in (1, 3)]
    s, t = at(tri, s), at(tri, t)
    candidates = {x for f in tri.triangles() if {v, s} <= set(vertices(f, 3))
                  for x in vertices(f, 3) if x not in {v, u, g, s, t}}
    p, = [x for x in candidates if len(directions(tri, u, x)) == 2]
    outer = directions(tri, u, p)
    inner_pairs = ((g, t), (g, s), (v, s), (v, t))
    inner = [directions(tri, a, b)[0] for a, b in inner_pairs]
    fixed = {frozenset(z): [e] for z, e in zip(inner_pairs, inner)}
    repeated = frozenset((p, u))
    fixed[repeated] = outer
    # Two old tetrahedral flags specify the switches from the 18-end to the 5-end.
    route = [s, at(tri, old[0]), *[at(tri, old[j]) for j in range(23, 17, -1)],
             at(tri, (28, 2)), at(tri, old[5]), at(tri, (1, 0)), t]
    charts = [(p, u, s), (p, v, s), (p, v, t), (p, u, t)]
    for a, b in zip(route, route[1:]):
        charts.extend(((u, a, b), (g, a, b)))
    chart = next(panels(tri, charts, fixed, repeated))
    assert len(chart) == 26
    assert fold(tri, chart, outer, inner, (u, v, p, g, s, t)) == 72
    assert tri.size() == 352
    return tri


def verify(recognise):
    stock = fixture()
    n, first, neighbor = 24, 12, 11
    u, g = [vertex(stock.tetrahedron(i*n-1), 2) for i in (1, 3)]
    points = {i: vertex(stock.tetrahedron(i), 3) for i in range(6, 18)}
    # Keep the same actual stock in all eleven alternative outputs.
    edge, = directions(stock, points[first], points[neighbor])
    axes = root_axes(stock, edge, u, g)
    others = [v for i, v in points.items() if i != first]
    remote, = [p for p, rays in axes.items() if all_targets(stock, p, rays, u, g, others)]
    local, = set(axes)-{remote}
    for j in points.keys()-{first}:
        tri = R.Triangulation3(stock)
        arc, receipt = fresh_write(tri, edge, points[neighbor], u, g, local, remote, points[j])
        arc, receipt = [[at(tri, flag) for flag in row] for row in (arc, receipt)]
        names = {i: vertex(tri.tetrahedron(i), 3) for i in points}
        names[first], names[neighbor] = arc[-1], arc[0]
        clock = [*[names[i] for i in range(6, neighbor)], *arc,
                 *[names[i] for i in range(first+1, 18)]]
        assert len(set(clock)) == len(clock) == 14 and len(set(receipt)) == 4
        assert set(clock) & set(receipt) == {names[first], names[j]}
        assert receipt[0] == names[first] and receipt[-1] == names[j]
        assert all(directions(tri, a, b) for path in (clock, receipt) for a, b in zip(path, path[1:]))
        assert tri.size() == 406
        if recognise:
            tri.simplify()
            assert tri.isSphere()
    print('The same source realizes all 11 partners on the ordered path, with 406 tetrahedra.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    verify(parser.parse_args().recognise)
