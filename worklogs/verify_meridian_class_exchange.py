"""Certify a two-block true-meridian merger with a numerical clock and two assignments."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_dividing_the_alphabet_direction import directions, vertices
from verify_duplicated_pole_gap_write import write as write_at_clock_gap
from verify_readable_pair_on_slit_stock import at, fresh_write
from verify_renewable_midpoint_spares import subdivide_ear
from verify_socket_hopf_band import R, fold
from verify_two_pole_payload_sweep import polygon_stock, vertex


# Each entry is (tetrahedron, opposite corner) after both protected prints.
PANELS = [(76, 3), (271, 0), (313, 0), (274, 1), (76, 2), (178, 2), (75, 2),
          (177, 2), (74, 2), (176, 2), (226, 0), (224, 0), (211, 2), (225, 0),
          (241, 1), (240, 0), (228, 0), (229, 0), (61, 2), (163, 2), (60, 2),
          (162, 2), (59, 2), (161, 2), (7, 3), (160, 3), (278, 1), (264, 1)]


def classes(tri, n, survivors):
    """Track the same original flagged sectors at both gaps and numerical stations."""
    groups = defaultdict(set)
    for h in survivors:
        for role, offset in [('source', 1), ('target', 2)]:
            cells = [tri.tetrahedron(r*n+3*h+offset) for r in range(4)]
            for side, i, j, c in [(0, 0, 3, 0), (1, 1, 2, 2)]:
                a, b = cells[i], cells[j]
                pole = vertex(a, c)
                assert pole == vertex(b, 2-c)
                if role == 'target':
                    assert a.edge(c, 3) == b.edge(2-c, 3)
                sig = (pole, a.edge(0, 2).index(), b.edge(0, 2).index())
                groups[sig].add((h, role, side))
    return groups


def extension_edges(tri, n, groups, sites):
    # All three phases contain these same two unchanged four-sector product intervals.
    result = []
    for h in sites:
        gap = 3*h+2
        cells = [tri.tetrahedron(r*n+gap) for r in range(4)]
        edge = cells[0].edge(1, 3)
        assert edge.degree() == 4 and all(t.edge(1, 3) == edge for t in cells)
        assert set(e.simplex().index() for e in edge.embeddings()) == {t.index() for t in cells}
        for side, i, j, c in [(0, 0, 3, 0), (1, 1, 2, 2)]:
            sig = (vertex(cells[i], c), cells[i].edge(0, 2).index(), cells[j].edge(0, 2).index())
            assert {(h, 'source', side), (h, 'target', side)} <= groups[sig]
        result.append(edge.index())
    return result


def paths(tri, n, arcs, sites, assignments):
    names = [vertex(tri.tetrahedron(k-1), 1) if k % 3 == 1
             else vertex(tri.tetrahedron(k), 3) for k in range(n)]
    clock = []
    for k, v in enumerate(names):
        clock.append(v)
        if k in arcs:
            clock.extend(dict.fromkeys(at(tri, f) for f in arcs[k][1:3]))
    assert len(set(clock)) == len(clock)
    neighbors = defaultdict(set)
    for edge in tri.edges():
        a, b = vertices(edge, 2)
        neighbors[a].add(b)
        neighbors[b].add(a)
    poles = {vertex(tri.tetrahedron(r*n+6), c) for r in range(4) for c in (0, 2)}
    occupied = set(clock) | poles

    def join(a, b):
        todo, parent = [a], {a: None}
        for v in todo:
            if v == b:
                path = []
                while v is not None:
                    path.append(v)
                    v = parent[v]
                occupied.update(path)
                return path[::-1]
            for w in sorted(neighbors[v]):
                if w not in parent and (w == b or w not in occupied):
                    parent[w] = v
                    todo.append(w)
        raise AssertionError('No interior-disjoint connection')

    ring = []
    for a, b in zip(clock, clock[1:]+clock[:1]):
        ring.extend(join(a, b)[:-1])
    assert len(set(ring)) == len(ring)
    circle_edges = {frozenset((a, b)) for a, b in zip(ring, ring[1:]+ring[:1])}
    for h in sites:
        edge = tri.tetrahedron(3*h+2).edge(1, 3)
        assert frozenset(vertices(edge, 2)) in circle_edges
    r1, r2 = [join(names[3*a+2], names[3*b+2]) for a, b in assignments]
    assert set(r1).isdisjoint(r2)
    for r in (r1, r2):
        assert set(r) & set(ring) == {r[0], r[-1]}
    # Every original numbered vertex occurs in order, even across the repaired gap.
    assert [v for v in ring if v in set(names)] == names
    return ring, r1, r2


def all_continuations(stock, n, survivors, full_class, routes, recognise, signatures):
    # Use only corner witnesses outside the source's four replaced tetrahedra.
    for i in sorted(survivors):
        gap = 3 * i + 1
        excluded = {row * n + gap for row in range(4)}
        poles = {vertex(stock.tetrahedron(cell), c) for cell in excluded for c in (0, 2)}
        assert all(poles.isdisjoint(r) for r in routes)
        witnesses = {}
        for route in routes:
            for v in route:
                occ = next(e for e in stock.vertex(v).embeddings()
                           if e.simplex().index() not in excluded)
                witnesses[v] = occ.simplex().index(), occ.vertex()
        large, = [s for s in (0, 1) if (i, 'source', s) in full_class]
        a, b = [vertex(stock.tetrahedron(gap), c) for c in (3, 1)]
        pos = routes[0].index(a)
        assert routes[0][(pos + 1) % len(routes[0])] == b
        for j in sorted(survivors - {i}):
            tri = R.Triangulation3(stock)
            h = 3 * j + 2
            hub, mids = write_at_clock_gap(tri, n, gap, h, large)
            z = at(tri, hub)
            ring, r1, r2 = [[at(tri, witnesses[v]) for v in r] for r in routes]
            ring.insert(pos + 1, z)
            r3 = [z, *(at(tri, f) for f in mids), at(tri, (h, 3))]
            edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
            for r in (ring, r1, r2, r3):
                assert len(set(r)) == len(r)
                assert all(frozenset((x, y)) in edges for x, y in zip(r, r[1:]))
            assert frozenset((ring[-1], ring[0])) in edges
            assert all(set(r) & set(ring) == {r[0], r[-1]} for r in (r1, r2, r3))
            assert set(r1).isdisjoint(r2) and set(r1).isdisjoint(r3) and set(r2).isdisjoint(r3)
            assert ring[(pos + 2) % len(ring)] == at(tri, witnesses[b])
            assert tri.size() == stock.size() + 46
            if signatures is not None:
                signatures.add(tri.isoSig())
            if recognise:
                tri.simplify()
                assert tri.isSphere()


def verify(recognise, continuations=False, unmarked=False, expand=(0, 0)):
    added_a, added_b = expand
    assert added_a >= 0 and added_b >= 0
    added = added_a + added_b
    n = 51 + 3 * added

    def shifted_slot(slot):
        return slot + (3 * added_a if slot > 17 else 0) + (3 * added_b if slot > 38 else 0)

    def shifted_site(h):
        return (shifted_slot(3 * h + 2) - 2) // 3

    def shifted_cell(k):
        if k >= 204:
            return k + 4 * (n - 51)
        row, slot = divmod(k, 51)
        return row * n + shifted_slot(slot)

    sites = [shifted_site(h) for h in (5, 12)]
    assignments = [(shifted_site(i), shifted_site(j)) for i, j in ((7, 3), (8, 2))]
    survivors = set(range(16 + added)) - {h for pair in assignments for h in pair}
    small = set(range(4, 7 + added_a))
    large = survivors - small
    tri = polygon_stock(n)
    arcs = {}

    def polar_write(i, j, local_side):
        gap = 3*i+1
        cells = [tri.tetrahedron(r*n+gap) for r in range(4)]
        poles = [vertex(cells[0], 0), vertex(cells[1], 2)]
        u, g = vertex(cells[0], 2), vertex(cells[2], 2)
        old = vertex(tri.tetrahedron(gap-1), 1)
        target = vertex(tri.tetrahedron(3*j+2), 3)
        eid = cells[0].edge(1, 3).index()
        arc, _ = fresh_write(tri, eid, old, u, g, poles[local_side], poles[1-local_side], target)
        arcs[gap] = arc
        return arc

    polar_write(*assignments[0], 0)
    initial = classes(tri, n, survivors)
    extension_edges(tri, n, initial, sites)
    arc = polar_write(*assignments[1], 1)
    s, t = [at(tri, f) for f in arc[1:3]]
    spare, = directions(tri, s, t)
    k, c, _ = subdivide_ear(tri, spare, s, t, 2)
    v = vertex(tri.tetrahedron(k), c)
    s, t = [at(tri, f) for f in arc[1:3]]
    pre = classes(tri, n, survivors)
    grow = set(extension_edges(tri, n, pre, sites))
    u, g = [vertex(tri.tetrahedron(i*n-1), 2) for i in (1, 3)]
    row = [tri.tetrahedron(shifted_cell(k)).triangle(c).index() for k, c in PANELS]
    assert all(tri.triangle(f).edge(c).index() not in grow for f in row for c in range(3))
    p, = set(vertices(tri.triangle(row[0]), 3))-{u, s}
    outer = []
    for f in (row[0], row[3]):
        face = tri.triangle(f)
        names = vertices(face, 3)
        outer.append(face.edge(3-names.index(p)-names.index(u)).index())
    pairs = ((g, t), (g, s), (v, s), (v, t))
    inner = [directions(tri, a, b)[0] for a, b in pairs]
    assert tri.size() == 314 + 12 * added and len(set(row)) == 28
    assert fold(tri, row, outer, inner, (u, v, p, g, s, t)) == 76
    post = classes(tri, n, survivors)
    extension_edges(tri, n, post, sites)

    def tagged(group, side):
        return {(i, role, side) for i in group for role in ('source', 'target')}

    sa, sb = tagged(small, 0), tagged(small, 1)
    la, lb = tagged(large, 0), tagged(large, 1)
    assert list(initial.values()).count(sa | la) == 1
    assert set(map(frozenset, initial.values())) == set(map(frozenset, [sa | la, sb, lb]))
    assert set(map(frozenset, pre.values())) == set(map(frozenset, [sa, sb, la, lb]))
    assert set(map(frozenset, post.values())) == set(map(frozenset, [sa | lb, sb, la]))
    # The two identified outer edges were the only difference between the two old signatures.
    keys = [sig for sig, tags in pre.items() if tags in (sa, lb)]
    assert len(keys) == 2 and keys[0][0] == keys[1][0] and keys[0][2] == keys[1][2]
    assert {s[1] for s in keys} == set(outer)
    routes = paths(tri, n, arcs, sites, assignments)
    for h in sites:
        gap = 3 * h + 2
        extension_poles = {vertex(tri.tetrahedron(row * n + gap), c)
                           for row in range(4) for c in (0, 2)}
        assert all(extension_poles.isdisjoint(r) for r in routes)
    result = (len(routes[0]), len(routes[1]) - 1, len(routes[2]) - 1)
    assert result == (58 + 3 * added, 3, 2)
    size = tri.size()
    assert size == 390 + 12 * added
    if continuations or unmarked:
        signatures = set() if unmarked else None
        all_continuations(tri, n, survivors, sa | lb, routes, recognise, signatures)
        count = len(survivors) * (len(survivors) - 1)
        print(f'All {count} ordered continuations retained the original clock and both assignments.')
        if unmarked:
            if added == 0:
                assert len(signatures) == count
            print(f'{len(signatures)} distinct unmarked isomorphism signatures.')
    if recognise:
        tri.simplify()
        assert tri.isSphere()
    print(f'Full class of {len(survivors)} sites after merging {len(small)} and {len(large)}. '
          f'Clock and assignment lengths {result} in a {size}-tetrahedron sphere.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--continuations', action='store_true')
    parser.add_argument('--unmarked', action='store_true')
    parser.add_argument('--expand', nargs=2, type=int, default=(0, 0), metavar=('R', 'S'))
    args = parser.parse_args()
    verify(args.recognise, args.continuations, args.unmarked, args.expand)
