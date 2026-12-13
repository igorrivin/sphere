"""Write an ordered assignment at a stock gap whose two poles already coincide."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_dividing_the_alphabet_direction import vertices
from verify_evacuated_pole_receipts import compatible_pool
from verify_healed_clock_writes import backup_panels, clocks, print_pair
from verify_single_rail_path_writes import R, link_edges, polygon_stock, split_vertex
from verify_socket_hopf_band import fold
from verify_two_pole_payload_sweep import exchange, free_gap, vertex, write_gates


def lookup_axes(tri, width, gap, large):
    rows = (0, 3) if large == 0 else (1, 2)
    cells = [tri.tetrahedron(r * width + gap) for r in rows]
    pole_corner = 0 if large == 0 else 2
    pole = vertex(cells[0], pole_corner)
    ends = (vertex(cells[0], 2 - pole_corner), vertex(cells[1], pole_corner))
    axes = tuple(c.edge(0, 2).index() for c in cells)
    return pole, ends, axes


def isolate(tri, width, gap, side):
    rows = (0, 3) if side == 0 else (1, 2)
    first, last = [tri.tetrahedron(r * width + gap) for r in rows]
    p = 0 if side == 0 else 2
    # The two link triangles on this side share st. Walk around their outer rim.
    points = [
        first.edge(p, 2 - p).index(), first.edge(p, 3).index(),
        last.edge(0, 2).index(), first.edge(p, 1).index(),
    ]
    wall = [first.triangle(1).index(), last.triangle(1).index(),
            last.triangle(3).index(), first.triangle(3).index()]
    joins, radial = link_edges(tri, vertex(first, p))
    outside = next(k for k in radial if k not in (first.index(), last.index()))
    inside, _ = split_vertex(tri, joins, radial, points, wall, first.index(), outside)
    # In each panel tetrahedron corner 0 is the new pole, corner 1 is the midpoint.
    # Faces opposite 3 of the first and third panels contain pole-midpoint-U/G.
    return (inside, 1), [(inside, 3), (inside + 2, 3)]


def write(tri, width, gap, target, large):
    before = tri.size()
    midpoint, small_path = isolate(tri, width, gap, 1 - large)
    assert tri.size() == before + 8 and free_gap(tri, width, gap)
    pole, ends, axes = lookup_axes(tri, width, gap, large)
    hits = compatible_pool(tri, width, {target}, pole, ends, axes)
    paths = [None, None]
    paths[large], paths[1 - large] = hits[target], small_path
    src, dst = exchange(tri, width, gap)
    roots = ((src, (0, 1, 2, 3)), (dst, (0, 1, 2, 3)))
    marks = write_gates(tri, *roots, paths)
    if large == 0:
        marks.reverse()
    assert tri.size() == before + 46
    return midpoint, marks


def verify(recognise):
    width, healed, gap, stations = 48, 12, 3, set(range(32, 44))
    stock = polygon_stock(width)
    assert print_pair(stock, width, healed, 0, 34)
    panels, outer, inner, ids = next(backup_panels(stock, width, healed))
    fold(stock, panels, outer, inner, ids)
    assert free_gap(stock, width, gap) is None
    poles = [lookup_axes(stock, width, gap, side)[0] for side in (0, 1)]
    assert poles[0] == poles[1]
    stations.remove(34)
    for large in (0, 1):
        pole, ends, axes = lookup_axes(stock, width, gap, large)
        available = compatible_pool(stock, width, stations, pole, ends, axes)
        assert available
        for target in sorted(available):
            tri = R.Triangulation3(stock)
            hub, mids = write(tri, width, gap, target, large)
            u = vertex(tri.tetrahedron(hub[0]), hub[1])
            # Each unchanged stock edge can still be read along the entire clock.
            # Temporarily treat the fresh gap as a single step between its actual ends.
            left = vertex(tri.tetrahedron(gap - 1), 1)
            right = vertex(tri.tetrahedron(gap + 1), 3)
            edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
            assert left != right and {left, u} in edges and {u, right} in edges
            # The original material edge st is gone. Use the unchanged stock flags
            # to specify this one new two-edge step when closing the cycle.
            completed = list(clocks(tri, width, [healed // 3], {gap: (left, right)}))
            chain = [u, *(vertex(tri.tetrahedron(k), c) for k, c in mids),
                     vertex(tri.tetrahedron(target), 3)]
            assert len(set(chain)) == 4
            assert all({a, b} in edges for a, b in zip(chain, chain[1:]))
            adjacent = defaultdict(set)
            for edge in tri.edges():
                a, b = vertices(edge, 2)
                adjacent[a].add(b)
                adjacent[b].add(a)
            for clock in completed:
                if chain[-1] != clock[target] or set(chain[:-1]) & set(clock.values()):
                    continue
                # The old healed assignment must still have a separate return path.
                start, goal = clock[healed + 2], clock[34]
                poles = set(free_gap(tri, width, healed + 3)[:4])
                blocked = (set(clock.values()) | set(chain) | poles) - {start, goal}
                seen, queue = {start}, [start]
                for v in queue:
                    for nxt in adjacent[v] - blocked - seen:
                        seen.add(nxt)
                        queue.append(nxt)
                if goal in seen:
                    break
            else:
                raise AssertionError('The complete clock must carry both assignments.')
            if recognise:
                tri.simplify()
                assert tri.isSphere()
        print(f'Large side {large}: all {len(available)} originally compatible targets written at +46.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    verify(parser.parse_args().recognise)
