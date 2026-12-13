"""Read persistent group mouths on two different, unchanged true XH edges."""

from argparse import ArgumentParser
from itertools import permutations
from random import Random

from verify_arbitrary_length_pole_routes import certify_port, edge
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_single_cone_slit import insert_cone
from verify_stationary_suspended_port import at, fan_lookup, panel_for, polygon_stock, vertices


# Y is the second corner mapping to the material X. The list orients all four faces.
PANELS = ('YDH', 'XHD', 'XDU', 'XUT')


def reorder(flag, perm):
    k, f, cs = flag
    return k, f, [cs[c] for c in perm]


def seed(n):
    tri = polygon_stock(n)
    corners = [(0, 0), (3*n, 0), (0, 2), (0, 3), (1, 3)]
    def lookup():
        x, h, u, d, b = [at(tri, z) for z in corners]
        faces = fan_lookup(tri, x)
        return faces[h, d], faces[d, u], faces[h, b]
    hd, du, hb = lookup()
    insert_pillow(tri, hd[0], hb[0])
    hd, du, _ = lookup()
    assert len(hd) == 2 and len(du) == 1
    # hd is arranged X,H,D. The shared edge here is X,D.
    insert_pillow(tri, reorder(hd[0], (0, 2, 1)), du[0])
    hd, _, _ = lookup()
    rail_flags = {}
    for q in hd:
        rail_flags[edge(tri, q, 0, 1)] = q
    assert len(rail_flags) == 2
    # Keep the singleton mouth on the primary rail.
    fixed = sorted(rail_flags.values(), key=lambda z:
                   sum(edge(tri, z, 0, 1) == edge(tri, f, 0, 1) for f in hd))
    return tri, corners[:4], fixed


def paired_panels(tri, faces, h, d, u, i, rail_ids):
    root, spare = rail_ids
    for data in panel_for(tri, faces, h, d, u, i):
        first = data[0]
        if edge(tri, first, 0, 1) != root:
            continue
        for mate in faces[h, d]:
            if (edge(tri, mate, 0, 1) == spare
                and edge(tri, mate, 0, 2) != edge(tri, first, 0, 2)
                and edge(tri, mate, 1, 2) == edge(tri, first, 1, 2)):
                yield [reorder(mate, (0, 2, 1)), *data]


def run(width, schedule, recognise):
    n = width + 1
    tri, (xf, hf, uf, df), rails = seed(n)
    remaining = set(range(1, n))
    saved = []
    def live_panels(i):
        h, x, u, d = [at(tri, z) for z in (hf, xf, uf, df)]
        faces = fan_lookup(tri, x)
        pair = [edge(tri, z, 0, 1) for z in rails]
        return paired_panels(tri, faces, h, d, u, i, pair)

    first = next(live_panels(1))
    # These flags name the secondary YD and DU, in that order.
    outer = [(first[0], (0, 1)), (first[2], (1, 2))]
    def fixed_outer(q):
        return (edge(tri, q[0], 0, 1), edge(tri, q[2], 1, 2)) == tuple(
            edge(tri, flag, *ends) for flag, ends in outer)

    for step, i in enumerate(schedule, 1):
        full = next(q for q in live_panels(i) if fixed_outer(q))
        assert certify_port(tri, PANELS, full) == 1
        assert {edge(tri, full[0], 0, v) for v in (1, 2)}.isdisjoint(
            {edge(tri, row, 0, v) for row in full[1:] for v in (1, 2)})
        fresh = insert_cone(tri, PANELS, full)
        assert tri.size() == 4*n + 4 + 8*step
        saved.append((fresh, i))
        remaining.remove(i)
        for j in remaining:
            assert any(fixed_outer(q) for q in live_panels(j))
        h, x = at(tri, hf), at(tri, xf)
        assert sum(1 for e in tri.edges() if set(vertices(e, 2)) == {x, h}) == 2
        material = {frozenset(vertices(e, 2)) for e in tri.edges()}
        for z, j in saved:
            marker = at(tri, z)
            assert frozenset((h, marker)) in material
            assert frozenset((marker, at(tri, (j, 3)))) in material
    if recognise:
        tri.simplify()
        assert tri.isSphere()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=9)
    parser.add_argument('--seed', type=int, default=17)
    parser.add_argument('--all-orders', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    assert args.width >= 2
    sites = list(range(1, args.width + 1))
    Random(args.seed).shuffle(sites)
    orders = permutations(sites) if args.all_orders else [sites]
    count = 0
    for order in orders:
        run(args.width, order, args.recognise)
        count += 1
    print(f'{count} schedules of {args.width} writes kept both true rails at every live group.')
