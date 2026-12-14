"""Keep the archived permutation while filling one pole and a decreasing subsequence at the other."""

from argparse import ArgumentParser
from itertools import permutations
from random import Random

from verify_two_order_archive_on_calibrated_suspensions import (
    R, archived_chart, at, monogon, read_pairing, working_faces,
)


def first_longest_decrease(order):
    paths = []
    for i, value in enumerate(order):
        earlier = (paths[j] for j in range(i) if order[j] > value)
        paths.append(max(earlier, key=len, default=[]) + [i])
    return max(paths, key=len)


def verify(order, recognise):
    m = len(order)
    tri, flags, sites, tags = archived_chart(order)

    def cap_slot(pole_flag, index, letter):
        pole, w = at(tri, pole_flag), at(tri, flags[2])
        edge = tri.tetrahedron(sites[index, letter]).edge(0, 1).index()
        (face, rays), = working_faces(tri, pole, w)[edge]
        assert rays[0] == rays[1], (order, index, letter, rays)
        old_chi = tri.vertex(pole).linkEulerChar()
        monogon(tri, face, pole)
        assert tri.vertex(at(tri, pole_flag)).linkEulerChar() == old_chi + 2

    for i in range(m):
        cap_slot(flags[1], i, 'd')
    q, h, _, o = [at(tri, f) for f in flags]
    assert tri.vertex(h).linkEulerChar() == 2
    assert tri.vertex(q).linkEulerChar() == 2 - 2*m

    selected = first_longest_decrease(order)
    for i in selected:
        cap_slot(flags[0], i, 'y')
    q, h, _, o = [at(tri, f) for f in flags]
    remaining = m - len(selected)
    sources, destinations = [[at(tri, tags[i, c]) for i in range(m)] for c in ('s', 'b')]
    for reader_end in (q, h):
        assert read_pairing(tri, reader_end, o, sources, destinations) == list(order)
    assert tri.size() == 182*m + 2*len(selected)
    assert tri.isValid() and tri.isConnected() and tri.isOrientable()
    assert tri.vertex(q).linkEulerChar() == 2 - 2*remaining
    assert all(v.linkType() == R.Vertex3.Link.Sphere for v in tri.vertices() if v.index() != q)
    assert tri.homology().rank() == remaining and not tri.homology().countInvariantFactors()
    if recognise:
        copy = R.Triangulation3(tri)
        if remaining == 0:
            copy.simplify()
            assert copy.isSphere()
        else:
            copy.truncateIdeal()
            copy.simplify()
            assert copy.recogniseHandlebody() == remaining
    return remaining


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=4)
    parser.add_argument('--seed', type=int, default=811)
    parser.add_argument('--all-orders', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    order = list(range(args.width))
    Random(args.seed).shuffle(order)
    orders = permutations(range(args.width)) if args.all_orders else [order]
    histogram = {}
    for p in orders:
        r = verify(p, args.recognise)
        histogram[r] = 1 + histogram.get(r, 0)
    print(f'{sum(histogram.values())} permutations decoded after filling; counts by residual genus {dict(sorted(histogram.items()))}.')
