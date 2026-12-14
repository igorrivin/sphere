"""Verify the four cap triangles on common data charts for a fixed-order word."""

from argparse import ArgumentParser
from collections import defaultdict
from random import Random

from read_four_rail_clock import indexed_charts
from verify_arbitrary_length_pole_routes import R, certify_port
from verify_chronology_on_four_rims import candidate_writes
from verify_two_stationary_directions import at, edge, insert_cone, seed, vertices


# The appended face's first two corners identify which edge of the prefix it caps.
TYPES = ('HXZ', 'YHZ', 'DYZ', 'UDZ')


def unmarked_word(tri):
    words = set()
    for sites, centres, neighbours in indexed_charts(tri, opposite_rank=4):
        parents = {v for v in centres if sites[v] <= 4}
        data = sorted(centres - parents, key=sites.get)
        if any(len(neighbours[v] & centres) != 1 or not (neighbours[v] & parents) for v in data):
            continue
        words.add(tuple(sites[next(iter(neighbours[v] & parents))] - 1 for v in data))
    word, = words
    return word


def prepared_stock(n):
    tri, roles, rails = seed(n)
    parents = {}
    for a in range(4):
        i = a + 1
        options = candidate_writes(tri, roles, {i}, {})
        # All four initial writes keep the same designated data/spare rails.
        polygon, flags, _ = next(q for q in options[i]
                                 if edge(tri, q[1][1], 0, 1) == edge(tri, rails[0], 0, 1)
                                 and edge(tri, q[1][0], 0, 2) == edge(tri, rails[1], 0, 1))
        parents[a] = insert_cone(tri, polygon, flags)
    return tri, roles, parents


def common_caps(tri, roles, parents, sites):
    candidates = candidate_writes(tri, roles, sites, parents)
    available = {}
    for station, charts in candidates.items():
        lookup = defaultdict(dict)
        for polygon, flags, parent in charts:
            if polygon[-1] == TYPES[parent]:
                prefix = tuple((k, f, tuple(cs)) for k, f, cs in flags[:4])
                lookup[prefix][parent] = polygon, flags
        available[station] = next(v for v in lookup.values() if len(v) == 4)
    return available


def verify(word, recognise):
    n = len(word) + 5
    tri, roles, parents = prepared_stock(n)
    centres = []
    for step, symbol in enumerate(word):
        available = common_caps(tri, roles, parents, set(range(step + 5, n)))
        polygon, flags = available[step + 5][symbol]
        centres.append(insert_cone(tri, polygon, flags))
    material = {frozenset(vertices(e, 2)) for e in tri.edges()}
    for i, flag in enumerate(centres, 5):
        node = at(tri, flag)
        assert frozenset((at(tri, (i, 3)), node)) in material
        assert [a for a, f in parents.items()
                if frozenset((node, at(tri, f))) in material] == [word[i - 5]]
    assert tri.size() == 14*len(word) + 56
    if len(word) >= 5:
        rebuilt = R.Triangulation3.fromIsoSig(tri.isoSig())
        assert unmarked_word(rebuilt) == tuple(word)
    if recognise:
        tri.simplify()
        assert tri.isSphere()


def verify_subsets(subsets, recognise):
    """Each centre sees precisely the named subset, even on an unlabelled copy."""
    m = len(subsets)
    assert m >= 9 and sum(map(len, subsets)) == 2*m
    n = m + 5
    tri, roles, parents = prepared_stock(n)
    for station, subset in enumerate(subsets, 5):
        stock = common_caps(tri, roles, parents, set(range(station, n)))[station]
        base, first = stock[0]
        polygon, flags = list(map(tuple, base[:4])), list(first[:4])
        for a in sorted(subset):
            word, charts = stock[a]
            # Each cap is attached at its indicated true edge, and its
            # abstract parent name differs from those of the other caps.
            polygon.append((*word[-1][:2], f'parent{a}'))
            flags.append(charts[-1])
        assert certify_port(tri, polygon, flags) == 1
        insert_cone(tri, polygon, flags)
    assert tri.size() == 16*m + 56
    out = R.Triangulation3.fromIsoSig(tri.isoSig())
    readings = set()
    for sites, centres, neighbours in indexed_charts(out, opposite_rank=4):
        masters = {v for v in centres if sites[v] <= 4}
        data = sorted(centres - masters, key=sites.get)
        if any(neighbours[v] & (centres - masters) for v in data):
            continue
        result = tuple(frozenset(sites[w] - 1 for w in neighbours[v] & masters)
                       for v in data)
        if sum(map(len, result)) == 2*m:
            readings.add(result)
    assert readings == {tuple(map(frozenset, subsets))}
    if recognise:
        tri.simplify()
        assert tri.isSphere()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--length', type=int, default=24)
    parser.add_argument('--seed', type=int, default=13)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--subsets', action='store_true')
    args = parser.parse_args()
    rng = Random(args.seed)
    if args.subsets:
        positions = set(rng.sample(range(4*args.length), 2*args.length))
        subsets = [frozenset(a for a in range(4) if 4*i+a in positions)
                   for i in range(args.length)]
        verify_subsets(subsets, args.recognise)
        print('Recovered all subsets at', len(subsets), 'stations')
    else:
        sample = [rng.randrange(4) for _ in range(args.length)]
        verify(sample, args.recognise)
        print('Verified every remaining four-parent chart, recovered word', ''.join(map(str, sample)))
