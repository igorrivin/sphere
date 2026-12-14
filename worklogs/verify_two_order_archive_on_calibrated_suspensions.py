"""Create and read a matching of two facial intervals through four compressions per slot."""

from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from random import Random

from verify_calibrated_two_rail_suspension import (
    R, at, monogon, rail_rows, suspension, two_edge_cap, working_faces,
)
from verify_folding_an_embedded_bigon import fold_bigon
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_stationary_suspended_port import fan_lookup


def face_words(permutation):
    m = len(permutation)
    assert m and sorted(permutation) == list(range(m))
    block = 'BdgasxbGADyXS'
    rotation = [(i, c) for i in range(m) for c in block] + [(i, 'Y') for i in range(m)]
    successor = dict(zip(rotation, rotation[1:] + rotation[:1]))
    inverse = {j: i for i, j in enumerate(permutation)}
    mate = {}
    for i, c in rotation:
        j = permutation[i] if c == 'y' else inverse[i] if c == 'Y' else i
        mate[i, c] = (j, c.swapcase())
    seen = set()
    faces = []
    for start in rotation:
        d = start
        row = []
        while d not in seen:
            row.append(d)
            seen.add(d)
            d = successor[mate[d]]
        if row:
            assert d == start
            faces.append(row)
    assert sorted(map(len, faces)) == [2]*m + [12*m]
    return faces, mate


def marked_suspension(permutation):
    faces, mate = face_words(permutation)
    main = max(range(len(faces)), key=lambda i: len(faces[i]))
    rows, sites, tags = [], {}, {}
    for j, face in enumerate(faces):
        for d, other in zip(face, face[1:] + face[:1]):
            pentagon = [('W', d), ('W', other), ('T', other), ('O', j), ('T', d)]
            sites[d] = len(rows)
            tags[d] = (len(rows)+4, 0)
            rows.extend((v, pentagon[(i+1) % 5], ('S', d)) for i, v in enumerate(pentagon))
    surface = R.Triangulation2()
    surface.newTriangles(len(rows))
    pending = {}
    for i, row in enumerate(rows):
        for f in range(3):
            # Exclude the parameter polygon's sides even when the polygon is a bigon.
            if i % 5 == 0 and f == 2:
                continue
            key = frozenset(v for c, v in enumerate(row) if c != f)
            if key not in pending:
                pending[key] = (i, f)
                continue
            j, g = pending.pop(key)
            p = R.Perm3(*(g if c == f else rows[j].index(v) for c, v in enumerate(row)))
            surface.triangle(i).join(f, surface.triangle(j), p)
    assert not pending
    for d, i in sites.items():
        if d[1].islower():
            surface.triangle(i).join(2, surface.triangle(sites[mate[d]]), R.Perm3(0, 1))
    m = len(permutation)
    assert surface.isValid() and surface.isClosed() and surface.isOrientable()
    assert surface.eulerChar() == 2-6*m
    centre = next((i, c) for i, row in enumerate(rows) for c, v in enumerate(row) if v == ('O', main))
    return suspension(surface), [(0, 3), (surface.size(), 3), (0, 0), centre], sites, tags


def read_pairing(tri, q, o, sources, destinations):
    """The flags select the oriented clock and its two marked initial sites."""
    n = len(sources)
    slot = {v: i for i, v in enumerate(sources + destinations)}
    material = set()
    for edge in tri.edges():
        u, v = (edge.vertex(j).index() for j in range(2))
        if u in slot and v in slot:
            material.add(tuple(sorted((slot[u], slot[v]))))
    assert len(slot) == 2*n and len(material) == n
    assert all(i < n <= j for i, j in material)
    # Rail orientation and initial corner are marks of polynomial multiplicity.
    order, = rail_rows(tri, q, o, sources + destinations)
    i = order.index(0)
    oriented = order[i:] + order[:i]
    if (n > 1 and oriented[1] != 1) or (n == 1 and oriented[1] != n):
        order.reverse()
        i = order.index(0)
        oriented = order[i:] + order[:i]
    assert oriented[:n] == list(range(n))
    dest = {label: j for j, label in enumerate(oriented[n:])}
    partner = dict(material)
    return [dest[partner[i]] for i in range(n)]


def archived_chart(permutation):
    m = len(permutation)
    tri, pole_flags, sites, tags = marked_suspension(permutation)

    def poles():
        return [at(tri, f) for f in pole_flags]

    def lookup(pole, i, c):
        w = at(tri, pole_flags[2])
        label = tri.tetrahedron(sites[i, c]).edge(0, 1).index()
        row, = working_faces(tri, pole, w)[label]
        return row

    def ray(flag):
        t, _, (a, b, _) = flag
        return tri.tetrahedron(t).edge(a, b).index()

    calibrations = []
    for i in range(m):
        q, _, _, _ = poles()
        f, dirs = lookup(q, i, 'g')
        assert dirs[0] == dirs[1]
        calibrations.append(monogon(tri, f, q))

    for i in range(m):
        q, h, w, _ = poles()
        qa, da = lookup(q, i, 'a')
        qb, db = lookup(q, i, 'b')
        assert set(da) == set(db) and da[0] != da[1]
        pair = two_edge_cap(tri, (qa, qb), q, da[0])
        _, h, w, _ = poles()
        hb, dirs = lookup(h, i, 'b')
        assert dirs[0] == dirs[1]
        cap_b = monogon(tri, hb, h)
        _, h, w, _ = poles()
        ha, dirs = lookup(h, i, 'a')
        assert dirs[0] != dirs[1]
        fold_bigon(tri, [ha, *[tri.tetrahedron(k).triangle(1).index()
                               for k in (pair, pair+1, cap_b)]], h, w)
        q, _, w, _ = poles()
        fans = fan_lookup(tri, q)
        first, second = [at(tri, tags[i, c]) for c in ('s', 'b')]
        choices = [(a, b) for a in fans[w, first] for b in fans[w, second] if ray(a) == ray(b)]
        assert choices
        insert_pillow(tri, *choices[0])
        q, h, w, _ = poles()
        seam, dirs = lookup(h, i, 's')
        assert dirs[0] == dirs[1]
        cap_s = monogon(tri, seam, h)
        for pole_index, c, cap in ((0, 's', cap_s), (1, 'g', calibrations[i])):
            pole, w = at(tri, pole_flags[pole_index]), at(tri, pole_flags[2])
            face, dirs = lookup(pole, i, c)
            assert dirs[0] != dirs[1]
            fold_bigon(tri, [face, tri.tetrahedron(cap).triangle(1).index()], pole, w)
        q, h, w, _ = poles()
        assert tri.vertex(q).linkEulerChar() == 2-4*m+2*(i+1)
        assert tri.vertex(h).linkEulerChar() == 2-6*m+4*(i+1)

    q, h, w, o = poles()
    q_data, h_data = set(), set()
    private = []
    for i in range(m):
        for c in 'xy':
            q_data.update(lookup(q, i, c)[1])
        for c in 'dxy':
            h_data.update(lookup(h, i, c)[1])
        private.append(set(lookup(q, i, 'd')[1]))
    assert len(q_data) == len(h_data) == 1
    assert all(len(pair) == 2 and q_data <= pair for pair in private)
    assert len(set.union(*private)) == m+1
    assert tri.isValid() and tri.isConnected() and tri.isOrientable()
    assert all(v.linkType() == R.Vertex3.Link.Sphere for v in tri.vertices() if v.index() not in (q, h))
    assert tri.homology().rank() == 2*m and tri.homology().countInvariantFactors() == 0
    assert tri.size() == 180*m
    sources, destinations = [[at(tri, tags[i, c]) for i in range(m)] for c in ('s', 'b')]
    decoded = read_pairing(tri, q, o, sources, destinations)
    assert decoded == list(permutation), (decoded, permutation)
    return tri, pole_flags, sites, tags


def verify(permutation):
    return archived_chart(permutation)[0]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=4)
    parser.add_argument('--seed', type=int, default=811)
    parser.add_argument('--all-orders', action='store_true')
    args = parser.parse_args()
    order = list(range(args.width))
    Random(args.seed).shuffle(order)
    orders = permutations(range(args.width)) if args.all_orders else [order]
    signatures = Counter(verify(p).isoSig() for p in orders)
    print(f'{sum(signatures.values())} decoded inputs, {len(signatures)} unmarked signatures, '
          f'{180*args.width} tetrahedra and residual genus {args.width} at each pole.')
