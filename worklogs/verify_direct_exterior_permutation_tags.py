"""Print each real letter as a common material vertex on two exterior edge circles."""

from argparse import ArgumentParser
from itertools import combinations
from random import Random

from verify_lune_midpoint_vertices import bisect
from verify_arbitrary_length_pole_routes import lift_banks
from verify_bulk_permutation_edge_registers import R, at, between, bulk, cells, compress, cyclic, vertices
from verify_native_permutation_path_fillings import face_flag, insert_cone
from verify_planar_reference_caps import cap_ribbon_detours
from verify_two_pole_polygon_resolution import fold_bank_pairs


def facets_on(tri, edge_id, third):
    faces = set()
    for em in tri.edge(edge_id).embeddings():
        t, p = em.simplex(), em.vertices()
        if t.vertex(p[2]).index() == third:
            faces.add(t.triangle(p[3]).index())
    return sorted(faces)


def ambient(tri, face):
    em = tri.triangle(face).embedding(0)
    return em.simplex().index(), em.face()


def tip_index(triangle, third):
    return vertices(triangle, 3).index(third)


def install(permutation):
    n = len(permutation)
    tri = bulk(permutation)
    coords = [(0, 0), (0, 2), (0, 3), (n, 2), (7*n, 0)]

    def roles():
        return [at(tri, f) for f in coords]

    q, h, d, r, u = roles()
    orig = [tri.tetrahedron(i).edge(2, 3).index() for i in range(n)]
    initial, = cells(tri, q, h, d, orig).values()
    flags = [[face_flag(tri, f, (q, h, d)) for f in initial[i]] for i in range(n)]
    readers = [[ambient(tri, facets_on(tri, e, s)[0]) for s in (r, u)] for e in orig]
    tags = []
    detours = []
    chosen = []
    other = []
    for i, pair in enumerate(flags):
        tips = []
        for source in pair:
            idx, _ = insert_cone(tri, [('q', 'h', 'd')], [source], check_closed=False)
            tips.append((idx, 0))
        # The first detour is the chosen ribbon arm, the second is its uncut mate.
        idx = tips[0][0]
        detours.extend(((idx, 3, (1, 2, 0)), (idx, 2, (1, 0, 3))))
        chosen.append(tips[0])
        other.append(tips[1])
        q, h, d, r, u = roles()
        e = tri.tetrahedron(i).edge(2, 3).index()
        b, c = [at(tri, f) for f in tips]
        f, = facets_on(tri, e, b)
        g, = facets_on(tri, e, c)
        flag1 = face_flag(tri, f, (h, d, b))
        flag2 = face_flag(tri, g, (d, h, c))
        root, _ = insert_cone(tri, [('h','d','b'), ('d','h','c')], [flag1, flag2], check_closed=False)
        tags.append((root, 0))
        for index, (k, face) in enumerate(readers[i]):
            q, h, d, r, u = roles()
            l = at(tri, tags[-1])
            head = (r, u)[index]
            active = tri.tetrahedron(k).triangle(face)
            corner = tip_index(active, head)
            side = active.edge(corner).index()
            loc = tri.triangle(facets_on(tri, side, l)[0])
            assert tri.move02(active, corner, loc, tip_index(loc, l))
        assert tri.isValid() and tri.isOrientable()
    return tri, coords, tags, detours, chosen, other


def read(tri, coords, tags, permutation):
    q, h, d, r, u = [at(tri, f) for f in coords]
    letters = {at(tri, f): i for i, f in enumerate(tags)}
    assert len(letters) == len(tags)
    for a, b, expected in ((h, r, list(range(len(tags)))),
                           (d, u, [permutation.index(i) for i in range(len(tags))])):
        edge, = between(tri, a, b)
        word = [letters[v] for em in edge.embeddings()
                if (v := em.simplex().vertex(em.vertices()[2]).index()) in letters]
        assert len(word) == len(tags) and cyclic(word) == cyclic(expected)


def try_fold(tri, coords, tags, permutation, apex):
    q, h, d, _, _ = [at(tri, f) for f in coords]
    z = at(tri, apex)
    rail = between(tri, q, z)
    if len(rail) != 1:
        return False
    genus = 1 - tri.vertex(z).linkEulerChar() // 2
    if not genus:
        return False
    # Only the last batch of cap tetrahedra meets QZ. All older flags are stable.
    T, mid = bisect(tri, rail[0])
    w = mid.index()
    q, h, d, _, _ = [at(T, f) for f in coords]
    z, = [v.index() for v in T.vertices() if v.isIdeal() and v.index() != q]
    read(T, coords, tags, permutation)
    for material in (h, d):
        loc = []
        for rim in between(T, w, material):
            fp, = facets_on(T, rim.index(), q)
            fz, = facets_on(T, rim.index(), z)
            loc.append((fp, fz))
        for (a, f), (b, g) in combinations(loc, 2):
            target = R.Triangulation3(T)
            # The two Q-side triangles share QW and have different Q->material rays.
            outer = lift_banks(target, [face_flag(target, a, (q, w, material)),
                                        face_flag(target, b, (q, material, w))])
            flags = [(k, cs[-1]) for (k, cs), _ in outer]
            Q = coords[0]
            zt = target.vertex(z).embedding(0)
            Z = zt.simplex().index(), zt.face()
            start = target.size()
            compress(target, z, material, w, f, g)
            z1 = at(target, Z)
            if target.vertex(z1).linkEulerChar() != 4 - 2 * genus:
                continue
            fold_bank_pairs(target, (flags, [(start, 1), (start + 1, 1)]))
            assert target.isValid() and target.isOrientable() and target.isConnected()
            assert target.vertex(at(target, Q)).linkEulerChar() == 2 - 2 * genus
            assert target.vertex(at(target, Z)).linkEulerChar() == 4 - 2 * genus
            read(target, coords, tags, permutation)
            if genus == 1:
                assert target.recogniseHandlebody() == 1
            return True
    raise AssertionError('No nonseparating Z cap with a Q disk to fold')


def duplicated_ears(block_order):
    """Remove every added four-valent cuff and check both polar bridge faces."""
    pi = [2 * dest + k for dest in block_order for k in (0, 1)]
    tri, coords, tags, detours, chosen, other = install(pi)
    start = cap_ribbon_detours(tri, detours)
    q = at(tri, coords[0])
    z = at(tri, (start, 0))

    def poles(space):
        root = at(space, coords[0])
        second, = [v.index() for v in space.vertices() if v.isIdeal() and v.index() != root]
        return root, second

    assert tri.vertex(z).isIdeal()
    for i in range(len(block_order)):
        q, z = poles(tri)
        a, b = [at(tri, f) for f in chosen[2*i:2*i+2]]
        eligible = []
        for e in between(tri, q, z):
            rim = {em.simplex().vertex(em.vertices()[2]).index() for em in e.embeddings()}
            if e.degree() == 4 and a in rim and b in rim:
                eligible.append(e.index())
        edge, = eligible
        for axis in (0, 1):
            next_tri = R.Triangulation3(tri)
            assert next_tri.move44(next_tri.edge(edge), axis)
            q1, z1 = poles(next_tri)
            u, v = [at(next_tri, f) for f in chosen[2*i:2*i+2]]
            legs = between(next_tri, u, v)
            if legs:
                bridge, = legs
                assert len(facets_on(next_tri, bridge.index(), q1)) == 1
                assert len(facets_on(next_tri, bridge.index(), z1)) == 1
                tri = next_tri
                break
        else:
            raise AssertionError('Neither octahedral axis gave the private bridge')
        read(tri, coords, tags, pi)
    q, z = poles(tri)
    assert len(between(tri, q, z)) == 1
    zf = tri.vertex(z).embedding(0)
    return try_fold(tri, coords, tags, pi, (zf.simplex().index(), zf.face()))


def verify(permutation):
    tri, coords, tags, detours, chosen, other = install(permutation)
    read(tri, coords, tags, permutation)
    start = cap_ribbon_detours(tri, detours)
    read(tri, coords, tags, permutation)
    return try_fold(tri, coords, tags, permutation, (start, 0))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=5)
    parser.add_argument('--samples', type=int, default=8)
    args = parser.parse_args()
    rng = Random(3128)
    orders = [list(range(args.width))] + [rng.sample(range(args.width), args.width) for _ in range(args.samples)]
    assert duplicated_ears([1, 0, 2])
    count = sum(verify(p) for p in orders)
    print(f'Read all {len(orders)} tagged tables and folded {count} one-face tables.')
