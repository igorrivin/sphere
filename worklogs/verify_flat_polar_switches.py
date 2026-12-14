"""Smooth both ends of a tagged two-pole table by re-pairing nine triangles."""

from itertools import combinations, product

from verify_direct_exterior_permutation_tags import (
    R, at, between, bisect, cap_ribbon_detours, face_flag, facets_on, install,
    lift_banks, read,
)


def vertex_flag(vertex):
    emb = vertex.embedding(0)
    return emb.simplex().index(), emb.face()


def edge_on(tri, face, v, w):
    emb = tri.triangle(face).embedding(0)
    tet, local = emb.simplex(), emb.vertices()
    corners = {tet.vertex(local[j]).index(): local[j] for j in range(3)}
    return tet.edge(corners[v], corners[w]).index()


def cycle_faces(tri, faces, shift):
    banks = lift_banks(tri, faces)
    for (tet, order), _ in banks:
        tri.tetrahedron(tet).unjoin(order[3])
    for j, ((tet, order), _) in enumerate(banks):
        other, dest = banks[(j + shift) % len(banks)][1]
        gluing = R.Perm4(*(dest[order.index(c)] for c in range(4)))
        tri.tetrahedron(tet).join(order[3], tri.tetrahedron(other), gluing)


def verify():
    permutation = [4, 3, 2, 1, 0]
    tri, coords, tags, paths, _, _ = install(permutation)
    start = cap_ribbon_detours(tri, paths)
    q, h, d, _, u = (at(tri, flag) for flag in coords)
    z = at(tri, (start, 0))
    rail, = between(tri, q, z)
    tri, midpoint = bisect(tri, rail)
    w = midpoint.index()
    q, h, d, _, u = (at(tri, flag) for flag in coords)
    z, = [v.index() for v in tri.vertices() if v.isIdeal() and v.index() != q]
    qflag, zflag = (vertex_flag(tri.vertex(v)) for v in (q, z))
    assert tri.vertex(q).linkEulerChar() == tri.vertex(z).linkEulerChar() == -2
    assert tri.size() == 140
    read(tri, coords, tags, permutation)

    # K has a separate spoke at each site. Its opposite apex is U, and the
    # two printed readers are HR and DU. No triangle at K contains either rail.
    hub, = [v.index() for v in tri.vertices() if v.index() not in (q, z, h, d, w, u)
            and len(between(tri, q, v.index())) == len(between(tri, u, v.index())) == 1
            and len(between(tri, h, v.index())) == len(permutation)]
    spokes = []
    for edge in between(tri, h, w):
        fq, = facets_on(tri, edge.index(), q)
        fz, = facets_on(tri, edge.index(), z)
        fk = facets_on(tri, edge_on(tri, fq, q, h), hub)
        if fk:
            spokes.append((face_flag(tri, fq, (q, w, h)),
                           face_flag(tri, fz, (z, w, h)),
                           [face_flag(tri, face, (q, hub, h)) for face in fk]))
    for chosen in combinations(spokes, 3):
        for shift in (1, -1):
            middle = R.Triangulation3(tri)
            cycle_faces(middle, [f[0] for f in chosen], shift)
            cycle_faces(middle, [f[1] for f in chosen], -shift)
            if not (middle.isValid() and middle.isOrientable() and middle.isConnected()):
                continue
            if middle.vertex(at(middle, qflag)).linkEulerChar() != -2:
                continue
            if middle.vertex(at(middle, zflag)).linkEulerChar() != 2:
                continue
            for faces in product(*(row[2] for row in chosen)):
                result = R.Triangulation3(middle)
                cycle_faces(result, list(faces), -shift)
                if not (result.isValid() and result.isOrientable() and result.isConnected()
                        and not result.isIdeal() and result.isClosed()):
                    continue
                read(result, coords, tags, permutation)
                assert result.size() == 140
                reduced = R.Triangulation3(result)
                reduced.simplify()
                if reduced.isSphere():
                    read(middle, coords, tags, permutation)
                    assert middle.recogniseHandlebody() == 2
                    print(f'All five tags survive. The intermediate is a genus-two '
                          f'handlebody and the closed result is S^3 ({result.size()} tetrahedra).')
                    return
    raise AssertionError('No simultaneous smoothing at K and W')


if __name__ == '__main__':
    verify()
