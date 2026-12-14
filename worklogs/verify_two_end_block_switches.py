"""Closed two-end block fixtures with the native registers and auxiliary vertices."""

from verify_direct_exterior_permutation_tags import (
    R, at, between, bisect, cap_ribbon_detours, face_flag, facets_on, install, read,
)
from verify_flat_polar_switches import cycle_faces, edge_on, vertex_flag


def multiply(left, right):
    return [left[i] for i in right]


def inverse(perm):
    result = [0] * len(perm)
    for i, j in enumerate(perm):
        result[j] = i
    return result


def put_cycle(perm, cycle):
    for i, j in zip(cycle, cycle[1:] + cycle[:1]):
        perm[i] = j


def orbit(perm, start):
    result = [start]
    i = perm[start]
    while i != start:
        result.append(i)
        i = perm[i]
    return result


def block_data(order):
    m = len(order)
    if sorted(order) != list(range(m)):
        raise ValueError('Block order must be a permutation')
    n = 3 * m + 2
    guards = [n - 2, n - 1]
    blocks, first, second = (list(range(n)) for _ in range(3))
    for i in range(m):
        put_cycle(blocks, [3*i, 3*i + 1, 3*i + 2])
    put_cycle(first, [3*i for i in range(m)] + guards)
    put_cycle(second, [3*i + 1 for i in order] + guards)
    return blocks, multiply(blocks, first), multiply(blocks, second)


def sector_rows(tri, q, z, mid, terminal, auxiliary, faces):
    rows = []
    for f in faces:
        radius = edge_on(tri, f, terminal, mid)
        far, = facets_on(tri, radius, z)
        old = edge_on(tri, f, q, terminal)
        fetch = facets_on(tri, old, auxiliary)
        rows.append((face_flag(tri, f, (q, mid, terminal)),
                     face_flag(tri, far, (z, mid, terminal)),
                     [face_flag(tri, g, (q, auxiliary, terminal)) for g in fetch]))
    return rows


def regular_switch(tri, rows, action):
    seen = set()
    for i in range(len(action)):
        if i in seen:
            continue
        cycle = orbit(action, i)
        seen.update(cycle)
        if len(cycle) == 1:
            continue
        for j, step in ((0, 1), (1, -1), (2, -1)):
            flags = [rows[k][j] if j < 2 else rows[k][j][0] for k in cycle]
            cycle_faces(tri, flags, step)


def switched_blocks(block_order):
    """Return (tri, coords, tags, native permutation, Q copies, (K_H, K_D))."""
    blocks, s, d = block_data(block_order)
    n = len(s)
    face = multiply(inverse(s), inverse(d))
    if len(orbit(face, 0)) != n:
        raise ValueError('These two block rotations do not have one face')
    # Put the two exceptional native lookups at the fixed calibration sites.
    source = orbit(s, n - 1)
    donor = orbit(inverse(d), n - 2)
    permutation = [donor.index(site) for site in source]
    tri, coords, tags, paths, chosen, _ = install(permutation)
    first = cap_ribbon_detours(tri, paths)
    q, h, dmat, r, u = (at(tri, flag) for flag in coords)
    z = at(tri, (first, 0))
    axis, = between(tri, q, z)
    tri, midpoint = bisect(tri, axis)
    w = midpoint.index()
    q, h, dmat, r, u = (at(tri, flag) for flag in coords)
    z, = [v.index() for v in tri.vertices() if v.isIdeal() and v.index() != q]
    rays, = between(tri, q, w)
    ring = [(em.simplex().vertex(em.vertices()[2]).index(),
             em.simplex().triangle(em.vertices()[3]).index()) for em in rays.embeddings()]
    first_h = next(i for i, (v, _) in enumerate(ring) if v == h)
    ring = ring[first_h:] + ring[:first_h]
    private = {at(tri, flag): i for i, flag in enumerate(chosen)}
    assert len(ring) == 4 * n
    # Number each H corner by the private B-arm met immediately after it.
    site_of_corner = [source[private[ring[4*i + 1][0]]] for i in range(n)]
    corner_of_site = inverse(site_of_corner)

    auxiliaries, charts = [], []
    for shift, terminal, outside in ((0, h, u), (2, dmat, r)):
        auxiliary, = [v.index() for v in tri.vertices()
                      if v.index() not in (q, z, h, dmat, w, r, u)
                      and len(between(tri, q, v.index())) == len(between(tri, outside, v.index())) == 1
                      and len(between(tri, terminal, v.index())) == n]
        auxiliaries.append(vertex_flag(tri.vertex(auxiliary)))
        faces = [ring[4*i + shift][1] for i in range(n)]
        charts.append(sector_rows(tri, q, z, w, terminal, auxiliary, faces))

    root_flags = [(emb.simplex().index(), emb.face()) for emb in tri.vertex(q).embeddings()]
    result = R.Triangulation3(tri)
    for rows, action in zip(charts, (blocks, multiply(d, multiply(blocks, inverse(d))))):
        native_action = multiply(corner_of_site, multiply(action, site_of_corner))
        assert all(len(row[2]) == 1 for i, row in enumerate(rows) if native_action[i] != i)
        regular_switch(result, rows, native_action)
    assert result.isValid() and result.isConnected() and result.isOrientable() and result.isClosed()
    read(result, coords, tags, permutation)
    return (result, coords, tags, permutation, {at(result, f) for f in root_flags},
            tuple(at(result, f) for f in auxiliaries))


if __name__ == '__main__':
    order = [0, 1, 2]
    t, *_ = switched_blocks(order)
    reduced = R.Triangulation3(t)
    reduced.simplify()
    group = reduced.group()
    assert group.countGenerators() == len(order) and group.countRelations() == 0
    print('Both exterior registers survive on the closed eleven-site fixture with free group of rank 3.')
