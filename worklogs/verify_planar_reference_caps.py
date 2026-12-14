"""Cap a planar working graph and check the renewed spokes of a bouquet."""

from verify_arbitrary_length_pole_routes import lift_banks
from verify_bulk_permutation_edge_registers import R, at, cells, polygon_stock
from verify_coidentifying_cohort_tips import panel, weld_transversely
from verify_native_permutation_path_fillings import face_flag, insert_cone


def planar_cap(tri, flags):
    """Insert the private detours and the cone on the specified ribbon map."""
    detours = []
    for flag in flags:
        idx, _ = insert_cone(tri, [('q', 'u', 'v')], [flag], check_closed=False)
        detours.extend(((idx, 3, (1, 2, 0)), (idx, 2, (1, 0, 3))))
    start = cap_ribbon_detours(tri, detours)
    assert tri.tetrahedron(start).vertex(0).linkEulerChar() == 2
    return start


def cap_ribbon_detours(tri, detours):
    """Attach the cone on a capped orientable ribbon neighbourhood."""
    banks = [side for pair in lift_banks(tri, detours) for side in pair]
    lookup = {(k, corners[3]): i for i, (k, corners) in enumerate(banks)}
    sectors = []
    for i, (k, corners) in enumerate(banks):
        for end in (1, 2):
            q, tip, entry = corners[0], corners[end], corners[3]
            tet = tri.tetrahedron(k)
            while True:
                exit_face, = set(range(4)) - {q, tip, entry}
                j = lookup.get((tet.index(), exit_face))
                if j is not None:
                    if i < j:
                        sectors.append((i, end, j, banks[j][1].index(tip)))
                    break
                perm = tet.adjacentGluing(exit_face)
                tet = tet.adjacentTetrahedron(exit_face)
                q, tip, entry = perm[q], perm[tip], perm[exit_face]
    for k, cs in banks[::2]:
        tri.tetrahedron(k).unjoin(cs[3])
    start = tri.size()
    tri.newTetrahedra(len(banks))
    for j, (k, cs) in enumerate(banks):
        tet = tri.tetrahedron(start + j)
        tet.join(0, tri.tetrahedron(k), R.Perm4(cs[3], *cs[:3]))
        if j % 2 == 0:
            tet.join(1, tri.tetrahedron(start + j + 1), R.Perm4())
    for i, end, j, other in sectors:
        perm = R.Perm4() if end == other else R.Perm4(2, 3)
        tri.tetrahedron(start + i).join(4 - end, tri.tetrahedron(start + j), perm)
    assert tri.isValid() and tri.isOrientable()
    return start


def check_bouquet(k):
    # One private destination group per adjacent pair of host sites.
    tri = polygon_stock(2 * k)
    for j in range(k):
        donor = polygon_stock(4)
        host_pages = [panel(tri, (0, 0), (0, 2), (i, 3)) for i in (2*j, 2*j+1)]
        donor_pages = [panel(donor, (0, 2), (i, 3), (0, 0)) for i in (0, 2)]
        weld_transversely(tri, donor, host_pages, donor_pages)
    q, h = [at(tri, f) for f in ((0, 0), (0, 2))]
    assert tri.vertex(q).linkEulerChar() == 2 - 2*k
    flags = []
    for j in range(k):
        sites = (2*j, 2*j+1)
        d = at(tri, (sites[0], 3))
        rims = [tri.tetrahedron(i).edge(2, 3).index() for i in sites]
        loc, = cells(tri, q, h, d, rims).values()
        flags.extend(face_flag(tri, loc[i][0], (q, h, d)) for i in (0, 1))
    old = tri.size()
    start = planar_cap(tri, flags)
    z = tri.tetrahedron(start).vertex(0).index()
    h = at(tri, (0, 2))
    edge, = [e for e in tri.edges() if {e.vertex(i).index() for i in (0, 1)} == {z, h}]
    assert edge.degree() == 4*k and tri.size() == old + 12*k
    assert tri.collapseEdge(edge)
    assert tri.size() == old + 8*k and tri.isValid() and tri.isOrientable()
    q, h = [at(tri, f) for f in ((0, 0), (0, 2))]
    ds = [at(tri, (2*j, 3)) for j in range(k)]
    assert len(set(ds)) == k and ds == [at(tri, (2*j+1, 3)) for j in range(k)]
    spokes = {}
    for f in tri.triangles():
        vs = [f.vertex(i).index() for i in range(3)]
        if q not in vs or h not in vs:
            continue
        third = set(vs) - {q, h}
        if len(third) != 1 or not third.issubset(ds):
            continue
        d, = third
        rail = f.edge(vs.index(d)).index()
        spokes.setdefault(rail, {}).setdefault(d, set()).add(f.edge(vs.index(h)).index())
    assert any(all(len(row.get(d, ())) == 2 for d in ds) for row in spokes.values())
    tri.simplify()
    assert tri.isSphere()


if __name__ == '__main__':
    for k in (2, 3, 4, 5, 8):
        check_bouquet(k)
        print(f'{k} handles removed; one actual source direction reaches both daughters of every target.')
