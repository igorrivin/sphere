"""Fill the slit along a triangulated polygon with the cone on its doubled boundary."""

from collections import defaultdict

from verify_arbitrary_length_pole_routes import R, lift_banks


def insert_cone(tri, polygon, flags, *, check_closed=True):
    banks = lift_banks(tri, flags)
    adjacency = defaultdict(list)
    for i, face in enumerate(polygon):
        for p in range(3):
            edge = frozenset(role for c, role in enumerate(face) if c != p)
            adjacency[edge].append((i, p))
    start = tri.size()
    tri.newTetrahedra(2*len(polygon))
    for (k, cs), _ in banks:
        tri.tetrahedron(k).unjoin(cs[-1])
    for i, sides in enumerate(banks):
        for bank, (k, cs) in enumerate(sides):
            cell = tri.tetrahedron(start + 2*i + bank)
            cell.join(0, tri.tetrahedron(k), R.Perm4(cs[-1], *cs[:3]))
    for sheets in adjacency.values():
        assert 1 <= len(sheets) <= 2
        if len(sheets) == 1:
            i, p = sheets[0]
            tri.tetrahedron(start + 2*i).join(p+1,
                tri.tetrahedron(start + 2*i + 1), R.Perm4())
            continue
        (i, p), (j, q) = sheets
        perm = R.Perm4(0, *[q+1 if c == p else polygon[j].index(role)+1
                             for c, role in enumerate(polygon[i])])
        for bank in (0, 1):
            tri.tetrahedron(start + 2*i + bank).join(p+1,
                tri.tetrahedron(start + 2*j + bank), perm)
    assert tri.isValid() and tri.isOrientable() and tri.isConnected()
    if check_closed:
        assert tri.isClosed()
    return start, 0
