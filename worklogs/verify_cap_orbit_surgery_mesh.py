"""Native rotating disk mapping tori, retained cap cores, and section-class fillings."""

from collections import defaultdict
from functools import cmp_to_key
from itertools import combinations

from regina import engine as regina
from verify_suspended_knot_scar_readout import decode


def rotating_disk_fill(n, levels):
    rings = 3
    disk = []
    for j in range(n):
        q = (j + 1) % n
        disk.append(((0, 0), (1, j), (1, q)))
        for r in range(1, rings):
            a, b, c, d = (r, j), (r, q), (r + 1, j), (r + 1, q)
            disk.extend(((a, b, d), (a, c, d)))

    def compare(first, second):
        r, x = first
        s, y = second
        if r != s:
            return r - s
        if x == y:
            return 0
        assert (x - y) % n in (1, n - 1)
        return -1 if (x - y) % n == 1 else 1

    def point(level, site):
        r, j = site
        if level == levels:
            return (0, r, (j + 1) % n if r else 0)
        return (level, r, j)

    tetrahedra = []
    for level in range(levels):
        for triangle in disk:
            ordered = sorted(triangle, key=cmp_to_key(compare))
            lower = [point(level, v) for v in ordered]
            upper = [point(level + 1, v) for v in ordered]
            for cut in range(3):
                tetrahedra.append(tuple(lower[: cut + 1] + upper[cut:]))

    boundary = defaultdict(list)
    for tet in tetrahedra:
        for face in combinations(tet, 3):
            if all(r == rings for _, r, _ in face):
                labels = {j for _, _, j in face}
                j = next(x for x in labels if (x + 1) % n in labels)
                assert labels == {j, (j + 1) % n}
                boundary[j].append(face)
    for j in range(n):
        assert len(boundary[j]) == 2 * levels
        for bank in (j, (j + 1) % n):
            centre = (levels, 0, bank)
            for level in range(levels):
                boundary[j].append(
                    (centre, (level, rings, bank), ((level + 1) % levels, rings, bank))
                )
        block = (levels + 1, 0, j)
        tetrahedra.extend((block, *face) for face in boundary[j])

    facets = defaultdict(list)
    edges = set()
    for index, tet in enumerate(tetrahedra):
        for f in range(4):
            facets[frozenset(tet[:f] + tet[f + 1 :])].append((index, f))
        edges.update(frozenset(pair) for pair in combinations(tet, 2))
    tri = regina.Triangulation3()
    native = [tri.newTetrahedron() for _ in tetrahedra]
    for pair in facets.values():
        assert len(pair) == 2
        (i, f), (j, g) = pair
        local = [
            g if p == f else tetrahedra[j].index(x) for p, x in enumerate(tetrahedra[i])
        ]
        native[i].join(f, native[j], regina.Perm4(*local))
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    size = tri.size()
    tri.simplify()
    assert tri.isSphere()

    # Specific directed vertical edges survive in the original, unsimplified sphere.
    successor = {}
    for r in (1, 2):
        for j in range(n):
            for level in range(levels):
                a, b = point(level, (r, j)), point(level + 1, (r, j))
                assert frozenset((a, b)) in edges
                successor[a] = b
    stations = [point(0, (r, j)) for r in (1, 2) for j in range(n)]
    registry = []
    for a in stations:
        b = successor[a]
        while b not in stations:
            b = successor[b]
        registry.append(stations.index(b))
    for phase in range(n):
        bits = [int(i == 0) for i in range(n)] + [int(i == phase) for i in range(n)]
        assert decode(registry, bits) == tuple((i + phase) % n for i in range(n))
    return size


if __name__ == "__main__":
    for n in (3, 5, 8):
        size = rotating_disk_fill(n, 3)
        print(
            f"{n} moving contact pairs recovered in a Regina-recognized {size}-tetrahedron sphere"
        )
