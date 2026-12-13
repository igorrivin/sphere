"""Follow a row split in a different cell and fill from either occupied daughter."""

from collections import defaultdict
from itertools import product

from verify_cartesian_quadrilateral_ports import disk_boundary, fill, read, stock
from verify_shared_binding_pants import R, cap_banks


PERMUTATION = (2, 6, 14, 3, 15, 7, 20, 0, 18, 16, 19, 11, 12,
               5, 21, 24, 1, 8, 13, 9, 22, 23, 4, 10, 17)
REMOTE = (6, 7, 10)


def cell(tri, panels, cap):
    key = f'c{cap}'
    _, boundary = disk_boundary(tri, 0, panels[key, 0] + panels[key, 1])
    return tuple(boundary[::2])


def cone_dome(panels, name):
    # The three side triangles of the old source cone above WO, OX, XW.
    return [(panels[name, role][0][0], 3, [2, 1, 0]) for role in (0, 2, 1)]


def reversed_faces(faces):
    return [(k, f, [cs[1], cs[0], cs[2]]) for k, f, cs in faces]


def boundary(tri, disk):
    """Return the oriented four external edges of a checked triangulated disk."""
    spans, vertices, faces = defaultdict(list), set(), set()
    for k, f, cs in disk:
        tet = tri.tetrahedron(k)
        faces.add(tet.triangle(f).index())
        for a, b in zip(cs, cs[1:] + cs[:1]):
            x, y = [tet.vertex(c).index() for c in (a, b)]
            vertices.add(x)
            spans[tet.edge(a, b).index()].append((x, y))
    assert len(faces) == 6 and len(vertices) == 6
    assert sorted(map(len, spans.values())) == [1] * 4 + [2] * 7
    assert all(len(occ) == 1 or occ[0] == tuple(reversed(occ[1])) for occ in spans.values())
    edges = {occ[0]: e for e, occ in spans.items() if len(occ) == 1}
    assert len(edges) == 4 and len({a for a, _ in edges}) == 4
    return edges


def verify():
    tri, panels, tracks, receipts, cap_flags = stock(PERMUTATION)
    pairs = sorted(tuple(sorted(PERMUTATION[i:i + 2])) for i in range(1, len(PERMUTATION), 2))
    assert read(tri, tracks, receipts, cap_flags) == pairs
    outer = cone_dome(panels, 'c0')
    fill(tri, panels, 0, 0, (('c0', 'c0'), ('c4', 'c4')))
    assert read(tri, tracks, receipts, cap_flags) == pairs
    remote_cells = {cell(tri, panels, cap) for cap in REMOTE}
    remote, = remote_cells
    local = cell(tri, panels, 9)
    assert local[0] == remote[0] and local[1] != remote[1]

    fill(tri, panels, 1, 1, (('f000', 'c0'), ('c9', 'c9')))
    assert read(tri, tracks, receipts, cap_flags) == pairs
    daughters = [cell(tri, panels, cap) for cap in REMOTE]
    assert daughters[0][0] != daughters[1][0] == daughters[2][0]
    assert len({site[1] for site in daughters}) == 1

    # Check all old and output panels of the merged class. Neither original
    # sign can make a three-panel-chart disk in the second occupied cell.
    origins = {'c0', 'c4', 'c9'} | {f'f{i}{s}{p}' for i, s, p in product(range(2), repeat=3)}
    available = defaultdict(list)
    for (name, role), faces in panels.items():
        if name in origins:
            available[role].append(faces)
    for kind in (0, 1):
        for a, b in product(available[0], available[kind + 1]):
            try:
                _, border = disk_boundary(tri, kind, a + b)
            except AssertionError:
                continue
            assert tuple(border[::2]) != daughters[1]

    # The fresh disk always uses OY. On the far daughter the master uses WX.
    old = tri.size()
    for cap in REMOTE:
        source = (panels['f110', 0] + panels['c4', 2] if cap == 6
                  else reversed_faces(outer + panels['f011', 1]))
        target = panels[f'c{cap}', 0] + panels[f'c{cap}', 2]
        a, b = boundary(tri, source), boundary(tri, target)
        assert a.keys() == b.keys()
        assert {a[side] for side in a if a[side] == b[side]} == set(cell(tri, panels, cap))
        cp = R.Triangulation3(tri)
        annulus = source + reversed_faces(target)
        assert len({cp.tetrahedron(k).triangle(f).index() for k, f, _ in annulus}) == 12
        cap_banks(cp, annulus, binding_edges=0)
        assert cp.size() == old + 24
        assert read(cp, tracks, receipts, cap_flags) == pairs
    return pairs


if __name__ == '__main__':
    result = verify()
    print(f'The remote cell splits into two occupied daughters. Native fillings with '
          f'each of the three remaining caps preserve all {len(result)} numbered pairs.')
