"""Perform two primitive quadrilateral annulus fillings and read the two target pairs."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import pairwise

from verify_opposite_gap_target_spheres import cut_and_cap, target_sphere
from verify_shared_binding_pants import DiskBook, boundaries, cap_banks, cap_sphere


def quadrilateral(tri, faces):
    verts, edges = [], []
    for cell, _, cs in faces:
        tet = tri.tetrahedron(cell)
        verts.append(tuple(tet.vertex(c).index() for c in cs[:2]))
        edges.append(tet.edge(*cs[:2]).index())
    assert all(verts[i][1] == verts[(i + 1) % 4][0] for i in range(4))
    return [v[0] for v in verts], edges


def primitive_fold(tri, cap, target):
    ends, a = quadrilateral(tri, cap)
    target_ends, b = quadrilateral(tri, target)
    assert len(set(ends)) == 4 and ends == target_ends
    assert a[0] == b[0] and a[2] == b[2]
    assert a[1] != b[1] and a[3] != b[3]
    annulus = cap + [(k, f, [cs[1], cs[0], cs[2]]) for k, f, cs in target]
    assert len({tri.tetrahedron(k).triangle(f).index() for k, f, _ in annulus}) == 8
    cap_banks(tri, annulus, binding_edges=0)


def edge_flag(book, page, a, b):
    for coords, (k, _, cs) in zip(book.grid, book.pages[page]):
        if a in coords and b in coords:
            return k, cs[coords.index(a)], cs[coords.index(b)]
    raise AssertionError('The marked grid edge must occur in its page.')


def path_vertices(tri, path):
    result = []
    for k, a, b in path:
        tet = tri.tetrahedron(k)
        start, end = [tet.vertex(c).index() for c in (a, b)]
        if result:
            assert result[-1] == start
        else:
            result.append(start)
        assert start != end
        result.append(end)
    return result


def decode(book, target_marks, receipt_marks, cap_flags):
    tri = book.tri
    tracks = {}
    binding = set()
    for binding_flag, paths in target_marks:
        k, a, b = binding_flag
        binding.add(tri.tetrahedron(k).edge(a, b).index())
        tips = [path_vertices(tri, path) for path in paths]
        assert tips[0][0] == tips[1][0]
        tracks[tips[0][0]] = [p[-1] for p in tips]
    index, = binding
    clock = tri.edge(index)
    order = [em.simplex().vertex(em.vertices()[2]).index() for em in clock.embeddings()]
    order = [v for v in order if v in tracks]
    assert len(order) == len(set(order)) == len(tracks)
    # Root and orient the target clock using two marked successive occurrences.
    origin, next_station = [path_vertices(tri, entry[1][0])[0] for entry in target_marks[:2]]
    off = order.index(origin)
    order = order[off:] + order[:off]
    if order[1] != next_station:
        order = [order[0], *reversed(order[1:])]
    assert order[1] == next_station
    target_of = {v: i for i, key in enumerate(order) for v in tracks[key]}

    sector_vertices = {tri.tetrahedron(k).vertex(c).index() for k, c in cap_flags}
    result = defaultdict(list)
    for printed, bank in receipt_marks:
        k, u, g = printed
        te = tri.tetrahedron(k)
        target = te.vertex(g).index()
        if target not in target_of:
            continue
        q, old, apex = bank
        cone = tri.tetrahedron(q)
        assert cone.vertex(old) == te.vertex(u)
        root = cone.vertex(apex)
        adjacent = {em.simplex().vertex(c).index() for em in root.embeddings()
                    for c in range(4) if c != em.vertex()}
        sector, = adjacent & sector_vertices
        result[sector].append(target_of[target])
    return sorted(tuple(sorted(tags)) for tags in result.values())


def verify(recognise=False):
    permutation = [2, 3, 4, 0, 1]
    m = len(permutation)
    book = DiskBook(2 * m + 2, second_gap=m + 1, crossbars=True)
    tri = book.tri
    quad_index = [i for i, face in enumerate(book.grid) if (2.5, 2.5) in face]
    assert len(quad_index) == 4
    target_quads, target_marks = [], []
    for j in range(m):
        page = m + 2 + j
        target_quads.append([book.pages[page][i] for i in quad_index])
        root = (1, 1)
        paths = [[root, (2, 1)], [root, (1, 2), (1, 3), (1, 4), (2, 4), (3, 4)]]
        marks = [[edge_flag(book, page, a, b) for a, b in pairwise(path)] for path in paths]
        target_marks.append((edge_flag(book, page, (0, 0), (1, 0)), marks))

    cuts, receipts, quads = [], [], []
    for i, j in enumerate(permutation, 1):
        page = m + 2 + j
        first = tri.size()
        assert book.write(i, page, (0, 0)) == [-1, 1]
        cuts.append([(first + 2 * h, book.gates[page, h, 0]) for h in (0, 1)])
        receipts.extend(book.last_receipts)
        quads.append([[(row[q], 0, [1, 2, 3]) for q in quad_index] for row in book.last_cones])
        assert boundaries(tri) == [2] * i
    cap_flags = []
    while tri.countBoundaryComponents():
        cap_flags.append((tri.size(), 0))
        cap_sphere(tri, tri.boundaryComponent(0))
    for i, row in enumerate(cuts):
        for h, site in enumerate(row):
            if i == 0 or h == 1 - i % 2:
                cut_and_cap(tri, target_sphere(tri, *site))
    expected = [(0, 1), (3, 4)]
    assert decode(book, target_marks, receipts, cap_flags) == expected

    old = tri.size()
    primitive_fold(tri, quads[1][0], target_quads[1])
    assert decode(book, target_marks, receipts, cap_flags) == expected
    primitive_fold(tri, quads[3][0], target_quads[0])
    assert tri.size() == old + 32
    assert decode(book, target_marks, receipts, cap_flags) == expected
    k, _, _ = target_marks[0][0]
    central = tri.tetrahedron(k).component().index()
    sphere = tri.triangulateComponents()[central]
    size = sphere.size()
    if recognise:
        sphere.simplify()
        assert sphere.isSphere()
    return expected, size


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    pairs, size = verify(args.recognise)
    print(f'Read {pairs} after both 16-tetrahedron primitive fillings. '
          f'The component carrying that clock has {size} tetrahedra.')
