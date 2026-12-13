"""Decode six numbered pairs through six alternating K4 quadrilateral fillings."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from verify_opposite_gap_target_spheres import cut_and_cap, target_sphere
from verify_primitive_quadrilateral_returns import edge_flag
from verify_shared_binding_pants import DiskBook, cap_banks, cap_sphere


O, W, X, Y = (2, 2), (3, 2), (3, 3), (2.75, 2.25)
PANELS = ((O, W, Y), (W, X, Y), (X, O, Y))
CENTRES = [tuple(sum(p[i] for p in triangle) / 3 for i in (0, 1)) for triangle in PANELS]
PERMUTATION = (7, 6, 2, 9, 12, 5, 11, 8, 3, 4, 0, 1, 10)
# Each row gives the sign and the disk's two panel origins, first on one
# participant, then the other. A filled panel origin fijk denotes operation
# i, side j of its cut, participant k. Letters c and t distinguish original
# paired-cap stock and spare target pages.
PROGRAM = (
    (0, ('c1', 'c1'), ('c5', 'c5')),
    (1, ('f010', 'c5'), ('c3', 'c3')),
    (0, ('c0', 'c0'), ('f111', 'c3')),
    (1, ('f110', 'c1'), ('t8', 't8')),
    (1, ('f000', 'f110'), ('c2', 'c2')),
    (0, ('f300', 't2'), ('c4', 'c4')),
)


def stock(permutation=PERMUTATION):
    page_faces = []
    for (u, v, w), z in zip(PANELS, CENTRES):
        page_faces.extend(((u, v, z), (v, w, z), (w, u, z)))
    page_faces.append((O, X, (2, 3)))
    m = len(permutation)
    book = DiskBook(
        3 * m + 2, second_gap=m + 1,
        central_patch=(((O, W), (X, Y)), (((2, 1), CENTRES[0]), (CENTRES[1], CENTRES[2])), page_faces),
    )
    tri = book.tri
    panel_indices = [[i for i, face in enumerate(book.grid) if face[-1] == z] for z in CENTRES]
    assert all(len(row) == 3 for row in panel_indices)
    tracks, receivers, cap_flags, cuts, panels = [[], []], [], [], [], {}
    for station in range(m):
        real = m + 2 + 2 * station
        tracks[0].append((edge_flag(book, real, (0, 0), (1, 0)), edge_flag(book, real, (1, 1), (2, 1))))
        tracks[1].append((edge_flag(book, real, W, X), edge_flag(book, real, W, CENTRES[1])))
        for kind, indices in enumerate(panel_indices):
            panels[f't{station}', kind] = [book.pages[real + 1][i] for i in indices]
    for job, station in enumerate(permutation):
        target = m + 2 + 2 * station
        first = tri.size()
        assert book.write(job + 1, target, (0, 0)) == [-1, 1]
        receivers.extend(book.last_receipts)
        cuts.append([(first + 2 * h, book.gates[target, h, 0]) for h in (0, 1)])
        if job and job % 2 == 0:
            row = book.last_cones[1]
            for kind, indices in enumerate(panel_indices):
                panels[f'c{job // 2 - 1}', kind] = [(row[i], 0, [1, 2, 3]) for i in indices]
    while tri.countBoundaryComponents():
        cap_flags.append((tri.size(), 0))
        cap_sphere(tri, tri.boundaryComponent(0))
    for job, sites in enumerate(cuts):
        for rail, site in enumerate(sites):
            if job == 0 or rail != job % 2:
                cut_and_cap(tri, target_sphere(tri, *site))
    return tri, panels, tracks, receivers, cap_flags


def disk_boundary(tri, kind, disk):
    """Require a genuine embedded six-face disk, including its true diagonal."""
    marks, edge_counts = set(), defaultdict(int)
    for k, f, corners in disk:
        tet = tri.tetrahedron(k)
        marks.add(tet.triangle(f).index())
        for a, b in combinations(corners, 2):
            edge_counts[tet.edge(a, b).index()] += 1
    assert len(marks) == 6 and sorted(edge_counts.values()) == [1] * 4 + [2] * 7
    boundary = ((0, 3, 4, 2), (0, 1, 5, 3))[kind]
    starts, ends, edges = [], [], []
    for i in boundary:
        k, _, (a, b, _) = disk[i]
        tet = tri.tetrahedron(k)
        starts.append(tet.vertex(a).index())
        ends.append(tet.vertex(b).index())
        edges.append(tet.edge(a, b).index())
    assert len(set(starts)) == 4 and ends == starts[1:] + starts[:1]
    assert all(edge_counts[e] == 1 for e in edges)
    vertices = {tri.tetrahedron(k).vertex(c).index() for k, _, cs in disk for c in cs}
    assert len(vertices) == 6
    return starts, edges


def fill(tri, panels, index, kind, origins):
    disks, boundaries = [], []
    for lower, upper in origins:
        disk = panels[lower, 0] + panels[upper, kind + 1]
        disks.append(disk)
        boundaries.append(disk_boundary(tri, kind, disk))
    (v, a), (w, b) = boundaries
    assert v == w and a[::2] == b[::2] and a[1] != b[1] and a[3] != b[3]
    annulus = disks[0] + [(k, f, [cs[1], cs[0], cs[2]]) for k, f, cs in disks[1]]
    assert len({tri.tetrahedron(k).triangle(f).index() for k, f, _ in annulus}) == 12
    old = tri.size()
    cones = cap_banks(tri, annulus, binding_edges=0)
    assert tri.size() == old + 24
    for side, row in enumerate(cones):
        for part, corners in enumerate(([1, 2, 3], [2, 1, 3])):
            for offset, panel_type in ((0, 0), (3, kind + 1)):
                panels[f'f{index}{side}{part}', panel_type] = [
                    (row[6 * part + offset + i], 0, corners) for i in range(3)
                ]
    return cones


def read(tri, tracks, receivers, cap_flags):
    def vertex(cell, corner):
        return tri.tetrahedron(cell).vertex(corner).index()

    label = {}
    for rail, stations in enumerate(tracks):
        edges = {tri.tetrahedron(k).edge(a, b).index() for (k, a, b), _ in stations}
        edge, = edges
        ring = tri.edge(edge)
        order = [emb.simplex().vertex(emb.vertices()[2]).index() for emb in ring.embeddings()]
        registers, targets = [], []
        for _, (k, a, b) in stations:
            registers.append(vertex(k, b if rail else a))
            targets.append(vertex(k, b))
        assert len(set(registers)) == len(registers)
        target_at = dict(zip(registers, targets))
        entries = [v for v in order if v in target_at]
        pos = entries.index(registers[0])
        entries = entries[pos:] + entries[:pos]
        if entries[1] != registers[1]:
            entries = [entries[0], *reversed(entries[1:])]
        assert entries == registers
        label.update({target_at[v]: j for j, v in enumerate(entries)})

    sectors = {vertex(k, c) for k, c in cap_flags}
    pairs = defaultdict(list)
    for (cell, source, target), (k, corner, apex) in receivers:
        final = vertex(cell, target)
        if final in label:
            assert vertex(cell, source) == vertex(k, corner)
            root = tri.tetrahedron(k).vertex(apex)
            neighbours = {em.simplex().vertex(q).index() for em in root.embeddings()
                          for q in range(4) if q != em.vertex()}
            sector, = neighbours & sectors
            pairs[sector].append(label[final])
    return sorted(tuple(sorted(pair)) for pair in pairs.values())


def verify(recognise):
    tri, panels, tracks, receivers, cap_flags = stock()
    expected = sorted(tuple(sorted(PERMUTATION[i:i + 2])) for i in range(1, len(PERMUTATION), 2))
    def component():
        cell = tracks[0][0][0][0]
        return tri.triangulateComponents()[tri.tetrahedron(cell).component().index()]

    def rank():
        reduced = component()
        reduced.simplify()
        return reduced.homology().rank()

    assert read(tri, tracks, receivers, cap_flags) == expected
    ranks = [rank()]
    for step, (kind, a, b) in enumerate(PROGRAM):
        fill(tri, panels, step, kind, (a, b))
        assert read(tri, tracks, receivers, cap_flags) == expected
        ranks.append(rank())
        if step == 0:
            # Both OW daughter circuits can be combined with both XY daughters
            # using the single healed OY edge in the opposite type of disk.
            ports = set()
            for side in ('f000', 'f010'):
                for origin in ('c1', 'c5'):
                    _, edges = disk_boundary(tri, 1, panels[side, 0] + panels[origin, 2])
                    ports.add(tuple(edges[::2]))
            assert len(ports) == 4
            assert all(len({p[h] for p in ports}) == 2 for h in (0, 1))
    assert ranks == list(range(6, -1, -1))
    central = component()
    assert central.isValid() and central.isClosed() and central.isOrientable()
    size = central.size()
    if recognise:
        central.simplify()
        assert central.isSphere()
    return expected, ranks, size


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    pairs, ranks, size = verify(args.recognise)
    print(f'Decoded {pairs} at all seven stages. Component ranks {ranks}. '
          f'Final component has {size} tetrahedra. Sphere recognition {args.recognise}.')
