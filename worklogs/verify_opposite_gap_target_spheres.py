"""Cut the actual two-face target spheres and recover their component graph."""

from argparse import ArgumentParser
from random import Random

from verify_shared_binding_pants import DiskBook, R, boundaries, cap_sphere


def target_sphere(tri, first, gate):
    source, _, roles = gate
    labels = [tri.tetrahedron(source).vertex(c).index() for c in roles]
    faces = []
    rims = []
    for k in (first, first + 1):
        tet = tri.tetrahedron(k)
        vs = [tet.vertex(c).index() for c in range(4)]
        cs = [vs.index(v) for v in labels]
        f, = set(range(4)) - set(cs)
        faces.append((k, f, cs))
        rims.append([tet.edge(cs[a], cs[b]).index() for a, b in ((0, 1), (0, 2), (1, 2))])
    assert len(set(rims[0])) == 3 and rims[0] == rims[1]
    assert tri.tetrahedron(faces[0][0]).triangle(faces[0][1]) != tri.tetrahedron(faces[1][0]).triangle(faces[1][1])
    return faces


def cut_and_cap(tri, faces):
    banks = []
    for k, f, cs in faces:
        tet = tri.tetrahedron(k)
        peer, perm = tet.adjacentTetrahedron(f), tet.adjacentGluing(f)
        banks.append(((k, f, cs), (peer.index(), perm[f], [perm[c] for c in cs])))
    for pair in banks:
        k, f, _ = pair[0]
        tri.tetrahedron(k).unjoin(f)
    apices = []
    for side in (0, 1):
        pair = []
        for wings in banks:
            k, f, cs = wings[side]
            cone = tri.newTetrahedron()
            cone.join(0, tri.tetrahedron(k), R.Perm4(f, *cs))
            pair.append(cone)
        for face in (1, 2, 3):
            pair[0].join(face, pair[1], R.Perm4())
        apices.append(pair[0].index())
    assert tri.isValid() and tri.isOrientable()
    return apices


def build(permutation):
    m = len(permutation)
    book = DiskBook(2 * m + 2, second_gap=m + 1)
    tri = book.tri
    cuts, receipts = [], []
    for i, index in enumerate(permutation, 1):
        target = m + 2 + index
        first = tri.size()
        assert book.write(i, target, (0, 0)) == [-1, 1]
        assert boundaries(tri) == [2] * i
        cuts.append([(first + 2 * h, book.gates[target, h, 0]) for h in (0, 1)])
        # A fixed face at the private source page, well away from all four poles,
        # has one cone per bank. Its two cap roots can be read after subsequent cuts.
        roots = [first + 4 + 72 * side for side in (0, 1)]
        receipts.append(roots)
    while tri.countBoundaryComponents():
        cap_sphere(tri, tri.boundaryComponent(0))
    return book, cuts, receipts


def run(permutation, recognise=False):
    m = len(permutation)
    book, cuts, receipts = build(permutation)
    tri = book.tri
    end_flags = []
    for row in cuts:
        end_flags.append([cut_and_cap(tri, target_sphere(tri, *site)) for site in row])
    assert tri.countComponents() == m

    def component(k):
        return tri.tetrahedron(k).component().index()

    target, _, _ = book.gates[m + 2, 0, 1]
    central = component(target)
    before = [component(receipts[i][1]) for i in range(m)]
    after = [component(receipts[i][0]) for i in range(m)]
    assert after == before[1:] + before[:1]
    assert before[0] == central and len(set(before)) == m
    for i, sides in enumerate(end_flags):
        for rail, (printer, stock) in enumerate(sides):
            assert component(stock) == central
            assert component(printer) == (before[i] if rail == 0 else after[i])
    if recognise:
        assert all(part.isSphere() for part in tri.triangulateComponents())

    # Re-run while retaining one tag per nonbootstrap job in the alternating pattern.
    book, cuts, _ = build(permutation)
    tri = book.tri
    tags = [[] for _ in range(m)]
    for i, row in enumerate(cuts):
        for h, site in enumerate(row):
            if i == 0 or h == i % 2:
                cut_and_cap(tri, target_sphere(tri, *site))
            else:
                tags[(i + h) % m].append(permutation[i])
    expected = len(tags[0]) + sum(len(row) == 2 for row in tags[1:])
    parts = tri.triangulateComponents()
    target, _, _ = book.gates[m + 2, 0, 1]
    central = tri.tetrahedron(target).component().index()
    assert len(parts) == 1 + sum(not row for row in tags[1:])
    if recognise:
        for k, part in enumerate(parts):
            part.simplify()
            if k == central:
                assert part.homology().rank() == expected
            else:
                assert part.isSphere()
    return len(parts), expected


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=5)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    assert args.jobs >= 2
    permutation = list(range(args.jobs))
    Random(args.seed).shuffle(permutation)
    count, rank = run(permutation, args.recognise)
    print(f'{args.jobs} jobs with opposite target banks. After the alternating cuts, '
          f'{count} components and predicted target-component first Betti number {rank}.')
