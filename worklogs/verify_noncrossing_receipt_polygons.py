"""Verify the strict-straddler path and the native shortcut collar in a half-book."""

from itertools import combinations, pairwise

from verify_independent_book_page_cuts import FaceTable, assemble_cells, join


def partitions(n):
    if n == 0:
        yield ()
        return
    for part in partitions(n - 1):
        yield (*part, (n - 1,))
        for i, block in enumerate(part):
            yield (*part[:i], (*block, n - 1), *part[i + 1:])


def core(n, chords):
    U = 4 * n
    intervals = [(i, j) for i, j in chords if j > i + 1]
    if any(i < a < j < b or a < i < b < j for (i, j), (a, b) in combinations(intervals, 2)):
        return None
    children = {span: [] for span in [(-1, n), *intervals]}
    for i, j in intervals:
        parent = min((span for span in children if span != (i,j) and span[0] <= i and j <= span[1]),
                     key=lambda span: span[1] - span[0])
        children[parent].append((i, j))
    triangles = []
    for (i, j), sub in children.items():
        sites = [t for t in range(max(0, i), min(j+1, n))
                 if all(not a < t < b for a, b in sub)]
        vertices = [U, *sites] if i == -1 else sites
        triangles.extend((vertices[0], a, b) for a, b in pairwise(vertices[1:]))
    assert len(triangles) == n-1
    return triangles


def arc(n, t, chords, edges):
    path = [4*n]
    for a, b in sorted(((a,b) for a,b in chords if a < t < b), key=lambda e: (e[0], -e[1])):
        if a != path[-1]:
            path.append(a)
    path += [t, n+t]
    assert len(set(path)) == len(path)
    assert all(frozenset(edge) in edges for edge in pairwise(path[:-1]))
    assert len(path)-1 <= sum(a < t < b for a, b in chords) + 2
    return path


def check_native(n, t, core_triangles, path):
    U, u, v = 4*n, 4*n+1, 4*n+2
    disk = [*core_triangles, (U, n, 0), (U, 2*n-1, n-1)]
    for y in range(n-1):
        x = n+y
        disk.extend(((x, x+1, y+1), (x, y+1, y)))
    cells = [(u, *tri) for tri in disk]
    cells += [(u, v, n+i, n+i+1) for i in range(n-1)]
    tri, witnesses, _ = assemble_cells(cells)
    assert tri.isBall() and len(disk) == 3*(n-1)+2
    table = FaceTable(tri, witnesses)
    section = [(u,a,b) for a,b in pairwise(path)] + [(u,v,n+t)]
    restore = []
    for face in section:
        (i, f, _), = table.lookup(face)
        tet = tri.tetrahedron(i)
        adj, perm = tet.adjacentTetrahedron(f), tet.adjacentGluing(f)
        restore.append((i, f, adj.index(), perm))
        tet.unjoin(f)
    parts = tri.triangulateComponents()
    assert len(parts) == 2 and all(piece.isBall() for piece in parts)
    for i, f, j, permutation in restore:
        tri.tetrahedron(i).join(f, tri.tetrahedron(j), permutation)
    assert tri.isBall()

    # Also attach the actual caps on both shores in the same cut table.
    old = tri.size()
    for i, f, _, _ in restore:
        tri.tetrahedron(i).unjoin(f)
    for side in (0, 1):
        z = 5*n + side
        uses = {}
        for (a,b), (i,f,j,p) in zip(pairwise(path), restore):
            index, facet = (i,f) if side == 0 else (j,p[f])
            # Match each face to the component of the original numerical prefix or suffix,
            # independent of which side received the first tetrahedron index.
            tet = tri.tetrahedron(index)
            goal = tri.tetrahedron(witnesses[n if side == 0 else 2*n-1][0]).component().index()
            if tet.component().index() != goal:
                index, facet = (j,p[f]) if side == 0 else (i,f)
                tet = tri.tetrahedron(index)
            uses[frozenset((u,a,b))] = tet, cells[index], facet
        cap_edges = [*pairwise(path), (path[-1], path[0])]
        for a,b in cap_edges:
            values = u,z,a,b
            tet = tri.newTetrahedron()
            for f in range(4):
                key = frozenset(values[:f]+values[f+1:])
                use = (tet, values, f)
                if key in uses:
                    join(uses.pop(key), use)
                else:
                    uses[key] = use
        assert frozenset((u,U,n+t)) in uses
    assert tri.size() == old + 2*len(path)
    parts = tri.triangulateComponents()
    assert len(parts) == 2 and all(piece.isBall() for piece in parts)


def main():
    tested = examples = 0
    for n in range(3, 9):
        for part in partitions(n):
            chords = [edge for block in part for edge in pairwise(block)]
            triangles = core(n, chords)
            if triangles is None:
                continue
            edges = {frozenset(edge) for triangle in triangles for edge in combinations(triangle, 2)}
            for t in range(1, n-1):
                path = arc(n, t, chords, edges)
                if (tested % 311 == 0 or len(path) >= 6) and examples < 75:
                    check_native(n, t, triangles, path)
                    examples += 1
                tested += 1
    print(f"{tested} noncrossing partition/threshold pairs; {examples} native ball cuts, "
          "chain inverses and compact end collars")


if __name__ == '__main__':
    main()
