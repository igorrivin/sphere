"""The universal crossed-lune exterior, and the meridian/disk slopes in a stock chart."""

from collections import deque
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations, product
from unittest.mock import patch

import verify_crossed_source_lunes as writer
from verify_independent_book_page_cuts import FaceTable, R
from verify_transport_packet_on_rank_carrier import glue


def universal_model():
    # Two differently indexed halves of the q-G circle; the other circle has four edges.
    sphere = R.Triangulation3()
    cells = {}
    for half in range(2):
        for j in range(4):
            cells[half, j] = (
                sphere.newTetrahedron().index(),
                (0, 1, 2 + j, 2 + (j + 1) % 4),
            )

    def facet(cell, f):
        number, roles = cell
        return number, f, roles

    for j in range(4):
        for f in (0, 1):
            glue(sphere, facet(cells[0, j], f), facet(cells[1, j], f))
        for half in range(2):
            glue(sphere, facet(cells[half, j], 2), facet(cells[half, (j + 1) % 4], 3))
    assert sphere.isSphere()
    for swap in (False, True):
        tri = R.Triangulation3(sphere)
        first, second = [(tri.newTetrahedron().index(), (0, 1, 2, 4)) for _ in range(2)]
        for f in (0, 1):
            glue(tri, facet(first, f), facet(second, f))
        for f, half, j in ((3, 0, 0), (2, 1, 2)):
            a, b = (second, first) if swap and half else (first, second)
            side = facet(cells[half, j], 3)
            tri.tetrahedron(side[0]).unjoin(side[1])
            glue(tri, facet(a, f), side)
            glue(tri, facet(b, f), facet(cells[half, (j - 1) % 4], 2))
        assert tri.isValid() and tri.size() == 10
        assert sum(v.isIdeal() and v.linkEulerChar() == 0 for v in tri.vertices()) == 2
        assert tri.isOrientable() != swap
        before = tri.isTxI()
        assert before != swap
        tri.simplify()
        print(f"Swapped {swap}, torus product {before}, simplified {tri.isoSig()}")


class BeforeFilling(Exception):
    """Stop precisely before the production writer installs any filling."""


def third_write():
    def capture(tri, refs, apex, roles, ft=None):
        raise BeforeFilling(tri, refs, apex)

    tri, refs, stations = writer.seed(99)
    current, far, receipts = 1, 3, []
    with redirect_stdout(StringIO()), patch.object(writer, "trycaps", capture):
        for i, target in enumerate((5, 3, 6)):
            try:
                tri, refs, current, far = writer.epoch(
                    tri, refs, stations, current, far, i, target, receipts
                )
            except BeforeFilling as captured:
                assert i == 2
                marked, refs, g = captured.args
                return marked, refs, g, stations
    raise ValueError("Expected a distinct-axis lune on the third write")


def remove_lune(marked, refs, q, g, a, b):
    sphere = R.Triangulation3(marked)
    labels = writer.tetra_roles(sphere, refs)
    pillow = [i for i, row in labels.items() if set(row) == {q, g, a, b}]
    assert len(pillow) == 2
    for vertex in (a, b):
        pair = []
        for i in pillow:
            tet, f = sphere.tetrahedron(i), labels[i].index(vertex)
            j, h = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)[f]
            assert j not in pillow
            pair.append((j, h, labels[j]))
            tet.unjoin(f)
        glue(sphere, *pair)
    for i in sorted(pillow, reverse=True):
        sphere.removeTetrahedronAt(i)
    origin = {}
    for i, row in labels.items():
        if i not in pillow:
            for j, role in enumerate(row):
                origin[role] = (i - sum(k < i for k in pillow), j)
    assert sphere.isSphere()
    return sphere, origin


def face_numbers(table, faces):
    return [table.tri.tetrahedron(i).triangle(f).index() for i, f, _ in faces]


def disk_half(table, q, g, w, x, station):
    keys = ((q, g, station), (q, x, station), (w, g, station), (w, x, station))
    solutions = []
    for faces in product(*(table.lookup(names) for names in keys)):
        edges = {}
        for face, names in zip(faces, keys):
            for u, v in combinations(sorted(names), 2):
                edges.setdefault((u, v), set()).add(table.edge_id(face, u, v))
        if all(len(indices) == 1 for indices in edges.values()):
            solutions.append(
                ({key: next(iter(indices)) for key, indices in edges.items()}, faces)
            )
    return solutions


def dual_coordinates(tri):
    """Contract a dual spanning tree, then diagonalise via integral unit pivots."""
    seen, queue, zero = {0}, [0], set()
    for i in queue:
        tet = tri.tetrahedron(i)
        for f in range(4):
            j = tet.adjacentTetrahedron(f).index()
            if j not in seen:
                seen.add(j)
                queue.append(j)
                zero.add(tet.triangle(f).index())
    assert len(seen) == tri.size()
    generators = set(range(tri.countTriangles())) - zero
    boundary = tri.dualBoundaryMap(2)
    relations = []
    for j in range(boundary.columns()):
        row = {i: boundary.entry(i, j).longValue() for i in generators}
        relations.append({i: value for i, value in row.items() if value})
    substitutions = []
    relations = [row for row in relations if row]
    while relations:
        pivot = min((row for row in relations if 1 in map(abs, row.values())), key=len)
        i = next(i for i, value in pivot.items() if abs(value) == 1)
        expr = {k: -value * pivot[i] for k, value in pivot.items() if k != i}
        relations.remove(pivot)
        for row in relations:
            coeff = row.pop(i, 0)
            if coeff:
                for k, value in expr.items():
                    row[k] = row.get(k, 0) + coeff * value
                    if not row[k]:
                        del row[k]
        relations = [row for row in relations if row]
        substitutions.append((i, expr))
        generators.remove(i)
    assert len(generators) == 2
    i, j = sorted(generators)
    values = {k: (0, 0) for k in zero}
    values.update({i: (1, 0), j: (0, 1)})
    for idx, expr in reversed(substitutions):
        values[idx] = tuple(
            sum(v * values[k][d] for k, v in expr.items()) for d in (0, 1)
        )
    return values


def cusp_class(tri, table, coords, apex, tips, faces):
    """Push a cusp-link path around each shared edge star to the dual 1-skeleton."""
    total = [0, 0]
    for j, v in enumerate(tips):
        left, right = faces[j - 1], faces[j]
        assert table.edge_id(left, apex, v) == table.edge_id(right, apex, v)
        start = left[0], left[2][apex], left[2][v]
        goal = right[0], right[2][apex], right[2][v]
        values, queue = {start: (0, 0)}, deque([start])
        while queue:
            state = queue.popleft()
            i, x, y = state
            tet = tri.tetrahedron(i)
            for f in set(range(4)) - {x, y}:
                perm = tet.adjacentGluing(f)
                other = tet.adjacentTetrahedron(f).index(), perm[x], perm[y]
                face = tet.triangle(f)
                front = face.front()
                sign = -1 if (i, f) == (front.simplex().index(), front.face()) else 1
                delta = coords[face.index()]
                step = tuple(values[state][d] + sign * delta[d] for d in (0, 1))
                if other not in values:
                    values[other] = step
                    queue.append(other)
                else:
                    assert values[other] == step
        for d in (0, 1):
            total[d] += values[goal][d]
    return tuple(total)


def material_loops(table, apex, tips):
    """Enumerate simple link cycles with specified material roles, allowing repetitions."""
    corners = [
        table.lookup((apex, s, tips[(j + 1) % len(tips)])) for j, s in enumerate(tips)
    ]
    for path in product(*corners):
        physical = [table.edge_id(f, apex, s) for f, s in zip(path, tips)]
        if len(set(physical)) != len(physical) or len(
            set(face_numbers(table, path))
        ) != len(tips):
            continue
        if all(
            table.edge_id(path[j - 1], apex, s) == physical[j]
            for j, s in enumerate(tips)
        ):
            yield path


def cap_square(tri, refs, apex, tips, sides):
    """Four tetrahedra on a simple cusp-link square, diagonal tips[1]--tips[3]."""
    labels = writer.tetra_roles(tri, refs)
    ports = []
    for j, (i, f, corners) in enumerate(sides):
        left, right = tips[j], tips[(j + 1) % 4]
        tet = tri.tetrahedron(i)
        other = tet.adjacentTetrahedron(f).index()
        mate = tet.adjacentGluing(f)[f]
        pair = ((i, f, labels[i]), (other, mate, labels[other]))
        sign = R.Perm4(corners[apex], corners[left], corners[right], f).sign()
        ports.append(pair if tet.orientation() * sign == 1 else pair[::-1])
    for pair in ports:
        i, f, _ = pair[0]
        tri.tetrahedron(i).unjoin(f)

    # The two abstract copies of a repeated name at tips[0], tips[2] may
    # have distinct directions in the cusp link. Glue the diagonal by cell incidence.
    copies = []
    for _ in range(2):
        side = []
        for tip in (tips[0], tips[2]):
            row = (apex, tip, tips[1], tips[3])
            assert len(set(row)) == 4
            side.append((tri.newTetrahedron().index(), row))
        side0, side1 = side
        glue(tri, (side0[0], 1, side0[1]), (side1[0], 1, side1[1]))
        copies.append(side)
    for k in (0, 1):
        first, second = copies[0][k], copies[1][k]
        glue(tri, (first[0], 0, first[1]), (second[0], 0, second[1]))
    for j, (which, missing) in enumerate(((0, 3), (1, 3), (1, 2), (0, 2))):
        for side, old in zip(copies, ports[j]):
            cell, row = side[which]
            glue(tri, (cell, missing, row), old)


def serial_stock_caps(marked, refs, q, g, a, u, far, v):
    first_tips = (g, u, far, v)
    table = FaceTable(marked, refs)
    (first_path,) = material_loops(table, q, first_tips)
    one = R.Triangulation3(marked)
    cap_square(one, refs, q, first_tips, first_path)
    assert (
        one.isValid()
        and one.isOrientable()
        and one.countVertices() == marked.countVertices()
    )
    assert [v.index() for v in one.vertices() if v.isIdeal()] == [
        one.tetrahedron(refs[g][0]).vertex(refs[g][1]).index()
    ]
    assert one.isSolidTorus()
    second_tips = (q, u, q, a)
    second_paths = tuple(material_loops(FaceTable(one, refs), g, second_tips))
    assert second_paths
    for path in second_paths:
        both = R.Triangulation3(one)
        cap_square(both, refs, g, second_tips, path)
        assert both.isValid() and both.isClosed() and both.isSphere()
        assert both.size() == marked.size() + 8
    print(
        f"Serial quadrilateral caps: {len(second_paths)} oriented continuations, all S^3 at +8"
    )


def spent_square_check(marked, refs, q, g, w, far, a, u, v):
    table = FaceTable(marked, refs)
    first_tips = (g, u, g, v)
    key = lambda tri, p, x: sorted(map(len, writer.rings(tri, refs, p, x)))
    old = key(marked, q, far), key(marked, w, g)
    checked = 0
    for path in material_loops(table, q, first_tips):
        filled = R.Triangulation3(marked)
        cap_square(filled, refs, q, first_tips, path)
        assert filled.isSolidTorus()
        for station in (u, v):
            second = (q, station, q, a)
            paths = list(material_loops(FaceTable(filled, refs), g, second))
            assert paths
            for continuation in paths:
                sphere = R.Triangulation3(filled)
                cap_square(sphere, refs, g, second, continuation)
                assert sphere.isValid() and sphere.isSphere()
                assert (key(sphere, q, far), key(sphere, w, g)) == old
                checked += 1
    assert checked == 8
    print("Spent square: eight oriented continuations, registry lengths", old)


def stock_model():
    marked, refs, g, sites = third_write()
    q, w, a, b, u, v = 0, 2, sites[19], sites[20], sites[10], sites[0]
    sphere, origin = remove_lune(marked, refs, q, g, a, b)
    (far,) = set(writer.rings(sphere, origin, *sites[28:30])[0]) - {q, w, g}
    source = FaceTable(sphere, origin)
    cut = tuple(sorted((q, g)))
    (gate_a,) = source.lookup((q, g, a))
    (gate_b,) = source.lookup((q, g, b))
    first = source.edge_id(gate_a, q, g)
    second = source.edge_id(gate_b, q, g)
    assert first != second
    matches = [
        (lf, rf)
        for left, lf in disk_half(source, q, g, w, far, u)
        for right, rf in disk_half(source, q, g, w, far, v)
        if (left[cut], right[cut]) == (first, second)
        and all(
            left[role] == right[role] for role in (left.keys() & right.keys()) - {cut}
        )
    ]
    (face_set,) = matches
    lf, rf = face_set
    print("Eight disk faces", face_numbers(source, lf + rf))
    assert marked.isTxI()
    table = FaceTable(marked, refs)
    coords = dual_coordinates(marked)
    gate_faces = table.lookup((q, g, a))
    assert len(gate_faces) == 2
    for first, second in combinations(sorted((q, g, a)), 2):
        assert len({table.edge_id(f, first, second) for f in gate_faces}) == 1

    def passage(apex, tips):
        fs = [
            table.lookup((apex, s, tips[(j + 1) % len(tips)]))
            for j, s in enumerate(tips)
        ]
        paths = [
            path
            for path in product(*fs)
            if all(
                table.edge_id(path[j - 1], apex, s) == table.edge_id(path[j], apex, s)
                for j, s in enumerate(tips)
            )
        ]
        classes = {
            cusp_class(marked, table, coords, apex, tips, path) for path in paths
        }
        (value,) = classes
        return value

    curves = (
        passage(q, (g, u, far, v)),
        passage(g, (q, u, w, v)),
        cusp_class(marked, table, coords, q, (g, a), gate_faces),
        cusp_class(marked, table, coords, g, (q, a), gate_faces),
    )
    lq, lg, mq, mg = curves
    parallel = lambda x, y: x in (y, tuple(-z for z in y))
    assert parallel(lq, lg) and parallel(mq, mg)
    assert abs(lq[0] * mg[1] - lq[1] * mg[0]) == 1
    spent_square_check(marked, refs, q, g, w, far, a, sites[10], sites[1])
    serial_stock_caps(marked, refs, q, g, a, u, far, v)
    print("Disk slope at each cusp, then gate slope at each cusp", curves)


if __name__ == "__main__":
    universal_model()
    stock_model()
