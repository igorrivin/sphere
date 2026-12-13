"""Build the simply connected register, certify its mod-two rank, and export oriented faces."""
import argparse
import json
from pathlib import Path

from verify_connector_support_homology import add_column
from verify_pairing_loops_on_the_gu_rim import build_registered_sphere
from verify_private_bridge_tree_fillings import FaceTable, edges_between


def head_register(permutation, collapse_target_faces=True, *, excursion_rows=None, native=None):
    n = len(permutation)
    assert sorted(permutation) == list(range(n)) and n
    if excursion_rows is not None and len(excursion_rows) != n:
        raise ValueError("supply one set of excursion indices per cap")
    if native is None:
        native = build_registered_sphere(permutation, range(n), False)
    tri, refs, sites, deposited, lengths = native
    table = FaceTable(tri, refs)

    def vertex(name):
        t, corner = refs[name]
        return tri.tetrahedron(t).vertex(corner).index()

    excluded = {vertex(1)}
    head_faces, target_faces, removed_edges = [], set(), set()
    offset = 24 * n
    for i, length in enumerate(lengths):
        base = offset + 64
        first = tri.tetrahedron(base)
        excluded.add(first.vertex(3).index())
        # The first three cap tets have tips v-q, q-A, A-v, in that order.
        slots = list(range(3))
        if excursion_rows is not None:
            count, remainder = divmod(length - 3, 4)
            assert remainder == 0
            selected = set(excursion_rows[i])
            if not selected <= set(range(count)):
                raise ValueError(f"excursion index out of range in cap {i}")
            for visit in sorted(selected):
                slots.extend(range(3 + 4 * visit, 7 + 4 * visit))
        polygon = []
        for j in slots:
            cell = tri.tetrahedron(base + j)
            polygon.append((cell.vertex(1).index(), cell.edge(1, 2).index()))
        for j, slot in enumerate(slots):
            assert tri.tetrahedron(base + slot).vertex(2).index() == polygon[(j + 1) % len(slots)][0]
        head_faces.append(polygon)
        target = sites[2 * n + permutation[i]]
        source = sites[2 * i]
        [(t, f, _)] = table.lookup((0, source, target))
        target_faces.add(tri.tetrahedron(t).triangle(f).index())
        [edge] = edges_between(tri, table, source, target)
        removed_edges.add(edge.index())
        offset = base + 2 * length + 4
    assert offset == tri.size()

    original = []
    edge_use = {}
    for face in tri.triangles():
        vs = [face.vertex(j).index() for j in range(3)]
        if excluded.intersection(vs):
            continue
        sides = [(vs[j], face.edge((j + 2) % 3).index()) for j in range(3)]
        for _, e in sides:
            edge_use.setdefault(e, []).append(face.index())
        if not collapse_target_faces or face.index() not in target_faces:
            original.append(sides)
    assert all(len(edge_use[e]) == 1 and edge_use[e][0] in target_faces for e in removed_edges)

    [axis] = edges_between(tri, table, 1, 4)
    u = vertex(4)
    midpoint_for = {}
    rim = []
    z_vertices = {vertex(z): i for i, z in deposited.items()}
    for emb in axis.embeddings():
        tet, perm = emb.simplex(), emb.vertices()
        tip = tet.vertex(perm[2]).index()
        if tip in z_vertices:
            corner = next(k for k in (perm[0], perm[1]) if tet.vertex(k).index() == u)
            edge = tet.edge(corner, perm[2]).index()
            mid = tri.countVertices() + len(rim)
            assert edge not in midpoint_for
            midpoint_for[edge] = mid
            rim.append((edge, z_vertices[tip]))
    assert len(rim) == 2 * n
    word = [x for _, x in rim]
    expected = list(range(n)) + sorted(range(n), key=permutation.__getitem__)
    assert any(expected == (order + order)[k:k + 2 * n] for order in (word, word[::-1])
               for k in range(2 * n))

    endpoints = {}
    for edge in tri.edges():
        a, b = (edge.vertex(j).index() for j in (0, 1))
        if not excluded.intersection((a, b)) and not (collapse_target_faces and edge.index() in removed_edges):
            endpoints[edge.index()] = (a, b)
    for edge, mid in midpoint_for.items():
        a, b = endpoints.pop(edge)
        endpoints['half', edge, a] = (a, mid)
        endpoints['half', edge, b] = (mid, b)
    faces = []
    free_vertex = tri.countVertices() + len(rim)
    for cap, polygon in enumerate(head_faces):
        if len(polygon) == 3:
            original.append(polygon)
            continue
        centre = free_vertex
        free_vertex += 1
        for j, (a, edge) in enumerate(polygon):
            nxt = (j + 1) % len(polygon)
            b = polygon[nxt][0]
            spoke, other = ('cap', cap, j), ('cap', cap, nxt)
            endpoints[spoke] = (centre, a)
            original.append([(centre, spoke), (a, edge), (b, other)])
    for face_id, sides in enumerate(original):
        if not any(e in midpoint_for for _, e in sides):
            faces.append(sides)
            continue
        boundary = []
        for j, (a, edge) in enumerate(sides):
            b = sides[(j + 1) % 3][0]
            if edge in midpoint_for:
                boundary += [(a, ('half', edge, a)), (midpoint_for[edge], ('half', edge, b))]
            else:
                boundary.append((a, edge))
        centre = free_vertex
        free_vertex += 1
        for j, (a, edge) in enumerate(boundary):
            b = boundary[(j + 1) % len(boundary)][0]
            spoke = ('spoke', face_id, j)
            other = ('spoke', face_id, (j + 1) % len(boundary))
            endpoints[spoke] = (centre, a)
            faces.append([(centre, spoke), (a, edge), (b, other)])
    for j, (left, _) in enumerate(rim):
        right, _ = rim[(j + 1) % len(rim)]
        a, b = midpoint_for[left], midpoint_for[right]
        edge = ('arc', j)
        endpoints[edge] = (a, b)
        faces.append([(u, ('half', left, u)), (a, edge), (b, ('half', right, u))])

    vertices = {v: i for i, v in enumerate(sorted({v for ends in endpoints.values() for v in ends}))}
    ids = {e: i for i, e in enumerate(endpoints)}
    oriented, basis = [], {}
    for sides in faces:
        boundary, bits = [], 0
        for j, (a, edge) in enumerate(sides):
            b = sides[(j + 1) % 3][0]
            pair = endpoints[edge]
            assert a != b and (a, b) in (pair, pair[::-1])
            boundary.append([ids[edge], 1 if pair == (a, b) else -1])
            bits ^= 1 << ids[edge]
        oriented.append(boundary)
        add_column(basis, bits)
    pairs = [[vertices[a], vertices[b]] for a, b in endpoints.values()]
    assert len(pairs) - len(vertices) + 1 == len(basis)
    return {'vertices': len(vertices), 'edges': pairs, 'faces': oriented}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='+', type=int)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--keep-target-faces', action='store_true')
    args = parser.parse_args()
    mesh = head_register(args.permutation, not args.keep_target_faces)
    if args.output:
        args.output.write_text(json.dumps(mesh, separators=(',', ':')) + '\n')
    print(f"{mesh['vertices']} vertices, {len(mesh['edges'])} edges, {len(mesh['faces'])} triangles")
