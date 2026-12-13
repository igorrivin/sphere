"""Native U*R -> z*R + z*F + U*F, with no old backing assumption."""
import json
from collections import defaultdict

from verify_interleaved_two_hub_reset import R, attach, ed, point
from verify_four_cone_data_free_archive import free_fan
from verify_material_chord_reset import cycle_join, named_edges, v_link_table


def reactivate(t, u, selected, fan_tip=None):
    """selected is an embedded disk of actual U-link triangles (old tets).

    Open only its perimeter U-faces.  The old selected tetrahedra become
    z*R, retaining every opposite face map.  Add the two cones on F.
    """
    selected = set(selected)
    uid = point(t, *u)
    corners, boundary = {}, []
    for i in selected:
        tet = t.tetrahedron(i)
        hits = [j for j in range(4) if point(t, i, j) == uid]
        assert len(hits) == 1
        c = corners[i] = hits[0]
        for f in range(4):
            if f == c or tet.adjacentTetrahedron(f).index() in selected:
                continue
            a, b = [j for j in range(4) if j not in (c, f)]
            boundary.append((i, f, c, a, b,
                             ed(t, i, c, a).index(), ed(t, i, c, b).index()))
    by_vertex = defaultdict(list)
    for j, entry in enumerate(boundary):
        for vertex in entry[-2:]:
            by_vertex[vertex].append(j)
    assert all(len(v) == 2 for v in by_vertex.values())
    ordered = []
    next_edge, vertex = 0, boundary[0][-2]
    while True:
        i, f, c, a, b, x, y = boundary[next_edge]
        if vertex == y:
            a, b, x, y = b, a, y, x
        assert vertex == x
        perm = t.tetrahedron(i).adjacentGluing(f)
        outside = t.tetrahedron(i).adjacentTetrahedron(f).index()
        ordered.append((i, f, c, a, b, outside,
                        tuple(perm[j] for j in range(4))))
        vertex = y
        next_edge = next(j for j in by_vertex[vertex] if j != next_edge)
        if next_edge == 0:
            break
    p = len(ordered)
    assert p == len(boundary) == len(by_vertex) and p >= 3
    fan_root = 0
    if fan_tip is not None:
        tip = point(t, *fan_tip)
        fan_root, = [q for q, (i, _, _, a, *_) in enumerate(ordered) if point(t, i, a) == tip]
    for i, f, *_ in ordered:
        t.tetrahedron(i).unjoin(f)
    z = next(iter(corners.items()))
    i, f, c, a, b, outside, perm = ordered[0]
    u = outside, perm[c]
    assert point(t, *u) != point(t, *z)
    faces, cells = free_fan(p, fan_root), {}
    for side in (0, 1):
        for j in range(len(faces)):
            cells[side, j] = t.size()
            t.newTetrahedron()
    for j in range(len(faces)):
        attach(t, (cells[0, j], 0), (cells[1, j], 0), range(4))
    occurrences = defaultdict(list)
    for j, (tri, edges) in enumerate(faces):
        for f, edge in enumerate(edges, 1):
            occurrences[edge].append((j, f))
    for edge, incident in occurrences.items():
        if edge[0] == 'b':
            assert len(incident) == 1
            continue
        (j, f), (k, g) = incident
        left, right = faces[j][0], faces[k][0]
        mapping = {0: 0, f: g}
        for h, vertex in enumerate(left, 1):
            if h != f:
                mapping[h] = right.index(vertex)+1
        for side in (0, 1):
            attach(t, (cells[side, j], f), (cells[side, k], g),
                   [mapping[h] for h in range(4)])
    for q, (i, f, c, a, b, outside, perm) in enumerate(ordered):
        (j, g), = occurrences['b', q]
        tri = faces[j][0]
        mapping = {c: 0, f: g, a: tri.index(q)+1,
                   b: tri.index((q+1) % p)+1}
        attach(t, (i, f), (cells[0, j], g), [mapping[h] for h in range(4)])
        inverse = {perm[h]: h for h in range(4)}
        attach(t, (outside, perm[f]), (cells[1, j], g),
               [mapping[inverse[h]] for h in range(4)])
    assert t.isValid() and t.isSphere()
    return u, z, p


def check():
    m = 7
    outputs = []
    regions = (set(range(2*m)),
               set(range(2*m)) | set(range(6*m, 8*m-1)))
    for region in regions:
        t = cycle_join(m)
        old_size = t.size()
        u, v, a = (0, 0), (2*m, 1), (0, 1)
        old_v = v_link_table(t, v, old_size)
        opposite = []
        for i in region:
            tet = t.tetrahedron(i)
            c = next(j for j in range(4) if point(t, i, j) == point(t, *u))
            opposite.append((i, c, tet.adjacentTetrahedron(c).index(),
                             tuple(tet.adjacentGluing(c)[j] for j in range(4))))
        u, z, p = reactivate(t, u, region)
        assert t.size() == old_size+2*(p-2)
        assert v_link_table(t, v, old_size) == old_v
        for i, c, other, gluing in opposite:
            tet = t.tetrahedron(i)
            assert tet.adjacentTetrahedron(c).index() == other
            assert tuple(tet.adjacentGluing(c)[j] for j in range(4)) == gluing
        assert not named_edges(t, u, a)
        assert named_edges(t, z, a)
        outputs.append(dict(old_disk_triangles=len(region), boundary_edges=p,
                            added_tetrahedra=2*(p-2), sphere=True,
                            old_opposite_faces_preserved=True,
                            interior_A_lookup_removed=True,
                            V_link_preserved=True))
    return outputs


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
