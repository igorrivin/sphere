"""Check the pinched binding disk and the three possible six-port tree fusions."""

from collections import defaultdict
from itertools import permutations

if not __debug__:
    raise RuntimeError("Run this verifier with assertions enabled; the finite incidence checks require them.")

from verify_folding_an_embedded_bigon import fold_bigon
from verify_recovered_station_edges import FaceTable, R, two_direction_book
from verify_filtered_lookup_run_repairs import cyclic_equal


def intrinsic_disk(tri, faces, boundary):
    """Verify that the actual face union is a disk with the indicated boundary edges."""
    surface = R.Triangulation2()
    occurrences = defaultdict(list)
    local_vertices = []
    for index in faces:
        face = tri.triangle(index)
        cell = surface.newTriangle()
        local_vertices.append([face.vertex(j).index() for j in range(3)])
        for j in range(3):
            emb = face.edgeMapping(j)
            occurrences[face.edge(j).index()].append((cell.index(), j, emb))
    assert {e for e, flags in occurrences.items() if len(flags) == 1} == set(boundary)
    for flags in occurrences.values():
        if len(flags) == 2:
            (i, j, a), (h, _, b) = flags
            gluing = b*a.inverse()
            surface.triangle(i).join(j, surface.triangle(h), R.Perm3(*(gluing[k] for k in range(3))))
        else:
            assert len(flags) == 1
    assert surface.isValid() and surface.isConnected() and surface.isOrientable()
    assert surface.eulerChar() == 1 and surface.countBoundaryComponents() == 1
    images = defaultdict(set)
    for i, vs in enumerate(local_vertices):
        for j, v in enumerate(vs):
            images[surface.triangle(i).vertex(j).index()].add(v)
    assert all(len(vs) == 1 for vs in images.values())
    assert len({next(iter(vs)) for vs in images.values()}) == surface.countVertices()


def check_pinch():
    tri, refs, sites = two_direction_book(9)
    table = FaceTable(tri, refs)
    a, b = (table.lookup((0, 5, sites[j]))[0] for j in (6, 7))
    start = tri.size()
    assert tri.move02(*table.site(a, 0, 5), *table.site(b, 0, 5))
    table = FaceTable(tri, refs)
    axis_edges = [e for e in tri.edges()
                  if {table.names[e.vertex(j).index()] for j in (0, 1)} == {0, 5}]
    short, long = sorted(axis_edges, key=lambda e: e.degree())
    assert short.degree() == 5 and long.degree() == 33
    before_pinch = tri.size()
    old_edges = []
    for e in (short, long):
        em = e.embedding(0)
        old_edges.append((em.simplex().index(), em.vertices()[0], em.vertices()[1]))
    tri.pinchEdge(short)
    short, long = [tri.tetrahedron(t).edge(i, j) for t, i, j in old_edges]
    assert all(e.isLoop() for e in (short, long)) and tri.size() == before_pinch + 2
    assert tri.isValid() and tri.isClosed() and tri.isSphere()
    gadget_faces = {tri.tetrahedron(t).triangle(j).index() for t in range(start, tri.size()) for j in range(4)}
    cones = []
    wings = defaultdict(dict)
    for idx in gadget_faces:
        face = tri.triangle(idx)
        es = sorted(face.edge(j).index() for j in range(3))
        if es.count(short.index()) == 1 and len(set(es)) == 2:
            cones.append(idx)
        for e in (short, long):
            if es.count(e.index()) == 1:
                sides = tuple(k for k in es if k != e.index())
                if len(set(sides)) == 2:
                    wings[sides][e.index()] = idx
    candidates = [(cone, fl[short.index()], fl[long.index()]) for cone in cones for fl in wings.values()
                  if {short.index(), long.index()} <= fl.keys()]
    assert candidates
    for triple in candidates:
        intrinsic_disk(tri, triple, [long.index()])
    print(f'Pinched long loop bounds a genuine three-face disk: {min(candidates)}.')


def suspended_sphere(offset):
    # Triangulate the disk with two Y-shaped stars. Cone its outer circle on the other side.
    p, q, outside = 6, 7, 8
    inside = [(0, 1, p), (1, 2, p), (3, 4, q), (4, 5, q),
              (2, 3, q), (2, q, p), (5, 0, p), (5, p, q)]
    triangles = [tuple((v + offset) % 6 if v < 6 else v for v in t) for t in inside]
    triangles += [(i, (i+1) % 6, outside) for i in range(6)]
    tri = R.Triangulation3()
    flags, neighbours = {}, defaultdict(list)
    for t, vertices in enumerate(triangles):
        for j, a in enumerate(vertices):
            b = vertices[(j+1) % 3]
            e = tuple(sorted((a, b)))
            neighbours[e].append(t)
            for v in (a, b):
                flags[t, e, v] = tri.newTetrahedron().index()
    for (t, (a, b), v), i in flags.items():
        e = (a, b)
        other = b if v == a else a
        different_vertex, = set(triangles[t]) - set(e)
        previous = tuple(sorted((v, different_vertex)))
        opposite, = set(neighbours[e]) - {t}
        adjacent = [flags[t, e, other], flags[t, e, other], flags[t, previous, v], flags[opposite, e, v]]
        for f, j in enumerate(adjacent):
            if i < j:
                tri.tetrahedron(i).join(f, tri.tetrahedron(j), R.Perm4())
    assert tri.isValid() and tri.isClosed() and tri.isSphere()

    def side(e, v):
        e = tuple(sorted(e))
        return flags[neighbours[e][0], e, v]

    return tri, side


def check_fusion(offset):
    tri, side = suspended_sphere(offset)
    def rail(e, v):
        return tri.tetrahedron(side(e, v)).edge(0, 1).index()

    # Corners 0 and 1 are the two suspension poles. Corner 2 is the bigon centre.
    poles = tuple(tri.tetrahedron(0).vertex(j).index() for j in (0, 1))
    groups = [[(offset+i) % 6 for i in range(3)], [(offset+3+i) % 6 for i in range(3)]]
    for root, leaves in zip((6, 7), groups):
        for leaf in leaves:
            e = (root, leaf)
            boundary = [rail(e, v) for v in e]
            disk = [tri.tetrahedron(side(e, v)).triangle(3).index() for v in e]
            assert len(set(boundary)) == 2
            intrinsic_disk(tri, disk, boundary)
            fold_bigon(tri, disk, *poles)
    central = (6, 7)
    reserve = [tri.tetrahedron(side(central,v)).triangle(3).index() for v in central]
    edges = [rail(central, v) for v in central]
    assert len(set(edges)) == 2
    intrinsic_disk(tri, reserve, edges)
    for root_edge, leaves in zip(edges, groups):
        assert all(rail((v, 8), v) == root_edge for v in leaves)
        assert all(rail((v, 8), v) != root_edge for v in set(range(6)) - set(leaves))
    for i, (root_edge, leaves) in enumerate(zip(edges, groups)):
        positions = [reserve[i]] + [tri.tetrahedron(side((v, 8), v)).triangle(3).index() for v in leaves]
        ring = [em.simplex().triangle(em.vertices()[2]).index() for em in tri.edge(root_edge).embeddings()]
        selected = [z for z in ring if z in positions]
        assert cyclic_equal(selected, positions)
    assert tri.isValid() and tri.isClosed() and tri.isSphere()
    print(f'Triples {groups} fuse to two true edges; the reserve bigon has {len(reserve)} faces.')


def check_near_source_schedules(half_size=5):
    """Replay every alternating target order on the actual two finite lists."""
    size = 2 * half_size
    source_order = [j for lo in range(0, size, 2) for j in (lo + 1, lo)]
    assert all(abs(a-b) <= 3 for a, b in zip(source_order, source_order[1:]))
    lower_orders = tuple(permutations(range(size, size + half_size)))
    tried = 0
    for high in permutations(range(size + half_size, 2 * size)):
        for low in lower_orders:
            rails = [list(range(size)), list(range(size, 2 * size))]
            targets = [target for pair in zip(high, low) for target in pair]
            for source, target in zip(source_order, targets):
                left, right = rails
                if source in right:
                    source, target = target, source
                first = left.index(source)
                second = right.index(target)
                rails = [left[first + 1:] + right[:second],
                         right[second + 1:] + left[:first]]
            assert rails == [[], []]
            tried += 1
    print(f'{tried} distinct alternating matchings accepted with source jumps at most three.')


if __name__ == '__main__':
    check_pinch()
    for shift in range(3):
        check_fusion(shift)
    check_near_source_schedules()
