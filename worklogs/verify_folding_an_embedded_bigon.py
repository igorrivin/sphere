"""Slit an embedded two-edge disk, add two cones, and identify its material sides."""
from collections import defaultdict
from verify_two_pool_coned_cut_handlebody import R


def join_cone_sides(surface, cones):
    for i, cell in enumerate(cones):
        triangle = surface.triangle(i)
        for j in range(3):
            other = triangle.adjacentTriangle(j).index()
            perm = triangle.adjacentGluing(j)
            if (i, j) < (other, perm[j]):
                cell.join(j, cones[other], R.Perm4(perm[0], perm[1], perm[2], 3))


def disk_sides(t, incidences, cut_faces, sides):
    """Continue a normal direction to the disk around its interior edges."""
    graph = defaultdict(set)
    for occurrences in incidences.values():
        if len(occurrences) == 1:
            continue
        (i, _, _, e), (j, _, _, _) = occurrences
        for ind, side in enumerate(sides[i]):
            cell_id, corners = side
            tet = t.tetrahedron(cell_id)
            # The old physical edge can recur in a generalized tetrahedron.
            a, b = [corners[k] for k in e]
            previous = corners[3]
            seen = set()
            while True:
                state = tet.index(), previous, a, b
                assert state not in seen
                seen.add(state)
                other, = set(range(4)) - {a, b, previous}
                arrived = tet.index(), other
                if arrived in cut_faces:
                    break
                perm = tet.adjacentGluing(other)
                tet = tet.adjacentTetrahedron(other)
                assert tet is not None
                a, b, previous = perm[a], perm[b], perm[other]
            neighbour = cut_faces[arrived]
            assert neighbour[0] == j
            graph[i, ind].add(neighbour)
            graph[neighbour].add((i, ind))
    components = []
    unused = {(i, k) for i in range(len(sides)) for k in (0, 1)}
    while unused:
        pending = [next(iter(unused))]
        comp = set()
        while pending:
            pos = pending.pop()
            if pos not in comp:
                comp.add(pos)
                pending.extend(graph[pos])
        assert len(comp) == len(sides)
        assert {i for i, _ in comp} == set(range(len(sides)))
        unused.difference_update(comp)
        components.append(dict(comp))
    assert len(components) == 2
    return components


def fold_bigon(t, faces, pole, black):
    """Modify t in place. Faces are triangle indices or (tet index/description, opposite corner).

    pole and black are current distinct physical vertex indices. Return a list
    of two pre-move side occurrences (tetrahedron index, local a, local b).
    In the new triangulation they represent the very same physical edge.
    """
    assert t.isValid() and pole != black
    named = {x.description(): x for x in t.tetrahedra() if x.description()}
    surface = R.Triangulation2()
    sides, physical_vertices = [], []
    incidences, cut_faces = defaultdict(list), {}
    for i, entry in enumerate(faces):
        if isinstance(entry, int):
            em = t.triangle(entry).embedding(0)
            te, opposite = em.simplex(), em.face()
        else:
            source, opposite = entry
            te = named[source] if isinstance(source, str) else t.tetrahedron(source)
        neighbour = te.adjacentTetrahedron(opposite)
        assert neighbour is not None
        tri = surface.newTriangle()
        corners = [j for j in range(4) if j != opposite] + [opposite]
        gluing = te.adjacentGluing(opposite)
        around = [(te.index(), corners), (neighbour.index(), [gluing[j] for j in corners])]
        for index, (cell, loc) in enumerate(around):
            key = cell, loc[3]
            assert key not in cut_faces
            cut_faces[key] = i, index
        sides.append(around)
        physical_vertices.append([te.vertex(j).index() for j in corners[:3]])
        for k in range(3):
            local = [j for j in range(3) if j != k]
            a, b = [corners[j] for j in local]
            edge = te.edge(a, b)
            assert not edge.isBoundary()
            perm = te.edgeMapping(R.Edge3.edgeNumber[a][b])
            ends = [corners.index(perm[j]) for j in (0, 1)]
            incidences[edge.index()].append((tri.index(), k, ends, local))

    rim = []
    for records in incidences.values():
        if len(records) == 1:
            rim.append(records[0])
            continue
        (i, k, a, _), (j, h, b, _) = records
        surface.triangle(i).join(k, surface.triangle(j),
                                 R.Perm3(*(h if u == k else b[a.index(u)] for u in range(3))))
    assert surface.isValid() and surface.isConnected() and surface.isOrientable()
    assert surface.countBoundaryComponents() == 1 and surface.eulerChar() == 1
    physical = {}
    for i, names in enumerate(physical_vertices):
        for k, v in enumerate(names):
            key = surface.triangle(i).vertex(k).index()
            assert key not in physical or physical[key] == v
            physical[key] = v
    assert len(set(physical.values())) == len(physical)
    assert len(rim) == 2
    assert {physical[v.index()] for v in surface.vertices() if v.isBoundary()} == {pole, black}
    assert all(not t.vertex(physical[v.index()]).isBoundary()
               for v in surface.vertices() if not v.isBoundary())
    components = disk_sides(t, incidences, cut_faces, sides)

    standard = [surface.newTriangle() for _ in range(2)]
    for j in (0, 1):
        standard[0].join(j, standard[1], R.Perm3())
    material = []
    for cap, (i, k, _, ends) in zip(standard, rim):
        te, corners = sides[i][0]
        material.append((te, corners[ends[0]], corners[ends[1]]))
        rhs = [2 if j == k else [pole, black].index(physical_vertices[i][j])
               for j in range(3)]
        surface.triangle(i).join(k, cap, R.Perm3(*rhs))
    assert surface.isClosed() and surface.isValid() and surface.eulerChar() == 2
    assert len({t.tetrahedron(i).edge(a, b).index() for i, a, b in material}) == 2

    original = t.size()
    for (i, corners), _ in sides:
        t.tetrahedron(i).unjoin(corners[3])
    for k, comp in enumerate(components):
        cones = [t.newTetrahedron() for _ in range(surface.size())]
        for j, te in enumerate(cones):
            te.setDescription(f"bigon-{original}-{k}-{j}")
        join_cone_sides(surface, cones)
        for i, side in sorted(comp.items()):
            cell, loc = sides[i][side]
            cones[i].join(3, t.tetrahedron(cell), R.Perm4(*loc))
        cones[-2].join(3, cones[-1], R.Perm4())
    assert t.size() == original + 2 * (len(faces) + 2)
    assert t.isValid()
    assert len({t.tetrahedron(i).edge(a, b).index() for i, a, b in material}) == 1
    return material


def fixture(boundary):
    sphere = R.Triangulation2()
    triangles = [sphere.newTriangle() for _ in range(4)]
    for i in (0, 2):
        for j in (0, 1):
            triangles[i].join(j, triangles[i + 1], R.Perm3())
    for i in (0, 1):
        triangles[i].join(2, triangles[i + 2], R.Perm3())
    assert sphere.isValid() and sphere.isClosed() and sphere.eulerChar() == 2
    t = R.Triangulation3()
    cones = []
    for s in range(2):
        half = [t.newTetrahedron() for _ in range(4)]
        for j, te in enumerate(half):
            te.setDescription(f"original-{s}-{j}")
        join_cone_sides(sphere, half)
        cones.append(half)
    for j in range(4):
        cones[0][j].join(3, cones[1][j], R.Perm4())
    faces = [(f"original-1-{j}", 3) for j in range(2)]
    if boundary:
        assert t.pachner(cones[0][2])
        p, b = (cones[1][0].vertex(j).index() for j in (0, 1))
        # The small tetrahedron opposite P in the subdivided northern chamber
        # meets the entire bigon only at B.
        bad, = [te for te in t.tetrahedra() if not te.description()
                and b in {te.vertex(j).index() for j in range(4)}
                and p not in {te.vertex(j).index() for j in range(4)}]
        t.removeTetrahedron(bad)
    assert t.isBall() if boundary else t.isSphere()
    pole, black = (cones[1][0].vertex(j).index() for j in (0, 1))
    assert not t.vertex(pole).isBoundary() and t.vertex(black).isBoundary() == boundary
    n = t.size()
    a, b = fold_bigon(t, faces, pole, black)
    assert t.tetrahedron(a[0]).edge(a[1], a[2]) == t.tetrahedron(b[0]).edge(b[1], b[2])
    assert t.isBall() if boundary else t.isSphere()
    return n, t.size()


if __name__ == "__main__":
    for boundary in (False, True):
        n, m = fixture(boundary)
        space = "ball" if boundary else "sphere"
        print(f"{space}: two old PB edges merged, {n} to {m} tetrahedra; topology recognised")
