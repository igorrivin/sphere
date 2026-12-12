"""Physically cut all independent page thresholds, including split parallel rim edges."""

from collections import defaultdict
from itertools import pairwise, product

from regina import engine as R

from verify_two_address_four_connected_join import formal_site
from verify_local_meridian_fan_edits import join


def rim_edges(rim):
    return list(pairwise((*rim, rim[0])))


def new_sphere(lengths):
    old = [(0, 1, 2), (1, 3, 0), (2, 3, 1), (0, 2, 3)]
    surface = [old[-1]]
    rims, tips = [], []
    for i, length in enumerate(lengths):
        outer = old[i]
        rim = tuple(("rim", i, k) for k in range(3))
        line = tuple(("page", i, k) for k in range(length + 2))
        rims.append((rim, outer[0]))
        tips.append(line)
        for (a, b), (p, q) in zip(rim_edges(outer), rim_edges(rim)):
            surface.extend(((a, b, q), (a, q, p)))

    cells = []
    for side, index in (("left", 0), ("right", -1)):
        completed = list(surface)
        for (rim, _), line in zip(rims, tips):
            completed.extend((p, q, line[index]) for p, q in rim_edges(rim))
        cells.extend((side, *face) for face in completed)
    for (rim, _), line in zip(rims, tips):
        cells.extend((p, q, x, y) for p, q in rim_edges(rim) for x, y in pairwise(line))

    tri, witnesses, boundary = assemble_cells(cells)
    assert not boundary and tri.isSphere()
    return tri, witnesses, surface, rims, tips


def assemble_cells(cells):
    tri = R.Triangulation3()
    sides, witnesses = defaultdict(list), {}
    for i, cell in enumerate(cells):
        tet = tri.newTetrahedron()
        for k, name in enumerate(cell):
            witnesses[name] = i, k
            sides[frozenset(cell[:k] + cell[k+1:])].append((tet, cell, k))
    boundary = set()
    for key, occurrences in sides.items():
        if len(occurrences) == 1:
            boundary.add(key)
        else:
            first, second = occurrences
            join(first, second)
    assert tri.isValid() and tri.isOrientable()
    return tri, witnesses, boundary


class FaceTable:
    def __init__(self, tri, witnesses):
        self.tri = tri
        self.names = {tri.tetrahedron(t).vertex(k).index(): label
                      for label, (t, k) in witnesses.items()}
        assert len(self.names) == tri.countVertices() == len(witnesses)
        self.faces = defaultdict(list)
        for face in tri.triangles():
            item = face.embedding(0)
            tet, facet = item.simplex(), item.face()
            corners = {self.names[tet.vertex(i).index()]: i for i in range(4) if i != facet}
            self.faces[frozenset(corners)].append((tet.index(), facet, corners))

    def lookup(self, names):
        return self.faces[frozenset(names)]

    def edge_id(self, face, p, q):
        i, _, corners = face
        return self.tri.tetrahedron(i).edge(corners[p], corners[q]).index()

    def site(self, face, p, q):
        i, f, corners = face
        return formal_site(self.tri, (i, f, corners[p], corners[q]))

    def compatible(self, rim, outer_tip, page):
        p, q = rim[:2]
        return [(gate, outer) for gate in self.lookup((p, q, page))
                for outer in self.lookup((p, q, outer_tip))
                if self.edge_id(gate, p, q) == self.edge_id(outer, p, q)]


def add_lune(tri, witnesses, rim, outer_tip, x):
    faces = FaceTable(tri, witnesses)
    (gate, outer), = faces.compatible(rim, outer_tip, x)
    p, q = rim[:2]
    old = tri.size()
    assert tri.move02(*faces.site(gate, p, q), *faces.site(outer, p, q))
    assert tri.size() == old + 2
    new_faces = FaceTable(tri, witnesses)
    for i in (old, old+1):
        tet = tri.tetrahedron(i)
        corners = {new_faces.names[tet.vertex(k).index()]: k for k in range(4)}
        assert set(corners) == {p, q, x, outer_tip}
        assert tet.edge(corners[x], corners[outer_tip]).degree() == 2


def face_ref(face):
    return face[:2]


def add_boundary_prism(cut, bottom, top):
    """Join two exposed triangles by a genuine three-tetrahedron product."""
    layers = []
    for layer, (tet, face, ordered_corners) in enumerate((bottom, top)):
        labels = [None] * 4
        for j, k in enumerate(ordered_corners):
            labels[k] = layer, j
        assert cut.tetrahedron(tet).adjacentTetrahedron(face) is None
        layers.append((cut.tetrahedron(tet), labels, face))
    b = [(0, j) for j in range(3)]
    t = [(1, j) for j in range(3)]
    cells = [(*b, t[2]), (b[0], b[1], t[1], t[2]), (b[0], *t)]
    sides = defaultdict(list)
    for outside, entries in zip(layers, (b, t)):
        sides[frozenset(entries)].append(outside)
    for cell in cells:
        tet = cut.newTetrahedron()
        for i in range(4):
            sides[frozenset(cell[:i] + cell[i+1:])].append((tet, cell, i))
    for pair in sides.values():
        if len(pair) == 2:
            join(*pair)
        else:
            assert len(pair) == 1
    assert cut.isValid() and cut.isOrientable()
    rectangle = []
    for labels in ((b[0], b[1], t[1]), (b[0], t[0], t[1])):
        (tet, _, face), = sides[frozenset(labels)]
        rectangle.append((tet.index(), face))
    return rectangle


def external_banks(tri, face):
    i, f = face_ref(face)
    tet = tri.tetrahedron(i)
    mate = tet.adjacentTetrahedron(f)
    gluing = tet.adjacentGluing(f)
    order = tuple(k for k in range(4) if k != f)
    return (i, f, order), (mate.index(), gluing[f], tuple(gluing[k] for k in order))


def check_cut(tri, selection, banks):
    assert len(selection) == len(set(selection))
    twin = R.Triangulation3(tri)
    for i, f in selection:
        assert twin.tetrahedron(i).adjacentTetrahedron(f) is not None
        twin.tetrahedron(i).unjoin(f)
    assert twin.isValid() and twin.isOrientable()
    assert twin.countBoundaryTriangles() == 2 * len(selection)
    components = twin.triangulateComponents()
    assert len(components) == 2
    for component in components:
        assert component.countBoundaryComponents() == 1
        assert component.countBoundaryTriangles() == len(selection)
        assert component.boundaryComponent(0).eulerChar() == 2
        component.simplify()
        assert component.isBall()
    add_boundary_prism(twin, *banks)
    assert twin.isConnected() and twin.size() == tri.size() + 3
    twin.simplify()
    assert twin.isBall()


def check_all(tri, witnesses, surface, rims, tips):
    table = FaceTable(tri, witnesses)
    gates = {frozenset((*rim[:2], outer)) for rim, outer in rims}
    common = []
    for face in surface:
        if frozenset(face) not in gates:
            item, = table.lookup(face)
            common.append(face_ref(item))
    exterior, = table.lookup((0, 2, 3))
    banks = external_banks(tri, exterior)
    per_channel = []
    for (rim, outer), line in zip(rims, tips):
        p, q, s = rim
        channel = []
        for x in line:
            second, = table.lookup((q, s, x))
            third, = table.lookup((s, p, x))
            choices = table.compatible(rim, outer, x)
            assert choices
            for first, back in choices:
                channel.append([face_ref(v) for v in (first, second, third, back)])
        per_channel.append(channel)
    cases = 0
    for choices in product(*per_channel):
        check_cut(tri, common + [face for block in choices for face in block], banks)
        cases += 1
    return cases


def half_book(lengths, arc_sizes):
    # Disjoint boundary intervals with two spare rim edges between neighbours.
    arcs, paths = [], []
    rim_size = sum(s + 2 for s in arc_sizes)
    cursor = 0
    for channel, (s, length) in enumerate(zip(arc_sizes, lengths)):
        arcs.append(tuple(range(cursor, cursor+s+1)))
        paths.append(tuple(("half-page", channel, j) for j in range(length)))
        cursor += s + 2
    polygon = tuple(range(rim_size))
    surface = [("disc centre", p, q) for p, q in rim_edges(polygon)]
    reserved = (arc_sizes[0], arc_sizes[0]+1)
    sides = []
    end_disk = list(surface)
    for sign in (0, 1):
        cone = "half-book apex", sign
        cells = [(cone, *f) for f in surface]
        for arc, path in zip(arcs, paths):
            old_join = len(path) // 2
            part = path[:old_join+1] if sign == 0 else path[old_join:][::-1]
            for p, q in pairwise(arc):
                cells.append((cone, p, q, part[0]))
                cells.extend((p, q, a, b) for a, b in pairwise(part))
                if sign == 0:
                    end_disk.append((p, q, part[-1]))
        donor, donor_witnesses, boundary = assemble_cells(cells)
        assert donor.isBall()
        ensure_boundary_sites(donor, [donor_witnesses[v] for path in paths
                                      for v in path if v in donor_witnesses])
        sides.append((cells, boundary))
    assert sides[0][1] & sides[1][1] == {frozenset(f) for f in end_disk}
    combined, witnesses, boundary = assemble_cells(sides[0][0] + sides[1][0])
    assert boundary == sides[0][1] ^ sides[1][1]
    assert combined.isBall()
    return combined, witnesses, surface, arcs, paths, reserved


def ensure_boundary_sites(tri, corners):
    for i, k in corners:
        assert tri.tetrahedron(i).vertex(k).isBoundary()


def recognize_disk(tri, boundary_facets):
    cap = R.Triangulation2()
    edge_uses = defaultdict(list)
    for index, facet in boundary_facets:
        tet = tri.tetrahedron(index)
        assert tet.adjacentTetrahedron(facet) is None
        labels = [tet.vertex(k).index() for k in range(4) if k != facet]
        triangle = cap.newTriangle()
        for j in range(3):
            edge_uses[frozenset(labels[:j] + labels[j+1:])].append((triangle, labels, j))
    for uses in edge_uses.values():
        if len(uses) == 2:
            (a, aa, i), (b, bb, j) = uses
            a.join(i, b, R.Perm3(*(j if k == i else bb.index(v)
                                    for k, v in enumerate(aa))))
        else:
            assert len(uses) == 1
    assert cap.isValid() and cap.isOrientable() and cap.isConnected()
    assert cap.countBoundaryComponents() == 1 and cap.eulerChar() == 1


def check_half_book():
    tri, witnesses, surface, arcs, paths, reserved = half_book((4, 5, 6), (1, 2, 2))
    table = FaceTable(tri, witnesses)
    all_sites = {v for path in paths for v in path}
    site_refs = defaultdict(list)
    for tet in tri.tetrahedra():
        for k in range(4):
            label = table.names[tet.vertex(k).index()]
            if label in all_sites:
                site_refs[label].append((tet.index(), k))
    flat_sites = [ref for ref_list in site_refs.values() for ref in ref_list]
    ensure_boundary_sites(tri, flat_sites)
    a, b = reserved
    side_banks = []
    for sign in (0, 1):
        apex = "half-book apex", sign
        (i, f, corners), = table.lookup((a, b, apex))
        side_banks.append((i, f, tuple(corners[v] for v in (a, b, apex))))
    cuts = 0
    for thresholds in product(*paths):
        disk = list(surface)
        for x, arc in zip(thresholds, arcs):
            disk.extend((p, q, x) for p, q in pairwise(arc))
        twin = R.Triangulation3(tri)
        caps = []
        for face in disk:
            actual, = table.lookup(face)
            front, rear = external_banks(tri, actual)
            caps.extend((front[:2], rear[:2]))
            twin.tetrahedron(front[0]).unjoin(front[1])
        assert twin.isValid() and twin.isOrientable()
        pieces = twin.triangulateComponents()
        assert len(pieces) == 2 and all(piece.isBall() for piece in pieces)
        ensure_boundary_sites(twin, flat_sites)
        for site, refs in site_refs.items():
            copies = {twin.tetrahedron(i).vertex(k).index() for i, k in refs}
            assert len(copies) == 1 + (site in thresholds)
        bridge = add_boundary_prism(twin, *side_banks)
        assert twin.isBall()
        ensure_boundary_sites(twin, flat_sites)
        recognize_disk(twin, caps + bridge)
        cuts += 1
    return tri.size(), cuts


def main():
    tri, witnesses, surface, rims, tips = new_sphere((2, 3, 4))
    counts = [check_all(tri, witnesses, surface, rims, tips)]
    sizes = [tri.size()]
    for (rim, outer), line in zip(rims, tips):
        for x in (line[1], line[-2]):
            add_lune(tri, witnesses, rim, outer, x)
    assert tri.isValid() and tri.isOrientable() and tri.isSphere()
    table = FaceTable(tri, witnesses)
    for rim, outer in rims:
        p, q = rim[:2]
        copies = table.lookup((p, q, outer))
        assert len(copies) == len({table.edge_id(f, p, q) for f in copies}) == 3
    counts.append(check_all(tri, witnesses, surface, rims, tips))
    sizes.append(tri.size())
    half_size, half_cuts = check_half_book()
    print(f"{half_cuts} half-book disk cuts in a {half_size}-tetrahedron ball, with boundary sites and prism-joined exposed disks")
    print(f"Actual page cuts {counts} on closed spheres of sizes {sizes}; "
          f"both components and each prism rejoin recognized as balls")


if __name__ == "__main__":
    main()
