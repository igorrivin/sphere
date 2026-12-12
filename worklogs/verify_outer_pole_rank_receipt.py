"""Write a true corner-to-rank edge and physically cut a hidden stock in the backed seed."""

from collections import defaultdict
from itertools import combinations

from verify_staggered_two_lane_book import R, build_and_check, join
from verify_two_address_four_connected_join import formal_site


def source_face(ball, ends, opposite):
    wanted = {*ends, opposite}
    i, j = next((i, j) for i, j, names in ball.facets() if names == wanted)
    return i, j, *(ball.cells[i].index(v) for v in ends)


def physical_edge(tri, ref):
    i, _, a, b = ref
    return tri.tetrahedron(i).edge(a, b)


def face_at(tri, ids, endpoints, edge_id):
    found = {}
    for tet in tri.tetrahedra():
        vertices = [tet.vertex(i).index() for i in range(4)]
        for side in range(4):
            if set(vertices[:side] + vertices[side + 1:]) != ids:
                continue
            corners = [vertices.index(v) for v in endpoints]
            if tet.edge(*corners).index() == edge_id:
                found[tet.triangle(side).index()] = tet.index(), side
    result, = found.values()
    return result


def true_vertex(ball, ref, label):
    i, j, *_ = ref
    k = next(k for k, name in enumerate(ball.cells[i]) if k != j and name == label)
    return ball.tri.tetrahedron(i).vertex(k).index()


def cap_vertex(tri, root):
    faces = []
    for old in tri.tetrahedra():
        corners = [old.vertex(k).index() for k in range(4)]
        for f in range(4):
            if old.adjacentTetrahedron(f) is None and root in corners[:f] + corners[f + 1:]:
                base = [k for k in range(4) if k != f]
                side_edges = [old.edge(*(base[k] for k in range(3) if k != q)).index()
                              for q in range(3)]
                faces.append((old.index(), f, corners, side_edges))
    open_sides = defaultdict(list)
    for i, f, corners, side_edges in faces:
        old = tri.tetrahedron(i)
        base = [k for k in range(4) if k != f]
        names = tuple(corners[k] for k in base) + ("cap",)
        tet = tri.newTetrahedron()
        old_names = list(corners)
        old_names[f] = "old-opposite"
        join((old, old_names, f), (tet, names, 3))
        for q, eid in enumerate(side_edges):
            open_sides[eid].append((tet, names, q))
    for refs in open_sides.values():
        if len(refs) == 2:
            join(*refs)
        else:
            assert len(refs) == 1
    return len(faces)


def write_and_cut(length, rank, double, skip_write=False):
    ball = build_and_check(length)
    tri = ball.tri
    ends_list = [("U", "V"), ("U", "A")] if double else [("U", "V")]
    if skip_write:
        ends_list = []
    ears = []
    if ends_list:
        ears.append(ball.layer(("U", "V", "z", "y"), [("U", "V", "z"), ("U", "V", "y")]))
    if double and not skip_write:
        ears.append(ball.layer(("U", "A", "y", "t"), [("U", "A", "y"), ("U", "A", "t")]))
    first = tri.size()
    for ends in ends_list:
        c, x = (source_face(ball, ends, site) for site in ("C", rank))
        old = physical_edge(tri, c)
        assert old == physical_edge(tri, x) and not old.isBoundary()
        assert tri.move02(*formal_site(tri, c), *formal_site(tri, x))
        ids = {true_vertex(ball, c, "C"), true_vertex(ball, x, rank)}
        new = tri.tetrahedron(tri.size() - 1)
        pair = [j for j in range(4) if new.vertex(j).index() in ids]
        assert len(pair) == 2 and new.edge(*pair).degree() == 2
    assert tri.size() == first + 2 * len(ends_list) and tri.isBall()
    ball.remove(ears)
    assert tri.isBall()

    cut = []
    for ends in (("U", "V"), ("U", "A")):
        ref = source_face(ball, ends, rank)
        pole_ids = [true_vertex(ball, ref, name) for name in ends]
        ids = {*pole_ids, true_vertex(ball, ref, rank)}
        exposed, = [e.index() for e in tri.edges() if e.isBoundary()
                    and {e.vertex(k).index() for k in (0, 1)} == set(pole_ids)]
        cut.append(face_at(tri, ids, pole_ids, exposed))
    for i, f in cut:
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents() == 2
    assert all(piece.isBall() for piece in tri.triangulateComponents())
    root = tri.tetrahedron(source_face(ball, ("U", "V"), "C")[0]).component().index()
    for site in range(length):
        if site == rank:
            continue
        for ends in ends_list:
            ref = source_face(ball, ends, site)
            assert (tri.tetrahedron(ref[0]).component().index() == root) == (site < rank)
            assert physical_edge(tri, ref).isBoundary() == (site > rank)
    return ball


def hidden_page(length, rank, site):
    ball = write_and_cut(length, rank, True)
    tri = ball.tri
    top = source_face(ball, ("U", "V"), site)
    uid = true_vertex(ball, top, "U")
    assert tri.vertex(uid).isBoundary()
    fan_size = cap_vertex(tri, uid)
    assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
    uid = true_vertex(ball, top, "U")
    assert not tri.vertex(uid).isBoundary()
    faces = []
    for outer in ("A", "V"):
        ends = ("U", outer)
        ref = source_face(ball, ends, site)
        c_ref = source_face(ball, ends, "C")
        cdv, = [(i,j,0,0) for i,j,names in ball.facets() if names == set("CDV")]
        cid = true_vertex(ball, cdv, "C")
        assert true_vertex(ball, c_ref, "C") == cid
        poles = [true_vertex(ball, ref, name) for name in ends]
        eid = physical_edge(tri, ref).index()
        for leaf in [cid, true_vertex(ball, ref, site)]:
            faces.append(face_at(tri, {*poles, leaf}, poles, eid))
    edges = defaultdict(list)
    for i, f in faces:
        tet = tri.tetrahedron(i)
        for a, b in combinations([k for k in range(4) if k != f], 2):
            e = tet.edge(a, b)
            edges[e.index()].append(e)
    assert sorted(map(len, edges.values())) == [1] * 4 + [2] * 4
    assert all(es[0].isBoundary() == (len(es) == 1) for es in edges.values())
    for i, f in faces:
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents() == 3
    assert all(k.isBall() for k in tri.triangulateComponents())
    return fan_size


def renewal_patch(tri, old_cells, front, new_cells, site, recorded_tip):
    def face_ref(tet, q, symbols):
        return tet.index(), q, tuple(symbols)

    ids = {}
    for k, cell in enumerate(new_cells):
        tet = tri.tetrahedron(front + k)
        for i, v in enumerate(cell):
            assert ids.setdefault(v, tet.vertex(i).index()) == tet.vertex(i).index()
    old_vd = old_cells.index(("C", "R", "V", "D"))
    ids["D"] = tri.tetrahedron(old_vd).vertex(3).index()

    def named_boundary(*symbols):
        target = {ids[v] for v in symbols}
        out = []
        for tet in tri.tetrahedra():
            for q in range(4):
                shape = [tet.vertex(k).index() for k in range(4)]
                if tet.adjacentTetrahedron(q) is None and set(shape[:q] + shape[q+1:]) == target:
                    names = [next((v for v in symbols if ids[v] == i), "outside") for i in shape]
                    names[q] = "outside"
                    out.append(face_ref(tet, q, names))
        result, = out
        return result

    first = tri.size()
    caps = [named_boundary(a, "C", "D") for a in ("A", "V")]
    # Direct face table after the two-face cone, the two-face layer and
    # the subdivision of the new one-tetrahedron boundary edge AV.
    patch = [("A", "C", "D", "next"), ("V", "C", "D", "next"),
             ("A", "C", "t", "next"), ("V", "C", "t", "next")]
    by_face = defaultdict(list)
    for ref in caps:
        i, q, names = ref
        by_face[frozenset(names[:q] + names[q+1:])].append((tri.tetrahedron(i), names, q))
    for cell in patch:
        tet = tri.newTetrahedron()
        for q in range(4):
            by_face[frozenset(cell[:q] + cell[q+1:])].append((tet, cell, q))
    for refs in by_face.values():
        if len(refs) == 2:
            join(*refs)
        else:
            assert len(refs) == 1
    assert tri.size() == first + 4 and tri.isValid()
    assert all(k.isBall() for k in tri.triangulateComponents())
    for k, cell in enumerate(patch):
        tet = tri.tetrahedron(first + k)
        for q, v in enumerate(cell):
            ids[v] = tet.vertex(q).index()
    true = {}
    for k, cell in enumerate(new_cells):
        tet = tri.tetrahedron(front + k)
        for q, v in enumerate(cell):
            true[v] = tet.vertex(q).index()
    assert true["C"] == ids["C"]
    exposed = [named_boundary(a, "C", "t") for a in ("A", "V")]
    old_half = [named_boundary(a, "C", 0) for a in ("A", "V")]
    new_disk = [named_boundary(a, "next", "D") for a in ("A", "V")]
    socket = old_half + exposed
    socket_faces = {(i, q) for i, q, _ in socket}
    star = {(tet.index(), q) for tet in tri.tetrahedra() for q in range(4)
            if tet.adjacentTetrahedron(q) is None and
            true["C"] in [tet.vertex(k).index() for k in range(4) if k != q]}
    assert star == socket_faces
    disk_vertices = {ids[v] for v in ("A", "V", "next", "D")}
    assert disk_vertices & {ids[v] for v in ("A", "V", "C", "t", 0)} == {ids["A"], ids["V"]}
    pages = []
    for a in ("A", "V"):
        index = 0 if a == "A" else 1
        anchor = tri.tetrahedron(first + index)
        sides = patch[index]
        edge = anchor.edge(sides.index(a), sides.index("C"))
        assert edge.isBoundary()
        assert anchor.adjacentTetrahedron(sides.index("D")) is not None
        for s in range(1, site+1):
            ref = face_at(tri, {true[a], true["C"], true[s]}, (true[a], true["C"]), edge.index())
            i, j = ref
            assert tri.tetrahedron(i).adjacentTetrahedron(j) is not None
            if s == site:
                pages.append(ref)
    # A next double-sided cut on two copies, then reflect the two window halves.
    duplicate = R.Triangulation3(tri)
    offset = duplicate.size()
    duplicate.insertTriangulation(tri)
    for i, f in pages:
        for shift in (0, offset):
            duplicate.tetrahedron(i + shift).unjoin(f)
    assert duplicate.countComponents() == 6
    for left, right in ((old_half, exposed), (exposed, old_half)):
        for (i, f, names), (j, g, other) in zip(left, right):
            renamed = tuple("end" if v in (0, "t") else v for v in names)
            mapped = tuple("end" if v in (0, "t") else v for v in other)
            join((duplicate.tetrahedron(i), renamed, f),
                 (duplicate.tetrahedron(j + offset), mapped, g))
    assert duplicate.isValid() and duplicate.countComponents() == 4
    assert all(k.isBall() for k in duplicate.triangulateComponents())
    roots = [{duplicate.tetrahedron(i + base).component().index() for i, _, _ in new_disk}
             for base in (0, offset)]
    assert len(roots[0]) == len(roots[1]) == 1 and roots[0] != roots[1]
    witness_index, witness_cell = next((k, cell) for k, cell in enumerate(new_cells)
                                       if {"C", "U", recorded_tip} <= set(cell))
    for side, root_component in enumerate(roots):
        witness = duplicate.tetrahedron(front + witness_index + side * offset)
        anchor = duplicate.tetrahedron(first + side * offset)
        assert witness.component().index() in root_component
        assert anchor.vertex(patch[0].index("C")) == witness.vertex(witness_cell.index("C"))
        assert witness.edge(witness_cell.index("C"), witness_cell.index(recorded_tip)).degree() == 4


def detach_and_register(tri, old_cells, front, new_cells, tip, site):
    if site >= tip - 1:
        return
    z = tip - 1
    raw = {frozenset(cell): (front + k, cell) for k, cell in enumerate(new_cells)}
    pure = {front + k for k, cell in enumerate(new_cells) if "U" not in cell}
    def ref(cell, omit):
        i, names = raw[frozenset(cell)]
        return i, names.index(omit), names
    def verts(ref):
        i, f, names = ref
        return {name: tri.tetrahedron(i).vertex(k).index() for k, name in enumerate(names) if k != f}
    def actual_triangle(ref):
        i, f, _ = ref
        return tri.tetrahedron(i).triangle(f)
    def boundary(ref):
        i, f, _ = ref
        return tri.tetrahedron(i).adjacentTetrahedron(f) is None
    def edge_id(ref, u, v):
        i, _, names = ref
        return tri.tetrahedron(i).edge(names.index(u), names.index(v)).index()
    clean_end = [ref((a,"C",z,tip), z) for a in ("A","V")]
    archive_end = [ref((a,"C",tip,"U"), "U") for a in ("A","V")]
    strip = [ref((a,"C",z,tip), "C") for a in ("A","V")]
    old_exit = [ref((a,"C",tip,"U"), "C") for a in ("A","V")]
    initial_rim = [ref((a,"C",0,1), 1) for a in ("A","V")]
    assert all(boundary(f) for f in strip + old_exit + initial_rim)
    for a, b in zip(clean_end, archive_end):
        assert actual_triangle(a) == actual_triangle(b)
        tri.tetrahedron(a[0]).unjoin(a[1])
    assert tri.isValid() and tri.countComponents() == 3
    assert all(piece.isBall() for piece in tri.triangulateComponents())
    for i in pure:
        tet = tri.tetrahedron(i)
        for j in range(4):
            neighbour = tet.adjacentTetrahedron(j)
            assert neighbour is None or neighbour.index() in pure
    assert set(verts(clean_end[0]).values()).isdisjoint(verts(archive_end[0]).values())
    for (i, f, old), (j, g, new) in zip(old_exit, strip):
        mapping = {tip:"z", "U":"terminal"}
        left = [mapping.get(v, v) for v in old]
        right = ["z" if v == z else "terminal" if v == tip else v for v in new]
        join((tri.tetrahedron(i), left, f), (tri.tetrahedron(j), right, g))
    assert tri.isValid() and tri.countComponents() == 2
    assert all(piece.isBall() for piece in tri.triangulateComponents())
    outside = set()
    for i in pure:
        for f in range(4):
            tet = tri.tetrahedron(i)
            neighbour = tet.adjacentTetrahedron(f)
            if neighbour is not None and neighbour.index() not in pure:
                outside.add(tet.triangle(f).index())
    assert outside == {actual_triangle(f).index() for f in strip}
    assert all(boundary(f) for f in clean_end + archive_end + initial_rim)
    old_e = []
    for a in ("A","V"):
        i, names = next((i,names) for i,names in enumerate(old_cells)
                        if set(names) == {"C","R","D",a})
        old_e.append((i, names.index("R"), names))
    e_new = old_e + archive_end
    assert all(boundary(f) for f in e_new)
    for i, a in enumerate(("A","V")):
        assert edge_id(old_e[i],a,"C") == edge_id(archive_end[i],a,"C")
        assert verts(archive_end[i])[tip] == verts(strip[i])[z]
        assert verts(clean_end[i])[tip] == verts((old_exit[i]))["U"]
        assert verts(archive_end[i])["C"] != verts(clean_end[i])["C"]
    edge_archive = edge_id(archive_end[0],"C",tip)
    assert edge_archive == edge_id(archive_end[1],"C",tip)
    assert tri.edge(edge_archive).isBoundary() and tri.edge(edge_archive).degree() == 2
    assert edge_archive != edge_id(clean_end[0],"C",tip)
    counts = defaultdict(int)
    for i, j, names in e_new:
        tet = tri.tetrahedron(i)
        for a,b in combinations([k for k in range(4) if k!=j],2):
            counts[tet.edge(a,b).index()] += 1
    assert counts[edge_archive] == 2
    assert sorted(counts.values()) == [1]*4+[2]*4
    chart_vertices = set.union(*(set(verts(f).values()) for f in e_new))
    outer = {verts(clean_end[i])[a] for i,a in enumerate(("A","V"))}
    active = []
    for rank in range(1,tip-1):
        section = [ref((a,"C",rank-1,rank),rank-1) for a in ("A","V")]
        assert set.union(*(set(verts(f).values()) for f in section)) & chart_vertices == outer
        if rank == site:
            active = section
    binding = [edge_id(clean_end[i],a,"C") for i,a in enumerate(("A","V"))]
    for i,a in enumerate(("A","V")):
        witness = ref((a,"C",z,tip),tip)
        assert edge_id(witness, a, "C") == binding[i]
        assert not boundary(witness)
        assert verts(witness)[z] == verts(archive_end[i])[tip]
    assert set.union(*(set(verts(f).values()) for f in initial_rim+clean_end)) & chart_vertices == outer
    # Perform the following observed cut and the two reflected half-window gluings.
    copy = R.Triangulation3(tri)
    offset = copy.size()
    copy.insertTriangulation(tri)
    for i,j,_ in active:
        for d in (0,offset):
            copy.tetrahedron(i+d).unjoin(j)
    assert copy.isValid() and copy.countComponents() == 6
    for left,right in ((initial_rim,clean_end),(clean_end,initial_rim)):
        for (i,f,names),(j,g,other) in zip(left,right):
            fr = ["window-tip" if v in (0,tip) else v for v in names]
            to = ["window-tip" if v in (0,tip) else v for v in other]
            join((copy.tetrahedron(i),fr,f),(copy.tetrahedron(j+offset),to,g))
    assert copy.isValid() and copy.countComponents()==4
    assert all(k.isBall() for k in copy.triangulateComponents())
    roots = [{copy.tetrahedron(i+d).component().index() for i,j,names in e_new} for d in (0,offset)]
    assert len(roots[0]) == len(roots[1]) == 1 and roots[0] != roots[1]


def rotate_clean_prefix(length, rank, site, skip_write=False):
    ball = write_and_cut(length, rank, True, skip_write)
    tri = ball.tri
    line = ["C", *range(rank + 1)]
    patch = {ball.cells.index((a, b, s, t))
             for a, b in (("A", "U"), ("U", "V")) for s, t in zip(line, line[1:])}
    old_faces = {}
    for i in patch:
        tet, names = tri.tetrahedron(i), ball.cells[i]
        for f in range(4):
            partner = tet.adjacentTetrahedron(f)
            if partner is not None and partner.index() in patch:
                continue
            mark = frozenset(names[:f] + names[f+1:])
            assert mark not in old_faces
            if partner is None:
                old_faces[mark] = None
                continue
            g = tet.adjacentGluing(f)
            frame = tuple(names[g.inverse()[k]] if k != g[f] else "other" for k in range(4))
            old_faces[mark] = partner, frame, g[f]
            tet.unjoin(f)

    upper = [*range(rank + 1), "U"]
    triangles = [("C", a, b) for a, b in zip(upper, upper[1:])]
    pairs = defaultdict(list)
    current = tri.size()
    new_cells = [(q, *base) for q in ("A", "V") for base in triangles]
    for cell in new_cells:
        tet = tri.newTetrahedron()
        for f in range(4):
            pairs[frozenset(cell[:f] + cell[f+1:])].append((tet, cell, f))
    assert len(new_cells) == len(patch)
    for mark, refs in pairs.items():
        if len(refs) == 2:
            assert mark not in old_faces
            join(*refs)
        elif old_faces[mark] is not None:
            join(refs[0], old_faces[mark])
    assert set(old_faces) == {mark for mark, refs in pairs.items() if len(refs) == 1}
    for i in sorted(patch, reverse=True):
        tri.removeTetrahedronAt(i)
    front = current - len(patch)
    assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
    tip_tet = tri.tetrahedron(front + rank)
    assert new_cells[rank][1:] == ("C", rank, "U")
    cx = {tip_tet.vertex(1).index(), tip_tet.vertex(2).index()}
    degree_list = sorted(e.degree() for e in tri.edges()
                         if {e.vertex(0).index(), e.vertex(1).index()} == cx)
    assert degree_list == ([4] if skip_write else [2, 2, 4])
    if skip_write:
        detach_and_register(R.Triangulation3(tri), ball.cells, front, new_cells, rank, site)
    renewal_patch(R.Triangulation3(tri), ball.cells, front, new_cells, site, rank)
    chosen = {}
    for k, cell in enumerate(new_cells):
        tet = tri.tetrahedron(front + k)
        for f in range(4):
            mark = frozenset(cell[:f] + cell[f+1:])
            if mark in (frozenset(("A", "C", site)), frozenset(("V", "C", site))):
                chosen[tet.triangle(f).index()] = tet.index(), f
    assert len(chosen) == 2
    for i, f in chosen.values():
        assert tri.tetrahedron(i).adjacentTetrahedron(f) is not None
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents() == 3
    assert all(k.isBall() for k in tri.triangulateComponents())


if __name__ == "__main__":
    for n in (4, 7, 11):
        for r in range(n):
            write_and_cut(n, r, False)
    sizes = [hidden_page(n, r, z) for n in (5, 8) for r in range(1, n) for z in range(r)]
    print(f"22 single receipts and exact rank cuts; {len(sizes)} subsequent hidden-stock page cuts; U-boundary star sizes {sorted(set(sizes))}.")
    repeats = [(n, r, z) for n in (5, 8) for r in range(2, n) for z in range(1, r)]
    for n, r, z in repeats:
        rotate_clean_prefix(n, r, z)
    print(f"{len(repeats)} clean-sector rotations, two-face root cuts, four-tetrahedron socket renewals and next reflected cuts.")
    for n, r, z in repeats:
        rotate_clean_prefix(n, r, z, skip_write=True)
    print(f"{len(repeats)} further full returns using the unique degree-four sector diagonal without any lune.")
    print(f"{sum(z < r - 1 for _, r, z in repeats)} pure-root detaches, swapped registrations, archived ranks and next reflected cuts.")
