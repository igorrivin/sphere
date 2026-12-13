"""Drill within one donor spot, fold the local PB bigon and certify the final marks."""
from argparse import ArgumentParser
from collections import defaultdict

from two_pool_even_register import capture, check as check_even
from verify_comparison_drill_with_an_ordered_y_port import (
    attach, read_face, restore_black, save_face, cyclic_match,
)
from verify_folding_an_embedded_bigon import fold_bigon
from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, save_edge, save_slots, vertex, vertices,
)
from verify_private_comparison_co_core_drill import annulus_rims, name_new_cells, truncate_vertex
from verify_relative_two_site_prisms import reduced_chain
from verify_two_pool_coned_cut_handlebody import R, build

ORDER = (2, 4, 1, 3)
GALLERY = (("59", 2), ("68", 1), ("cmp1:90", 3), ("50", 0), ("81", 1), ("port1:85", 1))


def stellarise_both_banks(t, banks):
    for side in range(2):
        cells = current_cells(t)
        name, _ = next(r for r in banks if r[0] in cells)
        assert t.pachner(cells[name])
        prefix = f"port{side}"
        name_new_cells(t, prefix)
        new = [a for a in t.tetrahedra() if a.description().startswith(prefix + ":")]
        shell, = [a for a in new if any(a.triangle(k).isBoundary() for k in range(4))]
        assert t.shellBoundary(shell)


def edge_index(t, saved):
    found, = restore_edges(saved, current_cells(t))
    return found


def cone_boundary_disk(t, refs, stage):
    chambers = []
    shared = defaultdict(list)
    for saved in refs:
        face = read_face(t, saved)
        em = face.embedding(0)
        order = [em.vertices()[j] for j in range(3)]
        labels = [("v", face.vertex(j).index()) for j in range(3)] + [("top", stage)]
        chambers.append((em.simplex().index(), em.face(), order, labels,
                         [face.edge(j).index() for j in range(3)]))
    for j, (i, f, corners, labels, edges) in enumerate(chambers):
        new = t.newTetrahedron()
        new.setDescription(f"collar{stage}:{j}")
        new.join(3, t.tetrahedron(i), R.Perm4(*corners, f))
        for k, edge in enumerate(edges):
            shared[edge].append((new.index(), k, labels))
    for incidence in shared.values():
        if len(incidence) != 2:
            assert len(incidence) == 1
            continue
        (a, f, av), (b, h, bv) = incidence
        t.tetrahedron(a).join(f, t.tetrahedron(b), R.Perm4(
            *(h if j == f else bv.index(av[j]) for j in range(4))))


def drill_local_gallery(t, slots, spots, even, even_y, original_y):
    stellarise_both_banks(t, original_y)
    left, cap, pb = attach(t, slots, 1)
    pole, centre = (vertex(t, left[1][k]) for k in ("P", "C"))
    ends = {t.tetrahedron(i).vertex(ports["F", sign]).index()
            for (_, sign), (i, _, ports) in cap.items() if ("F", sign) in ports}
    ports = []
    targets = []
    for side in range(2):
        new = [a for a in t.tetrahedra() if a.description().startswith(f"port{side}:")]
        q, = set.intersection(*(vertices(a, 4) for a in new)) - {pole}
        targets.append([(a.description(), k) for a in new for k in range(4)
                        if a.vertex(k).index() == q])
        port, = [f for f in t.triangles() if {pole, q} <= vertices(f, 3) and vertices(f, 3) & ends]
        ports.append(save_face(port))
    cells = current_cells(t)
    bridge = boundary_bridge(t, pole, centre, restore_edges(pb, cells))
    for j, (name, f) in enumerate(GALLERY):
        cells = current_cells(t)
        face = cells[name].triangle(f)
        first, = {cells[n].vertex(k).index() for n, k in targets[0] if n in cells}
        assert first in {em.simplex().vertex(em.face()).index() for em in face.embeddings()}
        assert t.pachner(face)
        name_new_cells(t, f"lay{j}")
        spots = {i: [save_edge(t.edge(edge_index(t, e))) for e in row] for i, row in spots.items()}
        bridge = [save_edge(t.edge(edge_index(t, e))) for e in bridge]
        ports = [save_face(read_face(t, f)) for f in ports]

    cells = current_cells(t)
    ends = {cells[n].vertex(k).index() for stock in targets for n, k in stock if n in cells}
    tube, = [e for e in t.edges() if vertices(e, 2) == ends and not e.isBoundary()]
    t.pinchEdge(tube)
    name_new_cells(t, "pin")
    bad, = [v for v in t.vertices() if not v.isValid()]
    link = bad.buildLink()
    assert link.isOrientable() and link.eulerChar() == 0 and link.countBoundaryComponents() == 2
    records = []
    for item in ports:
        em = read_face(t, item).embedding(0)
        cell, opp = em.simplex(), em.face()
        cut, = [j for j in range(4) if j != opp and cell.vertex(j).index() == bad.index()]
        records.append((cell.index(), opp, cut, sorted(set(range(4)) - {opp, cut})))
    outer = {}
    t, translation, annulus = truncate_vertex(t, bad.index(), 1, outer)

    def translate(saved):
        return [r for n, u, v in saved for r in translation[n, min(u, v), max(u, v)]]

    port_marks = []
    for i, f, cut, (a, b) in records:
        key = frozenset((("v", a), ("v", b), ("f", f)))
        cell, side, _ = outer[i, f, key]
        spokes = []
        for v in (a, b):
            x, y = ("f", f), ("c", cut, v)
            for (idx, facet, tri), (cell2, _, corners) in outer.items():
                if (i, f) == (idx, facet) and {x, y} <= tri:
                    spokes.append(save_edge(cell2.edge(corners.index(x), corners.index(y))))
                    break
        assert len(spokes) == 2
        port_marks.append((save_face(cell.triangle(side)), spokes))
    spots = {i: [translate(e) for e in row] for i, row in spots.items()}
    pb = translate(pb)
    bridge = [translate(e) for e in bridge]
    rims = annulus_rims(t, annulus)
    daughter_ids = restore_edges(pb, current_cells(t))
    assert len(daughter_ids) == 2
    daughters = [save_edge(t.edge(k)) for k in daughter_ids]
    for saved in bridge:
        assert t.collapseEdge(t.edge(edge_index(t, saved)))
    assert len({edge_index(t, r) for r in daughters}) == 2
    return t, {"slots": slots, "spots": spots, "pb": daughters, "rims": rims,
               "annulus": annulus, "ports": port_marks, "even": even, "even_y": even_y}


def folded_fixture(*, before_fold=None):
    t, _, records = build(ORDER, compression_data=True)
    for cell in t.tetrahedra():
        cell.setDescription(str(cell.index()))
    slots = {i: save_slots(t, rec) for i, rec in records.items()}
    original_y = {i: save_face(t.tetrahedron(r[2]["Y"][0]).triangle(r[2]["Y"][1]))
                  for i, r in records.items()}
    spots = {}
    for i, (_, roles, _) in records.items():
        ends = {vertex(t, roles[k]) for k in ("P", "C")}
        spots[i] = [save_edge(e) for e in t.edges() if vertices(e, 2) == ends]
    t, data = drill_local_gallery(t, slots, spots, capture(t, records),
                                  {i: original_y[i] for i in (2, 4)}, original_y[1])
    cells = current_cells(t)
    retained = [save_face(cells[n].triangle(k))
                for n, k in (("cmp1:94", 3), ("cmp1:88", 0), ("cmp1:100", 1))]
    # The three remaining faces of the six-face disk run through the opposite
    # Pc direction. Perform its legal 3–2 move and use the new transverse face.
    pole_edges = [edge_index(t, e) for e in data["spots"][1]]
    trim, = [t.edge(k) for k in pole_edges if t.edge(k).degree() == 3]
    common = {edge_index(t, r) for r in data["pb"]}
    p, b = sorted(vertices(t.edge(next(iter(common))), 2),
                  key=lambda n: t.vertex(n).isBoundary())
    c, = vertices(trim, 2) - {p}
    triangle, = [f for f in t.triangles() if vertices(f, 3) == {p, b, c}
                 and trim.index() in {f.edge(j).index() for j in range(3)}]
    detour = [save_edge(triangle.edge(j)) for j in range(3) if triangle.edge(j) != trim]
    kept, = [r for r in data["spots"][1] if edge_index(t, r) != trim.index()]
    data["spots"][1] = [kept] + detour
    assert t.pachner(trim)
    name_new_cells(t, "trim")
    new = [cell for cell in t.tetrahedra() if cell.description().startswith("trim:")]
    cross, = [new[0].triangle(k) for k in range(4) if new[0].adjacentTetrahedron(k) == new[1]]
    disk = retained + [save_face(cross)]
    contact = [read_face(t, r).edge(j) for r in disk for j in range(3)
               if read_face(t, r).edge(j).isBoundary()]
    private = set.union(*(vertices(e, 2) for e in contact)) - {b}
    assert len(private) == 2
    patches = [[save_face(f) for f in t.triangles() if f.isBoundary() and v in vertices(f, 3)]
               for v in sorted(private)]
    assert all(len(patch) == 2 for patch in patches)
    for j, faces in enumerate(patches):
        cone_boundary_disk(t, faces, j)
    faces = [read_face(t, r) for r in disk]
    assert not any(f.edge(j).isBoundary() for f in faces for j in range(3))
    assert {v.index() for f in faces for j in range(3) if (v := f.vertex(j)).isBoundary()} == {b}
    if before_fold is not None:
        before_fold(t, data, disk)
    fold_bigon(t, [r[0] for r in disk], p, b)
    assert len({edge_index(t, r) for r in data["pb"]}) == 1
    return t, data


def checked_local_chart(recognise=False):
    t, data = folded_fixture()
    _, _, pb = attach(t, data["slots"], 3)
    restore_black(t, pb, data["spots"], 3)
    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    assert t.boundaryComponent(0).eulerChar() == -4
    assert t.homology().rank() == 3 and t.homology().countInvariantFactors() == 0
    pf = check_even(t, data["even"], ORDER)
    tube_vertices = set().union(*(vertices(current_cells(t)[n].triangle(k), 3)
                                  for n, k in data["annulus"]))
    for mark, spokes in data["ports"]:
        f = read_face(t, mark)
        assert pf in {f.edge(j).index() for j in range(3)}
        g, = vertices(f, 3) - vertices(t.edge(pf), 2)
        for sp in spokes:
            endpoints = vertices(t.edge(edge_index(t, sp)), 2)
            assert g in endpoints and endpoints & tube_vertices
        tags = {read_face(t, r).index(): i for i, r in data["even_y"].items()}
        tags[f.index()] = 1
        word = [tags[k] for em in t.edge(pf).embeddings()
                if (k := em.simplex().triangle(em.vertices()[3]).index()) in tags]
        assert cyclic_match(word, [2, 4, 1]) or cyclic_match(word[::-1], [2, 4, 1])
    boundaries = {}
    for f in t.triangles():
        chain = 0
        for j in range(3):
            chain ^= 1 << f.edge(j).index()
        v = reduced_chain(chain, boundaries)
        if v:
            boundaries[v.bit_length() - 1] = v

    def read(records):
        chain = 0
        for r in records:
            chain ^= 1 << edge_index(t, r)
        return reduced_chain(chain, boundaries)

    classes = {i: read(edges) for i, edges in data["spots"].items()}
    mu = read(data["rims"][0])
    assert mu and mu == read(data["rims"][1]) == classes[1] ^ classes[2]
    assert classes[3] == classes[4]
    # The analytical check designates a particular third PB direction at B.
    # Replacing it by the common PB changes the class by the even generator.
    third, = [r for r in data["spots"][1] if vertices(t.edge(edge_index(t, r)), 2) ==
              vertices(t.edge(edge_index(t, data["pb"][0])), 2)]
    assert read([third, data["pb"][0]]) == classes[2]
    assert len({0, mu, classes[2], classes[4], mu ^ classes[2], mu ^ classes[4],
                classes[2] ^ classes[4], mu ^ classes[2] ^ classes[4]}) == 8
    if recognise:
        copy = R.Triangulation3(t, False, False)
        copy.simplify()
        assert copy.recogniseHandlebody() == 3
    return t, data["annulus"]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recognise", action="store_true")
    t, faces = checked_local_chart(parser.parse_args().recognise)
    print(f"{t.size()} tetrahedra, genus three, {len(faces)} marked tube faces")
