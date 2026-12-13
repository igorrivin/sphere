"""Read an actual comparison-tunnel meridian at an ordered Y position."""
from argparse import ArgumentParser

from two_pool_even_register import capture, check as check_even_register, cyclic_match
from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_edge, save_slots,
    vertex, vertices,
)
from verify_private_comparison_co_core_drill import annulus_rims, name_new_cells, truncate_vertex
from verify_relative_two_site_prisms import attach_comparison, reduced_chain
from verify_two_pool_coned_cut_handlebody import build, R

# Each entry specifies the tetrahedron on the far side of the next 2–3 move
# and its face crossed by the gallery. Integers name original chambers.
GALLERIES = {
    (2, 4, 1, 3): [(30, 0), (69, 2), (58, 1), (13, 0), (29, 2), (0, 0),
                    (46, 2), (20, 0), (21, 2), (42, 0), (41, 1), (14, 0), ("star:82", 2)],
    (1, 5, 3, 6, 2, 4): [(74, 0), (99, 1), (87, 0), (86, 3), (19, 0), (41, 2),
                          (0, 0), (38, 0), (39, 2), ("star:124", 0)],
    (3, 5, 1, 4, 6, 2): [(74, 0), (119, 1), (87, 0), (86, 3), (19, 0), (41, 2),
                          (0, 0), (38, 0), (39, 2), (27, 0), (26, 1), (63, 0), (64, 2),
                          (33, 0), (32, 1), (69, 0), (70, 2), ("star:124", 0)],
}


def save_face(face):
    return [(em.simplex().description(), em.face()) for em in face.embeddings()]


def read_face(t, saved):
    cells = current_cells(t)
    i, = {cells[name].triangle(k).index() for name, k in saved if name in cells}
    return t.triangle(i)


def make_port(t, record):
    """Stellar-subdivide the boundary triangle F,u,n in the indicated Y sector."""
    i, face = record[2]["Y"]
    p = vertex(t, record[1]["P"])
    old = t.tetrahedron(i)
    pole, = (j for j in range(4) if old.vertex(j).index() == p)
    assert old.triangle(pole).isBoundary() and pole != face
    assert t.pachner(old)
    name_new_cells(t, "star")
    new = [tet for tet in t.tetrahedra() if tet.description().startswith("star:")]
    shell, = (tet for tet in new if any(tet.triangle(k).isBoundary() for k in range(4)))
    assert t.shellBoundary(shell)


def attach(t, slots, i):
    left, right = (restore_slots(t, slots[j]) for j in (i, i + 1))
    b, p = (vertex(t, left[1][name]) for name in ("B", "P"))
    cell = t.tetrahedron(left[0][2][0])
    corners = {cell.vertex(k).index(): k for k in range(4)}
    saved = save_edge(cell.edge(corners[b], corners[p]))
    cap = attach_comparison(t, left, right)
    name_new_cells(t, f"cmp{i}")
    return left, cap, saved


def restore_black(t, pole_edge, spots, i):
    cells = current_cells(t)
    daughters = restore_edges(pole_edge, cells)
    assert len(daughters) == 2
    witnesses = [save_edge(t.edge(k)) for k in daughters]
    ends = [vertices(t.edge(next(iter(restore_edges(spots[j][0], cells)))), 2)
            for j in (i, i + 1)]
    pole, = ends[0] & ends[1]
    centre, = ends[0] - {pole}
    for saved in boundary_bridge(t, pole, centre, daughters):
        edge, = restore_edges(saved, current_cells(t))
        assert t.collapseEdge(t.edge(edge))
    cells = current_cells(t)
    unified = [restore_edges(w, cells) for w in witnesses]
    assert len(unified[0]) == 1 and unified[0] == unified[1]


def plug_port(t, cap, pole, slots, spots, pole_edge, gallery, *, stage=None, shore="-"):
    donor = 1 if stage is None else stage
    suffix = "" if stage is None else str(stage)
    ends = {}
    for (_, sign), (i, _, labels) in cap.items():
        for (role, _), k in labels.items():
            ends[role, sign] = t.tetrahedron(i).vertex(k).index()
    new = [tet for tet in t.tetrahedra() if tet.description().startswith(f"star{suffix}:")]
    q, = set.intersection(*(vertices(tet, 4) for tet in new)) - {pole}
    front = {ends["F", sign] for sign in ("+", "-")}
    marker, = [face for face in t.triangles()
               if {pole, q} <= vertices(face, 3) and vertices(face, 3) & front]
    f, = vertices(marker, 3) & front

    def vertex_records(v):
        return [(tet.description(), j) for tet in t.tetrahedra() for j in range(4)
                if tet.vertex(j).index() == v]

    def from_records(saved):
        cells = current_cells(t)
        v, = {cells[n].vertex(j).index() for n, j in saved if n in cells}
        return v

    tip_records = [vertex_records(v) for v in (ends["I", shore], q, pole, f)]
    marker = save_face(marker)
    for j, (name, opposite) in enumerate(gallery):
        cell = current_cells(t)[str(name)]
        face = cell.triangle(opposite)
        tips = {em.simplex().vertex(em.face()).index() for em in face.embeddings()}
        assert from_records(tip_records[0]) in tips
        assert t.pachner(face)
        name_new_cells(t, f"gallery{j}" if stage is None else f"gallery{stage}_{j}")
        cells = current_cells(t)
        spots = {i: [save_edge(t.edge(next(iter(restore_edges(e, cells))))) for e in pair]
                 for i, pair in spots.items()}
        marker = save_face(read_face(t, marker))
        for i in range(donor + 2, len(spots) + 1):
            slots[i] = save_slots(t, restore_slots(t, slots[i]))

    start, q, _, _ = (from_records(v) for v in tip_records)
    edge, = [e for e in t.edges() if not e.isBoundary() and vertices(e, 2) == {start, q}]
    t.pinchEdge(edge)
    name_new_cells(t, f"pinch{suffix}")
    bad, = [v for v in t.vertices() if not v.isValid()]
    link = bad.buildLink()
    assert link.isOrientable() and link.eulerChar() == 0 and link.countBoundaryComponents() == 2
    em = read_face(t, marker).embedding(0)
    cell, face = em.simplex(), em.face()
    old_index = cell.index()
    local = {cell.vertex(k).index(): k for k in range(4) if k != face}
    pp, ff, qq = local[from_records(tip_records[2])], local[from_records(tip_records[3])], local[bad.index()]
    outer = {}
    t, translation, annulus = truncate_vertex(t, bad.index(), donor, outer)

    def translate(saved):
        return [e for name, a, b in saved for e in translation[name, min(a, b), max(a, b)]]

    pole_edge = translate(pole_edge)
    spots = {i: [translate(e) for e in pair] for i, pair in spots.items()}
    # Truncating PFq gives a quadrilateral. Its face-centre fan supplies PFg
    # and a true spoke from g to each of the qP and qF cut points.
    key = frozenset((("v", pp), ("v", ff), ("f", face)))
    cell, opposite, _ = outer[old_index, face, key]
    registered = save_face(cell.triangle(opposite))
    spokes = []
    for target in (pp, ff):
        a, b = ("c", qq, target), ("f", face)
        for (idx, side, triangle), (cell, _, corners) in outer.items():
            if (idx, side) == (old_index, face) and {a, b} <= triangle:
                spokes.append(save_edge(cell.edge(corners.index(a), corners.index(b))))
                break
    assert len(spokes) == 2
    return t, pole_edge, spots, annulus, annulus_rims(t, annulus), registered, spokes


def check(order, recognise=False):
    t, _, records = build(order, compression_data=True)
    for cell in t.tetrahedra():
        cell.setDescription(str(cell.index()))
    even = capture(t, records)
    slots = {i: save_slots(t, rec) for i, rec in records.items()}
    old_y = {i: save_face(t.tetrahedron(rec[2]["Y"][0]).triangle(rec[2]["Y"][1]))
             for i, rec in records.items() if i % 2 == 0}
    spots = {}
    for i, (_, roles, _) in records.items():
        ends = {vertex(t, roles[k]) for k in ("P", "C")}
        spots[i] = [save_edge(e) for e in t.edges() if vertices(e, 2) == ends]
    make_port(t, records[1])
    left, cap, pole_edge = attach(t, slots, 1)
    t, pb, spots, annulus, rims, marked, spokes = plug_port(
        t, cap, vertex(t, left[1]["P"]), slots, spots, pole_edge, GALLERIES[order])
    restore_black(t, pb, spots, 1)
    for i in range(3, len(order), 2):
        _, _, pb = attach(t, slots, i)
        restore_black(t, pb, spots, i)

    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    rank = len(order) // 2 + 1
    assert t.boundaryComponent(0).eulerChar() == 2 - 2 * rank
    assert t.homology().rank() == rank and t.homology().countInvariantFactors() == 0
    cells = current_cells(t)
    pf = check_even_register(t, even, order)
    mark = read_face(t, marked)
    assert pf in {mark.edge(j).index() for j in range(3)}
    tip, = vertices(mark, 3) - vertices(t.edge(pf), 2)
    annulus_vertices = set().union(*(vertices(cells[n].triangle(k), 3) for n, k in annulus))
    for saved in spokes:
        e, = restore_edges(saved, cells)
        ends = vertices(t.edge(e), 2)
        assert tip in ends and bool(ends & annulus_vertices)
    tagged = {read_face(t, rec).index(): i for i, rec in old_y.items()}
    tagged[mark.index()] = 1
    actual = []
    for em in t.edge(pf).embeddings():
        f = em.simplex().triangle(em.vertices()[3]).index()
        if f in tagged:
            actual.append(tagged[f])
    expected = [i for i in order if i == 1 or i % 2 == 0]
    assert cyclic_match(actual, expected) or cyclic_match(actual[::-1], expected)

    basis = {}
    for face in t.triangles():
        chain = 0
        for j in range(3):
            chain ^= 1 << face.edge(j).index()
        remainder = reduced_chain(chain, basis)
        if remainder:
            basis[remainder.bit_length() - 1] = remainder

    def read(saved_edges):
        chain = 0
        for saved in saved_edges:
            edge, = restore_edges(saved, cells)
            chain ^= 1 << edge
        return reduced_chain(chain, basis)

    classes = {i: read(edges) for i, edges in spots.items()}
    meridian = read(rims[0])
    assert meridian and meridian == read(rims[1]) == classes[1] ^ classes[2]
    assert all(classes[i] == classes[i + 1] for i in range(3, len(order), 2))
    independent = {}
    for vector in [meridian] + [classes[i] for i in range(2, len(order) + 1, 2)]:
        remainder = reduced_chain(vector, independent)
        assert remainder
        independent[remainder.bit_length() - 1] = remainder
    size = t.size()
    if recognise:
        clone = R.Triangulation3(t, False, False)
        clone.simplify()
        assert clone.recogniseHandlebody() == rank
    return size, rank, actual


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    for o in GALLERIES:
        n, g, trace = check(o, args.recognise)
        print(f"{o}: {n} tetrahedra, genus {g}, PF trace {trace}", flush=True)
