"""Track two distinct tunnel meridians, their ordered face marks and the original spot loops."""
from argparse import ArgumentParser

from verify_comparison_drill_with_an_ordered_y_port import (
    R, attach, build, capture, check_even_register, current_cells, cyclic_match,
    name_new_cells, plug_port, read_face, reduced_chain, restore_black, restore_edges,
    restore_slots, save_edge, save_face, save_slots, vertex, vertices,
)

ORDER = (1, 5, 3, 6, 2, 4)
GALLERIES = {
    1: ("-", ((75, 0), (98, 1), (86, 0), (19, 0), (41, 2), (0, 0), (38, 0),
              (39, 2), ("star1:124", 0))),
    3: ("+", (("cmp3:625", 2), ("cmp3:631", 3), (49, 1), (29, 2), (67, 1), (17, 0),
              (64, 2), (116, 2), (117, 3), (66, 1), (65, 1), (26, 0), ("star3:621", 2))),
}


def make_current_port(t, banks, pole, donor):
    """Choose a coned boundary triangle incident to this saved physical Y face."""
    options = []
    for em in read_face(t, banks).embeddings():
        cell = em.simplex()
        for j in range(4):
            if cell.vertex(j).index() == pole and cell.triangle(j).isBoundary():
                options.append(cell.index())
    assert options and t.pachner(t.tetrahedron(min(options)))
    name_new_cells(t, f"star{donor}")
    new = [tet for tet in t.tetrahedra() if tet.description().startswith(f"star{donor}:")]
    shell, = (tet for tet in new if any(tet.triangle(j).isBoundary() for j in range(4)))
    assert t.shellBoundary(shell)


def check(recognise=False):
    t, _, records = build(ORDER, compression_data=True)
    for cell in t.tetrahedra():
        cell.setDescription(str(cell.index()))
    slots = {i: save_slots(t, rec) for i, rec in records.items()}
    even = capture(t, records)
    y, spots, tunnels = {}, {}, {}
    for i, (_, roles, tags) in records.items():
        cell, k = tags["Y"]
        y[i] = save_face(t.tetrahedron(cell).triangle(k))
        tips = {vertex(t, roles[name]) for name in ("C", "P")}
        spots[i] = [save_edge(e) for e in t.edges() if vertices(e, 2) == tips]
        assert len(spots[i]) == 2

    for donor in (1, 3, 5):
        if donor in GALLERIES:
            restored = restore_slots(t, slots[donor])
            make_current_port(t, y[donor], vertex(t, restored[1]["P"]), donor)
        left, cap, pb = attach(t, slots, donor)
        if donor in GALLERIES:
            shore, path = GALLERIES[donor]
            t, pb, spots, annulus, rims, mark, spokes = plug_port(
                t, cap, vertex(t, left[1]["P"]), slots, spots, pb, path, stage=donor, shore=shore)
            tunnels[donor] = annulus, rims, mark, spokes
        restore_black(t, pb, spots, donor)

    assert t.size() == 1190 and t.isValid() and t.isOrientable()
    assert t.countBoundaryComponents() == 1 and t.boundaryComponent(0).eulerChar() == -8
    assert t.homology().rank() == 5 and t.homology().countInvariantFactors() == 0
    cells = current_cells(t)
    pf = check_even_register(t, even, ORDER)
    boundary_basis = {}
    for face in t.triangles():
        chain = 0
        for j in range(3):
            chain ^= 1 << face.edge(j).index()
        rem = reduced_chain(chain, boundary_basis)
        if rem:
            boundary_basis[rem.bit_length() - 1] = rem

    def read(saved):
        chain = 0
        for refs in saved:
            e, = restore_edges(refs, cells)
            chain ^= 1 << e
        return reduced_chain(chain, boundary_basis)

    classes = {s: read(refs) for s, refs in spots.items()}
    meridians = []
    tags = {read_face(t, y[i]).index(): i for i in (2, 4, 6)}
    annulus_vertices = {}
    for donor, (annulus, rims, mark, spokes) in tunnels.items():
        face = read_face(t, mark)
        tags[face.index()] = donor
        assert pf in {face.edge(j).index() for j in range(3)}
        tip, = vertices(face, 3) - vertices(t.edge(pf), 2)
        ends = set().union(*(vertices(cells[n].triangle(k), 3) for n, k in annulus))
        annulus_vertices[donor] = ends
        for refs in spokes:
            edge, = restore_edges(refs, cells)
            endpoints = vertices(t.edge(edge), 2)
            assert tip in endpoints and endpoints & ends
        mu = read(rims[0])
        assert mu and mu == read(rims[1]) == classes[donor] ^ classes[donor + 1]
        meridians.append(mu)
    assert annulus_vertices[1].isdisjoint(annulus_vertices[3])
    assert classes[5] == classes[6]
    independent = {}
    for cls in meridians + [classes[i] for i in (2, 4, 6)]:
        rem = reduced_chain(cls, independent)
        assert rem
        independent[rem.bit_length() - 1] = rem

    trace = []
    for em in t.edge(pf).embeddings():
        index = em.simplex().triangle(em.vertices()[3]).index()
        if index in tags:
            trace.append(tags[index])
    expected = [s for s in ORDER if s != 5]
    assert cyclic_match(trace, expected) or cyclic_match(trace[::-1], expected)
    if recognise:
        clone = R.Triangulation3(t, False, False)
        clone.simplify()
        assert clone.recogniseHandlebody() == 5
    return t.size(), trace


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    size, trace = check(args.recognise)
    print(f"{size} tetrahedra, two independent tunnel meridians, PF trace {trace}")
