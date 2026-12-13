"""Run the full material compression at k independent white vertices."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import permutations

from verify_boundary_wall_fusion_with_future_guard import split_along_link_bigon
from verify_two_pool_complete_native_filling import cycle_marks
from verify_two_pool_coned_cut_handlebody import attach_primitive_handle, build, merge_front
from verify_two_pool_native_guards import edge, face, prepare


def material_hubs(t, signatures):
    result = {}
    for z, (f, e) in signatures.items():
        em = t.triangle(f).embedding(0)
        ee = t.edge(e).embedding(0)
        result[z] = ((em.simplex().index(), em.face()),
                     (ee.simplex().index(), ee.vertices()[0], ee.vertices()[1]))
    return result


def actual_pockets(t, signatures, colours):
    refs = material_hubs(t, signatures)
    pockets = {}
    wraps = {}
    for c in sorted(set(colours)):
        indices = [-c] + [i for i, colour in enumerate(colours, 1) if colour == c]
        local = {j: (face(t, refs[z][0]).index(), edge(t, refs[z][1]).index())
                 for j, z in enumerate(indices)}
        cells, wraps[c] = prepare(t, local)
        pockets.update({indices[i]: value for i, value in cells.items()})
    return pockets, wraps


def fill_multiple(order, colours, visits=None, *, check_ball=True):
    g = len(colours)
    t, signatures, records = build(order, colours=colours, compression_data=True)
    pockets, wraps = actual_pockets(t, signatures, colours)
    axis = wraps[0][0].fp
    marks = {f"Y{i}": rec[2]["Y"] for i, rec in records.items()}
    marks.update({f"R{c}": (pair[1].tet,0) for c, pair in wraps.items()})
    marks.update({f"V{i}": (p.right.tet,0) for i, p in pockets.items()})
    visits = list(range(1,g+1)) if visits is None else visits
    for i in visits:
        a, b = pockets[i].left, pockets[i].right
        attach_primitive_handle(t, records[i])
        assert edge(t, a.fp) != edge(t, b.fp)
        assert merge_front(t, a.wf, b.wf) == 4
        assert edge(t, a.pw) == edge(t, b.pw) and edge(t, a.wf) == edge(t, b.wf)
        old = face(t, a.pfw)
        white = t.tetrahedron(a.tet).vertex(0).index()
        sides = []
        for em in old.embeddings():
            te = em.simplex()
            w, = (j for j in range(4) if j != em.face() and te.vertex(j).index() == white)
            sides.append((te.index(), em.face(), w))
        faces = [face(t, f.pfw).embedding(0) for f in (a,b)]
        bridge = split_along_link_bigon(t, white, faces, require_valid=False)
        assert bridge.degree() == 2 and t.move20(bridge)
        assert edge(t, a.fp) == edge(t, b.fp)
        for ti, f, w in sides:
            side = "O" if t.tetrahedron(ti).vertex(w).isBoundary() else "I"
            marks[side + str(i)] = ti, f
        assert "O"+str(i) in marks and "I"+str(i) in marks
        assert t.isValid() and t.isOrientable()
    assert t.size() == 37*g + 4*len(set(colours))
    if check_ball:
        assert t.isBall()
    return t, cycle_marks(t, axis, marks)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("colours", nargs="+", type=int)
    parser.add_argument("--order", nargs="+", type=int)
    parser.add_argument("--census", action="store_true")
    args = parser.parse_args()
    g = len(args.colours)
    if args.census:
        inventory = Counter()
        for order in permutations(range(1,g+1)):
            t, _ = fill_multiple(order,args.colours)
            inventory[t.isoSig()] += 1
        print("Ball isomorphism classes", len(inventory), "multiplicities", dict(Counter(inventory.values())))
    else:
        order = args.order or list(range(1,g+1))
        t, marks = fill_multiple(order, args.colours)
        print("Ball", t.size(), "tetrahedra, PF", " ".join(marks))


if __name__ == "__main__":
    main()
