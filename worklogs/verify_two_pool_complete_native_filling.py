"""Attach every primitive handle to the same boundary, then read its material PF link."""

from argparse import ArgumentParser
from collections import defaultdict, deque
from hashlib import sha256
from itertools import permutations

from verify_boundary_wall_fusion_with_future_guard import split_along_link_bigon
from verify_two_pool_coned_cut_handlebody import (
    attach_primitive_handle, build, merge_front,
)
from verify_two_pool_native_guards import edge, face, prepare


def cycle_marks(t, axis_ref, witnesses):
    labelled = defaultdict(list)
    for name, ref in witnesses.items():
        labelled[face(t, ref).index()].append(name)
    result = []
    for em in edge(t, axis_ref).embeddings():
        fid = em.tetrahedron().triangle(em.vertices()[3]).index()
        result.extend(labelled.pop(fid, []))
    assert not labelled, labelled
    return result


def rooted_protocol_code(t, root, roles, facet_marks, receipts):
    """BFS with one ordered tetrahedron flagged and finite local protocol marks."""
    cells = {root: 0}
    charts = {root: (0, 1, 2, 3)}
    queue = deque([root])
    signature = sha256()
    while queue:
        i = queue.popleft()
        chart = charts[i]
        tet = t.tetrahedron(i)
        role = roles[i]
        # The local construction's numbered corners themselves are
        # retained as a four-colour palette, even when names coincide.
        decorations = [(k, role, facet_marks.get(tet.triangle(k).index())) for k in chart]
        decoration_edges = tuple(tet.edge(a, b).index() in receipts
                                 for j, a in enumerate(chart) for b in chart[j + 1:])
        adj = []
        for f in chart:
            other = tet.adjacentTetrahedron(f)
            if other is None:
                adj.append(None)
                continue
            h = other.index()
            transition = tuple(tet.adjacentGluing(f)[k] for k in chart)
            if h not in cells:
                cells[h] = len(cells)
                charts[h] = transition
                queue.append(h)
            adj.append((cells[h], tuple(charts[h].index(k) for k in transition)))
        signature.update(repr((decorations, decoration_edges, adj)).encode())
    return signature.hexdigest()


def fill(order, *, check_ball=True, inspect=False, protocol=False):
    genus = len(order)
    t, signatures, records, roles = build(order, compression_data=True, material_roles=True)
    pockets, wrap = prepare(t, signatures)
    for j in range(t.size() - len(roles)):
        roles.append(("guard", "flanks" if j < 2 * (genus + 1) else "pocket", j % 2))
    marked = {f"Y{j}": records[j][2]["Y"] for j in pockets}
    for j in pockets:
        # Internal facet between the two tetrahedra at the same V.
        marked[f"V{j}"] = pockets[j].right.tet, 0
    marked["V0"] = pockets[1].left.tet, 0
    rim_lengths = []
    before = t.size()
    for j in range(1, genus + 1):
        left, right = pockets[j].left, pockets[j].right
        attach_primitive_handle(t, records[j])
        assert edge(t, left.fp) != edge(t, right.fp)
        rim_lengths.append(merge_front(t, left.wf, right.wf))
        assert edge(t, left.pw) == edge(t, right.pw)
        assert edge(t, left.wf) == edge(t, right.wf)
        old = face(t, left.pfw)
        both = []
        for emb in old.embeddings():
            tet, perm = emb.simplex(), emb.vertices()
            corners = [perm[i] for i in range(3)]
            w, = [v for v in corners if tet.vertex(v) == t.tetrahedron(left.tet).vertex(0)]
            both.append((tet.index(), emb.face(), w))
        white = t.tetrahedron(left.tet).vertex(0).index()
        faces = [face(t, flank.pfw).embedding(0) for flank in (left, right)]
        bridge = split_along_link_bigon(t, white, faces, require_valid=False)
        assert bridge.degree() == 2 and t.move20(bridge)
        assert edge(t, left.fp) == edge(t, right.fp)
        for i, f, w in both:
            side = "O" if t.tetrahedron(i).vertex(w).isBoundary() else "I"
            marked[f"{side}{j}"] = i, f
        assert f"I{j}" in marked and f"O{j}" in marked
        assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
        assert t.boundaryComponent(0).eulerChar() == 2 - 2 * (genus - j)
        homology = t.homology()
        assert homology.rank() == genus - j and homology.countInvariantFactors() == 0
        roles.extend(("primitive", k) for k in range(11))
        roles.extend(("layer", k) for k in range(rim_lengths[-1] - 2))
    assert rim_lengths == [4] * genus
    assert t.size() == before + 13 * genus
    pf_order = cycle_marks(t, wrap[0].fp, marked)
    if inspect:
        for j, pocket in pockets.items():
            ii, ff = marked[f"I{j}"]
            fpw = t.tetrahedron(ii).triangle(ff)
            front = t.tetrahedron(wrap[0].tet).vertex(1)
            pole = t.tetrahedron(wrap[0].tet).vertex(2)
            inner, = [fpw.vertex(k).index() for k in range(3) if fpw.vertex(k) not in (front, pole)]
            receipt = edge(t, pocket.receipt)
            incidence = []
            for em in receipt.embeddings():
                te, perm = em.tetrahedron(), em.vertices()
                incidence.append([te.vertex(perm[k]).index() for k in (2, 3)])
            print(j, "inner", inner, "pole", pole.index(), "receipt", incidence)
    if check_ball:
        assert t.isBall()
    assert len(roles) == t.size() == 37 * genus + 4
    if protocol:
        facet_marks = {face(t, ref).index(): label[0] for label, ref in marked.items()}
        receipts = {edge(t, p.receipt).index() for p in pockets.values()}
        palette = rooted_protocol_code(t, pockets[1].left.tet, roles, facet_marks, receipts)
        return t, pf_order, palette
    return t, pf_order


def circular_equivalent(values, expected):
    if len(values) != len(expected):
        return False
    shift = values.index(expected[0])
    return values[shift:] + values[:shift] == expected


def census(max_genus):
    for g in range(1, max_genus + 1):
        balls, doubles, protocols = {}, set(), set()
        count = 0
        for perm in permutations(range(1, g + 1)):
            t, marks, palette = fill(perm, check_ball=False, protocol=True)
            expected = ["V0"]
            for j in range(1, g + 1):
                expected.extend((f"O{j}", f"V{j}"))
            for j in reversed(perm):
                expected.extend((f"I{j}", f"Y{j}"))
            assert circular_equivalent(marks, expected) or circular_equivalent(marks[::-1], expected)
            key = t.isoSig()
            if key not in balls:
                assert t.isBall()
                double = t.doubleOverBoundary()
                assert double.size() == 2 * t.size() and double.isSphere()
                balls[key] = double.isoSig()
            doubles.add(balls[key])
            protocols.add(palette)
            count += 1
        print(g, count, 37 * g + 4, len(balls), len(doubles), len(protocols), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int, default=[2, 4, 1, 3])
    parser.add_argument("--census", type=int, metavar="MAX_GENUS")
    args = parser.parse_args()
    if args.census is not None:
        census(args.census)
        return
    if sorted(args.order) != list(range(1, len(args.order) + 1)):
        parser.error("order must be a permutation of 1 through its length")
    t, marks = fill(args.order)
    print(f"Ball with {t.size()} tetrahedra for order {args.order}")
    print("PF", " ".join(marks))


if __name__ == "__main__":
    main()
