"""Fold material annuli and check three interleaved numerical writes in the native socket stock."""

from argparse import ArgumentParser
from bisect import bisect_left
from collections import defaultdict
from verify_folding_an_embedded_bigon import disk_sides, join_cone_sides
from verify_two_pool_coned_cut_handlebody import R


def fold(t, fs, rr, readouts, ids):
    """Install two solid-torus transitions, then reflect the two standard annular charts.

    The six rim vertices in order are O,x,W,U,G,K. The reflection fixes
    O,W,U,x, merges K with G and pairs the two supplied OW edges.
    """
    O, x, W, U, G, K = ids
    rims = set(rr + readouts)
    geom = {}
    faces = {}
    sides = []
    adj = defaultdict(list)
    cf = {}
    for j, face_id in enumerate(fs):
        f = t.triangle(face_id)
        em = f.embedding(0)
        te = em.simplex()
        opp = em.face()
        vs = [v for v in range(4) if v != opp] + [opp]
        p = te.adjacentGluing(opp)
        nb = te.adjacentTetrahedron(opp)
        sides.append([(te.index(), vs), (nb.index(), [p[v] for v in vs])])
        for z, (ti, zz) in enumerate(sides[-1]):
            cf[ti, zz[3]] = j, z
        faces[j] = tuple(te.vertex(v).index() for v in vs[:3])
        for k in range(3):
            ix = [i for i in range(3) if i != k]
            e = te.edge(vs[ix[0]], vs[ix[1]]).index()
            geom[e] = frozenset(faces[j][h] for h in ix)
            adj[e].append((j, k, 0, ix))
    banks = disk_sides(t, adj, cf, sides)
    seam = next(
        e for e in adj if e not in rims and geom[e] & {O, W} and geom[e] & {U, x}
    )
    (P,) = geom[seam] & {O, W}
    (B,) = geom[seam] & {U, x}
    (Q,) = {O, W} - {P}
    (A,) = {U, x} - {B}
    # Cut the old annulus using its material edge identifications.
    surf = R.Triangulation2()
    for _ in fs:
        surf.newTriangle()

    def join(j, k, i, h, roles):
        a, b = list(roles[j]), list(roles[i])
        a[k] = None
        b[h] = None
        perm = [h if z == k else b.index(a[z]) for z in range(3)]
        surf.triangle(j).join(k, surf.triangle(i), R.Perm3(*perm))

    assert all(len(records) == (1 if e in rims else 2) for e, records in adj.items())
    for e, records in adj.items():
        if len(records) == 2 and e != seam:
            (j, k, _, _), (i, h, _, _) = records
            join(j, k, i, h, faces)
    assert (
        surf.eulerChar() == 1
        and surf.isValid()
        and surf.isConnected()
        and surf.isOrientable()
        and surf.countBoundaryComponents() == 1
    )
    # Closing the temporary seam must give an embedded annulus, including at its vertices.
    whole = R.Triangulation2(surf)
    (j, k, _, _), (i, h, _, _) = adj[seam]
    roles = list(faces[i])
    roles[h] = None
    perm = [h if a == k else roles.index(faces[j][a]) for a in range(3)]
    whole.triangle(j).join(k, whole.triangle(i), R.Perm3(*perm))
    assert whole.isValid() and whole.isConnected() and whole.isOrientable()
    assert whole.countBoundaryComponents() == 2 and whole.eulerChar() == 0
    assert whole.countVertices() == len(set().union(*faces.values()))
    # Cut endpoints identify the same bank arcs at both seam ends, by local vertex equality.
    halves = []
    for j, k, _, _ in adj[seam]:
        se = surf.triangle(j)
        start = se.vertex(faces[j].index(P))
        stop = se.vertex(faces[j].index(B))

        def rim_end(ev, v):
            res = []
            for e in ev:
                if v not in geom[e]:
                    continue
                i, _, _, _ = adj[e][0]
                cv = surf.triangle(i).vertex(faces[i].index(v))
                if cv == (start if v == P else stop):
                    res.append(e)
            assert len(res) == 1, res
            return res[0]

        outer = rim_end(rr, P)
        inner = rim_end(readouts, B)
        (other,) = geom[inner] - {B}
        halves.append((j, k, outer, other))
    # Each pentagonal half of the standard annulus has rim P-Q-Y-A/B and two seam sides.
    # Exact order P,Q,A,Y,B runs along the half perimeter. Use a fan at P.
    standard = []
    sg = {}
    for j, k, outer, Y in halves:
        base = len(faces)
        rows = [(P, Q, A), (P, A, Y), (P, Y, B)]
        for row in rows:
            i = len(faces)
            faces[i] = row
            surf.newTriangle()
        # Need outer-rim and readout edges assigned by material occurrence, not just endpoints.
        for i in range(base, base + 3):
            for h in range(3):
                tip = frozenset(faces[i][z] for z in range(3) if z != h)
                if tip == {P, Q}:
                    e = outer
                else:
                    e = next((d for d in readouts if geom[d] == tip), None)
                if e is not None:
                    a, b, _, _ = adj[e][0]
                    join(i, h, a, b, faces)
        standard.append(list(range(base, base + 3)))
        sg[base + 2, 1] = (j, k)
        # interior fan edges
        join(base, 1, base + 1, 2, faces)
        join(base + 1, 1, base + 2, 2, faces)
    # Opposite meridian Q--A lies inside the standard annulus.
    join(standard[0][0], 0, standard[1][0], 0, faces)
    # two meridional cap disks (between matching copies of the two seam edges).
    caps = []
    for (i, k), (j, h) in sg.items():
        d = len(faces)
        for g in range(2):
            faces[d + g] = (P, B, -1)
            surf.newTriangle()
        join(d, 2, i, k, faces)
        join(d + 1, 2, j, h, faces)
        join(d, 0, d + 1, 0, faces)
        join(d, 1, d + 1, 1, faces)
        caps.append((d, d + 1))
    assert (
        surf.isValid()
        and surf.isClosed()
        and surf.isConnected()
        and surf.eulerChar() == 2
    )
    before = t.size()
    for l in range(len(fs)):
        ti, loc = sides[l][0]
        t.tetrahedron(ti).unjoin(loc[3])
    for bank in banks:
        cells = [t.newTetrahedron() for _ in faces]
        join_cone_sides(surf, cells)
        for i, side in bank.items():
            c, loc = sides[i][side]
            cells[i].join(3, t.tetrahedron(c), R.Perm4(*loc))
        for ca, cb in zip(caps[0], caps[1]):
            cells[ca].join(3, cells[cb], R.Perm4())
        for ca, cb in zip(*standard):
            cells[ca].join(3, cells[cb], R.Perm4())
    assert t.isValid() and t.isClosed() and t.isConnected() and t.isOrientable()
    return t.size() - before


from verify_transverse_receipt_linking import numerical_side
from verify_transverse_socket_edge import (
    corner,
    make_star,
    numerical_flags,
    rail_flags,
    source_spoke,
    write_edge,
)


def edge_flag(edge):
    flag = edge.embedding(0)
    perm = flag.vertices()
    return flag.simplex().index(), perm[0], perm[1]


def current_edge(tri, flag):
    index, a, b = flag
    return tri.tetrahedron(index).edge(a, b)


def restore_clock(tri, bank_marks, old_bases, rail, flags, origin, next_flag):
    """Reconnect the old faces by pairing cone banks at material contact vertices."""
    from verify_coned_socket_history import read_clock

    by_tip = defaultdict(list)
    for root, tag_cell, tag_corner in bank_marks:
        tip = tri.tetrahedron(tag_cell).vertex(tag_corner).index()
        by_tip[tip].append(root)
    removed = set()
    bridges = {}
    for roots in by_tip.values():
        assert len(roots) == 2
        left, right = roots
        correspondence = {left: (right, R.Perm4())}
        queue = [left]
        for left_cell in queue:
            right_cell, perm = correspondence[left_cell]
            lte, rte = tri.tetrahedron(left_cell), tri.tetrahedron(right_cell)
            for f in range(3):
                a = lte.adjacentTetrahedron(f).index()
                b = rte.adjacentTetrahedron(perm[f]).index()
                gl, gr = lte.adjacentGluing(f), rte.adjacentGluing(perm[f])
                updated = gr * perm * gl.inverse()
                assert updated[3] == 3
                if a in correspondence:
                    assert correspondence[a] == (b, updated)
                else:
                    correspondence[a] = (b, updated)
                    queue.append(a)
        left_star = set(correspondence)
        right_star = {pair[0] for pair in correspondence.values()}
        assert len(right_star) == len(left_star) and left_star.isdisjoint(right_star)
        assert removed.isdisjoint(left_star | right_star)
        removed |= left_star | right_star
        for l, (r, perm) in correspondence.items():
            assert (l in old_bases) == (r in old_bases)
            if l in old_bases:
                bridges[l] = (r, perm)
                bridges[r] = (l, perm.inverse())
    repairs = {}
    for first in bridges:
        te = tri.tetrahedron(first)
        start = te.adjacentTetrahedron(3).index()
        if start in removed:
            continue
        gluing = te.adjacentGluing(3).inverse()
        start_face = te.adjacentGluing(3)[3]
        cursor = first
        seen = set()
        while cursor in bridges:
            assert cursor not in seen
            seen.add(cursor)
            mate, perm = bridges[cursor]
            target = tri.tetrahedron(mate)
            gluing = target.adjacentGluing(3) * perm * gluing
            cursor = target.adjacentTetrahedron(3).index()
        assert cursor not in removed
        end_face = gluing[start_face]
        if (start, start_face) < (cursor, end_face):
            repairs[start, start_face, cursor, end_face] = gluing
    out = R.Triangulation3(tri)
    for (a, fa, b, fb), perm in repairs.items():
        assert a not in removed and b not in removed
        ta, tb = out.tetrahedron(a), out.tetrahedron(b)
        assert ta.adjacentTetrahedron(fa).index() in removed
        assert tb.adjacentTetrahedron(fb).index() in removed
        ta.unjoin(fa)
        tb.unjoin(fb)
        ta.join(fa, tb, perm)
    for idx in sorted(removed, reverse=True):
        out.removeTetrahedronAt(idx)
    removed_order = sorted(removed)

    def surviving(cell):
        assert cell not in removed
        return cell - bisect_left(removed_order, cell)

    forward = {flag: (surviving(flag[0]), flag[1]) for flag in flags}
    reverse = {after: before for before, after in forward.items()}
    order = read_clock(
        out,
        (surviving(rail[0]), rail[1]),
        set(reverse),
        forward[origin],
        forward[next_flag],
    )
    return [reverse[flag] for flag in order]


def certify(recognise):
    m = 6
    targets = list(range(0, 2 * m, 2))
    tri, guards, receivers, resets, _, _, rail = make_star(m, targets)
    gates = list(guards)
    gates[::2] = receivers
    initial = numerical_flags(tri, guards, rail)
    tips = {i: initial[i] for i in range(2 * m)}
    occurrences = defaultdict(list)
    for flag in rail_flags(tri, rail):
        occurrences[corner(tri, flag)].append(flag)
    x = tri.tetrahedron(guards[1][1]).vertex(1).index()
    spokes = {}
    for slot in range(1, 2 * m, 2):
        spokes[slot], tips[slot] = source_spoke(tri, guards[slot], occurrences)
    clock_sides = {}
    for slot, flag in tips.items():
        _, edge = numerical_side(tri, rail, flag, x, corner(tri, flag))
        clock_sides[slot] = edge_flag(tri.edge(edge))
    bank_marks = []
    old_bases = set()
    used = set()
    contacts = []
    cases = [
        (7, 0, (660, 669, 684, 4126, 4688, 18060), 374),
        (1, 8, (677, 682, 1242, 4109, 4123, 4125, 5277, 18177), 3269),
        (9, 4, (2890, 2892, 2957, 4111, 4131, 4133, 5278, 5840, 7511, 18301), 1827),
    ]
    for source, target, faces, target_side in cases:
        pillow, ends = write_edge(
            tri, gates[source], gates[target], resets[targets.index(target)]
        )
        source_tet = tri.tetrahedron(guards[source][1])
        pole, clock, wing, shoulder = [source_tet.vertex(j).index() for j in range(4)]
        target_tip = corner(tri, tips[target])
        source_foot = corner(tri, tips[source])
        ids = (pole, clock, wing, shoulder, target_tip, source_foot)
        assert len(set(ids)) == 6
        rims = []
        for cell in (pillow, pillow + 1):
            tet = tri.tetrahedron(cell)
            local = [
                next(j for j in range(4) if tet.vertex(j).index() == v)
                for v in (pole, wing)
            ]
            rims.append(tet.edge(*local).index())
        readout = [
            current_edge(tri, spokes[source]).index(),
            tri.tetrahedron(pillow).edge(*ends).index(),
            current_edge(tri, clock_sides[target]).index(),
            current_edge(tri, clock_sides[source]).index(),
        ]
        # The working face and the clock can use different xG edges.
        # Either closes the material path K-U-G to x with the same two numbered tips.
        side = tri.edge(target_side)
        assert {side.vertex(h).index() for h in (0, 1)} == {clock, target_tip}
        readout[2] = target_side
        used.update((source, target))
        live = [i for i in range(2 * m) if i not in used]
        live_faces = {tri.tetrahedron(gates[i][0]).triangle(3).index() for i in live}
        assert live_faces.isdisjoint(faces)
        added = fold(tri, faces, rims, readout, ids)
        assert added == 2 * len(faces) + 20
        first = tri.size() - added
        merged = corner(tri, tips[source])
        for root in (first, first + added // 2):
            tag = next(
                (i, j)
                for i in range(root, root + added // 2)
                for j in range(3)
                if tri.tetrahedron(i).vertex(j).index() == merged
            )
            bank_marks.append((root, *tag))
            old_bases.update(range(root, root + len(faces)))
        ordered = restore_clock(
            tri, bank_marks, old_bases, rail, tips.values(), tips[0], tips[1]
        )
        assert ordered == [tips[i] for i in range(2 * m)]
        contacts.append((source, target))
        decoded = {
            (a, b)
            for a in range(1, 2 * m, 2)
            for b in range(0, 2 * m, 2)
            if corner(tri, ordered[a]) == corner(tri, ordered[b])
        }
        assert decoded == set(contacts)
        assert all(corner(tri, tips[a]) == corner(tri, tips[b]) for a, b in contacts)
        assert len({corner(tri, tips[a]) for a, _ in contacts}) == len(contacts)
        for j in (0, 1):
            assert (
                len({tri.tetrahedron(gates[i][0]).edge(j, 2).index() for i in live})
                == 1
            )
        if recognise:
            clone = R.Triangulation3(tri)
            clone.simplify()
            assert clone.isSphere()
        print(
            f"{source} to {target}: {len(faces)} faces, {added} added tetrahedra, "
            f"{len(live)} live gates, {len(contacts)} material equalities, "
            f"{tri.size()} tetrahedra, original numbered clock recovered"
            + (", recognised sphere" if recognise else "")
        )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--recognise", action="store_true")
    certify(parser.parse_args().recognise)
