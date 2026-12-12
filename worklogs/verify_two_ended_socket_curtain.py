"""A four-panel socket names both strip ends and extends all ranks through one shared triangle."""

from collections import defaultdict
from itertools import combinations, pairwise

from verify_renewable_outer_pole_disk import mate
from verify_staggered_two_lane_book import NamedBall, R, join


def face(ball, symbols, exposed=False):
    rows = [
        (i, j, ball.cells[i])
        for i, j, key in ball.facets(exposed)
        if key == set(symbols)
    ]
    assert rows
    return rows[0]


def make(length):
    line = ["s", *range(length), "z", "x"]
    strip = NamedBall(
        [(outer, "C", u, v) for outer in ("A", "V") for u, v in pairwise(line)]
    )
    receiver = NamedBall([("A", "C", "x", "T"), ("A", "C", "T", "s")])
    receiver.layer(("A", "x", "T", "z"), [("A", "x", "T")])
    receiver.layer(("x", "T", "z", "V"), [("x", "T", "z")])
    assert strip.tri.isBall() and receiver.tri.isBall()
    tri = R.Triangulation3(strip.tri)
    offset = tri.size()
    tri.insertTriangulation(receiver.tri)
    for names in ["ACx", "ACs", "Axz", "Vxz"]:
        i, j, labels = face(strip, names, True)
        k, l, others = face(receiver, names, True)
        join((tri.tetrahedron(i), labels, j), (tri.tetrahedron(k + offset), others, l))
    assert tri.isValid() and tri.isBall()
    # The two first receiver cells name the two physical strip terminals.
    for which, label in [("ACx", "x"), ("ACs", "s")]:
        i, j, names = face(strip, which, True)
        tt = tri.tetrahedron(i)
        adj = tt.adjacentTetrahedron(j)
        assert adj.index() in (offset, offset + 1)
        token = receiver.cells[adj.index() - offset].index(label)
        assert (
            tt.vertex(names.index(label)) == adj.vertex(token)
            and adj.vertex(token).isBoundary()
        )
    return tri, strip, receiver, offset


def check(length):
    tri, strip, receiver, offset = make(length)
    signed = []
    for r in range(length):
        cut = R.Triangulation3(tri)
        faces = [face(strip, (outer, "C", r)) for outer in ("A", "V")]
        i, j, roles = face(receiver, "ACT")
        faces.append((i + offset, j, roles))
        edges = defaultdict(int)
        for i, j, names in faces:
            tet = cut.tetrahedron(i)
            assert tet.adjacentTetrahedron(j) is not None
            for k, l in combinations([c for c in range(4) if c != j], 2):
                edge = tet.edge(k, l)
                edges[edge.index()] += 1
        assert sorted(edges.values()) == [1] * 5 + [2] * 2
        assert all(
            cut.edge(e).isBoundary() == (degree == 1) for e, degree in edges.items()
        )
        for i, j, _ in faces:
            cut.tetrahedron(i).unjoin(j)
        parts = cut.triangulateComponents()
        assert (
            cut.isValid() and len(parts) == 2 and all(piece.isBall() for piece in parts)
        )
        x_side = cut.tetrahedron(offset).component().index()
        s_side = cut.tetrahedron(offset + 1).component().index()
        assert x_side != s_side
        for k in (2, 3):
            assert cut.tetrahedron(offset + k).component().index() == x_side
        # Every old rail cell survives, on its numerical side. Both copies
        # of AC have again become genuine boundary carriers after the cut.
        carriers = set()
        for index, cell in enumerate(strip.cells):
            left = cell[2]
            comp = cut.tetrahedron(index).component().index()
            if left == "s" or (isinstance(left, int) and left < r):
                assert comp == s_side
            else:
                assert comp == x_side
            if cell[0] == "A":
                edge = cut.tetrahedron(index).edge(0, 1)
                assert edge.isBoundary()
                carriers.add(edge.index())
        assert len(carriers) == 2
        signed.append((s_side, x_side))
    return len(signed)


def make_banks(length, suffix):
    tri, strip, receiver, offset = make(length)
    line = ["s", *range(suffix), "u"]
    foreign = NamedBall(
        [(outer, "C", a, b) for outer in ("A", "V") for a, b in pairwise(line)]
    )
    tip = foreign.layer(("A", "C", "T", "s"), [("A", "C", "s")])
    start = tri.size()
    tri.insertTriangulation(foreign.tri)
    for key in ("ATs", "TCs", "VCs"):
        donor, base = (strip, 0) if key == "VCs" else (receiver, offset)
        i, j, names = face(donor, key, True)
        k, t, others = face(foreign, key, True)
        join(
            (tri.tetrahedron(base + i), names, j),
            (tri.tetrahedron(start + k), others, t),
        )
    assert tri.isValid() and tri.isBall()
    cap_names = ("A", "C", "T", "u")
    new = tri.newTetrahedron()
    for key in ["ACT", "ACu"]:
        i, j, names = face(foreign, key, True)
        k = next(k for k, c in enumerate(cap_names) if c not in key)
        join((tri.tetrahedron(start + i), names, j), (new, cap_names, k))
    assert tri.isValid() and tri.isBall()
    return tri, strip, receiver, offset, foreign, start, tip


def concatenated(length, suffix):
    tri, strip, receiver, offset, foreign, start, tip = make_banks(length, suffix)
    seen_carriers = set()
    count = 0
    for model, shift, bank, cells in [
        (strip, 0, offset, length),
        (foreign, start, start + tip, suffix),
    ]:
        curtain_cell = tri.tetrahedron(bank)
        roles = receiver.cells[0] if model is strip else foreign.cells[tip]
        common = {
            (u, v): curtain_cell.edge(roles.index(u), roles.index(v)).index()
            for u, v in [("A", "T"), ("T", "C")]
        }
        assert all(tri.edge(e).isBoundary() for e in common.values())
        seen_carriers.add(tuple(common.values()))
        cut_flag = bank, next(i for i, v in enumerate(roles) if v not in "ACT")
        for r in range(cells):
            faces = [cut_flag]
            labelled = [(*cut_flag, roles)]
            for outer in ("A", "V"):
                i, j, local = face(model, (outer, "C", r))
                faces.append((i + shift, j))
                labelled.append((i + shift, j, local))
            shores = [[f, mate(tri, f)] for f in labelled]

            cut = R.Triangulation3(tri)
            es = defaultdict(int)
            for i, j in faces:
                tet = cut.tetrahedron(i)
                assert tet.adjacentTetrahedron(j) is not None
                for a, b in combinations([k for k in range(4) if k != j], 2):
                    es[tet.edge(a, b).index()] += 1
            assert sorted(es.values()) == [1] * 5 + [2] * 2
            assert all(cut.edge(e).isBoundary() == (n == 1) for e, n in es.items())
            for i, j in faces:
                cut.tetrahedron(i).unjoin(j)
            assert cut.isValid() and cut.countComponents() == 2
            assert all(comp.isBall() for comp in cut.triangulateComponents())
            for side in range(2):
                norm = cut.newTetrahedron()
                cell = ("A", "C", "T", r)
                for occurrences in shores[:2]:
                    ((i, j, local),) = [
                        f
                        for f in occurrences
                        if cut.tetrahedron(f[0]).component().index() == side
                    ]
                    target = next(
                        k
                        for k, v in enumerate(cell)
                        if v not in [val for l, val in enumerate(local) if l != j]
                    )
                    join((cut.tetrahedron(i), local, j), (norm, cell, target))
                for gone in ("A", "C"):
                    assert norm.adjacentTetrahedron(cell.index(gone)) is None
            assert (
                cut.isValid()
                and cut.countComponents() == 2
                and all(part.isBall() for part in cut.triangulateComponents())
            )
            count += 1
    assert len(seen_carriers) == 1
    seam = []
    for key in ("ATs", "TCs", "VCs"):
        donor, base = (strip, 0) if key == "VCs" else (receiver, offset)
        i, j, _ = face(donor, key, True)
        seam.append((i + base, j))
    for i, j in seam:
        tri.tetrahedron(i).unjoin(j)
    assert tri.isValid() and tri.countComponents() == 2
    assert all(comp.isBall() for comp in tri.triangulateComponents())
    return count


if __name__ == "__main__":
    print(
        f"{sum(check(n) for n in (2, 7, 19, 41))} two-ended registrations with true detour cuts"
    )

    print(
        f"{sum(concatenated(n, m) for n, m in [(3, 1), (7, 4), (5, 19)])} two-bank cuts and three seam inverses"
    )
