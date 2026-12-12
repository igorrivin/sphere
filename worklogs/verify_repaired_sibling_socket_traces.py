"""Native two-round borrowed rail and its boundary matching on genuine sibling sockets."""

from collections import defaultdict
from itertools import combinations, pairwise, product

from verify_staggered_two_lane_book import (
    NamedBall,
    R,
    build_and_check,
    join,
    socket_faces,
)


def attach_receipt_prism(tri, sides):
    """Attach a product with one centre on its genuine UV rectangle."""
    ends = []
    for level, keys in enumerate((("UVz", "UzL", "AUL"), ("UVQ", "UtQ", "UAt"))):
        remap = {"z": "p", "L": "q"} if level == 0 else {"Q": "p", "t": "q"}
        for key in keys:
            i, side, labels = sides[frozenset(key)]
            actual = [(level, remap.get(v, v)) for v in labels]
            ends.append((tri.tetrahedron(i), actual, side))
    surface = [[name for k, name in enumerate(cell) if k != side] for _, cell, side in ends]
    rim = ("A", "U", "V", "p", "q", "A")
    receipt = "shared rectangle centre"
    for a, b in pairwise(rim):
        corners = [(0, a), (0, b), (1, b), (1, a)]
        if {a, b} == {"U", "V"}:
            for v, w in zip(corners, corners[1:] + corners[:1]):
                surface.append([receipt, v, w])
        else:
            surface.extend(([corners[0], corners[1], corners[2]], [corners[0], corners[2], corners[3]]))
    uses = defaultdict(list)
    for tet, cell, side in ends:
        key = frozenset(v for k, v in enumerate(cell) if k != side)
        uses[key].append((tet, cell, side))
    for face in surface:
        cell = ["inside prism", *face]
        tet = tri.newTetrahedron()
        if receipt in cell:
            receipt_ref = tet.index(), cell.index(receipt)
        for j in range(4):
            uses[frozenset(cell[:j] + cell[j + 1 :])].append((tet, cell, j))
    for incidences in uses.values():
        if len(incidences) == 2:
            join(*incidences)
        else:
            assert len(incidences) == 1
    assert tri.isValid() and tri.isBall()
    return receipt_ref


def old_cell_ref(unit, a, b, site, near):
    (i,) = [i for i, cell in enumerate(unit.cells) if set(cell) == {a, b, site, near}]
    return i


def named_corners(tri):
    ball = object.__new__(NamedBall)
    ball.tri = tri
    ball.cells = [tuple(t.vertex(k).index() for k in range(4)) for t in tri.tetrahedra()]
    return ball


def physical_end_faces(ball, segment):
    roles = {}
    u, v, a = segment["u"], segment["v"], segment["a"]
    z, y, t = segment["z"], segment["y"], segment["t"]
    mapping = {
        frozenset((u, v, z)): "UVz",
        frozenset((u, z, y)): "UzL",
        frozenset((a, u, y)): "AUL",
        frozenset((u, a, t)): "UAt",
        frozenset((u, t, y)): "UtQ",
        frozenset((u, v, y)): "UVQ",
    }
    for i, j, key in ball.facets(boundary_only=True):
        if key in mapping:
            role = frozenset(mapping[key])
            iso = {u: "U", v: "V", a: "A", z: "z", t: "t", y: ("L" if "L" in role else "Q")}
            role_labels = [
                iso.get(name, "outside") if k != j else "outside" for k, name in enumerate(ball.cells[i])
            ]
            roles[role] = i, j, role_labels
    assert len(roles) == 6
    return roles


def physical_vertex(ball, i, label):
    return ball.tri.tetrahedron(i).vertex(ball.cells[i].index(label)).index()


def build_pair(length, pivot):
    unit = build_and_check(length)
    old_faces = list(unit.facets())
    tri = R.Triangulation3(unit.tri)
    for a, b in [("A", "U"), ("U", "V")]:
        i, j = next((i, j) for i, j, face in old_faces if face == {a, b, pivot})
        tri.tetrahedron(i).unjoin(j)
    assert tri.isValid() and tri.countComponents() == 2
    ref, corner = attach_receipt_prism(tri, socket_faces(unit))
    ball = named_corners(tri)
    receipt = ball.cells[ref][corner]
    segments = []
    for sign, near in enumerate((pivot - 1, pivot + 1)):
        inner = old_cell_ref(unit, "U", "V", pivot, near)
        aux = old_cell_ref(unit, "A", "U", pivot, near)

        def name(i, label):
            return ball.cells[i][unit.cells[i].index(label)]

        u, v, a = name(inner, "U"), name(inner, "V"), name(aux, "A")
        z, y = name(inner, near), name(inner, pivot)
        t = ("terminal", sign)
        c = ("private cap", sign)
        ball.layer((u, v, y, receipt), [(u, v, y), (u, v, receipt)])
        ball.layer((u, v, y, receipt), [(u, y, receipt), (v, y, receipt)])
        extension = ball.layer((a, u, y, t), [(a, u, y)])
        ball.cap_boundary_star(u, c)
        segments.append(
            {
                "a": a,
                "u": u,
                "v": v,
                "z": z,
                "y": y,
                "t": t,
                "c": c,
                "inner": inner,
                "extension": extension,
            }
        )
    killed = sorted([s[key] for s in segments for key in ("inner", "extension")])

    def after(i):
        assert i not in killed
        return i - sum(j < i for j in killed)

    ball.remove(killed)
    assert ball.tri.isValid() and ball.tri.isBall()

    def locate(name, neighbour):
        found = {
            physical_vertex(ball, i, name)
            for i, cell in enumerate(ball.cells)
            if name in cell and neighbour in cell
        }
        assert len(found) == 1
        return found.pop()

    boundary_edges = set()
    for i, side, _ in ball.facets(boundary_only=True):
        verts = [ball.tri.tetrahedron(i).vertex(j).index() for j in range(4) if j != side]
        boundary_edges.update(frozenset(pair) for pair in combinations(verts, 2))
    receipt_true = locate(receipt, segments[0]["c"])
    full_trace = []
    current_stock = []
    for sign, seg in enumerate(segments):
        y, c, z = seg["y"], seg["c"], seg["z"]
        end = locate(y, receipt)
        cap = locate(c, receipt)
        assert locate(y, z) != end
        assert frozenset((cap, end)) in boundary_edges
        assert frozenset((cap, receipt_true)) in boundary_edges
        full_trace.append((end, cap))
        stock = {}
        ids = range(pivot - 1) if sign == 0 else range(pivot + 2, length)
        for x in ids:
            faces = []
            for a, b in [("A", "U"), ("U", "V")]:
                i, j = next((i, j) for i, j, face in old_faces if face == {a, b, x})
                faces.append((after(i), j))
            stock[x] = faces
        current_stock.append(stock)
    trace = (*full_trace[0], receipt_true, *reversed(full_trace[1]))
    assert len(set(trace)) == 5
    for sign, stock in enumerate(current_stock):
        for faces in stock.values():
            for i, j in faces:
                protected_vertices = {
                    ball.tri.tetrahedron(i).vertex(k).index() for k in range(4) if k != j
                }
                assert protected_vertices.isdisjoint(trace)
    return ball, segments, receipt, current_stock


def check_second_round(length, pivot, other_pivot):
    balls = [build_pair(length, position) for position in (pivot, other_pivot)]
    views = [[physical_end_faces(ball, seg) for seg in segments] for ball, segments, _, _ in balls]
    dual = {"A": "A", "U": "U", "V": "V", "Q": "z", "z": "Q", "t": "L", "L": "t"}
    # Match the available ranks numerically from the root end of each segment.
    options = [list(zip(sorted(balls[0][3][slot]), sorted(balls[1][3][slot]))) for slot in range(2)]
    count = 0
    for ranks in product(*options):
        donors = []
        for side, (ball, _, _, stocks) in enumerate(balls):
            tri = R.Triangulation3(ball.tri)
            for slot, pair in enumerate(ranks):
                for i, j in stocks[slot][pair[side]]:
                    tri.tetrahedron(i).unjoin(j)
            assert tri.isValid() and tri.countComponents() == 3
            donors.append(tri)
        table = donors[0]
        offsets = (0, table.size())
        table.insertTriangulation(donors[1])
        for slot in range(2):
            for key, (i, j, labels) in views[0][slot].items():
                partner = frozenset(dual[v] for v in key)
                k, other_side, other = views[1][slot][partner]
                reflected = [dual.get(v, "outside") for v in labels]
                join(
                    (table.tetrahedron(i), reflected, j),
                    (table.tetrahedron(k + offsets[1]), other, other_side),
                )
        output = table.triangulateComponents()
        assert table.isValid() and len(output) == 2 and all(piece.isBall() for piece in output)

        def corner(side, label, neighbour, table=table, offsets=offsets):
            ball = balls[side][0]
            i = next(i for i, cell in enumerate(ball.cells) if label in cell and neighbour in cell)
            return table.tetrahedron(i + offsets[side]).vertex(ball.cells[i].index(label)).index()

        for side in (0, 1):
            end_sites = set()
            landmarks = set()
            for own, other in zip(balls[side][1], balls[1 - side][1]):
                receipt = balls[1 - side][2]
                station = corner(side, own["z"], own["y"])
                assert station == corner(1 - side, other["y"], receipt)
                centre = corner(1 - side, receipt, other["y"])
                assert centre != station
                end_sites.add(station)
                landmarks.add(centre)
            assert len(end_sites) == 2 and len(landmarks) == 1
        count += 1
    return count


if __name__ == "__main__":
    count = sum(check_second_round(9, p, q) for p, q in product(range(2, 7), repeat=2))
    print(
        f"{count} second-round rank pairs after 25 independent pairs of initial cuts; "
        "both reflected rails borrowed exactly"
    )
