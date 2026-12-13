"""Run successive ten-tetrahedron writes with different far-end auxiliary edges."""

from verify_filtered_lookup_run_repairs import rings, seed
from verify_independent_book_page_cuts import FaceTable
from verify_spent_paths_direct_crossed_lunes import cap_fan, crossed
from verify_unknotted_crossed_lune import cap_square, material_loops


def common_direction_stock(k):
    t, refs, sites = seed(2*k+1)
    q, g, u = 0, 1, sites[0]
    for j in range(1, k):
        table = FaceTable(t, refs)
        stop, = table.lookup((q, g, sites[2*j]))
        wing = table.edge_id(stop, q, g)
        base, = (f for f in table.lookup((q, g, u)) if table.edge_id(f, q, g) == wing)
        assert t.move02(*table.site(base, q, g), *table.site(stop, q, g))
    return t, refs, u, sites[1::2]


def auxiliary_face(table, q, g, u, tip, gate=None):
    if gate is None:
        gate, = table.lookup((q, g, tip))
    wing = table.edge_id(gate, q, g)
    face, = (f for f in table.lookup((q, g, u)) if table.edge_id(f, q, g) == wing)
    return face


def shared_write(t, refs, u, a, b, fresh, q=0, g=1, *, gate_faces=None):
    table = FaceTable(t, refs)
    gates = (None, None) if gate_faces is None else gate_faces
    left, right = [auxiliary_face(table, q, g, u, s, gate) for s, gate in zip((a, b), gates)]
    assert table.edge_id(left, q, g) != table.edge_id(right, q, g)
    assert table.edge_id(left, q, u) == table.edge_id(right, q, u)
    out = crossed(t, refs, q, g, a, b, gate_faces=gate_faces)
    sides = {out.tetrahedron(i).triangle(f).index() for i, f, _ in (left, right)}
    bigon = next(p for p in material_loops(FaceTable(out, refs), q, (g, u))
                 if {out.tetrahedron(i).triangle(f).index() for i, f, _ in p} == sides)
    cap_fan(out, refs, q, (g, u), bigon, fresh)
    square = next(material_loops(FaceTable(out, refs), g, (q, fresh, q, a)))
    cap_square(out, refs, g, (q, fresh, q, a), square)
    assert out.size() == t.size()+10 and out.isSphere()
    return out


def check():
    t, refs, u, sites = common_direction_stock(8)
    old_rim = rings(t, refs, 2, 3)
    t = shared_write(t, refs, u, sites[1], sites[5], -1, q=1, g=0)
    table = FaceTable(t, refs)
    left, right = [auxiliary_face(table, 0, 1, u, sites[i]) for i in (0, 3)]
    assert table.edge_id(left, 0, u) == table.edge_id(right, 0, u)
    assert table.edge_id(left, 1, u) != table.edge_id(right, 1, u)
    t = shared_write(t, refs, u, sites[0], sites[3], -2)
    table = FaceTable(t, refs)
    for i in (2, 4, 6, 7):
        assert len(table.lookup((0, 1, sites[i]))) == 1
    assert rings(t, refs, 2, 3) == old_rim
    live = set(sites)
    receipts = {frozenset(table.names[e.vertex(j).index()] for j in (0, 1)) for e in t.edges()}
    assert {p for p in receipts if p <= live} == {
        frozenset((sites[1], sites[5])), frozenset((sites[0], sites[3]))}


if __name__ == "__main__":
    check()
    print("Both ten-tetrahedron writes give spheres; all four remaining gates survive.")
