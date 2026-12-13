"""Transport the original meridians through a moved-endpoint comparison tunnel."""
from collections import Counter

from verify_comparison_drill_with_an_ordered_y_port import GALLERIES, attach, make_port
from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_slots, vertex, vertices,
)
from verify_private_comparison_co_core_drill import name_new_cells, truncate_vertex
from verify_short_disks_after_interleaved_comparisons import (
    edge_colours, initial_colours, normal_disks, prism_extension,
)
from verify_two_pool_coned_cut_handlebody import build


def checked_weights(t, potentials):
    result = edge_colours(t, potentials)
    assert len(result) == t.countEdges()
    return result


def vertex_records(t, index, excluding=()):
    return [(te.description(), j) for te in t.tetrahedra() if te.description() not in excluding
            for j in range(4) if te.vertex(j).index() == index]


def recover(t, saved):
    cells = current_cells(t)
    index, = {cells[n].vertex(j).index() for n, j in saved if n in cells}
    return index


def dividing_arc(t, potentials, index):
    """Check that changing the boundary corner pushes an ordinary disk patch."""
    v = t.vertex(index)
    link, inclusion = v.buildLink(), v.buildLinkInclusion()
    assert link.isValid() and link.isConnected() and link.isOrientable()
    assert link.eulerChar() == 1 and link.countBoundaryComponents() == 1
    neighbours, arcs = {}, {}
    for tri in link.triangles():
        te = t.tetrahedron(inclusion.tetImage(tri.index()))
        perm = inclusion.facePerm(tri.index())
        h = potentials[te.description()]
        for j in range(3):
            colour = h[perm[j]] ^ h[perm[3]]
            assert colour in (0, 1)
            key = tri.vertex(j).index()
            assert key not in neighbours or neighbours[key] == colour
            neighbours[key] = colour
        ends = [tri.edge(i).index() for i in range(3)
                if neighbours[tri.vertex((i + 1) % 3).index()] !=
                   neighbours[tri.vertex((i + 2) % 3).index()]]
        if ends:
            a, b = ends
            arcs.setdefault(a, []).append(b)
            arcs.setdefault(b, []).append(a)
    ends = [e for e, adj in arcs.items() if len(adj) == 1]
    assert len(ends) == 2 and all(link.edge(e).isBoundary() for e in ends)
    assert all(len(adj) in (1, 2) for adj in arcs.values())
    trace = [ends[0]]
    while fresh := [e for e in arcs[trace[-1]] if e not in trace]:
        trace.append(fresh[0])
    assert set(trace) == set(arcs)
    return len(trace) - 1


def gallery_flip(t, potentials, face, name, pole, start, punctured):
    shared = vertices(face, 3)
    reference = pole if pole in shared else min(shared)
    values, deleted = {}, []
    for em in face.embeddings():
        te = em.simplex()
        deleted.append(te.description())
        h = potentials[te.description()]
        anchor, = [j for j in range(4) if te.vertex(j).index() == reference]
        for j in range(4):
            v = te.vertex(j).index()
            local = h[j] ^ h[anchor]
            assert v not in values or values[v] == local
            values[v] = local
    if punctured:
        assert len(set(values.values())) <= 2
        assert all(z.bit_count() <= 1 for z in values.values())
        tips = [z for v, z in values.items() if v not in shared]
        assert len(tips) == 2
        if len({values[v] for v in shared}) == 1:
            assert tips[0] != tips[1] or tips[0] == values[reference]
    else:
        assert pole in shared and values[start] == values[pole] == 0
    sources = {v: vertex_records(t, v, deleted) for v in values}
    assert t.pachner(face)
    transported = {recover(t, src): values[v] for v, src in sources.items()}
    for te in t.tetrahedra():
        if not te.description():
            te.setDescription(f"{name}:{te.index()}")
            potentials[te.description()] = [transported[te.vertex(j).index()] for j in range(4)]
    checked_weights(t, potentials)


def corner_height(h, token):
    role, *where = token
    if role in ("v", "c"):
        return h[where[0]]
    if role == "f":
        return Counter(h[j] for j in range(4) if j != where[0]).most_common(1)[0][0]
    assert role == "centre"
    return Counter(h).most_common(1)[0][0]


def extend_over_pinch(t, potentials):
    """Solve the triangle cocycle equations only on the truncated two-cell pillow."""
    known = edge_colours(t, potentials)
    missing = [e.index() for e in t.edges() if e.index() not in known]
    local = {e: i for i, e in enumerate(missing)}
    pivots = {}
    for face in t.triangles():
        row, target = 0, 0
        for j in range(3):
            e = face.edge(j).index()
            if e in known:
                target ^= known[e]
            else:
                row ^= 1 << local[e]
        while row:
            k = row.bit_length() - 1
            if k not in pivots:
                pivots[k] = row, target
                break
            prev, value = pivots[k]
            row ^= prev
            target ^= value
        if not row:
            assert not target
    solution = [0] * len(missing)
    for i in sorted(pivots):
        row, value = pivots[i]
        for j in range(i):
            if (row >> j) & 1:
                value ^= solution[j]
        solution[i] = value
    known.update(zip(missing, solution))
    for te in t.tetrahedra():
        if te.description() not in potentials:
            potentials[te.description()] = [0] + [known[te.edge(0, j).index()] for j in (1, 2, 3)]


def checked_chart(order=(2, 4, 1, 3), *, punctured=False):
    """Return the drilled triangulation, old disk potentials, and flagged tube faces."""
    t, _, records = build(order, compression_data=True)
    for te in t.tetrahedra():
        te.setDescription(str(te.index()))
    potentials = initial_colours(t, records)
    slots = {i: save_slots(t, rec) for i, rec in records.items()}
    old, _ = records[1][2]["Y"]
    assert not any(potentials[str(old)])
    make_port(t, records[1])
    stars = [te for te in t.tetrahedra() if te.description().startswith("star:")]
    for te in stars:
        potentials[te.description()] = [0] * 4
    old_size = t.size()
    left, cap, pole_edge = attach(t, slots, 1)
    prism_extension(t, potentials, cap, old_size, 1)
    pole, centre = (vertex(t, left[1][v]) for v in ("P", "C"))
    q, = set.intersection(*(vertices(te, 4) for te in stars)) - {pole}
    start, = {t.tetrahedron(i).vertex(corners["I", "-"]).index()
              for i, _, corners in cap.values() if ("I", "-") in corners}
    sr, qr, pr, cr = (vertex_records(t, v) for v in (start, q, pole, centre))
    if not punctured:
        assert dividing_arc(t, potentials, start) == 7
        for name, j in sr:
            potentials[name][j] ^= 1
    checked_weights(t, potentials)
    for j, (name, op) in enumerate(GALLERIES[order]):
        f = current_cells(t)[str(name)].triangle(op)
        gallery_flip(t, potentials, f, f"step{j}", recover(t, pr), recover(t, sr), punctured)
        for i in range(3, len(order) + 1):
            slots[i] = save_slots(t, restore_slots(t, slots[i]))

    s, q = recover(t, sr), recover(t, qr)
    edge, = [e for e in t.edges() if vertices(e, 2) == {s, q} and not e.isBoundary()]
    if punctured:
        assert checked_weights(t, potentials)[edge.index()] == 1
    else:
        assert all(len(set(potentials[em.simplex().description()])) == 1
                   for em in edge.embeddings())
    t.pinchEdge(edge)
    name_new_cells(t, "pinch")
    if not punctured:
        for te in t.tetrahedra():
            if te.description().startswith("pinch:"):
                potentials[te.description()] = [0] * 4
        checked_weights(t, potentials)
    bad, = [v.index() for v in t.vertices() if not v.isValid()]
    chambers = {}
    t, translate, annulus = truncate_vertex(t, bad, 1, chamber_records=chambers)
    potentials = {name: [corner_height(potentials[old], token) for token in tokens]
                  for name, (old, tokens) in chambers.items() if old in potentials}
    if punctured:
        extend_over_pinch(t, potentials)
    checked_weights(t, potentials)
    pole_edge = [e for n, a, b in pole_edge for e in translate[n, min(a, b), max(a, b)]]
    for i in range(1, len(order), 2):
        if i == 1:
            p, c = recover(t, pr), recover(t, cr)
        else:
            old_size = t.size()
            left, cap, pole_edge = attach(t, slots, i)
            prism_extension(t, potentials, cap, old_size, i)
            p, c = (vertex(t, left[1][v]) for v in ("P", "C"))
        daughters = restore_edges(pole_edge, current_cells(t))
        for saved in boundary_bridge(t, p, c, daughters):
            eid, = restore_edges(saved, current_cells(t))
            assert checked_weights(t, potentials)[eid] == 0
            assert t.collapseEdge(t.edge(eid))
        checked_weights(t, potentials)
    cells = current_cells(t)
    for name, face in annulus:
        assert cells[name].triangle(face).isBoundary()
        if not punctured:
            assert len({potentials[name][j] for j in range(4) if j != face}) == 1
    return t, potentials, annulus


if __name__ == "__main__":
    tri, potentials, annulus = checked_chart()
    disks = normal_disks(tri, potentials, 2, False)
    print(f"{tri.size()} tetrahedra, old normal disk sizes {disks}, "
          f"{len(annulus)} disjoint tube triangles")
