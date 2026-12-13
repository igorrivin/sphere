"""Drill a comparison co-core, restore the black pole and check its actual meridian."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, permutations

from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_edge, save_slots,
    vertex, vertices,
)
import two_pool_even_register
from verify_relative_two_site_prisms import attach_comparison, reduced_chain
from verify_two_pool_coned_cut_handlebody import R, build


def name_new_cells(t, prefix):
    for cell in t.tetrahedra():
        if not cell.description():
            cell.setDescription(f"{prefix}:{cell.index()}")


def truncate_vertex(t, bad, stage, traced_faces=None, chamber_records=None):
    """Truncate only this vertex, retaining uncut chambers and their old edge records."""
    out = R.Triangulation3()
    outer = {}
    inner = defaultdict(list)
    edge_records = defaultdict(list)
    annulus = []

    def make_cell(old, corners, outside, keep=False):
        cell = out.newTetrahedron()
        cell.setDescription(old.description() if keep else f"drill{stage}:{cell.index()}")
        if chamber_records is not None:
            chamber_records[cell.description()] = old.description(), tuple(corners)
        for a, b in combinations(range(4), 2):
            if corners[a][0] == corners[b][0] == "v":
                i, j = sorted((corners[a][1], corners[b][1]))
                edge_records[old.description(), i, j].append((cell.description(), a, b))
        for j in range(4):
            face = frozenset(corners[:j] + corners[j + 1:])
            side = outside.get(face)
            record = cell, j, corners
            if side == -1:
                annulus.append((cell.description(), j))
            elif side is None:
                inner[old.index(), face].append(record)
            else:
                outer[old.index(), side, face] = record

    for old in t.tetrahedra():
        cut = [old.vertex(j).index() == bad for j in range(4)]
        if not any(cut):
            corners = [("v", j) for j in range(4)]
            make_cell(old, corners, {frozenset(corners[:j] + corners[j + 1:]): j
                                     for j in range(4)}, keep=True)
            continue

        # A face containing a removed corner becomes a polygon. Its face-centre fan
        # is invariant under the original gluing permutation. An untouched face
        # stays one triangle even when its tetrahedron is truncated.
        for f in range(4):
            face = [j for j in range(4) if j != f]
            polygon = []
            for k, j in enumerate(face):
                if cut[j]:
                    polygon.extend((("c", j, face[k - 1]), ("c", j, face[(k + 1) % 3])))
                else:
                    polygon.append(("v", j))
            triangles = ([polygon] if len(polygon) == 3 else
                         [[("f", f), polygon[k - 1], polygon[k]] for k in range(len(polygon))])
            for triangle in triangles:
                make_cell(old, triangle + [("centre",)], {frozenset(triangle): f})
        for j in range(4):
            if cut[j]:
                triangle = [("c", j, k) for k in range(4) if k != j]
                make_cell(old, triangle + [("centre",)], {frozenset(triangle): -1})

    def join(first, second, transport):
        a, i, av = first
        b, j, bv = second
        perm = [j if k == i else bv.index(transport(av[k])) for k in range(4)]
        a.join(i, b, R.Perm4(*perm))

    for records in inner.values():
        first, second = records
        join(first, second, lambda token: token)
    paired = set()
    for (i, f, face), record in outer.items():
        key = i, f, face
        old = t.tetrahedron(i)
        neighbour = old.adjacentTetrahedron(f)
        if key in paired or neighbour is None:
            continue
        perm = old.adjacentGluing(f)

        def transport(token):
            return (token[0],) + tuple(perm[k] for k in token[1:])

        other = neighbour.index(), perm[f], frozenset(map(transport, face))
        join(record, outer[other], transport)
        paired.update((key, other))
    if traced_faces is not None:
        traced_faces.update(outer)
    return out, edge_records, annulus


def annulus_rims(t, triangles):
    cells = current_cells(t)
    counts = Counter()
    for name, opposite in triangles:
        face = cells[name].triangle(opposite)
        assert face.isBoundary()
        counts.update(face.edge(j).index() for j in range(3))
    assert set(counts.values()) == {1, 2}
    boundary = {i for i, uses in counts.items() if uses == 1}
    at_vertex = defaultdict(list)
    for i in boundary:
        edge = t.edge(i)
        for j in (0, 1):
            at_vertex[edge.vertex(j).index()].append(i)
    assert all(len(v) == 2 for v in at_vertex.values())
    rims = []
    while boundary:
        first = next(iter(boundary))
        todo = [first]
        component = set()
        while todo:
            i = todo.pop()
            if i in component:
                continue
            component.add(i)
            for v in vertices(t.edge(i), 2):
                todo.extend(at_vertex[v])
        boundary.difference_update(component)
        rims.append([save_edge(t.edge(i)) for i in component])
    assert len(rims) == 2
    return rims


def comparison_drill(t, left, right, stage):
    cap = attach_comparison(t, left, right)
    name_new_cells(t, f"compare{stage}")
    endpoints = set()
    for (_, sign), (i, _, corners) in cap.items():
        if ("I", sign) in corners:
            endpoints.add(t.tetrahedron(i).vertex(corners["I", sign]).index())
    edge, = [e for e in t.edges() if not e.isBoundary() and vertices(e, 2) == endpoints]
    old_size = t.size()
    t.pinchEdge(edge)
    name_new_cells(t, f"pinch{stage}")
    bad, = [v for v in t.vertices() if not v.isValid()]
    link = bad.buildLink()
    assert link.isOrientable() and link.eulerChar() == 0 and link.countBoundaryComponents() == 2
    degree = bad.degree()
    out, translation, annulus = truncate_vertex(t, bad.index(), stage)
    assert out.isValid() and out.isOrientable() and out.countBoundaryComponents() == 1
    return out, translation, annulus_rims(out, annulus), (degree, out.size() - old_size)


def check(order, drilled):
    original_genus = len(order)
    t, _, records = build(order, compression_data=True)
    name_new_cells(t, "old")
    even_register = two_pool_even_register.capture(t, records)
    slots = {i: save_slots(t, record) for i, record in records.items()}
    spot_edges = {}
    y_faces = {}
    for i, (_, roles, witness) in records.items():
        cell, opposite = witness["Y"]
        y_faces[i] = [(em.simplex().description(), em.face())
                      for em in t.tetrahedron(cell).triangle(opposite).embeddings()]
        endpoints = {vertex(t, roles[name]) for name in ("P", "C")}
        spot_edges[i] = [save_edge(e) for e in t.edges() if vertices(e, 2) == endpoints]
        assert len(spot_edges[i]) == 2
    all_rims = {}
    costs = []
    for i in range(1, original_genus, 2):
        left, right = (restore_slots(t, slots[j]) for j in (i, i + 1))
        b, p = (vertex(t, left[1][name]) for name in ("B", "P"))
        cell = t.tetrahedron(left[0][2][0])
        corner = {cell.vertex(j).index(): j for j in range(4)}
        pole_edge = save_edge(cell.edge(corner[b], corner[p]))
        if i in drilled:
            t, translation, rims, cost = comparison_drill(t, left, right, i)
            costs.append(cost)

            def translate(saved):
                return [item for name, a, b in saved
                        for item in translation[name, min(a, b), max(a, b)]]

            spot_edges = {j: [translate(e) for e in pair] for j, pair in spot_edges.items()}
            all_rims = {j: [[translate(e) for e in rim] for rim in pair]
                        for j, pair in all_rims.items()}
            all_rims[i] = rims
            pole_edge = translate(pole_edge)
        else:
            attach_comparison(t, left, right)
            name_new_cells(t, f"compare{i}")

        cells = current_cells(t)
        daughters = restore_edges(pole_edge, cells)
        assert len(daughters) == 2
        witnesses = [save_edge(t.edge(k)) for k in daughters]
        tips = [vertices(t.edge(next(iter(restore_edges(spot_edges[j][0], cells)))), 2)
                for j in (i, i + 1)]
        pole, = tips[0] & tips[1]
        centre, = tips[0] - {pole}
        for saved in boundary_bridge(t, pole, centre, daughters):
            e, = restore_edges(saved, current_cells(t))
            assert t.collapseEdge(t.edge(e))
        cells = current_cells(t)
        unified = [restore_edges(w, cells) for w in witnesses]
        assert len(unified[0]) == 1 and unified[0] == unified[1]
        rank = original_genus - (i + 1) // 2 + len(all_rims)
        assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
        assert t.boundaryComponent(0).eulerChar() == 2 - 2 * rank
        assert t.homology().rank() == rank and t.homology().countInvariantFactors() == 0

    cells = current_cells(t)
    basis = {}
    for face in t.triangles():
        chain = 0
        for j in range(3):
            chain ^= 1 << face.edge(j).index()
        reduced = reduced_chain(chain, basis)
        if reduced:
            basis[reduced.bit_length() - 1] = reduced

    def read(saved_edges):
        chain = 0
        for saved in saved_edges:
            e, = restore_edges(saved, cells)
            chain ^= 1 << e
        return reduced_chain(chain, basis)

    classes = {i: read(pair) for i, pair in spot_edges.items()}
    independent = [classes[i] for i in range(2, original_genus + 1, 2)]
    for i in range(1, original_genus, 2):
        difference = classes[i] ^ classes[i + 1]
        if i in drilled:
            a, b = (read(rim) for rim in all_rims[i])
            assert a == b == difference and difference
            independent.append(difference)
        else:
            assert difference == 0
    pivots = {}
    for chain in independent:
        remainder = reduced_chain(chain, pivots)
        assert remainder
        pivots[remainder.bit_length() - 1] = remainder
    visible = sorted(i for i, refs in y_faces.items()
                     if any(name in cells for name, _ in refs))
    two_pool_even_register.check(t, even_register, order)
    return t.size(), t.homology().rank(), costs, visible


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int, default=[2, 4, 1, 3])
    parser.add_argument("--drill", nargs="+", type=int, default=[1])
    parser.add_argument("--all-four", action="store_true")
    args = parser.parse_args()
    orders = permutations(range(1, 5)) if args.all_four else [args.order]
    for order in orders:
        if sorted(order) != list(range(1, len(order) + 1)) or len(order) % 2:
            parser.error("give a permutation of an even number of sites")
        if not set(args.drill) <= set(range(1, len(order), 2)):
            parser.error("each drilled index must be an odd site in the given order")
        size, rank, costs, visible = check(order, set(args.drill))
        print(f"{tuple(order)}: {size} tetrahedra, boundary genus and H1 rank {rank}, "
              f"drills {costs}, Y carriers {visible}",
              flush=True)


if __name__ == "__main__":
    main()
