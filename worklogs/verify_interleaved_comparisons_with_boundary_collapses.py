"""Compare successive numerical pairs, restoring PB after arbitrary interleavings."""
from argparse import ArgumentParser
from collections import defaultdict, deque
from itertools import permutations

from verify_relative_two_site_prisms import attach_comparison, reduced_chain
from verify_two_pool_coned_cut_handlebody import build


def vertices(face, count):
    return {face.vertex(i).index() for i in range(count)}


def current_cells(t):
    return {cell.description(): cell for cell in t.tetrahedra() if cell.description()}


def vertex(t, ref):
    return t.tetrahedron(ref[0]).vertex(ref[1]).index()


def save_slots(t, record):
    faces, roles, _ = record
    names = {vertex(t, ref): name for name, ref in roles.items()}
    result = []
    for i, opposite in faces[1:]:
        banks = []
        for em in t.tetrahedron(i).triangle(opposite).embeddings():
            cell = em.simplex()
            corners = {names[cell.vertex(k).index()]: k
                       for k in range(4) if k != em.face()}
            banks.append((cell.description(), em.face(), corners))
        result.append(banks)
    return result


def restore_slots(t, saved):
    cells = current_cells(t)
    faces = [None]  # The independent old identity face is unused in a comparison.
    reps = {}
    for banks in saved:
        name, opposite, corners = next(bank for bank in banks if bank[0] in cells)
        cell = cells[name]
        faces.append((cell.index(), opposite))
        for role, corner in corners.items():
            ref = (cell.index(), corner)
            assert role not in reps or vertex(t, ref) == vertex(t, reps[role])
            reps[role] = ref
    return faces, reps, {}


def save_edge(edge):
    return [(em.simplex().description(), em.vertices()[0], em.vertices()[1])
            for em in edge.embeddings()]


def restore_edges(saved, cells):
    return {cells[name].edge(a, b).index() for name, a, b in saved if name in cells}


def boundary_bridge(t, pole, centre, daughters):
    """Find the short boundary path using the appropriate physical direction at P."""
    near = set().union(*(vertices(e, 2) for e in t.edges() if centre in vertices(e, 2)))
    near.difference_update((pole, centre))
    graph = defaultdict(list)
    for triangle in t.triangles():
        if pole not in vertices(triangle, 3):
            continue
        edges = [triangle.edge(i) for i in range(3)]
        rim = [e for e in edges if e.isBoundary() and pole not in vertices(e, 2)]
        if not rim:
            continue
        boundary, = rim
        if vertices(boundary, 2).isdisjoint(near):
            continue
        first, second = [e.index() for e in edges if e != boundary]
        graph[first].append((second, boundary.index()))
        graph[second].append((first, boundary.index()))

    start, finish = daughters
    queue = deque([(start, [])])
    seen = {start}
    while queue:
        direction, path = queue.popleft()
        if direction == finish:
            assert len(path) == 4
            return [save_edge(t.edge(i)) for i in path]
        for after, outer in graph[direction]:
            if after in seen:
                continue
            tip, = vertices(t.edge(after), 2) - {pole}
            if after != finish and tip not in near:
                continue
            seen.add(after)
            queue.append((after, path + [outer]))
    raise AssertionError("No boundary path between the designated PB daughters")


def verify_final_classes(t, spot_records):
    cells = current_cells(t)
    boundaries = {}
    for triangle in t.triangles():
        chain = 0
        for k in range(3):
            chain ^= 1 << triangle.edge(k).index()
        remainder = reduced_chain(chain, boundaries)
        if remainder:
            boundaries[remainder.bit_length() - 1] = remainder
    classes = {}
    for site, pair in spot_records.items():
        true_edges = []
        for saved in pair:
            edge, = restore_edges(saved, cells)
            true_edges.append(edge)
        assert len(set(true_edges)) == 2
        chain = (1 << true_edges[0]) ^ (1 << true_edges[1])
        classes[site] = reduced_chain(chain, boundaries)
    basis = {}
    for i in range(1, len(classes), 2):
        assert classes[i] == classes[i + 1]
        remainder = reduced_chain(classes[i], basis)
        assert remainder
        basis[remainder.bit_length() - 1] = remainder


def check(order):
    genus = len(order)
    assert genus % 2 == 0
    t, _, records = build(order, compression_data=True)
    for cell in t.tetrahedra():
        cell.setDescription(str(cell.index()))
    slots = {i: save_slots(t, record) for i, record in records.items()}
    spot_records = {}
    for site, record in records.items():
        core = {vertex(t, record[1][name]) for name in ("P", "C")}
        pair = [save_edge(edge) for edge in t.edges() if vertices(edge, 2) == core]
        assert len(pair) == 2
        spot_records[site] = pair
    initial_size = t.size()
    degrees = []
    for station in range(1, genus, 2):
        left, right = (restore_slots(t, slots[i]) for i in (station, station + 1))
        for role in ("B", "F", "P"):
            assert vertex(t, left[1][role]) == vertex(t, right[1][role])
        black, pole = (vertex(t, left[1][role]) for role in ("B", "P"))
        cell = t.tetrahedron(left[0][2][0])
        corners = {cell.vertex(k).index(): k for k in range(4)}
        original = save_edge(cell.edge(corners[black], corners[pole]))
        attach_comparison(t, left, right)
        for cell in t.tetrahedra():
            if not cell.description():
                cell.setDescription(f"{station}.{cell.index()}")
        cells = current_cells(t)
        daughters = restore_edges(original, cells)
        assert len(daughters) == 2
        witnesses = [save_edge(t.edge(i)) for i in daughters]
        path = boundary_bridge(t, vertex(t, left[1]["P"]), vertex(t, left[1]["C"]), daughters)
        for saved in path:
            index, = restore_edges(saved, current_cells(t))
            edge = t.edge(index)
            degrees.append(edge.degree())
            assert t.collapseEdge(edge)
        cells = current_cells(t)
        final = [restore_edges(saved, cells) for saved in witnesses]
        assert len(final[0]) == 1 and final[0] == final[1]
        rank = genus - (station + 1) // 2
        assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
        assert t.boundaryComponent(0).eulerChar() == 2 - 2 * rank
        assert t.homology().rank() == rank and t.homology().countInvariantFactors() == 0
    assert degrees == [2, 4, 4, 2] * (genus // 2)
    assert t.size() == initial_size + 6 * (genus // 2)
    verify_final_classes(t, spot_records)
    return t, degrees


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int)
    parser.add_argument("--through", type=int, default=4)
    args = parser.parse_args()
    if args.order:
        if sorted(args.order) != list(range(1, len(args.order) + 1)) or len(args.order) % 2:
            parser.error("order must be a permutation of an even number of sites")
        t, degrees = check(args.order)
        print(f"{t.size()} tetrahedra, H1={t.homology()}, collapse degrees={degrees}")
        return
    count = 0
    for genus in range(2, args.through + 1, 2):
        for order in permutations(range(1, genus + 1)):
            check(order)
            count += 1
    print(f"All interleaved comparisons verified on {count} permutations")


if __name__ == "__main__":
    main()
