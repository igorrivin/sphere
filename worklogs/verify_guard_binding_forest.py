"""Check the four socket bank flags, the cut-link forest and the two detached local pieces."""

import argparse
from collections import defaultdict

from verify_mixed_cyclic_guard import R, sheet, subdivide_ear
from verify_padded_crossing_receiver_pairs import ordinary_gate
from verify_reflected_wing_bridge_strips import mates
from verify_two_writes_in_a_cyclic_receiver import (
    face_number, fold_bigon, reflect_quadrilateral, require, vertex,
)


def signed_banks(tri, flag):
    result = []
    for c, f, roles in mates(tri, flag):
        corners = (*roles, f)
        sign = tri.tetrahedron(c).orientation() * R.Perm4(*corners).sign()
        result.append((sign, c, corners))
    require({side[0] for side in result} == {-1, 1}, 'Both sides of a local socket face')
    return sorted(result)


def attach(tri, local_disks):
    prepared = []
    for left, right in local_disks:
        prepared.append((signed_banks(tri, left), signed_banks(tri, right)))
    for left, right in prepared:
        for bank in (left, right):
            _, cell, corners = bank[0]
            tri.tetrahedron(cell).unjoin(corners[3])
    for left, right in prepared:
        for (_, c, p), (_, j, q) in zip(reversed(left), right):
            tri.tetrahedron(c).join(p[3], tri.tetrahedron(j), R.Perm4(*(q[p.index(k)] for k in range(4))))
    require(tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable(), 'Socket gluing')


def make_star(m, target_slots=None):
    if target_slots is None:
        target_slots = list(range(m))
    require(len(target_slots) == m and len(set(target_slots)) == m
            and all(0 <= slot < 2*m for slot in target_slots), 'Distinct target slots')
    core, _, core_ears, _, rail = sheet(1, 2*m)
    sat, banks, local, cuts, _ = sheet(1, 2)
    tri = R.Triangulation3(core)
    core_cells = set(range(core.size()))
    guard = core_ears[1]
    data, resets, binding = [], [], {}
    for i, target in enumerate(target_slots):
        off = tri.size()
        tri.insertTriangulation(sat)
        c = guard[target][0]
        slot = (c, 1, (0, 2, 3))
        j, (o, x, w, z) = banks[0]
        ear = tuple(off+k for k in local[0][0])
        attach(tri, [((c, 3, (0, 1, 2)), (off+j, z, (o, x, w))),
                     (slot, (ear[0], 1, (0, 2, 3)))])
        cell = tri.tetrahedron(c)
        require(cell.vertex(3).index() == tri.tetrahedron(ear[0]).vertex(3).index(), 'Registered material tip')
        _, _, copies = subdivide_ear(tri, cell.edge(0, 1).index(), cell.vertex(0).index(),
                                     cell.vertex(1).index(), expected_degree=7)
        core_cells.update(b for a, b in copies.items() if a in core_cells)
        rows = [[], [], []]
        for j, (o, x, w, z) in cuts:
            lo, hi = off+j, copies[off+j]
            rows[0].append((lo, z, (o, w, x)))
            rows[1].append((hi, x, (w, z, o)))
            rows[2].append((hi, o, (x, w, z)))
        for k, flag in enumerate(mates(core, slot)):
            guard_flag, data_flag = mates(tri, flag)
            binding[i, 'g', k] = guard_flag
            binding[i, 'b', k] = data_flag
        data.append(ear)
        resets.append(rows)
    return tri, guard, data, resets, binding, core_cells, rail


def full_table(tri, binding):
    reverse = {flag[:2]: label for label, flag in binding.items()}
    return {label: reverse[mates(tri, flag)[1][:2]] for label, flag in binding.items()}


def check_forest(tri, binding):
    adjacency = defaultdict(set)
    edges = set()
    for flag in binding.values():
        c, _, (o, w, g) = flag
        tet = tri.tetrahedron(c)
        a, b = (tet.edge(o, j).index() for j in (w, g))
        adjacency[a].add(b)
        adjacency[b].add(a)
        edges.add(face_number(tri, flag))
    components = 0
    remaining = set(adjacency)
    while remaining:
        components += 1
        queue = [remaining.pop()]
        for a in queue:
            todo = remaining & adjacency[a]
            remaining -= todo
            queue.extend(todo)
    require(len(edges) == len(adjacency)-components, 'Binding sides form a forest in the sphere link of O')


def cut_pieces(tri, guard, data, binding, core, targets):
    opened = {flag[:2] for flag in binding.values()}
    for i, r in enumerate(targets):
        for c in (*guard[len(data)+i], *data[r]):
            opened.add((c, 3))
    names = {flag[0]: (i, 'b', k) for (i, name, k), flag in binding.items() if name == 'b'}
    terminals = {(c, 3): (i, 'a', k) for i, ear in enumerate(data) for k, c in enumerate(ear)}
    unvisited = set(range(tri.size())) - core
    inventories = []
    while unvisited:
        todo = [unvisited.pop()]
        outside = set()
        ports = set()
        for c in todo:
            if c in names:
                ports.add(names[c])
            if (c, 3) in terminals:
                ports.add(terminals[c, 3])
            tet = tri.tetrahedron(c)
            for f in range(4):
                if (c, f) in opened:
                    continue
                j = tet.adjacentTetrahedron(f).index()
                if j in core:
                    outside.add((j, tet.adjacentGluing(f)[f]))
                elif j in unvisited:
                    unvisited.remove(j)
                    todo.append(j)
        inventories.append((len(todo), len(outside), ports))
    plugs = [p for p in inventories if p == (10, 2, set())]
    bodies = [p for p in inventories if p[:2] == (878, 0)]
    require(len(plugs) == len(bodies) == len(data) and len(inventories) == 2*len(data), 'Ten/878 cell split')
    for i in range(len(data)):
        require((878, 0, {(i, a, b) for a in ('a', 'b') for b in (0, 1)}) in bodies, 'Four receiver flags')


def run(targets):
    m = len(targets)
    tri, guard, data, resets, binding, core, _ = make_star(m)
    semantic = {flag[:2]: name for name, flag in binding.items()}
    check_forest(tri, binding)
    for k, r in enumerate(targets):
        old = full_table(tri, binding)
        gates = [(c, 3, (0, 1, 2)) for c in (guard[m+k][0], data[r][0])]
        length = ordinary_gate(tri, gates, [list(binding.values()), []])
        new = full_table(tri, binding)
        check_forest(tri, binding)
        outer, middle, inner = resets[r]
        require(len({vertex(tri, f, 1) for f in outer}) == 2, 'Fresh outer socket straddles')
        reflect_quadrilateral(tri, [outer])
        for pair in (middle, inner):
            fold_bigon(tri, [face_number(tri, f) for f in pair], vertex(tri, pair[0], 0), vertex(tri, pair[0], 1))
        require(full_table(tri, binding) == new, 'Restorations preserve the complete binding table')
        require(len(semantic) == 4*m, 'Distinct registered bank occurrences')
        check_forest(tri, binding)
        print(f'Source {m+k}, target {r}, {length} strip faces, {sum(old[a] != new[a] for a in old)} changed banks')
    cut_pieces(tri, guard, data, binding, core, targets)
    if tuple(targets) == (1, 0, 2):
        table = full_table(tri, binding)
        for group in ('g', 'b'):
            for side in (0, 1):
                require(table[0, group, side] == (1, group, 1-side), 'Reversed pair on both banks')
    print(f'{m} anonymous 878-tetrahedron bodies and {m} ten-tetrahedron guard plugs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--targets', nargs='+', type=int, default=[1, 0, 2])
    args = parser.parse_args()
    require(sorted(args.targets) == list(range(len(args.targets))) and args.targets, 'Nonempty permutation')
    run(args.targets)
