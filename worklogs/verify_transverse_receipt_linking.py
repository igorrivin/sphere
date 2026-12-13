"""Check the single transverse intersection of the registered path and an OW return disk."""

import argparse
from collections import defaultdict

from verify_coned_socket_history import numerical_flags
from verify_guard_binding_forest import make_star
from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_transverse_socket_edge import corner, rail_flags, source_spoke, write_edge
from verify_two_writes_in_a_cyclic_receiver import require


def numerical_side(tri, rail, mark, x, tip):
    """Return the true x-to-tip side of the prescribed triangle at the numerical rail."""
    cell, ends = rail
    axis = tri.tetrahedron(cell).edge(*ends)
    choices = set()
    for em in axis.embeddings():
        tet, p = em.simplex(), em.vertices()
        if (tet.index(), p[2]) != mark:
            continue
        at_x, = (i for i in (p[0], p[1]) if tet.vertex(i).index() == x)
        require(tet.vertex(p[2]).index() == tip, 'Numerical tip')
        choices.add((tet.triangle(p[3]).index(), tet.edge(at_x, p[2]).index()))
    choice, = choices
    return choice


def link_components(tri, tip, removed_faces):
    """Components of the dual triangle graph after cutting the link at its two equator edges."""
    components = {}
    for em in tri.vertex(tip).embeddings():
        start = (em.simplex().index(), em.vertex())
        if start in components:
            continue
        todo = [start]
        components[start] = start
        for c, k in todo:
            tet = tri.tetrahedron(c)
            for f in range(4):
                if f == k or tet.triangle(f).index() in removed_faces:
                    continue
                point = (tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)[k])
                if point not in components:
                    components[point] = start
                    todo.append(point)
    return components


def direction_component(tri, components, axis, tip):
    incident = set()
    for em in tri.edge(axis).embeddings():
        tet, perm = em.simplex(), em.vertices()
        k, = (v for v in (perm[0], perm[1]) if tet.vertex(v).index() == tip)
        incident.add(components[tet.index(), k])
    result, = incident
    return result


def check_probe(tri, source_gate, rail, spoke, foot_mark, target_mark, receipt):
    first, ends = receipt
    O, x, W, U = (source_gate.vertex(i).index() for i in range(4))
    K, G = (corner(tri, f) for f in (foot_mark, target_mark))
    require(len({O, x, W, U, K, G}) == 6, 'Six distinct physical vertices')
    tip_cell = tri.tetrahedron(first)
    printed = tip_cell.edge(*ends)
    require({printed.vertex(i).index() for i in (0, 1)} == {U, G}, 'Two registered print tips')
    c, a, b = spoke
    spoke_edge = tri.tetrahedron(c).edge(a, b)
    require({spoke_edge.vertex(i).index() for i in (0, 1)} == {K, U}, 'Registered source spoke')
    first_mark, second_mark = (numerical_side(tri, rail, f, x, v)
                               for f, v in ((foot_mark, K), (target_mark, G)))
    cycle = {printed.index(), spoke_edge.index(), first_mark[1], second_mark[1]}
    require(len(cycle) == 4, 'Four distinct edges of the closed probe')

    faces, rims, ou, wu = set(), set(), set(), set()
    pillow = set()
    for em in printed.embeddings():
        tet = em.simplex()
        require(tet.index() in (first, first + 1), 'The original two pillow tetrahedra')
        o, w, u, g = (next(k for k in range(4) if tet.vertex(k).index() == v) for v in (O, W, U, G))
        faces.add(tet.triangle(g).index())
        rims.add(tet.edge(o, w).index())
        ou.add(tet.edge(o, u).index())
        wu.add(tet.edge(w, u).index())
        pillow.add((tet.index(), u))
    require(len(pillow) == len(faces) == len(rims) == 2 and len(ou) == len(wu) == 1,
            'Embedded OWU disk with two different boundary OW edges')
    intrinsic_disk(tri, list(faces), list(rims))
    components = link_components(tri, U, faces)
    inside = direction_component(tri, components, printed.index(), U)
    outside = direction_component(tri, components, spoke_edge.index(), U)
    require(inside != outside and len(set(components.values())) == 2, 'Opposite germs at U')
    require({k for k, label in components.items() if label == inside} == pillow,
            'Exactly the two pillow sectors lie on the printed-edge side')
    return rims, {K, U, G, x}, U, len(components) - 2


def verify(width, jobs, slots):
    targets = list(range(width)) if slots is None else list(slots)
    tri, guard, receivers, resets, _, _, rail = make_star(width, targets)
    stock = dict(zip(targets, receivers))
    sample = tri.tetrahedron(next(iter(stock.values()))[0])
    working = sample.edge(0, 2).index()
    reserved = {}
    for target, reset in zip(targets, resets):
        for cell, _, (o, w, _) in reset[0]:
            if tri.tetrahedron(cell).edge(o, w).index() != working:
                require(target not in reserved, 'One private OW at each receiver')
                reserved[target] = cell, o, w
    require(len(reserved) == width, 'All receiver short edges identified')
    flags = defaultdict(list)
    for mark in rail_flags(tri, rail):
        flags[corner(tri, mark)].append(mark)
    clock = numerical_flags(tri, guard, rail)
    rows = []
    for source, target in jobs:
        require(source not in targets and target in targets, 'One source and one target slot')
        spoke, foot = source_spoke(tri, guard[source], flags)
        rows.append((spoke, foot, clock[target]))
    receipts = []
    for source, target in jobs:
        i = targets.index(target)
        receipts.append(write_edge(tri, guard[source], receivers[i], resets[i]))
    forest = defaultdict(set)
    probes = []
    for (source, _), (spoke, foot, target_mark), receipt in zip(jobs, rows, receipts):
        gate = tri.tetrahedron(guard[source][1])
        rims, nodes, U, exterior = check_probe(tri, gate, rail, spoke, foot, target_mark, receipt)
        a, b = rims
        require(b not in forest[a], 'Distinct physical return-bigon rims')
        forest[a].add(b)
        forest[b].add(a)
        probes.append((nodes, {gate.vertex(0).index(), gate.vertex(2).index(), U}, exterior))
    for i, (nodes, _, _) in enumerate(probes):
        for j, (_, disk, _) in enumerate(probes):
            if i != j:
                require(nodes.isdisjoint(disk), 'Off-diagonal probe misses the entire return disk')
    unseen = set(forest)
    ncomponents = 0
    while unseen:
        todo = [unseen.pop()]
        for v in todo:
            for w in forest[v] & unseen:
                todo.append(w)
                unseen.remove(w)
        ncomponents += 1
    require(ncomponents == 1 and len(forest) == 1 + len(jobs), 'Return rims form one tree')
    unavailable = {v for pair in jobs for v in pair}
    banks = dict(zip(targets, receivers))
    live = {tri.tetrahedron(banks.get(i, guard[i])[0]).edge(0, 2).index()
            for i in range(2 * width) if i not in unavailable}
    require(live <= set(forest), 'The tree covers all populated rails')
    untouched = {tri.tetrahedron(c).edge(o, w).index()
                 for target, (c, o, w) in reserved.items() if target not in unavailable}
    require(len(untouched) == width - len(jobs) and untouched.isdisjoint(forest),
            'The untouched short edges are distinct from each tree vertex')
    sample = tri.tetrahedron(guard[jobs[0][0]][1])
    pole, wing = (sample.vertex(i).index() for i in (0, 2))
    all_ow = {e.index() for e in tri.edges()
              if {e.vertex(0).index(), e.vertex(1).index()} == {pole, wing}}
    require(all_ow == untouched | set(forest), 'All final OW edges accounted for in this native stock')
    return len(forest), ncomponents, len(live), len(live & set(forest)), [row[2] for row in probes]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=3)
    parser.add_argument('--source', type=int, default=4)
    parser.add_argument('--target', type=int, default=1)
    parser.add_argument('--target-slots', type=int, nargs='+')
    parser.add_argument('--jobs', nargs='+', help='Disjoint permitted slot pairs s:r')
    args = parser.parse_args()
    jobs = [tuple(map(int, item.split(':'))) for item in args.jobs] if args.jobs else [(args.source, args.target)]
    vertices, components, live, covered, exterior = verify(args.width, jobs, args.target_slots)
    print(f'{len(jobs)} diagonal unit intersections, zero off diagonal; {vertices} OW edges in '
          f'{components} forest components, covering {covered}/{live} populated rails. '
          f'Exterior U-link triangle counts {exterior}.')
