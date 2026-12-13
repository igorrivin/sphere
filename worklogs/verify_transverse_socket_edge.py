"""Store disjoint noncrossing pairs of numbered slots as material edges in a sphere."""

from argparse import ArgumentParser
from collections import defaultdict

from verify_coned_socket_history import numerical_flags, read_clock
from verify_guard_binding_forest import make_star
from verify_padded_crossing_receiver_pairs import insert_pillow
from verify_two_writes_in_a_cyclic_receiver import (
    cross_pair, face_number, fold_bigon, reflect_quadrilateral, require, vertex,
)


def rail_flags(tri, rail):
    cell, ends = rail
    return [(em.simplex().index(), em.vertices()[2])
            for em in tri.tetrahedron(cell).edge(*ends).embeddings()]


def corner(tri, flag):
    return tri.tetrahedron(flag[0]).vertex(flag[1]).index()


def source_spoke(tri, ear, flags_by_tip):
    # The degree-four shoulder has exactly one neighbour away from the three poles.
    cell = tri.tetrahedron(ear[1])
    poles = {cell.vertex(j).index() for j in range(3)}
    shoulder = cell.vertex(3)
    spokes = {}
    for em in shoulder.embeddings():
        tet, a = em.simplex(), em.vertex()
        for b in range(4):
            if b != a and tet.vertex(b).index() not in poles:
                spokes[tet.edge(a, b).index()] = tet.index(), a, b
    require(len(spokes) == 1, 'Unique material source spoke')
    cell, a, b = next(iter(spokes.values()))
    tip = corner(tri, (cell, b))
    marks = flags_by_tip[tip]
    require(len(marks) == 1, 'Spoke foot has one numerical occurrence')
    return (cell, a, b), marks[0]


def check_sectors(tri, stock, arcs):
    outer = set()
    inner = set()
    for arc in arcs:
        if not arc:
            continue
        faces = {}
        axes = set()
        for i in arc:
            cell = tri.tetrahedron(stock[i][0])
            faces[cell.triangle(3).index()] = i
            axes.add(cell.edge(0, 2).index())
            inner.add(cell.edge(1, 2).index())
        require(len(axes) == 1, 'An entire open numerical interval shares OW')
        axis = axes.pop()
        require(axis not in outer, 'The two nonempty open intervals have different OW')
        outer.add(axis)
        order = []
        for em in tri.edge(axis).embeddings():
            face = em.simplex().triangle(em.vertices()[3]).index()
            if face in faces:
                order.append(faces[face])
        require(len(order) == len(arc) and arc[0] in order, 'Every unused gate occurs once')
        start = order.index(arc[0])
        rooted = order[start:] + order[:start]
        require(rooted in (arc, arc[:1] + arc[:0:-1]), 'Cyclic order along OW')
    require(len(inner) <= 1, 'All unused slots share xW')
    return [len(arc) for arc in arcs]


def write_edge(tri, raw, receiver, reset):
    source_side, target_side = (tri.tetrahedron(a[0]) for a in (raw, receiver))
    require(all(source_side.edge(j, 2) == target_side.edge(j, 2) for j in (0, 1)),
            'Fresh gates share both working rails')
    cross_pair(tri, (raw, receiver))
    outer, middle, inner = reset
    require(len({vertex(tri, flag, 1) for flag in outer}) == 2, 'The selected reset straddles')
    reflect_quadrilateral(tri, [outer])
    for flags in (middle, inner):
        fold_bigon(tri, [face_number(tri, flag) for flag in flags],
                   vertex(tri, flags[0], 0), vertex(tri, flags[0], 1))

    source_cell, target_cell = raw[1], receiver[0]
    source_side = tri.tetrahedron(source_cell)
    target_side = tri.tetrahedron(target_cell)
    require(source_side.edge(0, 2) == target_side.edge(0, 2), 'Both selected OWG faces share OW')
    require(source_side.adjacentTetrahedron(3) == target_side, 'The two faces flank one gate')
    flags = [(cell, 1, (0, 2, 3)) for cell in (source_cell, target_cell)]
    first = insert_pillow(tri, *flags)
    poles = {tri.tetrahedron(source_cell).vertex(j).index() for j in (0, 2)}
    ends = [j for j in range(4) if tri.tetrahedron(first).vertex(j).index() not in poles]
    require(len(ends) == 2, 'Transverse edge of the pillow')

    gate = [tri.tetrahedron(cell) for cell in raw]
    require(all(gate[0].vertex(j) == gate[1].vertex(j) for j in range(3)), 'Same ordered gate vertices')
    require(len({gate[0].vertex(j).index() for j in range(3)}) == 3, 'Embedded gate triangles')
    require(all(gate[0].edge(a, b) == gate[1].edge(a, b) for a, b in ((0, 1), (1, 2))),
            'The two triangles share exactly the Ox and xW sides')
    require(gate[0].edge(0, 2) != gate[1].edge(0, 2), 'Two different boundary sides OW')
    fold_bigon(tri, [cell.triangle(3).index() for cell in gate],
               gate[0].vertex(0).index(), gate[0].vertex(2).index())

    return first, ends


def verify(m, target_slots, jobs):
    require(m >= 1, 'Positive bank width')
    tri, guard, receivers, resets, _, _, rail = make_star(m, target_slots)
    require(tri.size() == 1453*m + 294, 'Initial stock size')
    reset_by_slot = dict(zip(target_slots, resets))
    stock = list(guard)
    for i, ear in zip(target_slots, receivers):
        stock[i] = ear
    clock = numerical_flags(tri, guard, rail)
    flags_by_tip = defaultdict(list)
    for flag in rail_flags(tri, rail):
        flags_by_tip[corner(tri, flag)].append(flag)
    spokes = {}
    for j, ear in enumerate(guard):
        if j not in reset_by_slot:
            spokes[j], clock[j] = source_spoke(tri, ear, flags_by_tip)
    require(read_clock(tri, rail, set(clock), *clock[:2]) == clock, 'Initial ordered slots')

    regions = [list(range(2*m))]
    prints = []
    for source, target in jobs:
        require(source in spokes and target in reset_by_slot, 'Source and target have the specified roles')
        candidates = [region for region in regions if source in region and target in region]
        require(len(candidates) == 1, 'Fresh endpoints in the same chord region')
        region = candidates[0]
        regions.remove(region)
        lo, hi = sorted((region.index(source), region.index(target)))
        regions.extend((region[lo+1:hi], region[hi+1:] + region[:lo]))
        prints.append(write_edge(tri, stock[source], stock[target], reset_by_slot[target]))
        check_sectors(tri, stock, regions)

    require(read_clock(tri, rail, set(clock), *clock[:2]) == clock, 'Final rooted numerical order')
    source_ends = {}
    for slot, (cell, a, b) in spokes.items():
        require(corner(tri, (cell, b)) == corner(tri, clock[slot]), 'Spoke reaches its numbered foot')
        tip = corner(tri, (cell, a))
        require(tip not in source_ends, 'Distinct source ends')
        source_ends[tip] = slot
    target_ends = {corner(tri, clock[slot]): slot for slot in target_slots}
    require(len(target_ends) == m and set(target_ends).isdisjoint(source_ends), 'Disjoint named banks')
    decoded = set()
    for cell, ends in prints:
        printed = tri.tetrahedron(cell).edge(*ends)
        v = {printed.vertex(j).index() for j in (0, 1)}
        source, = [source_ends[k] for k in v if k in source_ends]
        target, = [target_ends[k] for k in v if k in target_ends]
        decoded.add((source, target))
    require(len(decoded) == len(prints) and decoded == set(jobs), 'Unordered material-edge decoder')
    require(tri.size() == 1453*m + 294 + 26*len(jobs), 'Exact write cost')
    require(tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable(), 'Closed sphere chart')
    return tri, [len(region) for region in regions]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=4)
    parser.add_argument('--source', type=int, default=1)
    parser.add_argument('--target', type=int, default=2)
    parser.add_argument('--all-pairs', action='store_true')
    parser.add_argument('--target-slots', type=int, nargs='+', help='Numerical slots occupied by receivers')
    parser.add_argument('--jobs', nargs='+', help='Simultaneous pairs in numerical slot coordinates, e.g. 3:0 1:2')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    require(args.width >= 1, 'Positive bank size')
    targets = list(range(args.width)) if args.target_slots is None else args.target_slots
    sources = [i for i in range(2*args.width) if i not in targets]
    if args.jobs:
        require(not args.all_pairs, 'Choose a batch or all single-pair tests')
        batches = [[tuple(map(int, job.split(':'))) for job in args.jobs]]
    elif args.all_pairs:
        batches = ([(s, r)] for s in sources for r in targets)
    else:
        require(0 <= args.source < args.width and 0 <= args.target < args.width, 'Source and target bank ranks')
        batches = [[(sources[args.source], targets[args.target])]]
    for jobs in batches:
        tri, remaining = verify(args.width, targets, jobs)
        print(f'Pairs {jobs}, {tri.size()} tetrahedra, remaining region sizes {remaining}', flush=True)
        if args.recognise:
            tri.simplify()
            require(tri.isSphere(), 'Independent sphere recognition')
            print('Sphere recognised', flush=True)
