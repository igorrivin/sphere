"""Construct disjoint normal meridian disks after the four boundary edge collapses."""

from argparse import ArgumentParser
from itertools import combinations, permutations
from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_edge, save_slots, vertex,
)
from verify_relative_two_site_prisms import attach_comparison
from verify_two_pool_coned_cut_handlebody import build, R


def initial_colours(t, records):
    marked = {}
    for leaf, (_, roles, witness) in records.items():
        p, f, c = (vertex(t, roles[name]) for name in ("P", "F", "C"))
        i, op = witness["Y"]
        face = t.tetrahedron(i).triangle(op)
        n, = (face.vertex(j).index() for j in range(3) if face.vertex(j).index() not in (p, f))
        nr, = (face.edge(j).index() for j in range(3)
               if {face.edge(j).vertex(h).index() for h in (0, 1)} == {p, n})
        dirs = [edge for edge in t.edges()
                if {edge.vertex(j).index() for j in (0, 1)} == {p, c}]
        assert len(dirs) == 2
        shores = []
        for direction in dirs:
            corners = set()
            for em in direction.embeddings():
                tet = em.simplex()
                corners.update(tet.edge(3, j).index() for j in range(3))
            assert len(corners) == 5
            shores.append(corners)
        # The other spot is the one used by the four-edge boundary contraction.
        away, = (shore for shore in shores if nr not in shore)
        bit = 1 << ((leaf-1) // 2)
        assert away.isdisjoint(marked)
        marked.update(dict.fromkeys(away, bit))
    return {tet.description(): [marked.get(tet.edge(3, j).index(), 0) for j in range(3)] + [0]
            for tet in t.tetrahedra()}


def insert(values, key, value):
    assert key not in values or values[key] == value
    values[key] = value


def edge_colours(t, potentials):
    result = {}
    for tet in t.tetrahedra():
        if tet.description() not in potentials:
            continue
        local = potentials[tet.description()]
        for i, j in combinations(range(4), 2):
            insert(result, tet.edge(i, j).index(), local[i] ^ local[j])
    return result


def prism_extension(t, potentials, cap, old_size, stage):
    weights = edge_colours(t, potentials)
    ends = {}
    for (_, sign), (i, _, ports) in cap.items():
        tet = t.tetrahedron(i)
        for (name, _), corner in ports.items():
            insert(ends, (name, sign), tet.vertex(corner).index())
    vertical_pairs = {frozenset((ends[name, "+"], ends[name, "-"])) for name, sign in ends}
    old_size = int(old_size)
    for i in range(old_size, t.size()):
        tet = t.tetrahedron(i)
        tet.setDescription(f"{stage}.{i}")
        for a, b in combinations(range(4), 2):
            if frozenset((tet.vertex(a).index(), tet.vertex(b).index())) in vertical_pairs:
                insert(weights, tet.edge(a, b).index(), 0)
    # Every triangle carries a closed mod-two cochain. Values on each new
    # diagonal follow from its known edges in one of the face prisms.
    while len(weights) != t.countEdges():
        before = len(weights)
        for face in t.triangles():
            edges = [face.edge(j).index() for j in range(3)]
            unknown = [e for e in edges if e not in weights]
            if len(unknown) == 1:
                a = 0
                for e in edges:
                    a ^= weights.get(e, 0)
                weights[unknown[0]] = a
        assert len(weights) > before, "undetermined prism diagonal"
    for i in range(old_size, t.size()):
        tet = t.tetrahedron(i)
        potentials[tet.description()] = [0] + [weights[tet.edge(0, j).index()] for j in (1, 2, 3)]
    assert edge_colours(t, potentials) == weights


def disk_coordinates(t, potentials, genus):
    vectors = [[0] * (7*t.size()) for _ in range(genus)]
    for tet in t.tetrahedra():
        values = potentials[tet.description()]
        relative = [x ^ values[0] for x in values]
        bits = set(relative) - {0}
        if not bits:
            continue
        bit, = bits
        assert bit.bit_count() == 1, "two meridian systems use this tetrahedron"
        ones = [i for i, x in enumerate(relative) if x]
        zeroes = [i for i, x in enumerate(relative) if not x]
        if len(ones) == 2:
            position = 4 + R.quadSeparating[ones[0]][ones[1]]
        else:
            singleton, = (s for s in (ones, zeroes) if len(s) == 1)
            position = singleton[0]
        vectors[bit.bit_length()-1][7*tet.index()+position] = 1
    return vectors


def normal_disks(t, potentials, genus, check_cut, inventory=None):
    vectors = disk_coordinates(t, potentials, genus)
    for coordinates in vectors:
        surface = R.NormalSurface(t, R.NormalCoords.Standard, coordinates)
        assert surface.isConnected() and surface.isOrientable()
        assert surface.eulerChar() == 1 and surface.countBoundaries() == 1
    combined = [sum(row) for row in zip(*vectors)]
    assert max(combined) == 1
    if check_cut or inventory is not None:
        cut = R.NormalSurface(t, R.NormalCoords.Standard, combined).cutAlong()
        if check_cut:
            assert cut.isConnected() and cut.isBall()
        if inventory is not None:
            inventory.add((t.isoSig_EdgeDegrees(), cut.isoSig_EdgeDegrees()))
    return [sum(v) for v in vectors]


def check(order, check_cut=False, inventory=None):
    g = len(order)
    assert g > 0 and g % 2 == 0
    t, _, records = build(order, compression_data=True)
    for tet in t.tetrahedra():
        tet.setDescription(str(tet.index()))
    saved = {i: save_slots(t, rec) for i, rec in records.items()}
    potentials = initial_colours(t, records)
    assert len(edge_colours(t, potentials)) == t.countEdges()
    for i in range(1, g, 2):
        a, b = (restore_slots(t, saved[j]) for j in (i, i+1))
        b_id, p = vertex(t, a[1]["B"]), vertex(t, a[1]["P"])
        tet = t.tetrahedron(a[0][2][0])
        loc = {tet.vertex(j).index(): j for j in range(4)}
        pb = save_edge(tet.edge(loc[b_id], loc[p]))
        old_size = t.size()
        cap = attach_comparison(t, a, b)
        prism_extension(t, potentials, cap, old_size, i)
        daughters = restore_edges(pb, current_cells(t))
        path = boundary_bridge(t, vertex(t, a[1]["P"]), vertex(t, a[1]["C"]), daughters)
        for slot in path:
            e, = restore_edges(slot, current_cells(t))
            weights = edge_colours(t, potentials)
            assert weights[e] == 0, "the chosen normal disk crosses the edge to be collapsed"
            assert t.collapseEdge(t.edge(e))
            # The corner assignments on surviving tetrahedra define the descended map.
            assert len(edge_colours(t, potentials)) == t.countEdges()
    return t.size(), normal_disks(t, potentials, g//2, check_cut, inventory)


def packet_census(max_rank):
    for rank in range(1, max_rank + 1):
        odds = tuple(range(1, 2 * rank, 2))
        inventory = set()
        count = 0
        for evens in permutations(range(2, 2 * rank + 1, 2)):
            check(odds + evens, inventory=inventory)
            count += 1
        before = {source for source, _ in inventory}
        after = {ball for _, ball in inventory}
        for signature in after:
            assert R.Triangulation3.fromIsoSig(signature).isBall()
        print(f"rank {rank}: {count} orders, {len(before)} handlebodies, "
              f"{len(after)} cut balls", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int)
    parser.add_argument("--through", type=int, default=4)
    parser.add_argument("--check-cut", action="store_true")
    parser.add_argument("--packet-census", type=int, metavar="MAX_RANK",
                        help="fix the odd packet and vary all even orders, before and after cutting")
    args = parser.parse_args()
    if args.packet_census is not None:
        if args.order or args.packet_census < 1:
            parser.error("--packet-census needs a positive rank and no positional order")
        packet_census(args.packet_census)
    elif args.order:
        size, weights = check(args.order, args.check_cut)
        print(f"{size} tetrahedra; disk weights {weights}, total {sum(weights)}")
    else:
        count = 0
        shapes = set()
        for g in range(2, args.through+1, 2):
            for order in permutations(range(1, g+1)):
                size, weights = check(order, args.check_cut)
                shapes.add((size, tuple(weights)))
                count += 1
        print(f"{count} orders verified. Size and normal weights: {sorted(shapes)}")
