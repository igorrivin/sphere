"""Construct disjoint numerical registers for writes between sheets of a slit sphere."""

from collections import defaultdict
from dataclasses import dataclass

from verify_coned_socket_history import read_clock
from verify_guard_binding_forest import R, attach, signed_banks
from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_mixed_cyclic_guard import prepare_mixed, sheet, subdivide_ear
from verify_transverse_receipt_linking import direction_component, link_components, numerical_side
from verify_transverse_socket_edge import corner, rail_flags, source_spoke, write_edge
from verify_two_writes_in_a_cyclic_receiver import require


@dataclass
class Registers:
    tri: object
    guards: list
    receivers: dict
    rails: list
    slots: list
    spokes: dict


def install_receiver(tri, cell, template, mirrored=False):
    satellite, banks, local, cuts, _ = template
    off = tri.size()
    tri.insertTriangulation(satellite)
    anchor, (o, x, w, z) = banks[0]
    receiver = tuple(off + k for k in local[0][0])
    disks = [((cell, 3, (0, 1, 2)), (off + anchor, z, (o, x, w))),
             ((cell, 1, (0, 2, 3)), (receiver[0], 1, (0, 2, 3)))]
    if mirrored:
        # Reverse the choice of shore on both triangles of this same slit disk.
        pairs = [(signed_banks(tri, a), signed_banks(tri, b)) for a, b in disks]
        for left, right in pairs:
            for row in (left, right):
                _, j, p = row[0]
                tri.tetrahedron(j).unjoin(p[3])
        for left, right in pairs:
            for (_, j, p), (_, k, q) in zip(left, right):
                tri.tetrahedron(j).join(p[3], tri.tetrahedron(k), R.Perm4(*(q[p.index(v)] for v in range(4))))
        require(tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected(), 'Mirrored socket')
    else:
        attach(tri, disks)
    tet = tri.tetrahedron(cell)
    degree = 9 if mirrored else 7
    _, _, copied = subdivide_ear(tri, tet.edge(0, 1).index(), tet.vertex(0).index(),
                                 tet.vertex(1).index(), degree)
    rows = [[], [], []]
    for base, (o, x, w, z) in cuts:
        near, far = off + base, copied[off + base]
        rows[0].append((near, z, (o, w, x)))
        rows[1].append((far, x, (w, z, o)))
        rows[2].append((far, o, (x, w, z)))
    return receiver, rows


def prepare_registers(widths, target_slots):
    """Coordinates are zero-based (sheet, slot). True-edge flags survive an ordinary write."""
    widths = tuple(widths)
    targets = set(target_slots)
    require(widths and all(w > 0 for w in widths), 'Positive register widths')
    require(all(0 <= i < len(widths) and 0 <= j < widths[i] for i, j in targets),
            'Target coordinates lie on their sheets')
    tri, ears, _, axes = prepare_mixed([(1, width) for width in widths])
    guards = [stock[1:] for stock in ears]
    receivers = {}
    if targets:
        template = sheet(1, 2)
        for bank, slot in sorted(targets):
            receivers[bank, slot] = install_receiver(tri, guards[bank][slot][0], template)

    rails, slots, spokes = [], [], {}
    for bank, (cell, (o, x)) in enumerate(axes):
        original = tri.tetrahedron(cell)
        if original.vertex(o) != tri.tetrahedron(guards[bank][0][0]).vertex(0):
            o, x = x, o
        by_tip = defaultdict(list)
        for flag in rail_flags(tri, (cell, (o, x))):
            by_tip[corner(tri, flag)].append(flag)
        tips = []
        for index, ear in enumerate(guards[bank]):
            if (bank, index) in targets:
                marks = by_tip[tri.tetrahedron(ear[0]).vertex(3).index()]
                require(len(marks) == 8, 'Eight occurrences of the target tip')
                tips.append(marks[0])
            else:
                spoke, mark = source_spoke(tri, ear, by_tip)
                spokes[bank, index] = spoke
                tips.append(mark)

        degree = 39 * widths[bank] + 2
        _, _, copied = subdivide_ear(tri, original.edge(o, x).index(),
                                     original.vertex(o).index(), original.vertex(x).index(), degree)
        middle = tri.tetrahedron(copied[cell])
        subdivide_ear(tri, middle.edge(o, x).index(), middle.vertex(o).index(),
                      middle.vertex(x).index(), degree)
        rail = copied[cell], (o, x)
        rails.append(rail)
        by_tip.clear()
        for flag in rail_flags(tri, rail):
            by_tip[corner(tri, flag)].append(flag)
        row = [by_tip[corner(tri, (copied[k], h))][0] for k, h in tips]
        slots.append(row)
    host = Registers(tri, guards, receivers, rails, slots, spokes)
    require(tri.size() == 366 * sum(widths) + 300 * len(widths) + 877 * len(targets),
            'Exact volume with receivers and two subdivisions per register')
    verify_registers(host)
    return host


def verify_registers(host):
    tri = host.tri
    sample = tri.tetrahedron(host.guards[0][0][0])
    occupied = {sample.vertex(j).index() for j in range(3)}
    for (cell, ends), row in zip(host.rails, host.slots):
        tet = tri.tetrahedron(cell)
        vertices = {tet.vertex(k).index() for k in ends} | {corner(tri, mark) for mark in row}
        require(len(vertices) == 2 + len(row) and occupied.isdisjoint(vertices),
                'Selected triangular books have disjoint vertices and omit the three poles')
        occupied.update(vertices)
        require(set(row) <= set(rail_flags(tri, (cell, ends))), 'Numerical triangles meet the real rail')
        if len(row) > 1:
            require(read_clock(tri, (cell, ends), set(row), *row[:2]) == row, 'Rooted slot order')
    require(tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable(), 'Valid closed host')


def check_two_docks(host, source, target, spare_source, spare_target, receipt):
    """Linking with both unused raw ears connected to their own registered feet."""
    tri = host.tri
    source_bank, s = source
    target_bank, _ = target
    require(source_bank != target_bank and len({source, target, spare_source, spare_target}) == 4,
            'One write and two fresh docks')
    require(spare_source[0] == source_bank and spare_target[0] == target_bank,
            'Each register retains its own dock')
    gate = tri.tetrahedron(host.guards[source_bank][s][1])
    O, x, W, U = (gate.vertex(k).index() for k in range(4))
    printed_tet, ends = receipt
    printed = tri.tetrahedron(printed_tet).edge(*ends)
    cycle = []

    def add_edge(edge):
        cycle.append((edge.index(), {edge.vertex(i).index() for i in (0, 1)}))

    def add_spoke(coordinate):
        cell, a, b = host.spokes[coordinate]
        add_edge(tri.tetrahedron(cell).edge(a, b))

    def add_numeric(coordinate):
        bank, slot = coordinate
        rail = host.rails[bank]
        q = corner(tri, (rail[0], rail[1][0]))
        mark = host.slots[bank][slot]
        _, edge = numerical_side(tri, rail, mark, q, corner(tri, mark))
        add_edge(tri.edge(edge))

    def add_dock(coordinate):
        bank, slot = coordinate
        tet = tri.tetrahedron(host.guards[bank][slot][1])
        require(tet.vertex(1).index() == x, 'The two unused dock triangles retain their common x')
        add_edge(tet.edge(1, 3))

    add_edge(printed)
    add_numeric(target)
    add_numeric(spare_target)
    add_spoke(spare_target)
    add_dock(spare_target)
    add_dock(spare_source)
    add_spoke(spare_source)
    add_numeric(spare_source)
    add_numeric(source)
    add_spoke(source)
    vertices = [next(iter(nodes & cycle[(i+1) % len(cycle)][1]))
                for i, (_, nodes) in enumerate(cycle)]
    require(len(set(vertices)) == len(vertices) == len({edge for edge, _ in cycle}),
            'Ten distinct vertices and ten true edges form a simple closed path')
    require(U in vertices and {O, W}.isdisjoint(vertices), 'The cycle meets the two pillow faces only at U')

    faces, rim = set(), set()
    for em in printed.embeddings():
        tet = em.simplex()
        positions = {tet.vertex(k).index(): k for k in range(4)}
        g, = set(range(4)) - {positions[v] for v in (O, W, U)}
        faces.add(tet.triangle(g).index())
        rim.add(tet.edge(positions[O], positions[W]).index())
    require(len(faces) == len(rim) == 2, 'Pillow return bigon')
    intrinsic_disk(tri, list(faces), list(rim))
    sectors = link_components(tri, U, faces)
    require(len(set(sectors.values())) == 2, 'The return disk separates the link of U')
    require(direction_component(tri, sectors, printed.index(), U)
            != direction_component(tri, sectors, cycle[-1][0], U), 'Opposite germs at the single crossing')
    return len(cycle)


if __name__ == '__main__':
    sample = prepare_registers([3, 2, 2], [(1, 0), (2, 0)])
    receipt = write_edge(sample.tri, sample.guards[0][1], *sample.receivers[1, 0])
    verify_registers(sample)
    length = check_two_docks(sample, (0, 1), (1, 0), (0, 0), (1, 1), receipt)
    print(f'{sample.tri.size()} tetrahedra after a cross-register write. '
          f'The two spare docks close a {length}-edge path with one transverse intersection.')
