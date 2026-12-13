"""Check the relative ball diagram, direct cyclic gluing, and its compact resolution."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import replace
from itertools import permutations

from verify_two_pool_coned_cut_handlebody import R
from verify_unfolded_station_links import assemble_unfolded, make_packet, ribbon_genus


def port_chart(packet):
    ports = {}
    for (key, facet), (index, change) in packet.ports.items():
        member, sign, bank, _ = key
        assert facet == 0
        ports[bank, member, sign] = (index, change)
    return ports


def verify_relative_ball(packet, ports):
    t = packet.triangulation
    assert t.size() == 376 and t.isBall()
    vertices, edges, faces = {}, {}, {}
    for key, (index, change) in ports.items():
        tet = t.tetrahedron(index)
        vertices[key] = tuple(tet.vertex(change[k]).index() for k in (1, 2, 3))
        edges[key] = tuple(tet.edge(change[a], change[b]).index()
                           for a, b in ((1, 2), (2, 3), (3, 1)))
        face = tet.triangle(change[0])
        assert face.isBoundary()
        faces[key] = face.index()
    assert len(set(faces.values())) == 6
    x0, x1 = ('X', 1, -1), ('X', 2, 1)
    assert vertices[x0] == vertices[x1] and len(set(vertices[x0])) == 3
    assert edges[x0][1:] == edges[x1][1:] and edges[x0][0] != edges[x1][0]
    y = {(j, s): ('Y', j, s) for j in (1, 2) for s in (-1, 1)}
    assert set(vertices[x0]).isdisjoint(v for k in y.values() for v in vertices[k])
    assert len({vertices[k][0] for k in y.values()}) == 1
    assert len({vertices[k][2] for k in y.values()}) == 1
    assert len({v for k in y.values() for v in vertices[k]}) == 4
    assert len({edges[k][0] for k in y.values()}) == 4
    for j in (1, 2):
        assert vertices[y[j, -1]] == vertices[y[j, 1]]
        assert edges[y[j, -1]][1] == edges[y[j, 1]][1]
        assert edges[y[j, -1]][2] == edges[y[3-j, 1]][2]
    assert edges[y[1, -1]][2] != edges[y[2, -1]][2]

    boundary = {f.index(): f for f in t.triangles() if f.isBoundary()}
    for k in y.values():
        del boundary[faces[k]]
    adjacent = defaultdict(set)
    for i, f in boundary.items():
        for a in range(3):
            adjacent[f.edge(a).index()].add(i)
    pending = set(boundary)
    regions = {}
    while pending:
        region = set()
        todo = [pending.pop()]
        while todo:
            i = todo.pop()
            region.add(i)
            for a in range(3):
                new = pending & adjacent[boundary[i].edge(a).index()]
                pending.difference_update(new)
                todo.extend(new)
        rim = {e for e, owners in adjacent.items() if len(owners & region) == 1}
        member, = (j for j in (1, 2) if rim == {edges[y[j, s]][0] for s in (-1, 1)})
        assert member not in regions
        regions[member] = region
    assert set(regions) == {1, 2}
    assert {faces[x0], faces[x1]} <= regions[2]
    return {j: len(v) for j, v in regions.items()}


def assemble_without_root(order, packet, ports):
    n = len(order)
    assert n >= 2 and n % 2 == 0 and sorted(order) == list(range(1, n+1))
    r = n // 2
    tri = R.Triangulation3()
    width = packet.triangulation.size()
    for _ in range(r):
        tri.insertTriangulation(packet.triangulation)

    def glue(k, key, other, other_key):
        i, a = ports[key]
        j, b = ports[other_key]
        tri.tetrahedron(k*width+i).join(a[0], tri.tetrahedron(other*width+j), b*a.inverse())

    for k in range(r):
        glue(k, ('X', 2, 1), (k+1) % r, ('X', 1, -1))
    for i, v in enumerate(order):
        w = order[(i+1) % n]
        glue((v-1)//2, ('Y', 1+(v-1)%2, 1), (w-1)//2, ('Y', 1+(w-1)%2, -1))
    return tri


def cone_on_packet_boundary(packet):
    """Keep the entire parameterized boundary of the verified ball for the compact checks."""
    tile = packet.triangulation
    boundary = tile.boundaryComponent(0)
    surface = boundary.build()
    cone = R.Triangulation3()
    cells = [cone.newTetrahedron() for _ in surface.triangles()]
    numbers = {boundary.triangle(i).index(): i for i in range(surface.size())}
    for t in surface.triangles():
        i = t.index()
        for f in range(3):
            j, p = t.adjacentTriangle(f).index(), t.adjacentGluing(f)
            if (i, f) < (j, p[f]):
                cells[i].join(f, cells[j], R.Perm4.extend(p))
    ports = {}
    for key, (i, change) in packet.ports.items():
        tet = tile.tetrahedron(i)
        facet = change[key[1]]
        chart = tet.triangleMapping(facet).inverse() * change
        assert chart[key[1]] == 3
        ports[key] = numbers[tet.triangle(facet).index()], chart
    assert cone.isBall() and cone.size() == surface.size()
    return replace(packet, triangulation=cone, ports=ports, daughters=(), annulus=(), disk=())


def check_resolution(tri, genus, handles, compact):
    assert tri.isConnected() and tri.isOrientable() and all(e.isValid() for e in tri.edges())
    special = [v for v in tri.vertices() if v.isIdeal() or not v.isValid()]
    if genus:
        assert sorted((v.linkEulerChar(), v.buildLink().countBoundaryComponents())
                      for v in special) == [(1-2*genus, 1), (2-2*genus, 0)]
        if not compact:
            return
        assert tri.truncateIdeal()
        expected_boundary = [2-2*(genus+handles), 2-2*genus]
    else:
        assert not special
        expected_boundary = [2-2*handles]
        if compact:
            # Removing an interior ball implements the smooth pole truncation up to PL type.
            tri.puncture()
            expected_boundary.append(2)
    assert tri.isValid() and not tri.isIdeal()
    assert sorted(b.eulerChar() for b in tri.boundaryComponents()) == expected_boundary
    if compact:
        tri.simplify()
        group = tri.homology()
        assert group.rank() == 2*genus+handles and group.countInvariantFactors() == 0


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, default=3)
    parser.add_argument('--compact', action='store_true', help='truncate and test one order per genus')
    args = parser.parse_args()
    packet = make_packet(refill=True)
    ports = port_chart(packet)
    print('Complementary disk sizes by member:', verify_relative_ball(packet, ports), flush=True)
    if args.compact:
        reduced = cone_on_packet_boundary(packet)
        reduced_ports = port_chart(reduced)
    genera = Counter()
    for even in permutations(range(2, 2*args.rank+1, 2)):
        order = tuple(range(1, 2*args.rank, 2)) + even
        genus = ribbon_genus(order)
        compact = args.compact and not genera[genus]
        loose = assemble_without_root(order, packet, ports)
        check_resolution(loose, genus, args.rank-1, False)
        if compact:
            small = assemble_without_root(order, reduced, reduced_ports)
            check_resolution(small, genus, args.rank-1, True)
            rooted, _ = assemble_unfolded(order, reduced)
            check_resolution(rooted, genus, args.rank, True)
            print(f'Checked compact resolutions at genus {genus}', flush=True)
        genera[genus] += 1
    print('Orders by genus:', sorted(genera.items()))
