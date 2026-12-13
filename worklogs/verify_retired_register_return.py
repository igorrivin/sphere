"""Fold a return disk away from a retired singleton page and test its source-rooted inverse."""

from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, permutations
from struct import Struct

from verify_coned_socket_history import read_clock
from verify_folding_an_embedded_bigon import R, fold_bigon
from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_separate_socket_registers import prepare_registers
from verify_transverse_socket_edge import corner, write_edge

CORNERS = tuple((1 << j,) for j in range(4))
FACET = Struct("<I4B")


@dataclass(frozen=True)
class ReturnCost:
    incident_cells: int
    subdivision_cells: int
    cap_faces: int
    disk_faces: int
    fold_cells: int

    @property
    def total_added(self):
        return 26 + self.subdivision_cells + self.fold_cells


def support(point):
    return point[0] if len(point) == 1 else point[0] | point[1]


def other(face):
    return [j for j in range(4) if j != face]


def stellar(cells, corners, point):
    pieces = []
    for cell in cells:
        if all(p in cell for p in corners):
            for p in corners:
                pieces.append(tuple(point if v == p else v for v in cell))
        else:
            pieces.append(cell)
    return pieces


class PageMesh:
    """Refine only tetrahedra incident to the three vertices of one physical face."""

    def __init__(self, tri, page):
        self.original = tri
        self.tri = R.Triangulation3()
        self.children = []
        self.sides = {}
        self.vertices = {page.vertex(i).index() for i in range(3)}
        self.edges = {page.edge(i).index() for i in range(3)}
        assert len(self.vertices) == len(self.edges) == 3
        self.page = page.index()
        self.level = set()
        self.affected = 0
        self.tri.newTetrahedra(tri.size())
        for tet in tri.tetrahedra():
            pieces = self.pieces(tet)
            row = [(tet.index() if i == 0 else self.tri.newTetrahedron().index(), cell)
                   for i, cell in enumerate(pieces)]
            self.children.append(row)
            interior = {}
            for k, cell in row:
                for f in range(4):
                    face = tuple(cell[j] for j in other(f))
                    mask = support(face[0]) | support(face[1]) | support(face[2])
                    key = frozenset(face)
                    if mask == 15:
                        if key in interior:
                            l, g, peer = interior.pop(key)
                            self.join(k, f, face, l, g, peer, lambda p: p)
                        else:
                            interior[key] = k, f, face
                    else:
                        old_face = (15 ^ mask).bit_length() - 1
                        assert mask.bit_count() == 3
                        self.sides[tet.index(), old_face, key] = k, f, face
            assert not interior
        for (parent, f, _), (k, u, face) in self.sides.items():
            tet = tri.tetrahedron(parent)
            adj, perm = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)
            if (parent, f) > (adj, perm[f]):
                continue
            move = tuple(sum(1 << perm[i] for i in range(4) if mask & (1 << i)) for mask in range(16))

            def mapped(point):
                return tuple(sorted(move[v] for v in point))

            peer = frozenset(mapped(p) for p in face)
            l, v, inverse = self.sides[adj, perm[f], peer]
            self.join(k, u, face, l, v, inverse, mapped)
        assert self.tri.isValid() and self.tri.isClosed() and self.tri.isConnected()
        for row in self.children:
            for k, cell in row:
                for f in range(4):
                    if all(len(cell[i]) == 2 for i in other(f)):
                        self.level.add(self.tri.tetrahedron(k).triangle(f).index())

    def join(self, k, u, face, l, v, peer, mapped):
        positions = dict(zip(peer, other(v)))
        p = [v] * 4
        for j, pt in zip(other(u), face):
            p[j] = positions[mapped(pt)]
        self.tri.tetrahedron(k).join(u, self.tri.tetrahedron(l), R.Perm4(*p))

    def pieces(self, tet):
        vertices = [tet.vertex(j).index() for j in range(4)]
        inside = [j for j in range(4) if vertices[j] in self.vertices]
        cells = [CORNERS]
        if not inside:
            return cells
        self.affected += 1
        assert len(set(vertices)) == 4
        # Remove all extra faces and parallel edges between the page vertices.
        names = {1 << j: (0, k) for j, k in enumerate(vertices)}
        for n in (3, 2):
            unwanted = []
            for face in combinations(inside, n):
                if n == 3:
                    f, = set(range(4)) - set(face)
                    key = tet.triangle(f).index()
                    good = key == self.page
                else:
                    key = tet.edge(*face).index()
                    good = key in self.edges
                if not good:
                    unwanted.append((key, face))
            for key, face in sorted(unwanted):
                mask = sum(1 << j for j in face)
                names[mask] = n - 1, key
                cells = stellar(cells, [CORNERS[j] for j in face], (mask,))
        # Split each original or newly exposed mixed edge, in one compatible order.
        positive = {CORNERS[j] for j in inside}
        mixed = {tuple(sorted((u[0], v[0]))) for cell in cells for u, v in combinations(cell, 2)
                 if (u in positive) != (v in positive)}

        def edge_key(pair):
            a, b = pair
            return tuple(sorted((names[a], names[b])))

        assert len({edge_key(e) for e in mixed}) == len(mixed)
        for a, b in sorted(mixed, key=edge_key):
            cells = stellar(cells, [(a,), (b,)], (a, b))
        return cells

    def occurrence(self, parent, points):
        for k, cell in self.children[parent]:
            if all(p in cell for p in points):
                return k, [cell.index(p) for p in points]
        raise AssertionError('Missing subsimplex in the refined parent')

    def old_disk(self, parents):
        outside, inside = set(), set()
        for par, f in parents:
            tet = self.original.tetrahedron(par)
            positive = {CORNERS[j] for j in range(4) if tet.vertex(j).index() in self.vertices}
            for k, cell in self.children[par]:
                for g in range(4):
                    face = [cell[j] for j in other(g)]
                    if any(support(p) & (1 << f) for p in face):
                        continue
                    collection = inside if any(p in positive for p in face) else outside
                    collection.add(self.tri.tetrahedron(k).triangle(g).index())
        return outside, inside


def incidences(tri, faces):
    result = defaultdict(set)
    for f in faces:
        face = tri.triangle(f)
        for j in range(3):
            result[face.edge(j).index()].add(f)
    return result


def disk_vertices(tri, faces):
    return {tri.triangle(f).vertex(j).index() for f in faces for j in range(3)}


def cut_level(tri, level, equator, puncture):
    by_edge = incidences(tri, level)
    assert all(len(row) == 2 for row in by_edge.values())
    assert equator <= by_edge.keys()
    adjacent = defaultdict(set)
    for edge, row in by_edge.items():
        if edge not in equator:
            a, b = row
            adjacent[a].add(b)
            adjacent[b].add(a)
    unseen = set(level)
    caps = []
    while unseen:
        component = set()
        stack = [unseen.pop()]
        while stack:
            f = stack.pop()
            component.add(f)
            new = adjacent[f] & unseen
            unseen.difference_update(new)
            stack.extend(new)
        intrinsic_disk(tri, component, equator)
        caps.append(component)
    assert len(caps) == 2
    rims = {tri.edge(e).vertex(j).index() for e in equator for j in range(2)}
    assert disk_vertices(tri, caps[0]) & disk_vertices(tri, caps[1]) == rims
    clean, = [cap for cap in caps if puncture not in disk_vertices(tri, cap)]
    return clean


def printed_page(host, source, target):
    tri = host.tri
    raw = host.guards[source[0]][source[1]]
    first, ends = write_edge(tri, raw, *host.receivers[target])
    bank, slot = target
    axis_cell, axis = host.rails[bank]
    flag = host.slots[bank][slot]
    edge = tri.tetrahedron(axis_cell).edge(*axis)
    em, = [e for e in edge.embeddings() if (e.simplex().index(), e.vertices()[2]) == flag]
    page = em.simplex().triangle(em.vertices()[3])
    target_tip = corner(tri, flag)
    gate = tri.tetrahedron(raw[1])
    O, W, U = (gate.vertex(j).index() for j in (0, 2, 3))
    parents = []
    for k in (first, first + 1):
        cell = tri.tetrahedron(k)
        u, = [j for j in range(4) if cell.vertex(j).index() == U]
        assert set(cell.vertex(j).index() for j in other(u)) == {O, W, target_tip}
        parents.append((k, u))
    return page, parents, first, ends, (O, W, U, target_tip)


def detour(host, source, target):
    """Apply the print to host.tri; return the new, refined sphere and both surviving edge flags."""
    assert source[0] != target[0] and len(host.slots[target[0]]) == 1
    original_size = host.tri.size()
    page, parents, first, ends, old = printed_page(host, source, target)
    assert host.tri.size() == original_size + 26
    mesh = PageMesh(host.tri, page)
    assert mesh.vertices & set(old) == {old[3]}
    tri = mesh.tri
    before = tri.size()
    k, (mid,) = mesh.occurrence(first, [tuple(sorted(1 << i for i in ends))])
    puncture = tri.tetrahedron(k).vertex(mid).index()
    outside, inside = mesh.old_disk(parents)
    equator = {e for e, fl in incidences(tri, inside).items() if len(fl) == 1}
    intrinsic_disk(tri, inside, equator)
    cap = cut_level(tri, mesh.level, equator, puncture)
    disk = outside | cap
    rims = {e for e, fl in incidences(tri, disk).items() if len(fl) == 1}
    intrinsic_disk(tri, disk, rims)
    assert len(rims) == 2
    poles = [tri.edge(next(iter(rims))).vertex(j).index() for j in (0, 1)]
    legflags = [mesh.occurrence(first, [CORNERS[i], tuple(sorted(1 << j for j in ends))])
                for i in ends]
    printed_vertices = {tri.tetrahedron(c).vertex(i).index() for c, pair in legflags for i in pair}
    assert len(printed_vertices) == 3 and printed_vertices.isdisjoint(disk_vertices(tri, disk))
    fold_bigon(tri, list(disk), *poles)
    legs = [tri.tetrahedron(c).edge(*pair) for c, pair in legflags]
    assert legs[0] != legs[1]
    endpoints = [{e.vertex(i).index() for i in (0, 1)} for e in legs]
    assert len(endpoints[0] | endpoints[1]) == 3
    target_corner, = [i for i in ends if host.tri.tetrahedron(first).vertex(i).index() == old[3]]
    gcell, (gcorner,) = mesh.occurrence(first, [CORNERS[target_corner]])
    g = tri.tetrahedron(gcell).vertex(gcorner).index()
    assert g in endpoints[0] ^ endpoints[1]
    page_em = page.embedding(0)
    pc, points = mesh.occurrence(page_em.simplex().index(), [CORNERS[i] for i in other(page_em.face())])
    pf, = set(range(4)) - set(points)
    target_on_page, = [point for point in points if corner(tri, (pc, point)) == g]
    mesh.retired_page = pc, pf, target_on_page
    c, a, _ = host.spokes[source]
    assert c == mesh.children[c][0][0] and mesh.children[c][0][1] == CORNERS
    assert corner(tri, (c, a)) in (endpoints[0] ^ endpoints[1]) - {g}
    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isConnected()
    mesh.cost = ReturnCost(mesh.affected, before - host.tri.size(), len(cap), len(disk),
                           tri.size() - before)
    assert mesh.cost.fold_cells == 2 * (mesh.cost.disk_faces + 2)
    assert tri.size() == original_size + mesh.cost.total_added
    return mesh, legflags


def rooted_table(tri, root):
    """Return the complete face table in the order forced by an ordered parameter tetrahedron."""
    identity = (0, 1, 2, 3)
    queue = [(root, identity)]
    known = {root: (0, identity)}
    table = bytearray()
    for cell, corners in queue:
        tetrahedron = tri.tetrahedron(cell)
        for face in corners:
            adjacent = tetrahedron.adjacentTetrahedron(face).index()
            gluing = tetrahedron.adjacentGluing(face)
            transported = tuple(gluing[j] for j in corners)
            if adjacent not in known:
                known[adjacent] = len(queue), transported
                queue.append((adjacent, transported))
            number, order = known[adjacent]
            table.extend(FACET.pack(number, *(order.index(j) for j in transported)))
    assert len(queue) == tri.size()
    return bytes(table)


def run_order(order):
    width = len(order)
    host = prepare_registers([width] + [1] * width, [(i + 1, 0) for i in range(width)])
    initial = host.tri.size()
    paths = []
    retired_pages = []
    costs = []
    for source, target in enumerate(order):
        mesh, legs = detour(host, (0, source), (target + 1, 0))
        assert all(mesh.children[cell] == [(cell, CORNERS)] for old in paths for cell, _ in old)
        assert all(mesh.children[cell] == [(cell, CORNERS)] for cell, _, _ in retired_pages)
        paths.append(legs)
        retired_pages.append(mesh.retired_page)
        host.tri = mesh.tri
        costs.append(mesh.cost)
        for position, path in enumerate(paths):
            ends = [{host.tri.tetrahedron(c).vertex(i).index() for i in pair} for c, pair in path]
            cell, shoulder, foot = host.spokes[0, position]
            assert len(ends[0] | ends[1]) == 3
            page_cell, face, target_vertex = retired_pages[position]
            assert target_vertex != face
            assert ends[0] ^ ends[1] == {corner(host.tri, (cell, shoulder)),
                                         corner(host.tri, (page_cell, target_vertex))}
            assert corner(host.tri, (cell, foot)) == corner(host.tri, host.slots[0][position])
    assert read_clock(host.tri, host.rails[0], set(host.slots[0]), *host.slots[0][:2]) == host.slots[0]
    assert host.tri.size() == initial + sum(cost.total_added for cost in costs)
    return rooted_table(host.tri, host.rails[0][0]), initial, costs


def check_orders(width):
    reference = None
    count = 0
    for order in permutations(range(width)):
        table, initial, costs = run_order(order)
        assert all(cost == ReturnCost(291, 1295, 416, 420, 844) for cost in costs)
        if reference is None:
            reference = table
        assert table == reference
        count += 1
    print(f'{width} jobs, {count} target orders, one full rooted table; {initial} initial and '
          f'{len(reference) // (4 * FACET.size)} final tetrahedra. Each job has {costs[0]}.',
          flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, choices=(2, 3), default=2)
    for width in range(2, parser.parse_args().through + 1):
        check_orders(width)
