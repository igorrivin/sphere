"""Read the two actual sensor rails and the inner daughters of consecutive-pair pillows."""

import argparse
from collections import defaultdict
from itertools import count

from verify_private_bridge_tree_fillings import FaceTable, cyclic_equal, edges_between, physical_face
from verify_target_transport_of_the_connector_bridge import ConnectorPacket, refan_cap_prefix, two_direction_book
from verify_two_transfers_at_a_paired_source import close, install, path


def true_rail(tri, flag):
    tet, a, b = flag
    return tri.tetrahedron(tet).edge(a, b).index()


def face_rail(face, a, b):
    return face[0], face[2][a], face[2][b]


def directions(table, sensor, bridges):
    graph, role = defaultdict(list), {}
    for c, rails in [(sensor, None), *bridges.items()]:
        for face in table.lookup((1, 5, c)):
            if rails is not None and table.edge_id(face, 5, c) not in rails:
                continue
            x, y = table.edge_id(face, 1, 5), table.edge_id(face, 1, c)
            graph[x].append((y, face))
            graph[y].append((x, face))
            role[x], role[y] = 5, c
    return graph, role


def read_circle(tri, axis, flags):
    names = {tri.tetrahedron(t).triangle(k).index(): tag for tag, (t, k) in flags.items()}
    assert len(names) == len(flags)
    result = []
    for em in tri.edge(true_rail(tri, axis)).embeddings():
        f = em.simplex().triangle(em.vertices()[3]).index()
        if f in names:
            result.append(names[f])
    assert len(result) == len(flags)
    return result


def verify_split_spent(tri, table, spent, f1, c, s, d, w, x):
    """Build both pillows on consecutive halves of the spent axis and check their sides."""
    from verify_paired_hole_cap_union import split_native

    axis = table.edge_id(spent, 1, 5)
    images = {}
    mesh, _ = split_native(tri, tri.edge(axis), record_images=images)
    refs = {}
    for index, children in images.items():
        original = tri.tetrahedron(index)
        for child, corners in children:
            for k, corner in enumerate(corners):
                name = x if corner == 4 else table.names[original.vertex(corner).index()]
                refs[name] = child.index(), k

    def mapped_edge(flag):
        cell, a, b = flag
        child, corners = next((t, labels) for t, labels in images[cell] if a in labels and b in labels)
        return child.edge(corners.index(a), corners.index(b)).index()

    physical = FaceTable(mesh, refs)
    for end, left, right in [(1, c, s), (5, d, w)]:
        first, = physical.lookup((end, x, left))
        second, = physical.lookup((end, x, right))
        assert mesh.move02(*physical.site(first, end, x), *physical.site(second, end, x))
        physical = FaceTable(mesh, refs)
    c_face, = physical.lookup((x, 5, c))
    s_face, = physical.lookup((x, 5, s))
    top, = physical.lookup((x, c, s))
    assert physical.edge_id(c_face, c, x) == physical.edge_id(top, c, x)
    assert physical.edge_id(s_face, s, x) == physical.edge_id(top, s, x)
    assert physical.edge_id(c_face, c, 5) == mapped_edge(face_rail(spent, c, 5))
    assert physical.edge_id(s_face, s, 5) == mapped_edge(f1)
    daughters = {physical.edge_id(f, x, 5) for f in (c_face, s_face)}
    assert len(daughters) == 2
    disk = physical.lookup((x, 5, d))
    assert len(disk) == 2 and {physical.edge_id(f, x, 5) for f in disk} == daughters
    for label in (x, 5):
        assert len({physical.edge_id(f, label, d) for f in disk}) == 1

    # The two disk faces cut the vertex link of D into sectors. Locate both readout edges.
    blocked = {mesh.tetrahedron(f[0]).triangle(f[1]).index() for f in disk}
    components = {}
    for cell in mesh.tetrahedra():
        roles = [physical.names[cell.vertex(k).index()] for k in range(4)]
        if d not in roles or cell.index() in components:
            continue
        label = cell.index()
        stack = [cell]
        while stack:
            current = stack.pop()
            if current.index() in components:
                continue
            components[current.index()] = label
            for k in range(4):
                if physical.names[current.vertex(k).index()] != d and current.triangle(k).index() not in blocked:
                    stack.append(current.adjacentTetrahedron(k))
    assert len(set(components.values())) == 2

    def sector(other):
        edge, = edges_between(mesh, physical, d, other)
        side, = {components[e.simplex().index()] for e in edge.embeddings()}
        return side

    assert sector(w) != sector(0)
    assert len(edges_between(mesh, physical, 0, w)) == 1
    assert mesh.isValid() and mesh.isClosed() and mesh.isSphere()
    print(f'Spent degree {tri.edge(axis).degree()}, distinct Xv rails, marked D–W and q–D in opposite sectors.')


def run(permutation, split_spent=None):
    n = len(permutation)
    assert n >= 2 and n % 2 == 0 and sorted(permutation) == list(range(n))
    assert split_spent is None or 0 <= split_spent < n
    tri, refs, sites = two_direction_book(3 * n + 3)
    packet, fresh = ConnectorPacket(), count(-1, -1)
    pos = [0, 1, 2 * n + 2]
    tri, table, s, head, start = install(tri, refs, sites, pos, packet, fresh)
    assert table.edge_id(head[0], 1, 5) == table.edge_id(head[-1], 1, 5)
    close(tri, refs, table, s, head, start, 0, sites[0], [], [], fresh)
    rails, printers, cap_visits = {}, [], []
    flags = [{}, {}]
    axes = None
    for i, target in enumerate(permutation):
        pos = [2 + 2 * i, 3 + 2 * i, 2 * n + 3 + target]
        tri, table, c, head, start = install(tri, refs, sites, pos, packet, fresh)
        allowed = {k: {true_rail(tri, f) for f in group} for k, group in rails.items()}
        graph, role = directions(table, s, allowed)
        nodes, tail = path(graph, table.edge_id(head[-1], 1, 5), table.edge_id(head[0], 1, 5))
        assert role[nodes[1]] == s
        if axes is None:
            axes = [face_rail(tail[k], 5, s) for k in range(2)]
        assert [true_rail(tri, a) for a in axes] == [table.edge_id(f, 5, s) for f in tail[:2]]
        h, base, length = close(tri, refs, table, c, head, start, pos[0], sites[pos[0]],
                                tail, [role[x] for x in nodes[:-1]], fresh)
        table = FaceTable(tri, refs)
        banks = [physical_face(tri, table, base + bank * length + 3, 3) for bank in range(2)]
        axes_v = [table.edge_id(f, 1, 5) for f in banks]
        future = set()
        for j in range(i + 1, n):
            tet = tri.tetrahedron(8 * (2 + 2 * j) + 1)
            corners = [k for k in range(4) if table.names[tet.vertex(k).index()] in (1, 5)]
            future.add(tet.edge(*corners).index())
        assert not future or (len(future) == 1 and future <= set(axes_v))
        bank = axes_v.index(next(iter(future))) if future else 0
        other, = [f for f in table.lookup((1, 5, c)) if table.edge_id(f, 1, 5) == axes_v[1 - bank]]
        old_rail = face_rail(other, 5, c)
        out = None
        for j, (x, y) in enumerate(((5, s), (s, 5))):
            table = FaceTable(tri, refs)
            face = physical_face(tri, table, base + bank * length + 3 + j, 3)
            axis = table.edge_id(face, 1, x)
            if out is None:
                bridge, = [f for f in table.lookup((1, x, c)) if table.edge_id(f, 1, x) == axis]
            else:
                bridge = physical_face(tri, table, *out)
            first = tri.size()
            assert tri.move02(*table.site(bridge, 1, x), *table.site(face, 1, x))
            table = FaceTable(tri, refs)
            tet = tri.tetrahedron(first)
            corn = {table.names[tet.vertex(k).index()]: k for k in range(4)}
            out = first, corn[x]
            flags[j][f'R{i}'] = first, corn[1]
        output = physical_face(tri, table, *out)
        rails[c] = [old_rail, face_rail(output, 5, c)]
        w = h
        if length > 5:
            w = next(fresh)
            refan_cap_prefix(tri, refs, base, length, h,
                             ['target', 0, sites[pos[0]], 'source', s, 'outside'], w)
        printers.append(w)
        table = FaceTable(tri, refs)
        assert len(table.lookup((0, 5, w))) == 1
        if i == split_spent:
            spent = physical_face(tri, table, *other[:2])
            verify_split_spent(tri, table, spent, axes[0], c, s, sites[pos[1]], w, next(fresh))
            return
        for j, axis in enumerate(axes):
            f, = [f for f in table.lookup((5, s, w)) if table.edge_id(f, 5, s) == true_rail(tri, axis)]
            flags[j][f'W{i}'] = f[:2]
        for j in range(5, length, 2):
            a, b = (physical_face(tri, table, base + j + k, 0) for k in (0, 1))
            if s not in a[2]:
                continue
            assert s in b[2] and table.edge_id(a, h, s) == table.edge_id(b, h, s)
            visits = {table.edge_id(f, 5, s): f[:2] for f in (a, b)}
            tag = f'S{i}.{j}'
            for idx, axis in enumerate(axes):
                flags[idx][tag] = visits[true_rail(tri, axis)]
            cap_visits.append((tag, h, flags[0][tag], flags[1][tag]))
    words = [read_circle(tri, axis, face_flags) for axis, face_flags in zip(axes, flags)]
    assert cyclic_equal(words[0], words[1][::-1])
    assert tri.isValid() and tri.isClosed()
    print('First sensor rail:', ' '.join(words[0]), flush=True)

    pillows = []
    for i in range(0, n, 2):
        table = FaceTable(tri, refs)
        pair = [physical_face(tri, table, *flags[0][f'W{j}']) for j in (i, i + 1)]
        assert table.edge_id(pair[0], 5, s) == table.edge_id(pair[1], 5, s)
        first = tri.size()
        assert tri.move02(*table.site(pair[0], 5, s), *table.site(pair[1], 5, s))
        pillows.append(first)
    table = FaceTable(tri, refs)
    daughters = []
    for i, first in enumerate(pillows):
        pair = printers[2 * i:2 * i + 2]
        assert len(edges_between(tri, table, *pair)) == 1
        assert all(len(edges_between(tri, table, 0, w)) == 1 for w in pair)
        both = set()
        for k in (0, 1):
            tet = tri.tetrahedron(first + k)
            corners = {table.names[tet.vertex(j).index()]: j for j in range(4)}
            both.add(tet.edge(corners[s], corners[5]).index())
        assert len(both) == 2
        daughters.append(both)
    if len(pillows) >= 2:
        outside, = set.intersection(*daughters)
        inners = [next(iter(pair - {outside})) for pair in daughters]
        covered = [[] for _ in inners]
        for tag, h, f, g in cap_visits:
            a, b = physical_face(tri, table, *f), physical_face(tri, table, *g)
            assert not set(printers).intersection(a[2]) and not set(printers).intersection(b[2])
            assert table.edge_id(a, h, s) == table.edge_id(b, h, s)
            assert table.edge_id(a, h, 5) != table.edge_id(b, h, 5)
            assert table.edge_id(b, 5, s) == true_rail(tri, axes[1])
            rail = table.edge_id(a, 5, s)
            if rail in inners:
                covered[inners.index(rail)].append(tag)
        print('Ordinary sensor witnesses on the inner daughters:', covered, flush=True)
    assert tri.isSphere()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('permutation', nargs='*', type=int, default=[3, 0, 2, 1])
    parser.add_argument('--split-spent', type=int, metavar='ROW', help='test the two-axis marking at this row')
    args = parser.parse_args()
    run(args.permutation, args.split_spent)
