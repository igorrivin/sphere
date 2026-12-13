"""Read receiver pairs from shared private vertices after restoring a working wing."""

from argparse import ArgumentParser
from collections import Counter

from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_reflected_wing_bridge_strips import strip_reflection
from verify_renewable_midpoint_spares import subdivide_ear
from verify_two_writes_in_a_cyclic_receiver import (
    R, edge, face_number, nonpolar_components, prepare_receivers, require, vertex,
)


def flag(cell):
    return cell, 3, (0, 1, 2)


def banks(tri, stock, live):
    flags = [flag(c) for c in stock[0]]
    require(sum(vertex(tri, f, 2) == live for f in flags) == 1, 'One live bank')
    return sorted(flags, key=lambda f: vertex(tri, f, 2) != live)


def disk(tri, flags, rim):
    intrinsic_disk(tri, [face_number(tri, f) for f in flags], rim)


def join(tri, ears, a, b, live, old_bridge=()):
    (p, q), (r, s) = (banks(tri, ears[j], live) for j in (a, b))
    disk(tri, [p, r, *old_bridge], [edge(tri, f, 0, 1) for f in (p, r)])
    path = list(old_bridge)
    pairs = [(p, r), *zip(path[:len(path)//2], reversed(path[len(path)//2:]))]
    strip_reflection(tri, pairs)
    require(edge(tri, q, 0, 1) == edge(tri, s, 0, 1), 'Common numerical edge')
    disk(tri, [q, s], [edge(tri, f, i, 2) for f in (q, s) for i in (0, 1)])
    strip_reflection(tri, [(q, s)])

    faces = {}
    for j in (a, b):
        for station in (0, 2):
            for c in ears[j][station]:
                f = flag(c)
                faces[face_number(tri, f)] = f
    v = vertex(tri, q, 2)
    ends = [f for f in faces.values() if vertex(tri, f, 2) != v]
    middle = [f for f in faces.values() if vertex(tri, f, 2) == v]
    require(len(ends) == len(middle) == 2, 'Four faces on two numerical edges')
    middle.sort(key=lambda f: edge(tri, f, 0, 1) != edge(tri, ends[0], 0, 1))
    bridge = [ends[0], *middle, ends[1]]
    xfan = []
    for start in (0, 2):
        f = bridge[start]
        _, _, copies = subdivide_ear(tri, edge(tri, f, 0, 1), vertex(tri, f, 0), vertex(tri, f, 1))
        xfan.extend((copies[c], face, corners) for c, face, corners in bridge[start:start+2])
    # The x copies have corner roles T,x,W or T,x,V.
    fan_rim = [edge(tri, f, 0, 2) for f in xfan] + [edge(tri, f, 1, 2) for f in (xfan[0], xfan[-1])]
    disk(tri, xfan, fan_rim)
    strip_reflection(tri, [(xfan[0], xfan[-1]), (xfan[1], xfan[2])])
    require(edge(tri, xfan[0], 1, 2) == edge(tri, xfan[-1], 1, 2), 'Restored true xW')
    require(vertex(tri, bridge[1], 2) == vertex(tri, bridge[2], 2), 'One shared private vertex')
    disk(tri, bridge, [edge(tri, f, 0, 2) for f in (bridge[0], bridge[-1])])
    return bridge


def read_private_pairs(tri, rows, wings, midpoints, ports, first):
    """Use final coloured flags and the numbered rank slots. No old join list is read."""
    o, x, u = (vertex(tri, rows[0][a][0], b) for a, b in ((0, 0), (2, 0), (1, 2)))
    excluded = {o, x, u} | {vertex(tri, f, 2) for f in wings} | {vertex(tri, f, 1) for f in midpoints}
    comp = nonpolar_components(tri, excluded)
    named = {comp[vertex(tri, row[2][0], 2)]:i for i, row in enumerate(rows)}
    source = {}
    for f in first:
        face = tri.triangle(face_number(tri, f))
        sides = {comp[e.simplex().vertex(e.face()).index()] for e in face.embeddings()}
        name, = sides & named.keys()
        group, = sides - named.keys()
        require(group not in source or source[group] == named[name], 'The two first-receipt faces agree')
        source[group] = named[name]
    recorded = {}
    for f in ports:
        cell = tri.tetrahedron(f[0])
        owner = comp[cell.vertex(f[1]).index()]
        recorded.setdefault(vertex(tri, f, 2), set()).add(source[owner])
    return Counter(tuple(sorted(v)) for v in recorded.values() if len(v) > 1)


def verify(matching, recognise):
    schedule = [(0, 7), (2, 1), (4, 3), (6, 5)]
    tri, ears, rows = prepare_receivers(8, schedule)
    size = tri.size()
    live = vertex(tri, rows[0][2][0], 1)
    # Colouring a private corner or a gate face costs a constant number of roles per flag.
    wings = [flag(c) for sheet in ears for station in sheet for c in station]
    private = [f for _, j in schedule for f in (flag(c) for c in ears[j][0]) if vertex(tri, f, 2) != live]
    first = [flag(c) for i, _ in schedule for c in ears[i][0]]
    bridges = []
    for a, b in matching:
        live = vertex(tri, rows[0][2][0], 1)
        p, r = [banks(tri, ears[j], live)[0] for j in (a, b)]
        path = []
        if edge(tri, p, 0, 2) != edge(tri, r, 0, 2):
            require(len(bridges) == 1, 'This check crosses one prior four-face bridge')
            path = bridges[0]
            if edge(tri, path[0], 0, 2) != edge(tri, p, 0, 2):
                path = list(reversed(path))
        bridges.append(join(tri, ears, a, b, live, path))
        reads = read_private_pairs(tri, rows, wings, [f for br in bridges for f in br], private, first)
        expected = matching[len(bridges)-1:] if path else matching[:len(bridges)]
        labels = {j:i for i, j in schedule}
        require(reads == Counter(tuple(sorted((labels[j], labels[k]))) for j, k in expected),
                'Decode the private vertices through the original source attachments')
        require(tri.size() == size + 20*len(bridges), 'Two subdivisions per comparison')
    if recognise:
        check = R.Triangulation3(tri)
        check.simplify()
        require(check.isSphere(), 'Independent sphere recognition')
    print(f'{matching} gives {sorted(reads.elements())} at {tri.size()} tetrahedra', flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    verify([(7, 1), (3, 5)], args.recognise)
    verify([(7, 5), (1, 3)], args.recognise)
    verify([(7, 3), (1, 5)], args.recognise)
