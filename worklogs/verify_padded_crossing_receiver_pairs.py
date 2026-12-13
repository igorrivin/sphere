"""Trace two finished cyclic-receiver pairs across a padded bridge between W vertices."""

import argparse
from collections import Counter, defaultdict

from verify_cyclic_fresh_spare_chambers import R
from verify_reflected_wing_bridge_strips import bridge_path, mates, strip_reflection
from verify_renewable_midpoint_spares import subdivide_ear
from verify_simultaneous_wing_restoration import (
    FaceTable, edge, intrinsic_disk, reflect_quadrilateral, require, vertex, vertex_refs,
)
from verify_two_writes_in_a_cyclic_receiver import face_number, nonpolar_components, prepare_receivers


def insert_pillow(tri, first, second):
    """Open the two flags at their named common edge (first two corner roles)."""
    table = FaceTable(tri, vertex_refs(tri))
    sites = []
    for cell, facet, roles in (first, second):
        tet = tri.tetrahedron(cell)
        names = {tet.vertex(i).index(): i for i in range(4) if i != facet}
        sites.extend(table.site((cell, facet, names), *[tet.vertex(i).index() for i in roles[:2]]))
    index = tri.size()
    require(tri.move02(*sites), 'Two specified sites must admit a degree-two pillow')
    return index


def twin_gates(tri, ear, live):
    cell, = (c for c in ear if tri.tetrahedron(c).vertex(2).index() == live)
    gate = (cell, 3, (0, 1, 2))
    tet = tri.tetrahedron(cell)
    axis = tet.edge(0, 1)
    flags = []
    for em in axis.embeddings():
        p = em.vertices()
        flags.append((em.simplex().index(), p[3], (p[0], p[1], p[2])))
    index, = (i for i, f in enumerate(flags) if face_number(tri, f) == face_number(tri, gate))
    poles = [tet.vertex(i).index() for i in (0, 1, 2)]
    start = insert_pillow(tri, flags[index], flags[(index + 1) % len(flags)])
    result = []
    for i in (start, start + 1):
        tet = tri.tetrahedron(i)
        corners = tuple(next(j for j in range(4) if tet.vertex(j).index() == v) for v in poles)
        missing, = set(range(4)) - set(corners)
        result.append((i, missing, corners))
    return result


def subdivide(tri, flag, degree):
    cell, _, roles = flag
    tet = tri.tetrahedron(cell)
    first, second = roles[:2]
    return subdivide_ear(tri, tet.edge(first, second).index(), tet.vertex(first).index(),
                         tet.vertex(second).index(), expected_degree=degree)[2]


def restore(tri, ears, owner, receiver, north, candidates):
    """Reflect the x half at the first job gate, or the O half at the second."""
    source = ears[owner[receiver]][0]
    copies = subdivide(tri, (source[0], 3, (0, 1, 2)), 10)
    cells = [*source, *ears[receiver][1]]
    lower = [(c, 3, (0, 2, 1)) for c in cells]
    upper = [(copies[c], 3, (1, 2, 0)) for c in cells]
    reflect = upper if north else lower
    require(len({vertex(tri, f, 1) for f in reflect[:2]}) == 2, 'Half receipt must straddle')
    reflect_quadrilateral(tri, [reflect[:2]])
    candidates[0 if north else 1].extend(lower if north else upper)


def usable(tri, flags, wing=None):
    buckets = defaultdict(dict)
    for flag in flags:
        if wing is None or vertex(tri, flag, 1) == wing:
            radii = (edge(tri, flag, 0, 2), edge(tri, flag, 1, 2))
            buckets[radii][face_number(tri, flag)] = flag
    graph = defaultdict(dict)
    for faces in buckets.values():
        if len(faces) == 2:
            left, right = faces.values()
            a, b = (edge(tri, f, 0, 1) for f in (left, right))
            if a != b:
                graph[a][b], graph[b][a] = (left, right), (right, left)
    return graph


def reflect_disk(tri, gates, pairs):
    faces = [*gates, *[f for pair in pairs for f in pair]]
    intrinsic_disk(tri, [face_number(tri, f) for f in faces], [edge(tri, f, 0, 1) for f in gates])
    strip_reflection(tri, [gates, *pairs])
    return len(faces)


def ordinary_gate(tri, gates, candidates):
    require(len({vertex(tri, f, 2) for f in gates}) == 1, 'The ordinary strip has one W')
    pairs = []
    for pole, flags in enumerate(candidates):
        ends = [edge(tri, f, pole, 2) for f in gates]
        if ends[0] != ends[1]:
            path = bridge_path(usable(tri, flags, vertex(tri, gates[0], 2)), *ends)
            pairs.extend((left[0], right[1]) for left, right in zip(path, reversed(path)))
    return reflect_disk(tri, gates, pairs)


def transverse_bridge(tri, ear):
    """Place the subdivided opposite W diagonal in the two faces of the third gate."""
    faces = [(c, 3, (0, 1, 2)) for c in ear]
    names = [vertex(tri, faces[0], i) for i in (0, 1)] + [vertex(tri, f, 2) for f in faces]
    require(len(set(names)) == 4, 'Two W daughters and two numerical poles')
    start = insert_pillow(tri, *faces)
    tet = tri.tetrahedron(start)
    o, x, w0, w1 = (next(j for j in range(4) if tet.vertex(j).index() == v) for v in names)
    copies = subdivide(tri, (start, x, (w0, w1, o)), 2)
    return [[(start, omit, (p, w0, w1)), (copies[start], omit, (p, w1, w0))]
            for p, omit in ((o, x), (x, o))]


def padded_gate(tri, gates, panels, candidates):
    ordered = []
    for row in panels:
        left, right = row
        if vertex(tri, left, 1) != vertex(tri, gates[0], 2):
            left, right = right, left
        ordered.append((left, right))
    require(all(edge(tri, f, 0, 1) == edge(tri, g, 0, 2) for f, g in zip(ordered[0], gates)),
            'Both O arms must reach the designated gates')
    first, second = gates
    lower, upper = ordered[1]
    start, end = edge(tri, first, 1, 2), edge(tri, lower, 0, 1)
    natural, = bridge_path(usable(tri, candidates[1], vertex(tri, first, 2)), start, end)
    require(edge(tri, second, 1, 2) == edge(tri, upper, 0, 1), 'Matching wing for padding')
    flanks = []
    for cell, opposite, (o, x, w) in mates(tri, second):
        flanks.append((cell, o, (x, w, opposite)))
    pad = list(mates(tri, flanks[0]))
    insert_pillow(tri, *flanks)
    if edge(tri, pad[0], 0, 1) != edge(tri, second, 1, 2):
        pad.reverse()
    require(edge(tri, pad[0], 0, 1) == edge(tri, second, 1, 2)
            and edge(tri, pad[1], 0, 1) == edge(tri, upper, 0, 1), 'Padding must join both rails')
    extra = list(zip(natural, pad))
    for pole, rows in enumerate(([ordered[0]], [ordered[1], *extra])):
        candidates[pole].extend(v for pair in rows for f in pair for v in mates(tri, f))
    require(reflect_disk(tri, gates, [*ordered, *extra]) == 10, 'Padded disk must have ten faces')


def rank_groups(tri, ears, rows, extra_excluded=()):
    """Read equivalence of rank marks using the final nonpolar one-skeleton."""
    polar = {vertex(tri, f, 2) for row in rows for group in row[:2] for f in group}
    polar.update(vertex(tri, f, 1) for row in rows for group in (row[0], row[2]) for f in group)
    polar.update(tri.tetrahedron(c).vertex(2).index() for sheet in ears for group in sheet for c in group)
    polar.update((vertex(tri, rows[0][0][0], 0), vertex(tri, rows[0][2][0], 0)))
    comp = nonpolar_components(tri, polar | set(extra_excluded))
    by_site = defaultdict(set)
    for i, row in enumerate(rows):
        mark = vertex(tri, row[2][0], 2)
        by_site[comp[mark]].add(i)
    return {tuple(sorted(group)) for group in by_site.values()}, comp


def read_terminal(tri, ears, rows, candidates, last_faces, archive):
    """Read the latest two source numbers and the sole nonsingleton numerical component."""
    groups, loose = rank_groups(tri, ears, rows)
    centres = {vertex(tri, link[0], 2) for flags in candidates for edges in usable(tri, flags).values()
               for link in edges.values()}
    clean_groups, strict = rank_groups(tri, ears, rows, centres)
    require(all(len(group) == 1 for group in clean_groups), 'Deleting bridge centres must separate all roots')
    marks = [vertex(tri, row[2][0], 2) for row in rows]
    axis, = {tri.tetrahedron(f[0]).edge(f[2][2], g[2][0]).index()
             for _, middle, top in rows for f, g in zip(middle, top)}
    cycle = [em.simplex().vertex(em.vertices()[2]).index() for em in tri.edge(axis).embeddings()]
    order = [marks.index(v) for v in cycle if v in marks]
    require(len(order) == len(marks) and any(order == [(order[0] + k * sign) % len(marks)
            for k in range(len(marks))] for sign in (-1, 1)), 'Original numerical order around ux')
    labels = {strict[v]: index for index, v in enumerate(marks)}

    def tips(flag):
        return [tri.tetrahedron(c).vertex(f).index() for c, f, _ in mates(tri, flag)]

    a, b = [loose[v] for v in tips(last_faces[0])]
    require(a != b, 'Two different receiver bodies in the terminal cross gate')
    receivers = {a, b}
    visits = []
    for flag in last_faces[1:]:
        ends = tips(flag)
        receiver, = (loose[v] for v in ends if loose[v] in receivers)
        name, = (labels[strict[v]] for v in ends if loose[v] not in receivers)
        visits.append((receiver, name))
    require({r for r, _ in visits} == receivers, 'Two source faces end at different receiver bodies')
    low, high = [name for _, name in visits]
    group, = (s for s in groups if len(s) > 1)
    require(len(group) == 2, 'Exactly two numerical roots in that component')
    oriented = []
    for flag in archive:
        sides = [labels.get(strict.get(v)) for v in tips(flag)]
        if all(n is not None for n in sides):
            oriented.append(tuple(sides))
    require(len(set(oriented)) == 1 and set(oriented[0]) == set(group),
            'An oriented x-bridge face identifies both high roots in chronological order')
    return (low, high), oriented[0]


def verify(jobs_count=2, recognise=False, rotated=False):
    d = 4 * jobs_count
    schedule = [(i, (i - 1) % d) for i in range(0, d, 2)]
    owner = {j: i for i, j in schedule}
    tri, ears, rows = prepare_receivers(d, schedule)
    highs = list(range(d//2, d, 2))
    if rotated:
        require(jobs_count == 3, 'The comparison uses a three-job host')
        highs = highs[1:] + highs[:1]
    jobs = [((2*i - 1) % d, (h - 1) % d) for i, h in enumerate(highs)]
    twins = {}
    for receiver in sorted(owner):
        live = vertex(tri, rows[0][2][0], 1)
        twins[receiver] = twin_gates(tri, ears[receiver][0], live)
    gates = []
    for n, (a, b) in enumerate(jobs):
        left, right = twins[a], twins[b]
        first_b = 1 if n == 0 else 0
        gates.append([[left[1], right[first_b]],
                      [(ears[owner[a]][1][0], 3, (0, 1, 2)), right[1-first_b]],
                      [(ears[owner[b]][1][0], 3, (0, 1, 2)), left[0]]])
    candidates = [[], []]
    for n, (a, b) in enumerate(jobs):
        if n == 0:
            ordinary_gate(tri, gates[n][0], candidates)
        else:
            panels = transverse_bridge(tri, ears[owner[jobs[n-1][1]]][1])
            if vertex(tri, gates[n][0][0], 2) == vertex(tri, gates[n][0][1], 2):
                ordinary_gate(tri, gates[n][0], candidates)
            elif n == 1:
                padded_gate(tri, gates[n][0], panels, candidates)
            else:
                for p, arms in enumerate(panels):
                    if vertex(tri, arms[0], 1) != vertex(tri, gates[n][0][0], 2):
                        arms.reverse()
                    require(all(edge(tri, f, 0, 1) == edge(tri, g, p, 2)
                                and vertex(tri, f, 1) == vertex(tri, g, 2)
                                for f, g in zip(arms, gates[n][0])), 'Direct transverse incidence')
                    candidates[p].extend(v for f in arms for v in mates(tri, f))
                require(reflect_disk(tri, gates[n][0], panels) == 6, 'A six-face transverse gate')
        restore(tri, ears, owner, a, True, candidates)
        faces1 = ordinary_gate(tri, gates[n][1], candidates)
        restore(tri, ears, owner, b, False, candidates)
        faces2 = ordinary_gate(tri, gates[n][2], candidates)
        expected_faces = 2 if n == 0 else 6 if n == 1 else 4
        require(faces1 == faces2 == expected_faces, 'Length of both remaining gates')
        if n == 0:
            archive = tuple(candidates[1][:2])
        else:
            terminal, component = read_terminal(tri, ears, rows, candidates, [g[0] for g in gates[n]], archive)
            require(terminal == (2*n, highs[n]) and component == tuple(highs[:2]),
                    'Final gate and first connected pair at each complete write')
            if n == 1:
                prior, = set(component) - {terminal[1]}
                require((0, prior) == (0, highs[0]), 'Recover prior high partner using the prescribed first source')
    require(tri.size() == {2:7094, 3:10642, 4:14190}[jobs_count], 'Verified final cell count')
    if recognise:
        copy = R.Triangulation3(tri)
        copy.simplify()
        require(copy.isSphere(), 'Independent sphere recognition')
    print(f'{tri.size()} tetrahedra, {3*jobs_count} gates, terminal pair {terminal}, ordered old highs {component}')
    return tri


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(2, 3, 4), default=2)
    parser.add_argument('--recognise', action='store_true')
    parser.add_argument('--compare', action='store_true', help='Compare two different high permutations on 12 sheets')
    args = parser.parse_args()
    if args.compare:
        first = verify(3, args.recognise)
        second = verify(3, args.recognise, rotated=True)
        degrees = [Counter(e.degree() for e in tri.edges()) for tri in (first, second)]
        degree_two = [counts[2] for counts in degrees]
        require(degree_two == [1489, 1485], 'Degree-two edge counts distinguish the unmarked outputs')
        print(f'Degree-two edge counts {degree_two} at equal volume')
    else:
        verify(args.jobs, args.recognise)
