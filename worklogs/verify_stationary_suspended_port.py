"""Check arbitrary distinct station writes from one stationary true direction."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import permutations
from random import Random

from verify_arbitrary_length_pole_routes import certify_port, edge, splice
from verify_single_rail_path_writes import R, polygon_stock
from verify_two_choice_meridian_splice import at, vertices


PANELS = ('XHD', 'XDU', 'XUT')


def suspension():
    rim = 'XHDUT'
    base = list(PANELS) + ['W' + a + b for a, b in zip(rim, rim[1:] + rim[:1])]
    cells = [tip + face for face in base for tip in 'MN']
    bead = R.Triangulation3()
    bead.newTetrahedra(len(cells))
    unmatched, flags, corners = {}, {}, {}
    for k, cell in enumerate(cells):
        for f, role in enumerate(cell):
            corners[role] = k, f
            face = frozenset(cell[:f] + cell[f + 1:])
            flags[face] = k, f
            if face in unmatched:
                j, g = unmatched.pop(face)
                bead.tetrahedron(k).join(f, bead.tetrahedron(j),
                    R.Perm4(*[g if c == f else cells[j].index(z) for c, z in enumerate(cell)]))
            else:
                unmatched[face] = k, f
    assert not unmatched and bead.isValid() and bead.isClosed()
    def flag(labels):
        k, f = flags[frozenset(labels)]
        return k, f, [cells[k].index(role) for role in labels]
    return bead, [flag(w) for w in PANELS], [corners[z] for z in 'MN']


def fan_lookup(tri, x):
    faces = defaultdict(list)
    for face in tri.triangles():
        labels = vertices(face, 3)
        if x not in labels:
            continue
        em = face.embedding(0)
        tet, f = em.simplex(), em.face()
        corners = {tet.vertex(c).index(): c for c in range(4) if c != f}
        for a, b in permutations(z for z in labels if z != x):
            faces[a, b].append((tet.index(), f, [corners[z] for z in (x, a, b)]))
    return faces


def panel_for(tri, faces, h, d, u, index):
    # The tetrahedron indexed by the station survives and still carries its
    # original XUT corner. Face-table indices of parallel rays can change.
    end = index, 1, [0, 2, 3]
    result = []
    for middle in faces[d, u]:
        if edge(tri, middle, 0, 2) == edge(tri, end, 0, 1):
            result.extend([first, middle, end] for first in faces[h, d]
                          if edge(tri, first, 0, 2) == edge(tri, middle, 0, 1))
    return result


def run(width, schedule, recognise):
    n = width + 1
    tri = polygon_stock(n)
    h_flag, x_flag, u_flag = (3*n, 0), (0, 0), (0, 2)
    branches = {i: (0, 3) for i in range(1, n)}
    saved = []
    bead, cut, tips = suspension()
    for step, target in enumerate(schedule, 1):
        h, x, u = [at(tri, f) for f in (h_flag, x_flag, u_flag)]
        faces = fan_lookup(tri, x)
        current = branches.pop(target)
        choices = panel_for(tri, faces, h, at(tri, current), u, target)
        assert choices
        slit = choices[0]
        assert certify_port(tri, PANELS, slit) == 0
        off = splice(tri, slit, bead, cut)
        assert tri.size() == 4*n + 16*step
        new = [(off + k, c) for k, c in tips]
        saved.append((new[0], target))
        h, x, u = [at(tri, f) for f in (h_flag, x_flag, u_flag)]
        faces = fan_lookup(tri, x)
        for i, branch in branches.items():
            if branch == current:
                valid = [z for z in new if panel_for(tri, faces, h, at(tri, z), u, i)]
                assert len(valid) == 1
                branches[i] = valid[0]
            else:
                assert panel_for(tri, faces, h, at(tri, branch), u, i)
        assert sum(1 for e in tri.edges() if set(vertices(e, 2)) == {h, x}) == 1
        original = tri.tetrahedron(n)
        axis = original.edge(0, 2)
        ring = [em.simplex().vertex(em.vertices()[2]).index() for em in axis.embeddings()]
        start = ring.index(original.vertex(3).index())
        ring = ring[start:] + ring[:start]
        if ring[1] != original.vertex(1).index():
            ring = ring[:1] + ring[:0:-1]
        assert ring == [at(tri, (i, 3)) for i in range(n)]
        edges = {frozenset(vertices(e, 2)) for e in tri.edges()}
        for flag, i in saved:
            mark = at(tri, flag)
            assert frozenset((h, mark)) in edges and frozenset((ring[i], mark)) in edges
    if recognise:
        check = R.Triangulation3(tri)
        check.simplify()
        assert check.isSphere()
    return tri


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, default=9)
    parser.add_argument('--seed', type=int, default=17)
    parser.add_argument('--all-orders', action='store_true')
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    assert args.width >= 2
    sites = list(range(1, args.width+1))
    Random(args.seed).shuffle(sites)
    schedules = permutations(sites) if args.all_orders else [sites]
    count = 0
    for selection in schedules:
        tri = run(args.width, selection, args.recognise)
        count += 1
    print(f'{count} schedule(s), {args.width} arbitrary writes, {tri.size()} tetrahedra.')
