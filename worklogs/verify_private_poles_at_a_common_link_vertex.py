"""Check the flagged link paths in two independent private-pole streams."""

from verify_private_pole_surgery_ports import FaceTable, R, build_pair, vertex_refs
from verify_loop_rail_and_fusion_filler import intrinsic_disk


def require(condition, message):
    if not condition:
        raise ValueError(message)


def stellar_subdivide(pair, selected):
    result = R.Triangulation3()
    cells = {
        (tet.index(), f): result.newTetrahedron().index()
        for tet in pair.tetrahedra()
        for f in (range(4) if tet.index() in selected else [-1])
    }

    def child(i, f):
        return result.tetrahedron(cells[i, f if i in selected else -1])

    for tet in pair.tetrahedra():
        i = tet.index()
        for f in range(4):
            j, p = tet.adjacentTetrahedron(f).index(), tet.adjacentGluing(f)
            if (i, f) < (j, p[f]):
                child(i, f).join(f, child(j, p[f]), p)
        if i in selected:
            for k in range(4):
                for l in range(k):
                    child(i, k).join(l, child(i, l), R.Perm4(k, l))
    return result, child


def fixed_pair():
    raw, rows, _ = build_pair()
    sites = []
    for row, offset in zip(rows, (0, 92)):
        q, v, g, u = (row[k] for k in ('q', 'v', 'g', 'u'))
        w = raw.tetrahedron(offset + 8 * 4).vertex(3).index()
        flags = FaceTable(raw, vertex_refs(raw)).lookup((q, v, w))
        require(len(flags) == 1, 'The spare station must have one qvW face')
        i, f, _ = flags[0]
        tet = raw.tetrahedron(i)
        sides = {}
        for adjacent in (tet, tet.adjacentTetrahedron(f)):
            vertices = [adjacent.vertex(j).index() for j in range(4)]
            pole, = (z for z in (g, u) if z in vertices)
            roles = tuple(vertices.index(z) for z in (q, v, w, pole))
            sides['g' if pole == g else 'u'] = (adjacent.index(), roles)
        require(set(sides) == {'g', 'u'}, 'Spare triangle must have both pole tetrahedra')
        sites.append(sides)

    pair, child = stellar_subdivide(raw, {i for row in sites for i, _ in row.values()})
    ports, monitors = [], []
    for row in sites:
        oriented = {}
        for kind, (i, roles) in row.items():
            q, v, w, pole = roles
            port = child(i, pole)
            sign = port.orientation() * R.Perm4(*roles).sign()
            oriented[sign] = (port.index(), roles)
            if kind == 'g':
                # The two old external faces qvG and qWG are on different children.
                monitors.append((child(i, w).index(), child(i, v).index(), roles))
        require(set(oriented) == {-1, 1}, 'Incoming and outgoing ports have opposite signs')
        ports.append((oriented[-1], oriented[1]))
    require(pair.size() == 286, 'Size of the subdivided pair')
    return pair, ports, monitors


def join_ports(joins, i, first, j, second):
    left, left_roles = first
    right, right_roles = second
    p = R.Perm4(*[right_roles[left_roles.index(k)] for k in range(4)])
    joins[i, left] = (j, right, p)
    joins[j, right] = (i, left, p.inverse())


def glue_complements(pieces, joins):
    """Follow face pairings through the open tetrahedra, including consecutive ones."""
    result = R.Triangulation3()
    cells = {
        (i, k): result.newTetrahedron().index()
        for i, piece in enumerate(pieces) for k in range(piece.size())
        if (i, k) not in joins
    }
    for (i, k), index in cells.items():
        old = pieces[i].tetrahedron(k)
        for f in range(4):
            j, other, p = i, old.adjacentTetrahedron(f), old.adjacentGluing(f)
            visited = set()
            while (j, other.index()) in joins:
                state = (j, other.index(), p[f])
                require(state not in visited, 'Removed-face gluing failed to reach a remaining face')
                visited.add(state)
                j, partner, matching = joins[j, other.index()]
                corner = matching[p[f]]
                across = pieces[j].tetrahedron(partner)
                p = across.adjacentGluing(corner) * matching * p
                other = across.adjacentTetrahedron(corner)
            target = cells[j, other.index()]
            if (index, f) < (target, p[f]):
                result.tetrahedron(index).join(f, result.tetrahedron(target), p)
    require(result.isClosed() and result.isConnected() and result.isOrientable() and result.isValid(),
            'The result must be a connected closed orientable three-manifold')
    return result, cells


def stream(pair, ports, monitors, n, single_row):
    active_rows = (0,) if single_row else (0, 1)
    schedule = [(i, s) for i in range(n) for s in active_rows]
    joins = {}
    for (i, s), (j, t) in zip(schedule, schedule[1:]):
        join_ports(joins, i, ports[s][1], j, ports[t][0])
    tri, cells = glue_complements([pair] * n, joins)
    axes, hubs, poles, rays = set(), set(), set(), set()
    gates = []
    for i, s in schedule:
        gate_index, wing_index, (q, v, w, pole) = monitors[s]
        gate = tri.tetrahedron(cells[i, gate_index])
        wing = tri.tetrahedron(cells[i, wing_index])
        ray = gate.edge(q, pole).index()
        require(ray == wing.edge(q, pole).index(), 'Gate and wing must use the same qG edge')
        axes.add(gate.edge(q, v).index())
        hubs.add(wing.edge(q, w).index())
        poles.add(gate.vertex(pole).index())
        rays.add(ray)
        gates.append((gate.index(), wing.index(), (q, v, w, pole)))
    require(len(axes) == len(hubs) == 1, 'Physical qv and qW edges must each pool')
    require(len(poles) == n and len(rays) == len(schedule), 'Distinct private poles and gate rays')
    axis, = axes
    hub, = hubs
    coefficient, axis_coefficient, hub_coefficient = (284, 40, 3) if single_row else (282, 78, 6)
    require(tri.size() == coefficient * n + 2, 'Stream size')
    require(tri.edge(axis).degree() == axis_coefficient * n + 2, 'Stream qv degree')
    require(tri.edge(hub).degree() == hub_coefficient * n + 2, 'Stream qW degree')
    if n == 1:
        require(tri.homology().isFree(0 if single_row else 1), 'Homology of the one-job stream')
    gk, wk, (q, v, w, _) = monitors[0]
    gate, wing = tri.tetrahedron(cells[0, gk]), tri.tetrahedron(cells[0, wk])
    return tri, (gate.vertex(q).index(), gate.vertex(v).index(), wing.vertex(w).index()), axis, hub, gates


def split_spare(tri, roles, axis, hub):
    q, v, w = roles
    table = FaceTable(tri, vertex_refs(tri))
    flags = [flag for flag in table.lookup((q, v, w)) if table.edge_id(flag, q, v) == axis]
    require(len(flags) == 1, 'Expected one surviving spare qvW face')
    first, = flags
    i, face, _ = first
    tet = tri.tetrahedron(i)
    vertices = [tet.vertex(j).index() for j in range(4)]
    neighbour = tet.triangle(vertices.index(w)).index()
    second, = (flag for flag in table.lookup((q, v, vertices[face]))
               if tri.tetrahedron(flag[0]).triangle(flag[1]).index() == neighbour)
    sample = next((e.simplex().index(), e.vertices()[0], e.vertices()[1])
                  for e in tri.edge(hub).embeddings() if e.simplex().index() != i)
    old = tri.size()
    require(tri.move02(*(a for flag in (first, second) for a in table.site(flag, q, v))),
            'Spare numerical pillow')
    old_hub = tri.tetrahedron(sample[0]).edge(*sample[1:]).index()
    collars = []
    for k in (old, old + 1):
        new = tri.tetrahedron(k)
        vertices = [new.vertex(j).index() for j in range(4)]
        a, b, c = [vertices.index(z) for z in (q, v, w)]
        d, = set(range(4)) - {a, b, c}
        require(new.edge(a, c).index() == old_hub, 'Spare must use the old qW')
        collars.append((new.edge(a, b).degree(), k, (a, b, c, d)))
    (small, i, port), (big, j, retained) = sorted(collars)
    require(small == 2 < big, 'Short and long spare daughters')
    return (i, port), (j, retained)


def station_panel(tri, table, gate, wing, roles):
    q, x, w, g = roles
    X, W, G = gate.vertex(x).index(), wing.vertex(w).index(), gate.vertex(g).index()
    xg = gate.edge(x, g).index()
    wg = wing.edge(w, g).index()
    third, = (flag for flag in table.lookup((X, W, G))
              if table.edge_id(flag, X, G) == xg and table.edge_id(flag, W, G) == wg)
    xw = table.edge_id(third, X, W)
    faces = [gate.triangle(w).index(), wing.triangle(x).index(),
             tri.tetrahedron(third[0]).triangle(third[1]).index()]
    intrinsic_disk(tri, faces, [gate.edge(q, x).index(), wing.edge(q, w).index(), xw])
    return faces, xw


def verify(n, m, single_row):
    pair, ports, monitors = fixed_pair()
    a, ar, an, ah, gates_a = stream(pair, ports, monitors, n, single_row)
    b, br, bn, bh, gates_b = stream(pair, ports, monitors, m, single_row)
    short_a, long_a = split_spare(a, ar, an, ah)
    short_b, long_b = split_spare(b, br, bn, bh)
    joins = {}
    join_ports(joins, 0, short_a, 1, short_b)
    tri, cells = glue_complements([a, b], joins)
    rails, hubs, rays, poles = set(), set(), set(), set()
    table = FaceTable(tri, vertex_refs(tri))
    cap_disks = [[], []]
    panels = [[], []]
    for side, (k, (q, v, w, _)) in enumerate((long_a, long_b)):
        retained = tri.tetrahedron(cells[side, k])
        rails.add(retained.edge(q, v).index())
        hubs.add(retained.edge(q, w).index())
        z, = set(range(4)) - {q, v, w}
        cap_disks[0].append(retained.triangle(z).index())
        cap_disks[1].append(retained.triangle(w).index())
        for gate_index, wing_index, (qo, vo, wo, pole) in (gates_a, gates_b)[side]:
            gate = tri.tetrahedron(cells[side, gate_index])
            wing = tri.tetrahedron(cells[side, wing_index])
            require(gate.edge(qo, vo).index() == retained.edge(q, v).index(), 'Final gate axis')
            require(wing.edge(qo, wo).index() == retained.edge(q, w).index(), 'Final wing hub')
            require(gate.edge(qo, pole).index() == wing.edge(qo, pole).index(), 'Final private ray')
            rays.add(gate.edge(qo, pole).index())
            poles.add(gate.vertex(pole).index())
            faces, xw = station_panel(tri, table, gate, wing, (qo, vo, wo, pole))
            require(xw == retained.edge(v, w).index(), 'Final wing must use the common xW')
            panels[side].append(faces)
    rows_per_job = 1 if single_row else 2
    require(len(rays) == rows_per_job * (n + m) and len(poles) == n + m, 'Final labelled directions')
    require(len(rails) == 2 and len(hubs) == 1, 'Independent rails and a single common hub')
    for faces in cap_disks:
        intrinsic_disk(tri, faces, rails)
    for first in panels[0]:
        for second in panels[1]:
            intrinsic_disk(tri, first + second, rails)
    require(tri.size() == (284 if single_row else 282) * (n + m) + 6, 'Joined size')
    hub, = hubs
    require(tri.edge(hub).degree() == 3 * rows_per_job * (n + m) + 6, 'Joined qW degree')
    if single_row and (n, m) == (1, 2):
        simple = R.Triangulation3(tri)
        simple.simplify()
        require(simple.isSphere(), 'Recognition of the completed single-row host')
    print(f'{rows_per_job} row(s) per job, {n}+{m} jobs give {tri.size()} tetrahedra, long-rail degrees '
          f'{sorted(tri.edge(e).degree() for e in rails)}, common qW degree {tri.edge(hub).degree()}')


if __name__ == '__main__':
    for single_row in (True, False):
        for sizes in ((1, 2), (2, 3)):
            verify(*sizes, single_row=single_row)
