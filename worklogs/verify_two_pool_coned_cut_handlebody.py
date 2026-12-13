"""Build the two-pool first handlebody from its actual normal disk spots."""

from argparse import ArgumentParser
from collections import defaultdict, deque

try:
    import regina as R
    R.Triangulation3
except AttributeError:
    from regina import engine as R

from verify_factorial_dessin_identity_sites import cycle, matching, inverse, compose


def join2(surface, left, right, names):
    i, f = left
    j, h = right
    perm = [h if v == f else names[j].index(names[i][v]) for v in range(3)]
    surface.triangle(i).join(f, surface.triangle(j), R.Perm3(*perm))


def build(order, *, compression_data=False, material_roles=False, colours=None,
          guards_after=()):
    g = len(order)
    if colours is None:
        colours = (0,) * g
    colour_count = len(set(colours))
    assert len(colours) == g and set(colours) == set(range(colour_count))
    roots = [-c for c in range(colour_count)]
    guarded = tuple(guards_after)
    if len(set(guarded)) != len(guarded) or not set(guarded) <= set(order):
        raise ValueError("each guarded Y site must occur exactly once in guards_after")
    guards = {j: -colour_count-index for index, j in enumerate(guarded)}
    guard_darts = set(guards.values())
    sites = list(range(2*g+1)) + roots[1:] + list(guards.values())
    u = {z: z for z in sites}
    for c in range(colour_count):
        members = [-c] + [i for i, col in enumerate(colours, 1) if col == c]
        u.update(zip(members, members[1:] + members[:1]))
    y_packet = []
    for j in order:
        y_packet.append(g + j)
        if j in guards:
            y_packet.append(guards[j])
    a = cycle(sites, roots + y_packet)
    r = matching(sites, [(j, g + j) for j in range(1, g + 1)])
    t = compose(inverse(u), a)
    p = compose(inverse(a), r)
    moves = {"BW": p, "WF": inverse(t), "BF": {z: z for z in sites}}
    ends = {"BW": ("B", "W"), "WF": ("W", "F"), "BF": ("B", "F")}
    marked = ({("BW", z) for z in sites if z > 0} |
              {("WF", g + j) for j in range(1, g + 1)} |
              {("BF", j) for j in range(1, g + 1)})
    mid = {e: f"{e[0]}{e[1]}" for e in marked}
    face = R.Triangulation2()
    names = []
    paired = defaultdict(list)
    cuts = defaultdict(list)
    parent = {}
    # Each triangle crossed by a normal arc contains a small corner
    # triangle and a complementary quadrilateral. All true edges keep
    # their own names, including parallel B-W, B-F or W-F edges.
    for sign in (1, -1):
        for z in sites:
            side = {k: (k, z if sign == 1 else inverse(m)[z])
                    for k, m in moves.items()}
            packets = [k for k, e in side.items() if e in marked]
            boundary = {}
            for k, e in side.items():
                start, stop = ends[k]
                chain = [start, mid[e], stop] if e in marked else [start, stop]
                for x, y in zip(chain, chain[1:]):
                    boundary[frozenset((x, y))] = (e, frozenset((x, y)))
            turns = frozenset()
            if not packets:
                tris = [("B", "W", "F")]
            else:
                assert len(packets) == 2
                left, right = packets
                common, = set(ends[left]) & set(ends[right])
                l, = set(ends[left]) - {common}
                h, = set(ends[right]) - {common}
                ml, mh = mid[side[left]], mid[side[right]]
                turns = frozenset((ml, mh))
                tris = [(common, ml, mh), (ml, l, h), (ml, h, mh)]
            for tri in tris:
                i = face.newTriangle().index()
                names.append(tri)
                parent[i] = (sign, z)
                for edge in range(3):
                    endpoints = frozenset(tri[v] for v in range(3) if v != edge)
                    if endpoints == turns:
                        cuts[sign, z].append((i, edge))
                    else:
                        key = boundary.get(endpoints, ((sign, z), endpoints))
                        paired[key].append((i, edge))
    for pair in paired.values():
        assert len(pair) == 2
        join2(face, *pair, names)
    assert face.isConnected() and face.isOrientable()
    assert face.eulerChar() == 2 - 2 * g and face.countBoundaryComponents() == 2 * g
    # Triangulate each disk spot as a four-triangle cone. Labels of its
    # opposite cap facets follow the shared original normal arc, not an
    # arbitrary rotational registration.
    cut_triangles = face.size()
    rim = {}
    caps = defaultdict(list)
    cap_vertices = defaultdict(list)
    for arc, pair in cuts.items():
        assert len(pair) == 2
        for i, f in pair:
            triangle = face.triangle(i)
            circle = triangle.edge(f).boundaryComponent().index()
            s, h = [v for v in range(3) if v != f]
            rim[i, f] = (arc, circle, s, h,
                         triangle.vertex(s).index(), triangle.vertex(h).index())
    for (i, f), (arc, circle, s, h, sv, hv) in rim.items():
        j = face.newTriangle().index()
        names.append((names[i][s], names[i][h], f"cap{circle}"))
        join2(face, (i, f), (j, 2), names)
        caps[arc].append(j)
        cap_vertices[circle, sv].append((j, 1))
        cap_vertices[circle, hv].append((j, 0))
    for pair in cap_vertices.values():
        assert len(pair) == 2
        join2(face, *pair, names)
    assert face.isClosed() and face.isConnected() and face.eulerChar() == 2
    ball = R.Triangulation3()
    for _ in names:
        ball.newTetrahedron()
    for i in range(face.size()):
        for f in range(3):
            triangle = face.triangle(i)
            j = triangle.adjacentTriangle(f).index()
            perm = triangle.adjacentGluing(f)
            if (i, f) < (j, perm[f]):
                ball.tetrahedron(i).join(f, ball.tetrahedron(j),
                                         R.Perm4(perm[0], perm[1], perm[2], 3))
    assert ball.isValid() and ball.isBall()
    for j, k in caps.values():
        # The two disk-centre vertices have distinct temporary names.
        perm = [names[k].index(s) for s in names[j][:2]] + [2, 3]
        ball.tetrahedron(j).join(3, ball.tetrahedron(k), R.Perm4(*perm))
    assert ball.isValid() and ball.isOrientable() and ball.isConnected()
    assert ball.countBoundaryComponents() == 1
    assert ball.boundaryComponent(0).eulerChar() == 2 - 2 * g
    homology = ball.homology()
    assert homology.rank() == g and homology.countInvariantFactors() == 0

    # Read every original conical face P-W-F above an untouched hub WF
    # edge. Its F/P and W/P edges are physical directions.
    pf, pw, signatures = set(), set(), {}
    for i in range(cut_triangles):
        if not {"F", "W"} <= set(names[i]):
            continue
        sign, z = parent[i]
        label = z if sign == 1 else t[z]
        if label > g:
            continue
        tet = ball.tetrahedron(i)
        f, w = names[i].index("F"), names[i].index("W")
        other = 3 - f - w
        pf.add(tet.edge(f, 3).index())
        pw.add(tet.edge(w, 3).index())
        record = (tet.triangle(other).index(), tet.edge(f, w).index())
        if label in signatures:
            assert signatures[label] == record
        signatures[label] = record
    assert len(pf) == 1 and len(pw) == colour_count + len(guards)
    assert set(signatures) == set(roots) | set(range(1, g+1)) | guard_darts
    assert len(set(signatures.values())) == g + colour_count + len(guards)
    if not compression_data:
        return ball, signatures
    # Each entry is an old tetrahedron occurrence. Native edits can
    # renumber true faces, edges and vertices even in unmodified cells.
    cones = defaultdict(list)
    for j in range(cut_triangles):
        if parent[j][0] == 1:
            cones[parent[j][1]].append(j)

    def cone_face(label, a_name, b_name):
        for j in cones[label]:
            if {a_name, b_name} <= set(names[j]):
                return j, 3 - names[j].index(a_name) - names[j].index(b_name)
        raise AssertionError((label, a_name, b_name))

    data = {}
    for leaf in range(1, g + 1):
        m = f"BF{leaf}"
        b = cone_face(g + leaf, "B", "F")
        fm = cone_face(leaf, "F", m)
        bm = cone_face(leaf, "B", m)
        cap_pair = caps[1, leaf]
        faces = [b, fm, bm]
        for j in cap_pair:
            faces.append((j, 1 - names[j].index(m)))
        representatives = {
            "B": (b[0], names[b[0]].index("B")),
            "F": (b[0], names[b[0]].index("F")),
            "M": (fm[0], names[fm[0]].index(m)),
            "P": (b[0], 3),
            "C": (cap_pair[0], 2),
        }
        witnesses = {
            "Y": cone_face(g + leaf, "F", f"WF{g + leaf}"),
        }
        if leaf in guards:
            witnesses["guard"] = cone_face(guards[leaf], "W", "F")
        data[leaf] = (faces, representatives, witnesses)
    if not material_roles:
        return ball, signatures, data
    cap_context = {}
    for arc, pair in caps.items():
        for shore, tet_id in enumerate(pair):
            cap_context[tet_id] = arc, shore
    roles = []
    for tet_id, labels in enumerate(names):
        if tet_id in parent:
            sign, label = parent[tet_id]
            kind = "equator"
        else:
            (sign, label), shore = cap_context[tet_id]
            kind = f"cap{shore}"
        if label in guard_darts:
            site_type = "guard"
        else:
            site_type = "root" if label <= 0 else "x" if label <= g else "y"
        corner_types = tuple(vertex.rstrip("0123456789") for vertex in labels) + ("P",)
        roles.append((kind, sign, site_type, corner_types))
    return ball, signatures, data, roles


def attach_primitive_handle(t, record):
    """Thicken a five-face annulus, then glue a triangular prism 2-handle."""
    face_occurrences, representatives = record[:2]
    cap = [("B", "F", "M")]
    refs = attach_polygon_handle(t, face_occurrences, representatives, cap)
    return {sign: ref for (_, sign), ref in refs.items()}


def attach_polygon_handle(t, face_occurrences, representatives, cap_triangles):
    """Open the specified cone faces, thicken the rim, and cap by a polygon prism."""
    true_names = {t.tetrahedron(i).vertex(j).index(): name
                  for name, (i, j) in representatives.items()}
    assert len(true_names) == len(representatives)
    rim = set().union(*map(set, cap_triangles))
    opened = []
    rim_edges = {}
    for i, f in face_occurrences:
        old = t.tetrahedron(i)
        neighbour = old.adjacentTetrahedron(f).index()
        perm = old.adjacentGluing(f)
        corners = {true_names[old.vertex(j).index()]: j for j in range(4) if j != f}
        edges = {}
        for a_name, a_corner in corners.items():
            for b_name, b_corner in corners.items():
                if a_corner < b_corner:
                    key = frozenset((a_name, b_name))
                    edges[key] = old.edge(a_corner, b_corner).index()
                    if key <= rim:
                        rim_edges[key] = edges[key]
        other = {name: perm[j] for name, j in corners.items()}
        opened.append((((i, f, corners), (neighbour, perm[f], other)), edges))
    assert len({t.tetrahedron(i).triangle(f).index() for i, f in face_occurrences}) == len(face_occurrences)
    for i, f in face_occurrences:
        t.tetrahedron(i).unjoin(f)
    sides = defaultdict(set)
    for banks, _ in opened:
        for i, _, corners in banks:
            verts = {t.tetrahedron(i).vertex(corners[z]).index() for z in corners if z in rim}
            for v in verts:
                sides[v].update(verts)
    assert len(sides) == 2 * len(rim)
    component = {min(sides)}
    while component != (bigger := set.union(*(sides[v] for v in component))):
        component = bigger
    assert len(component) == len(rim)
    bank_sign = {v: '+' if v in component else '-' for v in sides}
    attachments = {}
    pieces = []
    for k, (banks, edges) in enumerate(opened):
        pieces.append((k, sorted(banks[0][2]), edges))
        for i, f, corners in banks:
            old = t.tetrahedron(i)
            signs = {bank_sign[old.vertex(corners[z]).index()] for z in corners if z in rim}
            sign, = signs
            positions = {(z, sign if z in rim else ''): j for z, j in corners.items()}
            attachments[k, sign] = (i, f, positions)
    cap = len(pieces)
    for j, corners in enumerate(cap_triangles):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            pair = frozenset((corners[a], corners[b]))
            rim_edges.setdefault(pair, ("cap diagonal", pair))
        pieces.append((cap + j, sorted(corners), rim_edges))
    glue = defaultdict(list)
    cap_refs = {}
    for k, labels, edges in pieces:
        moving = [z for z in labels if z in rim]
        stationary = [(z, '') for z in labels if z not in rim]
        for j in range(len(moving)):
            tet = t.newTetrahedron()
            corners = (stationary + [(z, '+') for z in moving[:j + 1]] +
                       [(z, '-') for z in moving[j:]])
            for f in range(4):
                ports = {tok: n for n, tok in enumerate(corners) if n != f}
                names3 = frozenset(z for z, _ in ports)
                signs = {sign for _, sign in ports if sign}
                if len(signs) == 1 and len(names3) == 3:
                    sign, = signs
                    if k >= cap:
                        cap_refs[k - cap, sign] = (tet.index(), f, ports)
                    else:
                        old_i, old_f, old_ports = attachments[k, sign]
                        perm = [None] * 4
                        for tok, n in ports.items():
                            perm[n] = old_ports[tok]
                        perm[f] = old_f
                        tet.join(f, t.tetrahedron(old_i), R.Perm4(*perm))
                else:
                    target = ('edge', edges[names3]) if len(names3) == 2 else ('cell', k)
                    glue[target, frozenset(ports)].append((tet.index(), f, ports))
    for pair in glue.values():
        assert len(pair) == 2, pair
        (i, f, left), (j, h, right) = pair
        perm = [None] * 4
        for tok, n in left.items():
            perm[n] = right[tok]
        perm[f] = h
        t.tetrahedron(i).join(f, t.tetrahedron(j), R.Perm4(*perm))
    assert len(cap_refs) == 2 * len(cap_triangles)
    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    return cap_refs


def guard_occurrence(t, edge_id, initial_f):
    edge = t.edge(edge_id)
    occurrence = edge.embedding(0)
    tet = occurrence.tetrahedron()
    f, w = (occurrence.vertices()[j] for j in range(2))
    if tet.vertex(w).index() == initial_f:
        w, f = f, w
    assert tet.vertex(f).index() == initial_f and tet.vertex(w).index() != initial_f
    return tet.index(), w, f


def edge_at(t, ref):
    i, a, b = ref
    return t.tetrahedron(i).edge(a, b)


def short_white_rim(t, first, last):
    wi, w, _ = first
    white = t.tetrahedron(wi).vertex(w).index()
    graph = defaultdict(list)
    for tet in t.tetrahedra():
        for f in range(4):
            if tet.adjacentTetrahedron(f) is not None:
                continue
            for corner in range(4):
                if corner != f and tet.vertex(corner).index() == white:
                    pair = [tet.edge(corner, j).index() for j in range(4) if j not in (f, corner)]
                    graph[pair[0]].append(pair[1])
                    graph[pair[1]].append(pair[0])
    start, stop = (edge_at(t, ref).index() for ref in (first, last))
    paths = deque([[start]])
    seen = {start}
    while paths:
        path = paths.popleft()
        if path[-1] == stop:
            return path
        for nxt in graph[path[-1]]:
            if nxt not in seen:
                seen.add(nxt)
                paths.append(path + [nxt])
    raise ValueError("guard directions are in different white link components")


def merge_front(t, first, last, max_distance=12):
    """Shorten the W boundary fan and identify its two opposing F daughters."""
    initial = short_white_rim(t, first, last)
    assert 2 <= len(initial) - 1 <= max_distance, initial
    path = initial
    while len(path) > 3:
        t.layerOn(t.edge(path[1]))
        new_path = short_white_rim(t, first, last)
        assert len(new_path) < len(path)
        path = new_path
    assert t.closeBook(t.edge(path[1]))
    assert edge_at(t, first) == edge_at(t, last)
    assert t.isValid() and t.isOrientable()
    return len(initial) - 1


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("order", nargs="*", type=int, default=[2, 4, 1, 3])
    args = parser.parse_args()
    if sorted(args.order) != list(range(1, len(args.order) + 1)):
        parser.error("order must be a permutation of 1 through its length")
    handlebody, guards, records = build(args.order, compression_data=True)
    print(dict(order=args.order, tetrahedra=handlebody.size(),
               boundary_euler=handlebody.boundaryComponent(0).eulerChar(),
               first_betti=handlebody.homology().rank(), distinct_WF_guards=len(guards),
               physical_PF=1, initial_physical_PW=1))
    for leaf in args.order:
        attached = R.Triangulation3(handlebody)
        f_tet, f_corner = records[leaf][1]["F"]
        initial_f = attached.tetrahedron(f_tet).vertex(f_corner).index()
        flanks = [guard_occurrence(attached, guards[j][1], initial_f)
                  for j in (leaf - 1, leaf)]
        attach_primitive_handle(attached, records[leaf])
        assert attached.size() == handlebody.size() + 11
        assert attached.boundaryComponent(0).eulerChar() == 4 - 2 * len(args.order)
        homology = attached.homology()
        assert homology.rank() == len(args.order) - 1 and homology.countInvariantFactors() == 0
        merge_front(attached, *flanks)
    print(f"All {len(records)} native one-step 2-handles passed.")


if __name__ == "__main__":
    main()
