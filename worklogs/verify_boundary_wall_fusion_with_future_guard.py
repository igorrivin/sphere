"""Relative wall fusion in a triangulated ball, with a following guarded link path."""

from collections import defaultdict

try:
    from regina import Perm4, Triangulation3, Edge3
except ImportError:
    from regina.engine import Perm4, Triangulation3, Edge3


def suspend_disk():
    """W and X are poles. F is on the disk rim; P and J lie in its interior."""
    disk = ["PFJ", "JFE", "JEA", "PJA", "PAB", "PBC", "PCF"]
    names = [pole + tri for pole in "WX" for tri in disk]
    t = Triangulation3()
    t.newTetrahedra(len(names))
    facets = {}
    refs = {}
    for i, tet in enumerate(names):
        for j, name in enumerate(tet):
            refs.setdefault(name, (i, j))
            key = frozenset(tet.replace(name, ""))
            if key in facets:
                k, l = facets.pop(key)
                perm = [l if s == j else names[k].index(vertex)
                        for s, vertex in enumerate(tet)]
                t.tetrahedron(i).join(j, t.tetrahedron(k), Perm4(*perm))
            else:
                facets[key] = (i, j)
    assert t.isBall()
    return t, refs


def vertex(t, ref):
    return t.tetrahedron(ref[0]).vertex(ref[1]).index()


def rim_edges(t):
    return sum(e.isBoundary() for e in t.edges())


def edge_between(t, refs, a, b):
    ends = {vertex(t, refs[a]), vertex(t, refs[b])}
    return [e for e in t.edges() if {e.vertex(j).index() for j in range(2)} == ends]


def face_occurrences(t, refs, letters):
    desired = {vertex(t, refs[a]) for a in letters}
    return [face.embedding(0) for face in t.triangles()
            if {face.vertex(j).index() for j in range(3)} == desired]


def unique(items):
    assert len(items) == 1, len(items)
    return items[0]


def corners_of_edge(t, em, refs, a, b):
    tet = em.simplex()
    ends = [next(j for j in range(4) if j != em.face() and
                 tet.vertex(j).index() == vertex(t, refs[name])) for name in (a, b)]
    return (tet.index(), *ends)


def physical_edge(t, recorded):
    idx, a, b = recorded
    return t.tetrahedron(idx).edge(Edge3.edgeNumber[a][b])


def face_ref(em):
    return em.simplex().index(), em.face()


def physical_face(t, recorded):
    idx, opposite = recorded
    return t.tetrahedron(idx).triangle(opposite)


def open_faces(t, axis, faces):
    ids = {em.simplex().triangle(em.face()).index() for em in faces}
    slots = [j for j, em in enumerate(axis.embeddings())
             if em.simplex().triangle(em.vertices()[3]).index() in ids]
    assert len(slots) == 2 and t.move02(axis, *slots)


def split_along_link_bigon(t, w_id, faces, require_valid=True):
    # Two new tetrahedra interpolate opposite W corners on the two true faces.
    # This is the boundary version of the face table in verify_four_face_tree_restoration.
    old_w = [(tet.index(), j) for tet in t.tetrahedra() for j in range(4)
             if tet.vertex(j).index() == w_id]
    records = []
    for em in faces:
        src, opposite = em.simplex(), em.face()
        w = unique([j for j in range(4) if j != opposite and src.vertex(j).index() == w_id])
        x, y = [j for j in range(4) if j not in (opposite, w)]
        records.append((src.index(), opposite, w, x, y, src.adjacentTetrahedron(opposite).index(),
                        src.adjacentGluing(opposite), src.edge(Edge3.edgeNumber[w][x]).index(),
                        src.edge(Edge3.edgeNumber[w][y]).index()))
    for i, op, *_ in records:
        t.tetrahedron(i).unjoin(op)
    daughters = sorted({vertex(t, ref) for ref in old_w})
    assert len(daughters) == 2
    sides = defaultdict(list)
    banks = [daughters.index(vertex(t, (i, w))) for i, _, w, *_ in records]
    bridge = None
    for (i, op, w, x, y, n, old_glue, dx, dy), bank in zip(records, banks):
        new = t.newTetrahedron()
        order = [None, None, x, y]
        order[bank] = w
        order[1-bank] = op
        new.join(1-bank, t.tetrahedron(i), Perm4(*order))
        other = [old_glue[v] for v in order]
        other[0], other[1] = other[1], other[0]
        new.join(bank, t.tetrahedron(n), Perm4(*other))
        sides[dx].append((new.index(), 3, 2))
        sides[dy].append((new.index(), 2, 3))
        bridge = new.index()
    assert len(sides) == 2
    for occurrences in sides.values():
        (i, f, x), (j, g, y) = occurrences
        glue = [0, 1, None, None]
        glue[f], glue[x] = g, y
        t.tetrahedron(i).join(f, t.tetrahedron(j), Perm4(*glue))
    if require_valid:
        assert t.isValid() and t.isBall()
    return t.tetrahedron(bridge).edge(0)


def run(use_collar, same_backing_p, same_front_f):
    t, refs = suspend_disk()
    # Choose a reference at W in the untouched outside sector.
    refs["W"] = (4, 0)
    if same_backing_p:
        # Two different physical WP directions ending at the very same P.
        open_faces(t, unique(edge_between(t, refs, "W", "P")),
                   [unique(face_occurrences(t, refs, "WPF")),
                    unique(face_occurrences(t, refs, "WPA"))])
        assert t.isBall() and len(edge_between(t, refs, "W", "P")) == 2
    before = t.size()
    axis = unique(edge_between(t, refs, "F", "P"))
    face = face_occurrences(t, refs, "WPF")[0]
    pw = corners_of_edge(t, face, refs, "W", "P")
    # Save pre-existing corner occurrences away from every subsequently deleted cell.
    by_direction = {physical_edge(t, corners_of_edge(t, em, refs, "W", "P")).index():
                    corners_of_edge(t, em, refs, "W", "P")
                    for em in face_occurrences(t, refs, "WPA")}
    if same_backing_p:
        next_pw = unique([r for edge_id, r in by_direction.items()
                          if edge_id != physical_edge(t, pw).index()])
    open_faces(t, axis, [face, unique(face_occurrences(t, refs, "XPF"))])
    assert t.isBall() and t.size() == before + 2
    assert len(edge_between(t, refs, "F", "P")) == 2
    assert len(face_occurrences(t, refs, "WPF")) == 2 + same_backing_p
    assert unique(edge_between(t, refs, "W", "F")).isBoundary()
    assert not physical_edge(t, pw).isBoundary()
    assert len(face_occurrences(t, refs, "WFJ")) == len(face_occurrences(t, refs, "WJA")) == 1
    faces = [em for em in face_occurrences(t, refs, "WPF")
             if physical_edge(t, corners_of_edge(t, em, refs, "W", "P"))
             == physical_edge(t, pw)]
    assert len(faces) == 2
    current_faces = [face_ref(em) for em in faces]
    axes = [corners_of_edge(t, em, refs, "F", "P") for em in faces]
    assert physical_edge(t, axes[0]) != physical_edge(t, axes[1])
    future_patches = []
    def guard_record(em, via, rim):
        return (face_ref(em), corners_of_edge(t, em, refs, "W", via),
                corners_of_edge(t, em, refs, "W", rim))
    for patch, rim in [("WFJ", "F"), ("WJA", "A")]:
        future_patches.append(guard_record(unique(face_occurrences(t, refs, patch)), "J", rim))
    if same_backing_p:
        for patch, rim in [("WPF", "F"), ("WPA", "A")]:
            following = unique([em for em in face_occurrences(t, refs, patch)
                                if physical_edge(t, corners_of_edge(t, em, refs, "W", "P"))
                                == physical_edge(t, next_pw)])
            future_patches.append(guard_record(following, "P", rim))
    old_wf = future_patches[0][2]
    old_wa = future_patches[1][2]
    if same_front_f:
        # Fold facets XFE and XEA away from W. F=A as a manifold vertex,
        # while the two guarded directions in the disk lk(W) stay distinct.
        assert t.closeBook(unique(edge_between(t, refs, "X", "E")))
        assert vertex(t, refs["F"]) == vertex(t, refs["A"]) and t.isBall()
        assert physical_edge(t, old_wf) != physical_edge(t, old_wa)
    boundary_edges = rim_edges(t)
    if use_collar:
        first = t.layerOn(physical_edge(t, old_wf))
        second = t.layerOn(first.edge(5))
        first_id, second_id = first.index(), second.index()
        assert t.isBall() and not physical_edge(t, old_wf).isBoundary()
    faces = [physical_face(t, record).embedding(0) for record in current_faces]
    bridge = split_along_link_bigon(t, vertex(t, refs["W"]), faces)
    assert bridge.degree() == 2 and t.has20(bridge)
    assert t.move20(bridge)
    assert t.isValid() and t.isBall()

    if use_collar:
        assert t.hasShellBoundary(t.tetrahedron(second_id))
        assert t.shellBoundary(t.tetrahedron(second_id))
        assert t.hasShellBoundary(t.tetrahedron(first_id))
        assert t.shellBoundary(t.tetrahedron(first_id))

    assert t.isBall() and t.size() == before + 2 and rim_edges(t) == boundary_edges
    assert physical_edge(t, axes[0]) == physical_edge(t, axes[1])
    outer_w = t.vertex(vertex(t, refs["W"]))
    assert outer_w.isBoundary()
    assert physical_edge(t, old_wf) != physical_edge(t, old_wa)
    for i in range(0, len(future_patches), 2):
        left, right = future_patches[i : i + 2]
        assert physical_face(t, left[0]) != physical_face(t, right[0])
        assert physical_edge(t, left[1]) == physical_edge(t, right[1])
        assert not physical_edge(t, left[1]).isBoundary()
        for (rec, radial, rim), expected in zip((left, right), (old_wf, old_wa)):
            face = physical_face(t, rec)
            assert outer_w in [face.vertex(j) for j in range(3)]
            assert {physical_edge(t, rim).index(), physical_edge(t, radial).index()} <= {
                face.edge(j).index() for j in range(3)}
            assert physical_edge(t, rim) == physical_edge(t, expected)
            assert physical_edge(t, rim).isBoundary()
    print(f"collar={use_collar}, shared P={same_backing_p}, shared F={same_front_f}: "
          "one FP, both next faces on outer W")


if __name__ == "__main__":
    for collar in (True, False):
        for same_p in (False, True):
            for same_f in (False, True):
                run(collar, same_p, same_f)
