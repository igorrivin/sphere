"""Shortcut two consecutive comparison disks in an actual triangulated three-sphere."""

from collections import defaultdict

from verify_loop_rail_and_fusion_filler import intrinsic_disk, suspended_sphere
from verify_private_pole_surgery_ports import R


def require(test, message):
    if not test:
        raise ValueError(message)


def slit_and_cone(tri, faces):
    """Cone the doubled boundary of a certified embedded disk in a closed triangulation."""
    old_size = tri.size()
    sides = []
    for face in faces:
        occurrence = tri.triangle(face).embedding(0)
        tet, j = occurrence.simplex(), occurrence.face()
        other, p = tet.adjacentTetrahedron(j), tet.adjacentGluing(j)
        sides.append(((tet.index(), j), (other.index(), p[j])))
    for first, _ in sides:
        tri.tetrahedron(first[0]).unjoin(first[1])
    require(tri.countBoundaryComponents() == 1 and tri.boundaryComponent(0).eulerChar() == 2,
            'Slitting the disk must expose a sphere')

    bases, sewing = [], defaultdict(list)
    for i, j in (flag for pair in sides for flag in pair):
        tet = tri.tetrahedron(i)
        corners = [k for k in range(4) if k != j] + [j]
        vertices = [tet.vertex(v).index() for v in corners[:3]]
        require(len(set(vertices)) == 3, 'This coning helper uses three distinct face vertices')
        for omit in range(3):
            a, b = [k for k in range(3) if k != omit]
            edge = tet.edge(corners[a], corners[b]).index()
            sewing[edge].append((len(bases), omit, vertices))
        bases.append((i, corners))

    cones = tri.newTetrahedra(len(bases))
    for k, (i, corners) in enumerate(bases):
        cones[k].join(3, tri.tetrahedron(i), R.Perm4(*corners))
    for entries in sewing.values():
        (i, a, left), (j, b, right) = entries
        p = R.Perm4(*[b if k == a else right.index(left[k]) for k in range(3)], 3)
        cones[i].join(a, cones[j], p)
    require(tri.isValid() and tri.isClosed() and tri.size() == old_size + 2 * len(faces),
            'Cone filling and exact size')
    return old_size, sides


def face_witnesses(tet, j):
    other, perm = tet.adjacentTetrahedron(j), tet.adjacentGluing(j)
    return ((tet.description(), j), (other.description(), perm[j]))


def resolve(tri, marked):
    surviving = {tet.description(): tet for tet in tri.tetrahedra() if tet.description()}
    panels = []
    for boundary, middle in marked:
        outer = next((surviving[name], j) for name, j in boundary if name in surviving)
        inner = next(((surviving[name], j) for name, j in middle if name in surviving), None)
        if inner is None:
            # Both old tetrahedra on this hub face were consumed by adjacent preparation moves.
            tet, f = outer
            vertices = {tet.vertex(k).index() for k in range(4) if k != f}
            inner_face, = (face for face in tri.triangles()
                           if face.index() != tet.triangle(f).index()
                           and {face.vertex(k).index() for k in range(3)} == vertices)
            em = inner_face.embedding(0)
            inner = em.simplex(), em.face()
        panels.append([outer, inner])
    return panels


def prepared_star():
    tri, side = suspended_sphere(0)
    for tet in tri.tetrahedra():
        tet.setDescription(f'original-{tet.index()}')
    marked = [[face_witnesses(tri.tetrahedron(side((leaf, 6), v)), 3) for v in (leaf, 6)]
              for leaf in range(3)]
    for k in range(2):
        panels = resolve(tri, marked[k:k+2])
        terminals = {next(te.vertex(j).index() for j in range(4)
                          if j not in (0, 1, f)) for (te, f), _ in panels}
        mid = panels[0][1][0].edge(0, 1)
        neighbours = defaultdict(set)
        for em in mid.embeddings():
            tet, p = em.simplex(), em.vertices()
            a, b = tet.vertex(p[2]).index(), tet.vertex(p[3]).index()
            if a in terminals:
                neighbours[b].add(a)
            if b in terminals:
                neighbours[a].add(b)
        chamber, = (a for a, seen in neighbours.items() if seen == terminals)
        em = next(em for em in mid.embeddings()
                  if em.simplex().vertex(em.vertices()[2]).index() == chamber)
        require(tri.pachner(em.simplex().triangle(em.vertices()[3])), 'Preparing the consecutive wedge')
    return tri, resolve(tri, marked)


def add_and_verify(tri, panels):
    poles = {panels[0][0][0].vertex(j).index() for j in (0, 1)}
    rail_flags, panel_ids = [], []
    for pair in panels:
        rails, faces = [], []
        for tet, j in pair:
            a, b = [k for k in range(4) if tet.vertex(k).index() in poles]
            rails.append((tet.index(), a, b))
            faces.append(tet.triangle(j).index())
        rail_flags.append(rails)
        panel_ids.append(faces)

    def rail(flag):
        t, a, b = flag
        return tri.tetrahedron(t).edge(a, b)

    middle = rail(rail_flags[0][1])
    require(middle.index() == rail(rail_flags[1][1]).index(), 'Same middle rail')
    termini = {pair[1] for pair in panel_ids}
    between, = (tet for tet in tri.tetrahedra()
                if termini <= {tet.triangle(j).index() for j in range(4)})
    other = [between.triangle(j).index() for j in range(4) if between.triangle(j).index() not in termini]
    bypass = [panel_ids[0][0], panel_ids[1][0], *other]
    intrinsic_disk(tri, bypass, [rail(pair[0]).index() for pair in rail_flags])

    old_valence = middle.degree()
    old_word = [(em.simplex().index(), em.vertices()[2]) for em in middle.embeddings()]
    start, banks = slit_and_cone(tri, bypass)
    middle = rail(rail_flags[0][1])
    current_word = [(em.simplex().index(), em.vertices()[2]) for em in middle.embeddings()]
    require(current_word == old_word, 'Whole middle rail link, with characteristic flags')
    outer = [rail(pair[0]).index() for pair in rail_flags]
    require(len(set(outer + [middle.index()])) == 3, 'Three original true rails')
    fresh = {}
    for j in range(start, tri.size()):
        tet = tri.tetrahedron(j)
        for k in range(3):
            face = tet.triangle(k)
            for edge in {face.edge(h).index() for h in range(3)} & set(outer):
                fresh[edge] = face.index()
    intrinsic_disk(tri, list(fresh.values()), outer)

    retained = []
    for i, pair in enumerate(panels):
        inside = pair[1][0].triangle(pair[1][1])
        old_radii = {inside.edge(j).index() for j in range(3)} - {middle.index()}
        surviving = []
        for te, j in banks[i]:
            face = tri.tetrahedron(te).triangle(j)
            if old_radii <= {face.edge(k).index() for k in range(3)}:
                surviving.append(face.index())
        end, = surviving
        first_tet, first_corner = next((tri.tetrahedron(h), j) for h, j in banks[i]
                                      if tri.tetrahedron(h).triangle(j).index() == end)
        retained.append([(first_tet, first_corner), pair[1]])
        intrinsic_disk(tri, [inside.index(), end], [middle.index(), outer[i]])
        ring = [em.simplex().triangle(em.vertices()[2]).index() for em in tri.edge(outer[i]).embeddings()]
        pos = ring.index(fresh[outer[i]])
        require(end in (ring[(pos-1) % len(ring)], ring[(pos+1) % len(ring)]),
                'Fresh comparison immediately adjacent to the retained original terminal')
    witnesses = []
    for e in outer:
        em = tri.triangle(fresh[e]).embedding(0)
        witnesses.append((em.simplex().index(), em.face()))
    return retained, witnesses, [rail_flags[k][0] for k in range(2)], old_valence


def verify():
    tri, panels = prepared_star()
    old_count = tri.size()
    first, disk_one, rim_one, valence = add_and_verify(tri, panels[:2])
    second, _, _, valence_two = add_and_verify(tri, [first[1], panels[2]])
    require(valence == valence_two, 'Hub unchanged by both shortcuts')
    # The new first rim disk and the unused first spoke still exist after the second cut.
    for faces, rails in [
        ([tri.tetrahedron(i).triangle(j).index() for i, j in disk_one],
         [tri.tetrahedron(i).edge(a, b).index() for i, a, b in rim_one]),
        ([tet.triangle(j).index() for tet, j in first[0]],
         [tet.edge(0, 1).index() for tet, _ in first[0]]),
    ]:
        intrinsic_disk(tri, faces, rails)
    require(len(second) == 2 and tri.size() == old_count + 16, 'Two eight-tetrahedron shortcuts')
    copy = R.Triangulation3(tri)
    copy.simplify()
    require(copy.isSphere(), 'Recognition after both shortcuts')
    print(f'Two adjacent shortcuts cost 16 tetrahedra; hub degree {valence} and both new rims verified')


if __name__ == '__main__':
    verify()
