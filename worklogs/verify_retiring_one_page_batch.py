"""Replay one bulk receipt while retiring all working page inscriptions in Regina."""

from collections import defaultdict
from itertools import combinations, permutations

from verify_independent_book_page_cuts import FaceTable, add_lune, assemble_cells, rim_edges
from verify_interleaved_two_hub_reset import occurrence_split


def edge_table(tri, faces):
    result = defaultdict(set)
    for edge in tri.edges():
        names = frozenset(faces.names[edge.vertex(i).index()] for i in (0, 1))
        result[names].add(edge.index())
    return result


def tagged_tet(tri, label):
    match, = (tet for tet in tri.tetrahedra() if tet.description() == label)
    return match


def native_reset(chosen, retirement=None):
    poles = tuple(range(6))
    sites = tuple(range(6, 14))
    p, q = poles[:2]
    u, v = poles[3:5]
    backing = sites[0]
    cells = [(a, b, x, y) for a, b in rim_edges(poles) for x, y in rim_edges(sites)]
    tri, original, boundary = assemble_cells(cells)
    assert not boundary and tri.isSphere()
    initial = tri.size()
    lune_tags = {}
    for x in chosen:
        at = tri.size()
        add_lune(tri, original, (p, q), backing, x)
        tag = f"native lune for {x}"
        tri.tetrahedron(at).setDescription(tag)
        lune_tags[x] = tag
    assert tri.size() == initial + 2*len(chosen)
    before = FaceTable(tri, original)
    assert len(edge_table(tri, before)[frozenset((p, q))]) == len(chosen) + 1

    frames = []
    for x in chosen:
        (i, facet, corners), = before.lookup((u, v, x))
        frames.append((i, facet, (corners[v], corners[x], corners[u])))
    receipt_tet, receipt_corner = occurrence_split(tri, (), original[u], face_frames=frames)
    receipt_tag = "fresh bulk receipt"
    tri.tetrahedron(receipt_tet).setDescription(receipt_tag)
    assert tri.size() == initial + 4*len(chosen)

    # Every archived old inscription is still an actual native degree-two edge.
    for x in retirement or reversed(chosen):
        tet = tagged_tet(tri, lune_tags[x])
        anchor = tagged_tet(tri, receipt_tag)
        faces = FaceTable(tri, {**original, "z": (anchor.index(), receipt_corner)})
        corners = {faces.names[tet.vertex(k).index()]: k for k in range(4)}
        edge = tet.edge(corners[x], corners[backing])
        assert edge.degree() == 2 and tri.move20(edge)
    anchor = tagged_tet(tri, receipt_tag)
    faces = FaceTable(tri, {**original, "z": (anchor.index(), receipt_corner)})
    edges = edge_table(tri, faces)
    assert tri.isValid() and tri.isClosed() and tri.isOrientable() and tri.isSphere()
    assert tri.size() == initial + 2*len(chosen)

    work, = edges[frozenset((p, q))]
    expected_sectors = {frozenset((x,y)) for x, y in rim_edges(sites)}
    actual_sectors = []
    for embedding in tri.edge(work).embeddings():
        order = embedding.vertices()
        tet = embedding.simplex()
        actual_sectors.append(frozenset(faces.names[tet.vertex(order[k]).index()]
                                        for k in (2, 3)))
    assert len(actual_sectors) == len(sites) and set(actual_sectors) == expected_sectors
    for x in sites:
        sole, = faces.lookup((p, q, x))
        assert faces.edge_id(sole, p, q) == work

    # Read the retired sites just from z's true neighbours, omitting the two poles.
    archived = {x for x in sites if edges[frozenset(("z", x))]}
    assert archived == set(chosen)
    for x in archived:
        leaf, = edges[frozenset(("z", x))]
        assert tri.edge(leaf).degree() == 2
    adjacent = {name for pair, physical in edges.items() if physical and "z" in pair
                for name in pair if name != "z"}
    assert adjacent == {u, v, *chosen}
    uz, = edges[frozenset((u, "z"))]
    zv, = edges[frozenset(("z", v))]
    seen = []
    for triangle in faces.lookup((u, v, "z")):
        seen.append(faces.edge_id(triangle, u, v))
        assert faces.edge_id(triangle, u, "z") == uz
        assert faces.edge_id(triangle, "z", v) == zv
    assert len(seen) == len(chosen)
    assert set(seen) == edges[frozenset((u, v))]

    return tri, original, (anchor.index(), receipt_corner), sites


def second_reset(first_batch, second_batch):
    tri, original, w1, sites = native_reset(first_batch)
    p, q, u, v = 0, 1, 3, 4
    with_first = {**original, "w1": w1}
    for x in second_batch:
        at = tri.size()
        add_lune(tri, with_first, (p, q), sites[0], x)
        tri.tetrahedron(at).setDescription(f"second working lune {x}")
    old = FaceTable(tri, with_first)

    parents = {}
    for edge_id in edge_table(tri, old)[frozenset((u, v))]:
        edge = tri.edge(edge_id)
        old_germs = []
        for emb in edge.embeddings():
            tet = emb.simplex()
            cs = {old.names[tet.vertex(i).index()]: i for i in range(4)}
            old_germs.append((tet.index(), cs[u], cs[v]))
        parents[edge_id] = old_germs

    def frame(face, last):
        i, facet, c = face
        return i, facet, (c[v], c[last], c[u])

    frames = []
    sites_by_parent = defaultdict(list)
    for x in second_batch:
        leaf, = old.lookup((u, v, x))
        parent = old.edge_id(leaf, u, v)
        sites_by_parent[parent].append(x)
        frames.append(frame(leaf, x))
    for socket in old.lookup((u, v, "w1")):
        if old.edge_id(socket, u, v) in sites_by_parent:
            frames.append(frame(socket, "w1"))
    assert len(frames) == len(second_batch) + len(sites_by_parent)
    tag = "second bulk receipt"
    fresh_t, fresh_corner = occurrence_split(tri, (), original[u], face_frames=frames)
    tri.tetrahedron(fresh_t).setDescription(tag)
    for x in reversed(second_batch):
        receipt = tagged_tet(tri, tag)
        tet = tagged_tet(tri, f"second working lune {x}")
        faces = FaceTable(tri, {**with_first, "w2": (receipt.index(), fresh_corner)})
        cs = {faces.names[tet.vertex(k).index()]: k for k in range(4)}
        edge = tet.edge(cs[x], cs[sites[0]])
        assert edge.degree() == 2 and tri.move20(edge)
    receipt = tagged_tet(tri, tag)
    faces = FaceTable(tri, {**with_first, "w2": (receipt.index(), fresh_corner)})
    edges = edge_table(tri, faces)
    assert tri.isSphere() and tri.size() == 48 + 2*len(first_batch) + 2*len(frames)
    for w, batch in (("w1", first_batch), ("w2", second_batch)):
        assert {x for x in sites if edges[frozenset((w, x))]} == set(batch)
    working, = edges[frozenset((p, q))]
    for x in sites:
        page, = faces.lookup((p, q, x))
        assert faces.edge_id(page, p, q) == working
    assert tri.edge(working).degree() == len(sites)

    # Both triangles must use the same physical diagonal; their other
    # sides must gauge the same three-edge path for all UV daughters.
    uw2, = edges[frozenset((u, "w2"))]
    bridge, = edges[frozenset(("w2", "w1"))]
    w1v, = edges[frozenset(("w1", v))]
    covered = set()
    for parent, germs in parents.items():
        children = {tri.tetrahedron(i).edge(a, b).index() for i, a, b in germs}
        assert len(children) == len(sites_by_parent.get(parent, [])) + 1
        if parent in sites_by_parent:
            first_tip, second_tip, diag_start, diag_end = "w2", "w1", v, "w2"
        else:
            first_tip, second_tip, diag_start, diag_end = "w1", "w2", u, "w1"
        for child in children:
            candidates = [f for f in faces.lookup((u, v, first_tip))
                          if faces.edge_id(f, u, v) == child]
            assert candidates
            caps = []
            for first in candidates:
                diagonal = faces.edge_id(first, diag_start, diag_end)
                for second in faces.lookup((diag_start, diag_end, second_tip)):
                    if faces.edge_id(second, diag_start, diag_end) != diagonal:
                        continue
                    physical_sides = {faces.edge_id(face, a, b)
                                      for face in (first, second)
                                      for a, b in combinations(face[2], 2)}
                    if physical_sides == {child, uw2, bridge, w1v, diagonal}:
                        caps.append((first[:2], second[:2]))
            assert caps
        assert not (children & covered)
        covered.update(children)
    assert covered == edges[frozenset((u, v))]
    return len(sites_by_parent)


def polygon_certificates(faces, edges, levels):
    """For each physical diagonal, triangulate towards the consecutive gauge chain."""
    accepted = {}
    for gap in range(1, len(levels)):
        for i in range(len(levels)-gap):
            j = i + gap
            a, b = levels[i], levels[j]
            possibilities = {}
            if gap == 1:
                gauge, = edges[frozenset((a, b))]
                possibilities[gauge] = ()
            else:
                for k in range(i+1, j):
                    h = levels[k]
                    for face in faces.lookup((a, h, b)):
                        left = faces.edge_id(face, a, h)
                        right = faces.edge_id(face, h, b)
                        if left in accepted[i, k] and right in accepted[k, j]:
                            outer = faces.edge_id(face, a, b)
                            possibilities[outer] = (*accepted[i, k][left], face,
                                                    *accepted[k, j][right])
            accepted[i, j] = possibilities
    return accepted


def link_tree(faces, edges, old_path, u, selected, backing):
    exterior = polygon_certificates(faces, edges, old_path)
    rank = {w: i for i, w in enumerate(old_path)}
    root, = edges[frozenset((u, old_path[-1]))]
    actual_levels = {}
    parent = {}
    distance = {root: 0}
    for w in reversed(old_path):
        i = rank[w]
        for germ in edges[frozenset((u, w))]:
            actual_levels[germ] = w
            if germ == root:
                continue
            choices = []
            for j in range(i+1, len(old_path)):
                newer = old_path[j]
                for face in faces.lookup((u, w, newer)):
                    if (faces.edge_id(face, u, w) != germ
                            or faces.edge_id(face, w, newer) not in exterior[i, j]):
                        continue
                    target = faces.edge_id(face, u, newer)
                    if target in distance:
                        choices.append((1 + distance[target], target, face))
            assert choices, (w, germ)
            length, next_germ, chosen = min(choices, key=lambda c: c[:2])
            parent[germ] = next_germ, chosen
            distance[germ] = length

    taken = {}
    for leaf, previous in [*((x, old_path[0]) for x in selected), (backing, old_path[-1])]:
        face, = faces.lookup((u, previous, leaf))
        source = faces.edge_id(face, u, leaf)
        germ = faces.edge_id(face, u, previous)
        actual_levels[source] = leaf
        taken[source] = germ, face
        while germ != root:
            next_germ, face = parent[germ]
            taken[germ] = next_germ, face
            germ = next_germ
    # The native slit helper groups radial cut edges by local corner role.
    # Orient its input tree by depth parity, allowing repeated true labels
    # on different physical directions of the U link.
    frames = []
    for source, (target, face) in taken.items():
        depth = 0
        at = source
        while at in taken:
            depth += 1
            at = taken[at][0]
        assert at == root
        first, second = (source, target) if depth % 2 else (target, source)
        t, f, corners = face
        frames.append((t, f, (corners[actual_levels[first]], corners[actual_levels[second]],
                              corners[u])))
    return frames


def check_disk(faces, triangles, perimeter):
    from collections import Counter

    assert len({(t, f) for t, f, _ in triangles}) == len(triangles)
    counts = Counter(faces.edge_id(face, a, b) for face in triangles
                     for a, b in combinations(face[2], 2))
    assert set(perimeter) == {e for e, degree in counts.items() if degree == 1}
    assert all(degree in (1, 2) for degree in counts.values())
    assert len(triangles) == len(perimeter)-2


def multiple_resets(batches):
    poles, sites = tuple(range(6)), tuple(range(6, 18))
    p, q, u, v = 0, 1, 3, 4
    backing = sites[0]
    cells = [(a, b, x, y) for a, b in rim_edges(poles) for x, y in rim_edges(sites)]
    tri, original, _ = assemble_cells(cells)
    previous = [v]
    sizes = []

    def known():
        return {**original, **{w: (tagged_tet(tri, w).index(), 3) for w in previous[1:]}}

    for number, batch in enumerate(batches, 1):
        start = tri.size()
        for x in batch:
            at = tri.size()
            add_lune(tri, known(), (p, q), backing, x)
            tri.tetrahedron(at).setDescription(f"working {x}")
        table = FaceTable(tri, known())
        edges = edge_table(tri, table)
        frames = link_tree(table, edges, previous, u, batch, backing)
        assert len(frames) <= 1 + number*len(batch)
        i, k = occurrence_split(tri, (), original[u], face_frames=frames)
        assert k == 3
        new = f"epoch {number}"
        tri.tetrahedron(i).setDescription(new)
        previous.append(new)
        for x in reversed(batch):
            table = FaceTable(tri, known())
            tet = tagged_tet(tri, f"working {x}")
            cs = {table.names[tet.vertex(k).index()]: k for k in range(4)}
            assert tri.move20(tet.edge(cs[x], cs[backing]))
        table = FaceTable(tri, known())
        edges = edge_table(tri, table)
        assert tri.isSphere() and tri.size() == start + 2*len(frames)
        work, = edges[frozenset((p, q))]
        for x in sites:
            page, = table.lookup((p, q, x))
            assert table.edge_id(page, p, q) == work
        for w, chosen in zip(previous[1:], batches):
            assert {x for x in sites if edges[frozenset((x, w))]} == {backing, *chosen}

        path = (*previous, u)
        certificates = polygon_certificates(table, edges, path)
        gauges = []
        for a, b in zip(path, path[1:]):
            gauge, = edges[frozenset((a, b))]
            gauges.append(gauge)
        for daughter in edges[frozenset((u, v))]:
            disk = certificates[0, len(path)-1][daughter]
            check_disk(table, disk, [*gauges, daughter])

        # A single actual backing fan mates every one of those gauge paths.
        fan = []
        for (a, b), gauge in zip(zip(path, path[1:]), gauges):
            page, = table.lookup((backing, a, b))
            assert table.edge_id(page, a, b) == gauge
            fan.append(page)
        vr, = edges[frozenset((v, backing))]
        ur, = edges[frozenset((u, backing))]
        check_disk(table, fan, [*gauges, ur, vr])
        sizes.append(len(frames))
    return tuple(sizes)


def main():
    count = 0
    # Sites adjacent to the backing on the C8 already have an old backing edge.
    # Include them too, forcing the receipts to use the inserted physical copies.
    for batch in combinations(range(7, 14), 3):
        for order in permutations(batch):
            native_reset(order)
            count += 1
    for retire in permutations((7, 9, 13)):
        native_reset((13, 7, 9), retire)
    first = (7, 9, 12)
    spare = sorted(set(range(7, 14)) - set(first))
    sectors = {second_reset(first, batch) for k in range(1, len(spare) + 1)
               for batch in combinations(spare, k)}
    assert sectors == {1, 2, 3}
    histories = [((7, 12), (10, 15), (9, 14), (8, 16), (11, 17)),
                 ((8, 14, 17), (10,), (11, 15), (9, 13), (7, 12)),
                 ((8,), (11,), (7,), (15,), (10,)),
                 ((7, 8, 9), (10, 11), (12, 13), (14, 15), (16, 17))]
    costs = [multiple_resets(batches) for batches in histories]
    print(f"Five epochs on one spare gauge, actual slit edge counts {costs}; "
          "every daughter disk and common backing fan checked")
    print(f"15 second resets covering one, two, or three old sectors; "
          "all spare daughters cap to three common physical gauges")
    print(f"{count} three-site bulk resets plus all six retirement orders for one batch in C6*C8; 48 initial and 54 final "
          "tetrahedra, restored working links and exact receipt neighbours")


if __name__ == "__main__":
    main()
