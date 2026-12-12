"""Fill a physical link polygon and expose the two directions to its private centre."""

from itertools import combinations

from verify_independent_book_page_cuts import FaceTable, R
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue, mate


def cap_polygon(tri, refs, apex, vertices, facets, tip):
    """Cone the two link disks from one true central vertex; return a new table."""
    assert len(vertices) == len(facets) >= 2 and tip not in refs
    table = FaceTable(tri, refs)
    labels = tetra_roles(tri, refs)
    ports = []
    directions = []
    face_ids = []
    for j, face in enumerate(facets):
        i, f, corners = face
        a, b = vertices[j], vertices[(j + 1) % len(vertices)]
        assert {apex, a, b} == set(corners) and len(corners) == 3
        if table.edge_id(face, apex, b) != table.edge_id(
            facets[(j + 1) % len(facets)], apex, b
        ):
            return None
        directions.append(table.edge_id(face, apex, a))
        face_ids.append(tri.tetrahedron(i).triangle(f).index())
        first = (i, f, labels[i])
        k, h, _ = mate(tri, first)
        second = (k, h, labels[k])
        parity = (
            tri.tetrahedron(i).orientation()
            * R.Perm4(corners[apex], corners[a], corners[b], f).sign()
        )
        ports.append((first, second) if parity == 1 else (second, first))
    if len(set(directions)) != len(directions) or len(set(face_ids)) != len(face_ids):
        return None
    out = R.Triangulation3(tri)
    for (i, f, _), _ in ports:
        out.tetrahedron(i).unjoin(f)
    count = len(vertices)
    cells = [[out.newTetrahedron().index() for j in range(count)] for shore in range(2)]
    roles = [(apex, tip, vertices[j], vertices[(j + 1) % count]) for j in range(count)]
    for j, row in enumerate(roles):
        glue(out, (cells[0][j], 0, row), (cells[1][j], 0, row))
        next_j = (j + 1) % count
        for bank in range(2):
            glue(out, (cells[bank][j], 1, row), ports[j][bank])
            glue(out, (cells[bank][j], 2, row), (cells[bank][next_j], 3, roles[next_j]))
    new_refs = dict(refs)
    new_refs[tip] = cells[0][0], 1
    return out, new_refs


def gate_bigon(tri, refs, apex, other, station, tip):
    """Locate the two distinct gate facets forming the meridian of a written lune."""
    table = FaceTable(tri, refs)
    for f, h in combinations(table.lookup((apex, other, station)), 2):
        trial = cap_polygon(tri, refs, apex, (other, station), (f, h), tip)
        if trial is None:
            continue
        output, new_refs = trial
        i, j = new_refs[apex]
        if (
            output.isValid()
            and output.countVertices() == tri.countVertices() + 1
            and output.tetrahedron(i).vertex(j).linkEulerChar() == 2
        ):
            return output, new_refs
    raise ValueError("No simple compressing gate bigon")


def recover_unmarked(template, refs, q, g, a, b):
    """Undo this one *formal* lune and locate its two old physical axes."""
    from collections import defaultdict
    from verify_link_source_propagation import incident_edges

    table = FaceTable(template, refs)
    labels = tetra_roles(template, refs)
    (axis,) = [
        edge
        for edge in incident_edges(template, table, a, b)
        if template.edge(edge).degree() == 2
        and all(
            set(labels[e.simplex().index()]) == {q, g, a, b}
            for e in template.edge(edge).embeddings()
        )
    ]
    remove = {e.simplex().index() for e in template.edge(axis).embeddings()}
    original = R.Triangulation3()
    indices = {}
    original_refs = {}
    ports = defaultdict(list)
    for i, row in labels.items():
        if i in remove:
            continue
        new_i = original.newTetrahedron().index()
        indices[i] = new_i
        for j, role in enumerate(row):
            original_refs[role] = new_i, j
    for i, new_i in indices.items():
        tet = template.tetrahedron(i)
        for f, role in enumerate(labels[i]):
            other = tet.adjacentTetrahedron(f).index()
            h = tet.adjacentGluing(f)[f]
            side = new_i, f, labels[i]
            if other in remove:
                ports[frozenset(labels[i]) - {role}].append(side)
            elif (i, f) < (other, h):
                glue(original, side, (indices[other], h, labels[other]))
    axes = []
    for first, second in ports.values():
        glue(original, first, second)
    for first, _ in ports.values():
        i, _, row = first
        axes.append(original.tetrahedron(i).edge(row.index(q), row.index(g)).index())
    assert len(axes) == 2 and axes[0] != axes[1]
    return original, original_refs, axes


def source_paths(tri, refs, q, start, end, permitted, max_length):
    """Enumerate simple paths in the original vertex link, in increasing length."""
    from collections import defaultdict, deque

    table = FaceTable(tri, refs)
    neighbours = defaultdict(set)
    roles = {}
    for triple, facets in table.faces.items():
        if q not in triple or not (triple - {q}) <= permitted:
            continue
        a, b = triple - {q}
        for face in facets:
            left = table.edge_id(face, q, a)
            right = table.edge_id(face, q, b)
            neighbours[left].add(right)
            neighbours[right].add(left)
            roles[left], roles[right] = a, b
    queue = deque([(start,)])
    while queue:
        path = queue.popleft()
        if len(path) > max_length + 1:
            return
        if path[-1] == end:
            yield [roles[x] for x in path[:-1]]
            continue
        for node in neighbours[path[-1]]:
            if node not in path:
                queue.append((*path, node))


def physical_cycles(tri, refs, table, apex, vertices, tip):
    """Close named edges only when all incident radial edge germs agree."""
    k = len(vertices)
    faces = [
        table.lookup((apex, v, vertices[(j + 1) % k])) for j, v in enumerate(vertices)
    ]

    def extend(j, chosen, directions):
        if j == k:
            trial = cap_polygon(tri, refs, apex, vertices, chosen, tip)
            if trial is not None:
                yield trial
            return
        for face in faces[j]:
            a = table.edge_id(face, apex, vertices[j])
            b = table.edge_id(face, apex, vertices[(j + 1) % k])
            if (j and a != directions[-1]) or (j != k - 1 and b in directions):
                continue
            if j == k - 1 and b != directions[0]:
                continue
            yield from extend(
                j + 1, [*chosen, face], ([a] if j == 0 else directions) + [b]
            )

    yield from extend(0, [], [])


def source_path_fill(tri, refs, sites, stage, owner, max_length=12):
    """Find an S³ return avoiding the two working registers; verify the added shortcuts."""
    from verify_filtered_lookup_run_repairs import rings

    q, w = 0, 2
    a, b = sites[9 * stage + 1 : 9 * stage + 3]
    original, old_refs, (left, right) = recover_unmarked(tri, refs, q, owner, a, b)
    bigon_tip = 9000000 + 10 * stage
    star_tip = bigon_tip + 1
    solid, solid_refs = gate_bigon(tri, refs, owner, q, a, bigon_tip)
    table = FaceTable(solid, solid_refs)
    older_tips = {v for v in refs if v >= 9000000 and (v - 9000000) % 10 == 1}
    permitted = {owner, *sites[: 9 * (stage + 1)], *older_tips}
    searched = set()
    for names in source_paths(
        original, old_refs, q, left, right, permitted, max_length
    ):
        key = tuple(names)
        if key in searched:
            continue
        searched.add(key)
        for cycle in (names, [*names, owner, bigon_tip]):
            for trial, new_refs in physical_cycles(
                solid, solid_refs, table, q, cycle, star_tip
            ):
                if not (
                    trial.isValid()
                    and trial.isClosed()
                    and trial.countVertices() == solid.countVertices() + 1
                    and trial.homology().isTrivial()
                ):
                    continue
                small = R.Triangulation3(trial)
                small.simplify()
                if not small.isSphere():
                    continue
                assert trial.size() == tri.size() + 4 + 2 * len(cycle)
                circles = rings(trial, new_refs, q, star_tip)
                assert len(circles) == 2 and all(
                    sorted(r) == sorted(cycle) for r in circles
                )
                assert rings(trial, new_refs, w, owner) == rings(tri, refs, w, owner)
                print(
                    f"Crossed write {stage}: meridian bigon and {len(cycle)}-edge transverse polygon",
                    flush=True,
                )
                return trial, new_refs
    raise ValueError(
        f"No recognized sphere return from a source path of at most {max_length} edges"
    )


if __name__ == "__main__":
    from verify_crossed_source_lunes import run

    run([0, 3, 1, 4, 2, 5], polygonal_repair=source_path_fill)
