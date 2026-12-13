"""Search the labelled two-sheeted cover of the cusp link for short sphere fillings."""

from collections import defaultdict, deque
from itertools import count, permutations

from verify_adjacent_connector_cusp import before_fill
from verify_filtered_lookup_run_repairs import cyclic_equal, rings
from verify_recovered_station_edges import FaceTable, R, two_direction_book
from verify_spent_paths_direct_crossed_lunes import cap_fan


def odd_dual_facets(tri):
    """Find a generator of dual H^1 with F_2 coefficients, zero on a spanning tree."""
    zero, visited, queue = set(), {0}, deque([0])
    while queue:
        tet = tri.tetrahedron(queue.popleft())
        for j in range(4):
            other = tet.adjacentTetrahedron(j).index()
            if other not in visited:
                visited.add(other)
                queue.append(other)
                zero.add(tet.triangle(j).index())
    generators = [f.index() for f in tri.triangles() if f.index() not in zero]
    position = {f: j for j, f in enumerate(generators)}
    relations = {}
    for edge in tri.edges():
        row = 0
        for corner in edge.embeddings():
            face = corner.simplex().triangle(corner.vertices()[2]).index()
            if face in position:
                row ^= 1 << position[face]
        while row and row.bit_length() - 1 in relations:
            row ^= relations[row.bit_length() - 1]
        if row:
            relations[row.bit_length() - 1] = row
    free, = set(range(len(generators))) - relations.keys()
    solution = 1 << free
    for j, row in sorted(relations.items()):
        if (solution & row).bit_count() % 2:
            solution |= 1 << j
    return {f for j, f in enumerate(generators) if solution >> j & 1}


def link_graph(tri, table, g):
    """Assign each cusp edge the crossing parity between fixed dual cells at its tips."""
    odd = odd_dual_facets(tri)
    role, parity, graph = {}, {}, defaultdict(list)
    for edge in tri.edges():
        tips = {table.names[edge.vertex(j).index()] for j in (0, 1)}
        if g not in tips:
            continue
        e = edge.index()
        role[e], = tips - {g}
        em = edge.embedding(0)
        start = em.simplex().index()
        parity[e, start] = 0
        queue = deque([(start, em.vertices()[0], em.vertices()[1])])
        while queue:
            i, a, b = queue.popleft()
            tet = tri.tetrahedron(i)
            for j in set(range(4)) - {a, b}:
                other = tet.adjacentTetrahedron(j).index()
                value = parity[e, i] ^ (tet.triangle(j).index() in odd)
                if (e, other) in parity:
                    assert parity[e, other] == value
                else:
                    parity[e, other] = value
                    perm = tet.adjacentGluing(j)
                    queue.append((other, perm[a], perm[b]))
    for names, faces in table.faces.items():
        if g not in names:
            continue
        a, b = names - {g}
        for face in faces:
            x, y = (table.edge_id(face, g, name) for name in (a, b))
            value = parity[x, face[0]] ^ parity[y, face[0]]
            graph[x].append((y, value, face))
            graph[y].append((x, value, face))
    return graph, role


def short_curves(tri, refs, g, protected, blocked):
    graph, role = link_graph(tri, FaceTable(tri, refs), g)
    allowed = {x for x in graph if role[x] not in protected and x not in blocked}
    cycles = []
    for x in sorted(allowed):
        start, finish = (x, 0), (x, 1)
        previous, queue = {start: None}, deque([start])
        while queue and finish not in previous:
            here = queue.popleft()
            for y, value, face in graph[here[0]]:
                other = y, here[1] ^ value
                if y in allowed and other not in previous:
                    previous[other] = here, face
                    queue.append(other)
        if finish not in previous:
            continue
        nodes, faces = [], []
        here = finish
        while here != start:
            here, face = previous[here]
            nodes.append(here[0])
            faces.append(face)
        if len(set(nodes)) == len(nodes):
            cycles.append(([role[z] for z in reversed(nodes)], faces[::-1]))
    return sorted(cycles, key=lambda pair: len(pair[0]))


def local_side(table, site):
    gate, = table.lookup((4, 5, site))
    diagonal = table.edge_id(gate, 4, 5)
    helper, = [f for f in table.lookup((4, 5, 1)) if table.edge_id(f, 4, 5) == diagonal]
    return table.edge_id(helper, 4, 1), table.edge_id(helper, 5, 1)


def build(matching):
    n = len(matching)
    tri, refs, sites = two_direction_book(3 * n)
    fresh, peeled, contacts, used, lengths = count(-1, -1), set(), [], set(), []
    for i, j in enumerate(matching):
        a, d, b = sites[2 * i], sites[2 * i + 1], sites[2 * n + j]
        peeled.add(a)
        contacts.extend(((a, b), (a, d)))
        used.update((a, b, d))
        cusp, _ = before_fill(tri, refs, sites, a, b, d, peeled, fresh)
        table = FaceTable(cusp, refs)
        virgin = set(sites) - used
        blocked = {table.edge_id(f, 0, 1) for s in virgin for f in table.lookup((0, 1, s))}
        for tips, faces in short_curves(cusp, refs, 1, virgin | {4}, blocked):
            out, new = R.Triangulation3(cusp), dict(refs)
            cap_fan(out, new, 1, tips, faces, next(fresh))
            if not out.isClosed() or not out.homology().isTrivial():
                continue
            output = FaceTable(out, new)
            if any(local_side(output, sites[2 * k]) != local_side(output, sites[2 * k + 1])
                   for k in range(i + 1, n)):
                continue
            assert out.isSphere()
            tri, refs = out, new
            lengths.append(len(tips))
            break
        else:
            raise ValueError(f"No tested cap works at {matching}, round {i + 1}")
        found = []
        for edge in tri.edges():
            tips = frozenset(output.names[edge.vertex(z).index()] for z in (0, 1))
            if tips <= set(sites):
                assert edge.degree() == 2
                found.append(tips)
        assert len(found) == len(contacts) and set(found) == {frozenset(c) for c in contacts}
        ring, = rings(tri, refs, 0, 4)
        assert cyclic_equal([x for x in ring if x in sites], [x for x in sites if x not in peeled])
    assert tri.size() == 24 * n + 64 * n + 2 * sum(lengths)
    return tri, lengths


def check(matching):
    tri, lengths = build(matching)
    return tri.isoSig(), lengths


if __name__ == "__main__":
    signatures = set()
    for matching in permutations(range(3)):
        signature, lengths = check(matching)
        signatures.add(signature)
        print(f"{matching} uses cap lengths {lengths}")
    assert len(signatures) == 6
