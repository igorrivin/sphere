"""Read variable-volume flag donors after pruning their shared transverse sites."""

from collections import Counter
from itertools import combinations, pairwise, permutations, product
from math import comb
from random import Random

from verify_pillow_slit_words import Example3, IDENTITY, key, prepare
from verify_three_vertex_rainbow_substitution import erase, insert, rainbow_classes
from verify_three_transverse_edge_stars import (
    Table, cell, cycle_edges, decoded_volumes, spacer, stack, stellar,
)


def varying_donor(a, d, choices, extend_f=False, extend_g=False):
    e = (0, 1)
    f = (a, a + 1)
    g = (a + 3, a + 4)
    body = {cell(*first, *second)
            for first in cycle_edges(list(range(a)))
            for second in cycle_edges(list(range(a, a+d)))}
    fresh = a + d
    for i, sector in enumerate(choices, 2):
        body = stellar(body, (i, a + sector), fresh)
        fresh += 1
    for extended, axis in ((extend_f, f), (extend_g, g)):
        if extended:
            table = Table(sorted(body))
            rim = table.rim((*axis, *e))
            internal = [edge for edge in cycle_edges(rim) if
                        min(edge) >= 2 and max(edge) >= a+d]
            assert internal
            body = stellar(body, internal[0], fresh)
            fresh += 1
    table = Table(sorted(body))
    first = set(table.rim((*f, *e)))
    second = set(table.rim((*g, *e)))
    rim_edges = list(cycle_edges(table.rim((*e, *f))))
    faces = {tuple(tri) for tet in body for tri in combinations(tet, 3)}
    vertices = set().union(*body) - set(range(a, a+d)) - set(e)
    assert not any(all(cell(v, *edge) in faces for edge in rim_edges) for v in vertices)
    heights = len(first), len(second), len(first & second) - 2
    return (table, (*e, *f)), heights


def edge_degree(body, x, y):
    return sum(x in tet and y in tet for tet in body)


def forward(body, g, site):
    tri = {*g, site}
    old = [tet for tet in body if tri <= set(tet)]
    assert len(old) == 2
    diagonal = tuple((set(tet) - tri).pop() for tet in old)
    assert edge_degree(body, *diagonal) == 0
    new = {cell(*diagonal, *edge) for edge in combinations(tri, 2)}
    return (body - set(old)) | new


def reverse(body, g, diagonal):
    incident = {tet for tet in body if set(diagonal) <= set(tet)}
    assert len(incident) == 3
    other, = set().union(*incident) - set(g) - set(diagonal)
    restored = {cell(*g, other, v) for v in diagonal}
    return (body - incident) | restored


def interval(table, g, f, left, right):
    rim = table.rim((*g, *f))
    at = rim.index(left)
    sequence = rim[at:] + rim[:at]
    sequence = sequence[:sequence.index(right)+1]
    if f[0] in sequence:
        at = rim.index(right)
        seq = rim[at:] + rim[:at]
        sequence = list(reversed(seq[:seq.index(left)+1]))
    return sequence


def missing_tetrahedra(body):
    faces = {tri for tet in body for tri in combinations(tet, 3)}
    neighbors = {}
    for tet in body:
        for v in tet:
            neighbors.setdefault(v, set()).update(tet)
    missing = set()
    for a, b, c in faces:
        for v in neighbors[a] & neighbors[b] & neighbors[c]:
            quad = (a, b, c, v)
            if v > c and quad not in body and all(tri in faces for tri in combinations(quad, 3)):
                missing.add(quad)
    return missing


def insert_payload(body, slot, kind):
    if kind == 0:
        return body
    if kind in (1, 2):
        # The boundary of a 4-simplex, optionally with its own facet subdivided.
        fresh = max(max(tet) for tet in body) + 1
        result = stellar(body, slot, fresh)
        if kind == 2:
            return stellar(result, cell(fresh, *slot[1:]), fresh + 1)
        return result
    # The boundary of a cross-polytope is a prime with 16 tetrahedra.
    start = 1 + max(max(tet) for tet in body)
    opposite = zip(slot, range(start, start+4))
    cross = {cell(*quad) for quad in product(*opposite)}
    return (body - {slot}) | (cross - {slot})


def strip_payloads(body, base_exceptions, root):
    marked = missing_tetrahedra(body) - base_exceptions
    adjacent = {}
    for tet in body:
        for tri in combinations(tet, 3):
            adjacent.setdefault(tri, []).append(tet)
    domain = {}
    for seam in marked:
        stopped = set(combinations(seam, 3))
        reached = {root}
        todo = [root]
        while todo:
            for tri in combinations(todo.pop(), 3):
                if tri not in stopped:
                    for tet in adjacent[tri]:
                        if tet not in reached:
                            reached.add(tet)
                            todo.append(tet)
        domain[seam] = body - reached
    outer = {seam: region for seam, region in domain.items()
             if not any(region < other for other in domain.values())}
    return body.difference(*(outer.values())) | set(outer)


def check_ear_counts():
    for length in range(1, 8):
        chambers = set()
        for schedule in permutations(range(1, length+1)):
            path = list(range(length + 2))
            triangles = []
            for x in schedule:
                i = path.index(x)
                triangles.append(tuple(path[i-1:i+2]))
                path.pop(i)
            chambers.add(tuple(sorted(triangles)))
        assert len(chambers) == comb(2 * length, length) // (length + 1)
        assert all({tri[1] for tri in rows} == set(range(1, length+1)) for rows in chambers)


def native_payload():
    source = Example3.bingsHouse()
    raw = key(source, 0, IDENTITY)
    tri, index, near_frame = prepare(raw)
    near = tri.tetrahedron(index)
    facet = near_frame[-1]
    far = near.adjacentTetrahedron(facet)
    gluing = near.adjacentGluing(facet)
    pair = [(index, near_frame), (far.index(), tuple(gluing[c] for c in near_frame))]
    near.unjoin(facet)
    assert tri.isBall()
    return tri, pair


def paint(table, slots):
    tri = table.native()
    payload, pair = native_payload()
    attached = set()
    for t, f in slots:
        attached.add(insert(tri, tri.tetrahedron(t).triangle(f), payload, pair))
    assert tri.isValid() and tri.isClosed() and tri.isOrientable()
    return tri, attached


def outer_rims(tri, root):
    all_cells = frozenset(range(tri.size()))
    dual = [[(tet.adjacentTetrahedron(i).index(), tet.triangle(i).index())
             for i in IDENTITY] for tet in tri.tetrahedra()]
    enclosed = []
    for faces in rainbow_classes(tri).values():
        if len(faces) < 2:
            continue
        stop = {face.index() for face in faces}
        reached = {root}
        todo = [root]
        while todo:
            for other, interface in dual[todo.pop()]:
                if interface not in stop and other not in reached:
                    reached.add(other)
                    todo.append(other)
        enclosed.append(all_cells - reached)
    return {group for group in enclosed if not any(group < other for other in enclosed)}


def transport_slots(letters, slots_by_letter):
    offset = 0
    output = []
    for (table, cap), slots in zip(letters, slots_by_letter, strict=True):
        kept = [i for i, tet in enumerate(table.tetrahedra) if not set(cap[:2]) <= set(tet)]
        translate = {idx: offset + j for j, idx in enumerate(kept)}
        output.extend((translate[i], f) for i, f in slots)
        offset += len(kept)
    return output


def native_tip_faces(tri, table, flag, tips):
    names = {}
    for i, tet in enumerate(table.tetrahedra):
        for j, name in enumerate(tet):
            actual = tri.tetrahedron(i).vertex(j).index()
            assert names.setdefault(name, actual) == actual
    face_counts = Counter(cell(*(f.vertex(i).index() for i in range(3))) for f in tri.triangles())
    for x, y in cycle_edges(table.rim(flag)):
        for w in tips:
            assert face_counts[cell(names[x], names[y], names[w])] == 1


def make_row(letters, rng):
    k = len(letters)
    d = len(letters[0][0].rim(letters[0][1]))
    raw, cap, names = stack([spacer(d), *letters])
    f, g = (0, 1), (3, 4)
    f_rim = raw.rim((*f, *g))
    g_rim = raw.rim((*g, *f))
    shared = set(f_rim) & set(g_rim)
    left, right = d+1, d+k+1
    old_interval = interval(raw, g, f, left, right)
    marked = set(old_interval[1:-1]) & shared
    original = {cell(*tet) for tet in raw.tetrahedra}
    assert len(raw.tetrahedra) == len(original)
    exceptions = sorted(shared - marked)
    body = original
    fresh = 1 + max(max(tet) for tet in body)
    centres = dict(zip(exceptions, range(fresh, fresh+len(exceptions))))
    for v, centre in centres.items():
        body = stellar(body, (*g, v), centre)
    seeded = body
    left, right = centres[left], centres[right]
    path = interval(Table(sorted(body)), g, f, left, right)
    assert path[1:-1] == old_interval[1:-1]
    assert all(edge_degree(body, x, y) == 0 for i, x in enumerate(path)
               for y in path[i+2:]), path
    excluded = {cell(*path[:2]), cell(*path[-2:])}
    order = sorted(marked)
    rng.shuffle(order)
    slots = {}
    active = path[:]
    for v in order:
        i = active.index(v)
        left_site, middle, right_site = active[i-1:i+2]
        body = forward(body, g, v)
        slots[v] = [cell(pole, left_site, middle, right_site) for pole in g]
        active.pop(i)
    bare = body
    old_missing = missing_tetrahedra(body)
    special_vertices = set(names[0].values()) | {d+k+1}
    assert all(set(seam) <= special_vertices for seam in old_missing)
    layout = [0,1,2,3] * (len(order)//2 + 1)
    layout = layout[:2*len(order)]
    rng.shuffle(layout)
    for i, slot in enumerate(s for v in sorted(slots) for s in slots[v]):
        body = insert_payload(body, slot, layout[i])
    root = cell(*cap)
    assert root in body
    decorated = body
    assert strip_payloads(body, old_missing, root) == bare
    repaired = Table(sorted(body))
    assert set(repaired.rim((*f, *g))).isdisjoint(repaired.rim((*g, *f)))
    assert len(repaired.tetrahedra) == len(original) + 4*len(exceptions) + len(marked) + sum((0,3,6,14)[i] for i in layout)
    assert len(repaired.rim((*g, *f))) == len(g_rim)-len(marked)
    triangular = set()
    for x, pair in slots.items():
        y, _, z = sorted(set(pair[0]) - {g[0]}, key=path.index)
        triangular.add(cell(y, x, z))
        for pole in g:
            triangular.update((cell(pole, x, y), cell(pole, x, z)))
    assert len(triangular) == 5 * len(slots)
    native_slots = {}
    for i, tet in enumerate(repaired.tetrahedra):
        for other in range(4):
            tri = tet[:other] + tet[other+1:]
            if tri in triangular:
                native_slots.setdefault(tri, (i, other))
    assert len(native_slots) == len(triangular)
    stored = repaired, (*f, *g)
    body = strip_payloads(decorated, old_missing, root)
    for _ in order:
        path = interval(Table(sorted(body)), g, f, left, right)
        candidates = [edge for edge in pairwise(path)
                      if cell(*edge) not in excluded and edge_degree(body, *edge) == 3]
        assert candidates
        body = reverse(body, g, rng.choice(candidates))
    assert body == seeded
    for old, fresh in reversed(list(centres.items())):
        collapsed = [cell(*(old if v == fresh else v for v in tet)) for tet in body]
        body = {tet for tet in collapsed if len(set(tet)) == 4}
    assert body == original
    return stored, len(exceptions), len(marked), list(native_slots.values()), repaired.tetrahedra.index(root)


def main():
    check_ear_counts()
    rng = Random(3881)
    a, d = 7, 8
    schedules = [
        ((2,2,2,2,2), False, False),
        ((0,0,0,0,0), True, False),
        ((0,3,2,3,0), True, True),
        ((0,2,3,3,2), False, True),
    ]
    donors = [varying_donor(a, d, *s) for s in schedules]
    heights = [h for _, h in donors]
    assert len(set(heights)) == len(donors) and len({h[2] for h in heights}) > 2
    letters = [entry for entry, _ in donors]
    k, ell, t = len(letters), 3, 2
    columns = []
    all_slots = []
    exceptions = set()
    deletions = set()
    orders = list(permutations(range(k)))
    rng.shuffle(orders)
    for group in range(t):
        rows = []
        row_slots = []
        for j in range(ell):
            take = [letters[i] for i in orders[group*ell+j]]
            row, special, count, slots, root = make_row(take, rng)
            if j == 0 and group == 0:
                native_row, attached = paint(row[0], slots)
                assert outer_rims(native_row, root) == attached
                erase(native_row, attached)
                assert native_row.isoSig() == row[0].native().isoSig()
            row_slots.append(slots)
            rows.append(row)
            exceptions.add(special)
            deletions.add(count)
        col, cap, _ = stack(rows)
        width = len(rows[0][0].rim(rows[0][1]))
        assert decoded_volumes(col, cap, range(width+1, width+ell)) == [
            len(row[0].tetrahedra) for row in rows
        ]
        slots_in_column = transport_slots(rows, row_slots)
        native_col, _ = paint(col, slots_in_column)
        native_tip_faces(native_col, col, cap, range(width+1, width+ell))
        columns.append((col, (*cap[2:], *cap[:2])))
        all_slots.append(slots_in_column)
    assert len(exceptions) == len(deletions) == 1
    assert deletions == {k-1+sum(h[2] for h in heights)}
    whole, cap, _ = stack(columns)
    width = len(columns[0][0].rim(columns[0][1]))
    assert decoded_volumes(whole, cap, range(width+1, width+t)) == [
        len(col[0].tetrahedra) for col in columns
    ]
    old_size = sum(len(letter[0].tetrahedra) for letter in letters)
    data_cost = old_size - k*d - sum(h+j-4-2*s for h,j,s in heights)
    expected = sum(len(letter[0].tetrahedra)-d-h-j+4+2*s
                   for letter, (h,j,s) in donors)
    assert data_cost == expected
    slots_in_final = transport_slots(columns, all_slots)
    native, _ = paint(whole, slots_in_final)
    native_tip_faces(native, whole, cap, range(width+1, width+t))
    final_size = native.size()
    assert native.isValid() and native.isClosed() and native.isOrientable()
    native.simplify()
    assert native.isSphere()
    print(f"Four mixed donors (h,j,s)={heights}; {deletions.pop()} ordinary inverse moves "
          f"per row; Catalan fillings through length seven, arbitrary nested simplex payloads, "
          f"{len(slots_in_final)} native payloads, {final_size}-tetrahedron sphere "
          "and all seams verified.")


if __name__ == "__main__":
    main()
