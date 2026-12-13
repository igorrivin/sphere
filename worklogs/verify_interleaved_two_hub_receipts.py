"""Write two interleaved station pairs on true edges and recognise the resulting sphere."""

from collections import defaultdict
from itertools import permutations, product

from verify_common_direction_crossed_writes import auxiliary_face
from verify_folding_an_embedded_bigon import fold_bigon
from verify_independent_book_page_cuts import FaceTable, R
from verify_spent_paths_direct_crossed_lunes import cap_fan, crossed
from verify_transport_packet_on_rank_carrier import glue
from verify_unknotted_crossed_lune import cap_square, material_loops


Q, G, U, V = 0, 1, 4, 5


def book(k):
    t = R.Triangulation3()
    pages = (((Q, G, U), (Q, G, V)), ((U, V, Q), (U, V, G)))
    refs, sides = {}, {}
    for j in range(2*k):
        station = 10000+j
        for page in (j, (j+1) % (2*k)):
            for chart in pages[page % 2]:
                row = (*chart, station)
                i = t.newTetrahedron().index()
                for f, name in enumerate(row):
                    refs[name] = i, f
                    names = frozenset(row[:f] + row[f+1:])
                    key = (page, names) if f == 3 else names
                    if key in sides:
                        glue(t, sides.pop(key), (i, f, row))
                    else:
                        sides[key] = i, f, row
    assert not sides and t.isSphere()
    return t, refs


def physical_names(t, refs):
    return {name: t.tetrahedron(i).vertex(j).index() for name, (i, j) in refs.items()}


def refresh(t, refs):
    seen, out = set(), {}
    for name, (i, j) in refs.items():
        if i >= t.size():
            continue
        vertex = t.tetrahedron(i).vertex(j).index()
        if vertex not in seen:
            out[name] = i, j
            seen.add(vertex)
    fresh = max(refs)+1
    for vertex in t.vertices():
        if vertex.index() not in seen:
            em = vertex.embedding(0)
            out[fresh] = em.simplex().index(), em.face()
            fresh += 1
    return out


def transverse_write(t, refs, primary, secondary, a, b, c):
    table = FaceTable(t, refs)
    arms = [auxiliary_face(table, Q, G, primary, z) for z in (a, b)]
    t = crossed(t, refs, Q, G, a, b)
    ids = {t.tetrahedron(i).triangle(f).index() for i, f, _ in arms}
    first = next(p for p in material_loops(FaceTable(t, refs), Q, (G, primary))
                 if {t.tetrahedron(i).triangle(f).index() for i, f, _ in p} == ids)
    cap_fan(t, refs, Q, (G, primary), first, c)
    tips = (Q, c, Q, secondary)
    second = next(material_loops(FaceTable(t, refs), G, tips))
    cap_square(t, refs, G, tips, second)
    assert t.isSphere()
    return t


def four_faces(t, refs, c, primary, secondary):
    table = FaceTable(t, refs)
    rows = [(w, f) for w in (primary, secondary) for f in table.lookup((Q, c, w))]
    assert len(rows) == 4
    return table, rows


def install_cones(t, table, entries, middle, bank_fold=None):
    """Slit the disk, build both cone balls, then attach their two middle facets.

    Each entry supplies the actual old triangle, its oriented chart, and a
    substitution of abstract for material vertex names at a pinched boundary.
    """
    banks, charts = [], []
    for (i, f, md), tri, rename in entries:
        te = t.tetrahedron(i)
        other = te.adjacentTetrahedron(f)
        loc = {rename.get(n, n): h for n, h in md.items()}

        def names(cell):
            row = [table.names[cell.vertex(h).index()] for h in range(4)]
            return tuple(rename.get(n, n) for n in row)

        pair = ((i, f, names(te)), (other.index(), te.adjacentFacet(f), names(other)))
        sign = te.orientation() * R.Perm4(*[loc[z] for z in tri], f).sign()
        banks.append(pair if sign > 0 else pair[::-1])
        charts.append(tri)
    for left, _ in banks:
        t.tetrahedron(left[0]).unjoin(left[1])
    halves = []
    for side in (0, 1):
        cells, pending = [], {}
        for j, tri in enumerate(charts + middle):
            row = (*tri, -501-side)
            n = t.newTetrahedron().index()
            cells.append((n, 3, row))
            for k in range(3):
                key = frozenset(row[:k] + row[k+1:])
                if key in pending:
                    glue(t, (n, k, row), pending.pop(key))
                else:
                    pending[key] = n, k, row
            if j < len(banks):
                glue(t, cells[-1], banks[j][side])
        assert not pending
        halves.append(cells[-2:])
    if bank_fold is None:
        for left, right in zip(*halves):
            glue(t, left, right)
    else:
        for cells in halves:
            left, right = [(i, f, tuple(bank_fold.get(z, z) for z in row))
                           for i, f, row in cells]
            glue(t, left, right)
    return halves


def first_pair(t, refs, a, b):
    c = -1
    t = transverse_write(t, refs, U, V, a, b, c)
    table, rows = four_faces(t, refs, c, U, V)
    old_v = [(i, k) for i in range(t.size()) for k in range(4)
             if table.names[t.tetrahedron(i).vertex(k).index()] == V]
    physical = physical_names(t, refs)
    fold_bigon(t, [t.tetrahedron(i).triangle(f).index() for _, (i, f, _) in rows],
               physical[Q], physical[U])
    refs = refresh(t, refs)
    table = FaceTable(t, refs)
    daughters = {table.names[t.tetrahedron(i).vertex(k).index()] for i, k in old_v}
    assert len(daughters) == 2
    va, vb = [next(w for w in daughters if table.lookup((Q, s, w))
                   and table.lookup((G, s, w))) for s in (a, b)]
    assert va != vb
    path = (va, a, b, vb)
    entries = []
    for pole in (Q, G):
        for x, y in zip(path, path[1:]):
            face, = table.lookup((pole, x, y))
            tri = (pole, x, y) if pole == Q else (pole, y, x)
            entries.append((face, tri, {}))
    left, right = [table.lookup((Q, U, s))[0] for s in (a, b)]
    assert t.move02(*table.site(left, Q, U), *table.site(right, Q, U))
    table = FaceTable(t, refs)
    halves = install_cones(t, table, entries, [(Q, vb, va), (G, va, vb)])
    i, _, row = halves[0][-1]
    e = t.tetrahedron(i).edge(row.index(va), row.index(vb))
    assert e.degree() == 4 and t.collapseEdge(e) and t.isSphere()
    return t, refresh(t, refs)


def second_pair(t, refs, a, b, left_index, right_index):
    c = -100*t.size()-2
    closing = c-1
    t = transverse_write(t, refs, V, U, a, b, c)
    table, rows = four_faces(t, refs, c, V, U)
    for w in (V, U):
        assert len({table.edge_id(f, Q, w) for tip, f in rows if tip == w}) == 2
    directions = sorted({table.edge_id(f, Q, c) for _, f in rows})
    assert len(directions) == 2
    q0, q1 = -201, -202
    rim = (q0, V, q1, U)
    entries = []
    for w, face in rows:
        qi = (q0, q1)[directions.index(table.edge_id(face, Q, c))]
        ends = (qi, w) if (rim.index(qi)+1) % 4 == rim.index(w) else (w, qi)
        entries.append((face, (*ends, c), {Q: qi}))
    install_cones(t, table, entries, [(q0, V, U), (q1, U, V)], {q0: Q, q1: Q})
    assert t.isValid() and t.isOrientable() and t.isSolidTorus()
    refs = refresh(t, refs)
    table = FaceTable(t, refs)
    tips = (G, U, b)
    chart = [(8*left_index, 3), (8*right_index, 1), (8*right_index+1, 2)]
    ids = [t.tetrahedron(i).triangle(f).index() for i, f in chart]
    polygon, = (p for p in material_loops(table, Q, tips)
                if [t.tetrahedron(i).triangle(f).index() for i, f, _ in p] == ids)
    cap_fan(t, refs, Q, tips, polygon, closing)
    assert t.isSphere()
    return t, refs, closing


def check(k, i, j, h, l):
    # Cyclic station order h,i,l,j makes (i,j) and (h,l) interleave.
    assert 0 <= h < i < l < j < k
    t, refs = book(k)
    stations = [10000+2*x for x in range(k)]
    t, refs = first_pair(t, refs, stations[i], stations[j])
    assert t.size() == 8*k+36
    t, refs, _ = second_pair(t, refs, stations[h], stations[l], h, l)
    assert t.size() == 8*k+64
    physical = physical_names(t, refs)
    ring, = (e for e in t.edges() if
             {e.vertex(x).index() for x in (0, 1)} == {physical[G], physical[V]})
    # The two physical Gu rings retain two consecutive blocks of old numeric slots.
    # Read identical finite corner roles in angular order, including their true vertices.
    roots = {x: t.tetrahedron(8*x).vertex(3).index() for x in range(k)}
    assert len(set(roots.values())) == k
    blocks = []
    for e in t.edges():
        if {e.vertex(w).index() for w in (0, 1)} != {physical[G], physical[U]}:
            continue
        slots = [em.simplex() for em in e.embeddings()
                 if em.simplex().index() < 8*k and em.simplex().index() % 8 == 0]
        blocks.append([te.index()//8 for te in slots])
        assert [te.vertex(3).index() for te in slots] == [roots[x] for x in blocks[-1]]
    assert len(blocks) == 2 and sorted(x for block in blocks for x in block) == list(range(k))

    def linear_orders(block):
        for seq in (block, block[::-1]):
            for offset in range(len(seq)):
                yield seq[offset:] + seq[:offset]

    def old_cycle(seq):
        return all(seq[(j+1) % k] == (seq[j]+1) % k for j in range(k))

    assert any(old_cycle(left+right) for left, right in
               product(linear_orders(blocks[0]), linear_orders(blocks[1])))
    edges = defaultdict(list)
    for e in t.edges():
        edges[frozenset(e.vertex(x).index() for x in (0, 1))].append(e)
    for x, y in ((i, j), (h, l)):
        assert any(e.degree() == 2 for e in edges[frozenset((roots[x], roots[y]))])
    table = FaceTable(t, refs)
    for x in set(range(k))-{h, i, l, j}:
        assert all(auxiliary_face(table, Q, G, w, stations[x]) for w in (U, V))
    return ring.degree()


def renew_gu(t, refs, target, closing):
    table = FaceTable(t, refs)
    supports = ((G, U, target), (G, U, closing), (G, target, closing), (U, target, closing))
    disk = []
    for tri in supports:
        (i, f, _), = table.lookup(tri)
        disk.append(t.tetrahedron(i).triangle(f).index())
    names = physical_names(t, refs)
    fold_bigon(t, disk, names[G], names[U])
    return refresh(t, refs)


def matching_fibre():
    # The source and target sets and first boundary pair are fixed for all six runs.
    k = 10
    boundary_pair = (0, 5)
    source_slots = (6, 7, 8)
    targets = (1, 2, 3)
    signature = None
    stations = [10000+2*x for x in range(k)]
    for perm in permutations(targets):
        t, refs = book(k)
        t, refs = first_pair(t, refs, *[stations[x] for x in boundary_pair])
        used = {0, 5}
        pairs = [boundary_pair]
        for h, l in zip(source_slots, perm):
            t, refs, closing = second_pair(t, refs, stations[h], stations[l], h, l)
            refs = renew_gu(t, refs, stations[l], closing)
            pairs.append((h, l))
            used.update((h, l))
            table = FaceTable(t, refs)
            rails = {}
            for y in (U, V):
                for pole in (Q, G):
                    cells = defaultdict(set)
                    for x in set(range(k))-used:
                        gate = auxiliary_face(table, Q, G, y, stations[x])
                        cells[table.edge_id(gate, pole, y)].add(x)
                    rails[pole, y] = list(cells.values())
            assert all(len(rails[x]) == 1 for x in ((G, U), (Q, V), (G, V)))
            assert {frozenset(block) for block in rails[Q, U]} == {
                frozenset(set(range(1, 5))-used), frozenset(set(range(6, 10))-used)}
            roots = [t.tetrahedron(8*x).vertex(3).index() for x in range(k)]
            ds = {frozenset(e.vertex(y).index() for y in (0, 1)) for e in t.edges()
                  if e.degree() == 2}
            assert all(frozenset((roots[a], roots[b])) in ds for a, b in pairs)
        assert t.size() == 8*k+36+40*len(perm) and t.isSphere()
        current = t.isoSig()
        if signature is None:
            signature = current
        assert current == signature
    print("Six permutations give the same unmarked isomorphism signature after renewal.")


if __name__ == "__main__":
    for k, i, j, h, l in ((4, 1, 3, 0, 2), (6, 1, 5, 0, 2),
                           (8, 1, 5, 0, 3), (9, 3, 8, 1, 5)):
        print(f"{k} wings, crossing station pairs {(i, j), (h, l)}, "
              f"{8*k+64} tetrahedra, surviving Gv degree {check(k, i, j, h, l)}.")
    matching_fibre()
