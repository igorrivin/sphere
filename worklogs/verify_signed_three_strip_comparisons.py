"""Build the rooted signed comparison in two or three actual meridian strips."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import permutations

from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_edge, save_slots,
    vertex, vertices,
)
from verify_two_pool_coned_cut_handlebody import attach_polygon_handle, build


def facet(t, ref):
    i, f = ref
    return t.tetrahedron(i).triangle(f)


def occurrence(tr):
    em = tr.embedding(0)
    return em.simplex().index(), em.face()


def strip_faces(t, index, p, c, midpoint, ends):
    def find(*vs):
        return index[frozenset(vs)]
    first, = find(p, ends[0], midpoint)
    second, = find(p, ends[1], midpoint)
    caps = find(p, c, midpoint)
    assert len(caps) == 2
    return [occurrence(t.triangle(j)) for j in [first, second, *caps]]


def sector(t, roles, label, name, midpoint, wanted):
    for te in t.tetrahedra():
        kind, sign, bank, corners = roles[te.index()]
        if (kind, sign, bank) != ('equator', 1, label):
            continue
        if name in corners and te.vertex(corners.index(name)).index() == midpoint and wanted in corners:
            return te.index(), corners.index(wanted)
    raise AssertionError((label, name, midpoint, wanted))


def triangle_record(t, records, roles, guards, index, odd, even, extra):
    old, ro, _ = records[odd]
    _, re, we = records[even]
    live = {k: ro[k] for k in ('B', 'F', 'P')}
    live.update(O=ro['M'], C=ro['C'], D=re['C'])
    b, f, p = (vertex(t, live[k]) for k in ('B', 'F', 'P'))
    witness = facet(t, we['Y'])
    n, = vertices(witness, 3) - {f, p}
    te = t.tetrahedron(we['Y'][0])
    live['E'] = te.index(), next(k for k in range(4) if te.vertex(k).index() == n)
    live['W'] = sector(t, roles, 'y', 'WF', n, 'W')
    w = vertex(t, live['W'])
    cross = strip_faces(t, index, p, vertex(t, re['C']), n, (f, w))
    faces = old[1:] + cross
    if extra is None:
        # The original positive root tetrahedron has its BWF triangle uncut.
        root_face = t.triangle(guards[-((odd-1)//2)][0])
        root, = [em.simplex() for em in root_face.embeddings()
                 if roles[em.simplex().index()][:3] == ('equator', 1, 'root')]
        names = [root.vertex(j).index() for j in range(4)]
        faces.append((root.index(), names.index(f)))
        polygon = [('B', 'O', 'F'), ('B', 'F', 'E'), ('B', 'E', 'W')]
    else:
        _, rd, _ = records[extra]
        u = sector(t, roles, 'x', 'BF', vertex(t, rd['M']), 'BW')
        live.update(J=u, K=rd['C'])
        faces += strip_faces(t, index, p, vertex(t, rd['C']), vertex(t, u), (w, b))
        polygon = [('B', 'O', 'F'), ('B', 'F', 'E'), ('B', 'E', 'W'), ('B', 'W', 'J')]
    return ([None] + faces, live, {}), polygon


def chain_reducer(t):
    """Signed reduction of oriented edge cycles modulo triangular boundaries over F_3."""
    basis = {}

    def reduce(row):
        for pivot in sorted(basis, reverse=True):
            factor = row.get(pivot, 0)
            if factor:
                for e, v in basis[pivot].items():
                    z = (row.get(e, 0) - factor*v) % 3
                    if z:
                        row[e] = z
                    else:
                        row.pop(e, None)
        return row

    for face in t.triangles():
        row = Counter()
        for f in range(3):
            a, b = (face.edgeMapping(f)[i] for i in (0, 1))
            row[face.edge(f).index()] += 1 if (b-a) % 3 == 1 else -1
        row = reduce({e: n % 3 for e, n in row.items() if n % 3})
        if row:
            pivot = max(row)
            basis[pivot] = {e: n*row[pivot] % 3 for e, n in row.items()}
    return reduce


def fill(order, extra, *, check_signs=True):
    stride = 3 if extra else 2
    rank = len(order)//stride
    assert sorted(order) == list(range(1, len(order)+1))
    t, guards, records, roles = build(order, colours=[j//stride for j in range(len(order))],
                                      compression_data=True, material_roles=True)
    for te in t.tetrahedra():
        te.setDescription(str(te.index()))
    index = defaultdict(list)
    for tr in t.triangles():
        index[frozenset(vertices(tr, 3))].append(tr.index())
    saved, cores = {}, {}
    for i, rec in records.items():
        p, c = (vertex(t, rec[1][key]) for key in ('P', 'C'))
        pair = [save_edge(e) for e in t.edges() if vertices(e, 2) == {p, c}]
        assert len(pair) == 2
        cores[i] = pair
    for j in range(rank):
        i = stride*j+1
        record, polygon = triangle_record(t, records, roles, guards, index, i, i+1,
                                          i+2 if extra else None)
        saved[i] = save_slots(t, record), polygon
    for i, (slots, polygon) in saved.items():
        ff, rr, _ = restore_slots(t, slots)
        b, p = (vertex(t, rr[k]) for k in ('B', 'P'))
        te = t.tetrahedron(ff[2][0])
        corners = [te.vertex(k).index() for k in range(4)]
        before = save_edge(te.edge(corners.index(p), corners.index(b)))
        attach_polygon_handle(t, ff[1:], rr, polygon)
        for te in t.tetrahedra():
            if not te.description():
                te.setDescription(f'{i}.{te.index()}')
        daughters = restore_edges(before, current_cells(t))
        assert len(daughters) == 2
        p = vertex(t, rr['P'])
        # The third strip supplies its own black restoration.
        centre = vertex(t, rr['K' if extra else 'C'])
        for state in boundary_bridge(t, p, centre, daughters):
            e, = restore_edges(state, current_cells(t))
            assert t.collapseEdge(t.edge(e))
        assert len(restore_edges(before, current_cells(t))) == 1
    expected = len(order)-rank
    assert t.isValid() and t.isOrientable() and t.countBoundaryComponents() == 1
    assert t.boundaryComponent(0).eulerChar() == 2-2*expected
    assert t.homology().rank() == expected and t.homology().countInvariantFactors() == 0
    if check_signs:
        cc = current_cells(t)
        directions = {i: [next(iter(restore_edges(ss, cc))) for ss in sets]
                      for i, sets in cores.items()}
        p, = set.intersection(*(vertices(t.edge(x), 2)
                                for i in (1, 2) for x in directions[i]))
        reduce = chain_reducer(t)
        for i in saved:
            row = {}
            for h in range(stride):
                site_coefficient = -1 if h == 2 else 1
                for bank, edge in enumerate(directions[i+h]):
                    edge_sign = 1 if t.edge(edge).vertex(0).index() == p else -1
                    row[edge] = site_coefficient * (1 if bank == 0 else -1) * edge_sign % 3
            assert not reduce(row)
    return t


def census(r, extra):
    stride = 3 if extra else 2
    variable = list(range(1, stride*r, stride))
    fixed = [stride*j+a for j in reversed(range(r)) for a in range(2, stride+1)]
    sigs, count = set(), 0
    for ordering in permutations(variable):
        t = fill(list(ordering)+fixed, extra, check_signs=(count == 0))
        sigs.add(t.isoSig())
        count += 1
    print(f"{r} classes, {count} inputs, {len(sigs)} unmarked endpoints, {t.size()} tetrahedra",
          flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=3)
    parser.add_argument('--extra', action='store_true')
    args = parser.parse_args()
    for r in range(1, args.through+1):
        census(r, args.extra)
