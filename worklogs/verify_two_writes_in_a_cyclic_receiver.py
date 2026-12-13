"""Verify the two physical receipts, live wings, and final rooted component readout."""

import argparse
from collections import Counter, defaultdict

from verify_cyclic_fresh_spare_chambers import cyclic_cover
from verify_folding_an_embedded_bigon import fold_bigon
from verify_loop_rail_and_fusion_filler import intrinsic_disk
from verify_renewable_midpoint_spares import cross_pair, occurrence, prepare_ear, subdivide_ear
from verify_simultaneous_wing_restoration import (
    R, edge, reflect_quadrilateral, require, sphere_books, vertex,
)


def prepare(d):
    base, table, (O, x, W, Z), stocks = sphere_books(1, 2)
    long_edges = {base.tetrahedron(g).edge(*roles[:2]).index()
                  for stock in stocks for _, g, _, roles in stock}
    branch, = (f for f in table.lookup((O, x, W)) if table.edge_id(f, O, x) not in long_edges)
    k = base.edge(table.edge_id(branch, O, x))
    cells = []
    for em in k.embeddings():
        t = em.simplex()
        names = [t.vertex(i).index() for i in range(4)]
        cells.append((t.index(), tuple(names.index(v) for v in (O, x, W, Z))))
    panels = [[occurrence(base, f) for f in faces] for stock in stocks for faces, *_ in stock]
    base_ears = [prepare_ear(base, O, x, W, panel) for panel in panels]
    n = base.size()
    tri = cyclic_cover(base, branch, d)
    ears = [[tuple(s*n+c for c in pair) for pair in base_ears] for s in range(d)]
    source = tri.tetrahedron(branch[0])
    o, xi = branch[2][O], branch[2][x]
    _, _, copies = subdivide_ear(tri, source.edge(o, xi).index(), source.vertex(o).index(),
                                source.vertex(xi).index(), expected_degree=2*d)
    rows = []
    for s in range(d):
        sheet = [[], [], []]
        for cell, (o, x, w, z) in cells:
            lo = s*n+cell
            hi = copies[lo]
            sheet[0].append((lo, z, (o, w, x)))  # O, W, midpoint
            sheet[1].append((hi, x, (w, z, o)))  # W, Z, midpoint
            sheet[2].append((hi, o, (x, w, z)))  # x, W, Z
        rows.append(sheet)
    require(tri.size() == 872*d, 'Prepared volume')
    return tri, ears, rows


def face_number(tri, flag):
    return tri.tetrahedron(flag[0]).triangle(flag[1]).index()


def check_live(tri, ears, sheets):
    cells = [tri.tetrahedron(c) for s in sheets for pair in ears[s] for c in pair]
    if cells:
        require(len({(t.edge(0, 2).index(), t.edge(1, 2).index()) for t in cells}) == 1,
                'All future stations must share both physical wings')


def nonpolar_components(tri, polar):
    graph = defaultdict(list)
    for e in tri.edges():
        a, b = (e.vertex(i).index() for i in (0, 1))
        if a not in polar and b not in polar:
            graph[a].append(b)
            graph[b].append(a)
    component = {}
    for v in tri.vertices():
        root = v.index()
        if root in polar or root in component:
            continue
        stack = [root]
        component[root] = root
        while stack:
            for b in graph[stack.pop()]:
                if b not in component:
                    component[b] = root
                    stack.append(b)
    return component


def read(tri, O, x, ux, live, wings):
    """Use only final vertex classes, the ordered poles, and the marked rank edge."""
    u, = {tri.edge(ux).vertex(i).index() for i in (0, 1)} - {x}
    polar = {O, x, live, u}
    comp = nonpolar_components(tri, polar)
    marks = []
    for em in tri.edge(ux).embeddings():
        q = em.simplex().vertex(em.vertices()[2]).index()
        if q not in polar:
            marks.append(q)
    reads = []
    for e in tri.edges():
        if e.degree() != 10 or {e.vertex(i).index() for i in (0, 1)} != {O, x}:
            continue
        pairs = []
        for em in e.embeddings():
            t, p = em.simplex(), em.vertices()
            if t.vertex(p[2]).index() not in wings:
                continue
            face = t.triangle(p[3])
            sides = sorted(comp[side.simplex().vertex(side.face()).index()] for side in face.embeddings())
            pairs.append(tuple(sides))
        require(len(pairs) == 2 and pairs[0] == pairs[1], 'Both material receipt faces must agree')
        reads.append(pairs[0])
    return marks, comp, Counter(reads)


def join_receivers(tri, live, ears, rows, first_receipts, receivers):
    """Join the live faces of two completed self-loops and read the resulting source pair."""
    banks = []
    for j in receivers:
        cell, = (c for c in ears[j][0] if tri.tetrahedron(c).vertex(2).index() == live)
        other = tri.tetrahedron(cell).adjacentTetrahedron(3).index()
        require(other in ears[j][2], 'The live self-loop must connect the two receiver-owned stations')
        banks.append((cell, other))
    for i in (0, 1):
        require(len({tri.tetrahedron(c).edge(i, 2).index() for bank in banks for c in bank}) == 1,
                'The two live self-loops must share a material wing at each pole')
    private = {c for sheet in ears for pair in sheet for c in pair
               if tri.tetrahedron(c).vertex(2).index() != live}
    cross_pair(tri, banks)
    O, x, u = (vertex(tri, rows[0][a][0], b) for a, b in ((0, 0), (2, 0), (1, 2)))
    private_wings = {tri.tetrahedron(c).vertex(2).index() for c in private}
    daughters = {tri.tetrahedron(c).vertex(2).index() for bank in banks for c in bank}
    require(len(daughters) == 2, 'The live wing vertex must split')
    comp = nonpolar_components(tri, {O, x, u} | daughters)
    names = {comp[vertex(tri, row[2][0], 2)]:s for s, row in enumerate(rows)}
    groups = {comp[tri.tetrahedron(ears[j][0][0]).vertex(3).index()] for j in receivers}
    require(len(groups) == 2 and groups.isdisjoint(names), 'Distinct anonymous receivers')
    degree_twenty, = (e for e in tri.edges() if e.degree() == 20 and
                      {e.vertex(i).index() for i in (0, 1)} == {O, x})
    links = Counter()
    for em in degree_twenty.embeddings():
        t, p = em.simplex(), em.vertices()
        if t.vertex(p[2]).index() in private_wings | daughters:
            face = t.triangle(p[3])
            pair = [comp[m.simplex().vertex(m.face()).index()] for m in face.embeddings()]
            links[tuple(sorted(pair))] += 1
    require(links == Counter({tuple(sorted(groups)): 2, **{(g, g):1 for g in groups}}),
            'The two cross-receiver faces and both private self-faces must remain')
    # Obtain the external source names through the unmodified first-receipt edges.
    result = set()
    for e in tri.edges():
        if e.degree() != 10 or {e.vertex(i).index() for i in (0, 1)} != {O, x}:
            continue
        for em in e.embeddings():
            t, p = em.simplex(), em.vertices()
            if t.vertex(p[2]).index() not in private_wings | daughters:
                continue
            pair = {comp[m.simplex().vertex(m.face()).index()] for m in t.triangle(p[3]).embeddings()}
            if pair & groups:
                result.update(names[g] for g in pair if g in names)
    require(result == {first_receipts[j] for j in receivers}, 'Independent source labels at the third join')
    return sorted(result)


def prepare_receivers(d, schedule):
    flat = [s for pair in schedule for s in pair]
    require(d >= 2 and len(set(flat)) == len(flat) and all(0 <= s < d for s in flat),
            'Each sheet may occur at most once, as external source or receiver')
    tri, ears, rows = prepare(d)
    used = set()
    written = []
    for i, j in schedule:
        first = (ears[i][0], ears[j][1])
        cross_pair(tri, first)
        a, b, c = rows[j]
        require(len({vertex(tri, f, 1) for f in a}) == 2 and len({edge(tri, f, 0, 2) for f in a}) == 1,
                'The two receiver faces must straddle on one Ou daughter')
        reflect_quadrilateral(tri, [a])
        for pair in (b, c):
            faces = [face_number(tri, f) for f in pair]
            intrinsic_disk(tri, faces, [edge(tri, f, 0, 1) for f in pair])
            fold_bigon(tri, faces, vertex(tri, pair[0], 0), vertex(tri, pair[0], 1))
        second = (ears[j][0], ears[j][2])
        cross_pair(tri, second)
        written.extend((first, second))
        used.update((i, j))
        check_live(tri, ears, set(range(d))-used)
    for source, target in written:
        for cell in source:
            t = tri.tetrahedron(cell)
            require(t.adjacentTetrahedron(3).index() in target and t.adjacentGluing(3) == R.Perm4(),
                    'A recorded station face pairing changed')
    return tri, ears, rows


def verify(d, schedule, recognise=False, final_receivers=None):
    tri, ears, rows = prepare_receivers(d, schedule)
    root = tri.tetrahedron(ears[0][0][0])
    O, x = (root.vertex(k).index() for k in (0, 1))
    wings = {tri.tetrahedron(c).vertex(2).index() for sheet in ears for pair in sheet for c in pair}
    live = vertex(tri, rows[0][2][0], 1)
    rank_edges = set()
    z = []
    for _, mid, top in rows:
        # Same x-side cell in the last two rows, with midpoint and x in different corners.
        for f, g in zip(mid, top):
            rank_edges.add(tri.tetrahedron(f[0]).edge(f[2][2], g[2][0]).index())
        z.append(vertex(tri, top[0], 2))
    ux, = rank_edges
    require(all(vertex(tri, f, 1) == live for row in rows for f in row[2]),
            'Every rank-edge tetrahedron must use the live wing vertex')
    marks, comp, receipts = read(tri, O, x, ux, live, wings)
    directions = [z.index(v) for v in marks]
    require(len(set(z)) == len(directions) == d and any(directions == [(directions[0]+k*s) % d for k in range(d)]
            for s in (-1, 1)), 'The rank edge must retain the original cyclic sheet order')
    heavy = []
    for sheet in ears:
        names = {comp[tri.tetrahedron(c).vertex(3).index()] for pair in sheet for c in pair}
        name, = names
        heavy.append(name)
    require(len(set(heavy)) == d, 'Each original station group must have a distinct component')
    receivers = {j for _, j in schedule}
    numbered = {comp[v] for v in z}
    for j in receivers:
        require(all(comp[vertex(tri, f, q)] == heavy[j] for f in rows[j][0] for q in (1, 2)),
                'The private W and Ou endpoint must lie with their own receiver')
    require(all((heavy[s] == comp[z[s]]) if s not in receivers else (heavy[s] not in numbered)
                for s in range(d)), 'External sources must have numbers and used receivers must be anonymous')
    expected = Counter(tuple(sorted((heavy[i], heavy[j]))) for i, j in schedule)
    expected.update((heavy[j], heavy[j]) for _, j in schedule)
    require(receipts == expected and tri.size() == 872*d+16*len(schedule), 'Recovered receipts and volume')
    if final_receivers is not None:
        labels = join_receivers(tri, live, ears, rows,
                                {j:i for i, j in schedule}, final_receivers)
        print(f'Third join groups numbered sources {labels}', flush=True)
    if recognise:
        copy = R.Triangulation3(tri)
        copy.simplify()
        require(copy.isSphere(), 'Independent recognition as a sphere')
    print(f'{d} sheets, {schedule}, {sum(receipts.values())} receipts, {tri.size()} tetrahedra', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    verify(2, [(0, 1)], args.recognise)
    verify(4, [(0, 3), (2, 1)])
    verify(7, [(6, 2), (1, 5), (3, 0)])
    verify(8, [(0, 7), (2, 1), (4, 3), (6, 5)], args.recognise, final_receivers=(7, 3))
