"""Join unequal slit sphere books and read guard slots on their private numerical rail."""

import argparse
from collections import Counter
from itertools import accumulate

from verify_two_writes_in_a_cyclic_receiver import (
    R, cross_pair, face_number, fold_bigon, occurrence, prepare_ear, reflect_quadrilateral,
    require, sphere_books, subdivide_ear, vertex,
)


def sheet(a, b):
    tri, table, (O, x, W, Z), stocks = sphere_books(a, b)
    axes = {tri.tetrahedron(stock[0][1]).edge(*stock[0][3][:2]).index() for stock in stocks}
    slit, = (f for f in table.lookup((O, x, W)) if table.edge_id(f, O, x) not in axes)
    ramification = tri.edge(table.edge_id(slit, O, x))
    cuts = []
    for em in ramification.embeddings():
        tet = em.simplex()
        names = [tet.vertex(i).index() for i in range(4)]
        cuts.append((tet.index(), tuple(names.index(v) for v in (O, x, W, Z))))
    panels = [[[occurrence(tri, f) for f in faces] for faces, *_ in stock] for stock in stocks]
    ears = [[prepare_ear(tri, O, x, W, panel) for panel in group] for group in panels]
    c, f, ns = slit
    old = tri.tetrahedron(c)
    p = old.adjacentGluing(f)
    ns = tuple(ns[v] for v in (O, x, W)) + (f,)
    banks = [(c, ns), (old.adjacentTetrahedron(f).index(), tuple(p[k] for k in ns))]
    if old.orientation()*R.Perm4(*ns).sign() < 0:
        banks.reverse()
    # The other row's incidence depends on which side is used in the initial two-book sum.
    guard = {tri.tetrahedron(e[0]).vertex(3).index() for e in ears[1]}
    rails = []
    for e in tri.edges():
        if e.degree() != 39*b+2 or {e.vertex(i).index() for i in (0, 1)} != {O, x}:
            continue
        colours = [em.simplex().vertex(em.vertices()[2]).index() for em in e.embeddings()]
        if guard <= set(colours):
            em = e.embedding(0)
            rails.append((em.simplex().index(), tuple(em.vertices()[i] for i in (0, 1))))
    rail, = rails
    return tri, banks, ears, cuts, rail


def prepare_mixed(sizes):
    stock = {s: sheet(*s) for s in set(sizes)}
    pieces = [stock[s] for s in sizes]
    offsets = [0, *accumulate(p[0].size() for p in pieces)]
    tri = R.Triangulation3()
    tri.newTetrahedra(offsets[-1])
    def put(a, p, b, q):
        gluing = R.Perm4(*(q[p.index(k)] for k in range(4)))
        tri.tetrahedron(a).join(p[3], tri.tetrahedron(b), gluing)
    for s, (old, banks, *_rest) in enumerate(pieces):
        skip = {(c, corners[3]) for c, corners in banks}
        for tet in old.tetrahedra():
            i = tet.index()
            for f in range(4):
                p = tet.adjacentGluing(f)
                j = tet.adjacentTetrahedron(f).index()
                if (i, f) < (j, p[f]) and (i, f) not in skip:
                    tri.tetrahedron(offsets[s]+i).join(f, tri.tetrahedron(offsets[s]+j), p)
        c, bank = banks[0]
        nxt = (s+1) % len(pieces)
        j, other = pieces[nxt][1][1]
        put(offsets[s]+c, bank, offsets[nxt]+j, other)
    require(tri.isValid() and tri.isClosed() and tri.isConnected() and tri.isOrientable(), 'Mixed host')
    c, (o, x, _, _) = pieces[0][1][0]
    base = tri.tetrahedron(c)
    _, _, copies = subdivide_ear(tri, base.edge(o, x).index(), base.vertex(o).index(),
                                 base.vertex(x).index(), expected_degree=2*len(pieces))
    all_ears, all_rows, rails = [], [], []
    for off, (_, _, ears, cuts, (c, corners)) in zip(offsets, pieces):
        all_ears.append([tuple(off+v for v in e) for stock in ears for e in stock])
        rails.append((off+c, corners))
        rows = [[], [], []]
        for j, (o, x, w, z) in cuts:
            lo, hi = off+j, copies[off+j]
            rows[0].append((lo, z, (o, w, x)))
            rows[1].append((hi, x, (w, z, o)))
            rows[2].append((hi, o, (x, w, z)))
        all_rows.append(rows)
    require(tri.size() == 288*sum(a+b for a,b in sizes)+8*len(sizes), 'Mixed volume')
    return tri, all_ears, all_rows, rails


def slot_order(tri, guard, rail):
    c, (p, q) = rail
    e = tri.tetrahedron(c).edge(p, q)
    tips = {tri.tetrahedron(ear[0]).vertex(3).index(): i for i,ear in enumerate(guard)}
    colours = [tips[v] for em in e.embeddings()
               if (v := em.simplex().vertex(em.vertices()[2]).index()) in tips]
    require(Counter(colours) == Counter({i: 8 for i in tips.values()}), 'Eight native rail registrations')
    if len(tips) == 1:
        return [0]
    word = [v for i,v in enumerate(colours) if v != colours[i-1]]
    require(len(word) == len(tips), 'Single circular run per slot')
    k = word.index(0)
    word = word[k:]+word[:k]
    require(word == list(range(len(tips))) or word == [0,*range(len(tips)-1,0,-1)], 'Numerical order')
    return word


def run(guard_size, recognise=False):
    d = guard_size+1
    sizes = [(1, 2)]*guard_size+[(1, guard_size)]
    tri, ears, rows, rails = prepare_mixed(sizes)
    guard = ears[-1][1:]
    slots = slot_order(tri, guard, rails[-1])
    for r in range(guard_size):
        s = guard_size-1-r
        cross_pair(tri, (guard[s], ears[r][1]))
        outer, middle, inner = rows[r]
        reflect_quadrilateral(tri, [outer])
        for pair in (middle, inner):
            fold_bigon(tri, [face_number(tri,f) for f in pair],
                       vertex(tri,pair[0],0), vertex(tri,pair[0],1))
        cross_pair(tri, (ears[r][0], ears[r][2]))
        check = {(tri.tetrahedron(c).edge(0,2).index(), tri.tetrahedron(c).edge(1,2).index())
                 for ear in guard[:s] for c in ear}
        require(len(check) <= 1, 'All remaining guard slots on one operating pair of wings')
    require(slots == slot_order(tri, guard, rails[-1]), 'Original physical guard registration survives')
    anchor = {tri.tetrahedron(ear[0]).vertex(3).index(): i for i,ear in enumerate(guard)}
    for r in range(guard_size):
        registered = []
        for c in ears[r][1]:
            adj = tri.tetrahedron(c)
            nbr = adj.adjacentTetrahedron(3)
            registered.append(anchor.get(nbr.vertex(adj.adjacentGluing(3)[3]).index()))
        require({i for i in registered if i is not None} == {guard_size-1-r}, 'One native receipt side registers the slot')
    require(tri.size() == 288*sum(a+b for a,b in sizes)+8*d+16*guard_size, 'Two-write volume')
    if recognise:
        simplified = R.Triangulation3(tri)
        simplified.simplify()
        require(simplified.isSphere(), 'Sphere recognition after unequal-book writes')
    print(f'{d} sheets, {guard_size} registered slots, {tri.size()} tetrahedra')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--slots', type=int, default=3)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    run(args.slots, args.recognise)
