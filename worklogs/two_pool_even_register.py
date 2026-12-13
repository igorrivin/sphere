"""Read both even site orders from one physical edge and the even disk centres."""

from collections import defaultdict

from verify_interleaved_comparisons_with_boundary_collapses import current_cells, vertex, vertices


def capture(t, records):
    def banks(ref, p, f):
        cell, opposite = ref
        tr = t.tetrahedron(cell).triangle(opposite)
        m, = vertices(tr, 3) - {p, f}
        result = []
        for em in tr.embeddings():
            te = em.simplex()
            corners = {te.vertex(k).index(): k for k in range(4) if k != em.face()}
            result.append((te.description(), em.face(), corners[p], corners[f], corners[m]))
        return result

    sites = {}
    for i, (facets, roles, markers) in records.items():
        if i % 2:
            continue
        p, f, c = (vertex(t, roles[z]) for z in ('P', 'F', 'C'))
        cref = [(te.description(), k) for te in t.tetrahedra() for k in range(4)
                if te.vertex(k).index() == c]
        sites[i] = banks(facets[1], p, f), banks(markers['Y'], p, f), cref
    return sites


def cyclic_match(actual, target):
    if len(actual) != len(target):
        return False
    return any(actual[j:] + actual[:j] == target for j in range(len(actual)))


def check(t, sites, order):
    cells = current_cells(t)
    edge_by_ends = defaultdict(list)
    for edge in t.edges():
        edge_by_ends[frozenset(vertices(edge, 2))].append(edge.index())
    marks = defaultdict(dict)
    seen_centres = set()
    for i, (numerical, prescribed, cap) in sites.items():
        c, = {cells[name].vertex(k).index() for name, k in cap if name in cells}
        assert c not in seen_centres
        seen_centres.add(c)
        for kind, banks in [('X', numerical), ('Y', prescribed)]:
            surviving = 0
            for name, facet, p, f, m in banks:
                if name not in cells:
                    continue
                te = cells[name]
                direc = te.edge(p, f).index()
                marker = te.vertex(m).index()
                link, = edge_by_ends[frozenset((marker, c))]
                token = (kind, i, link)
                fid = te.triangle(facet).index()
                assert fid not in marks[direc] or marks[direc][fid] == token
                marks[direc][fid] = token
                surviving += 1
            assert surviving
    # All numerical points and all prescribed points must be read on one physical PF.
    target = [('X', i) for i in sorted(sites)] + [('Y', i) for i in reversed(order) if i in sites]
    axes = []
    for eid, tagged in marks.items():
        trace = []
        for em in t.edge(eid).embeddings():
            f = em.simplex().triangle(em.vertices()[3]).index()
            if f in tagged:
                trace.append(tagged[f][:2])
        if cyclic_match(trace, target) or cyclic_match(trace[::-1], target):
            axes.append(eid)
    axis, = axes
    return axis
