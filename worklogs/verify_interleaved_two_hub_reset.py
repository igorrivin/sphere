"""Occurrence audit for the simultaneous interleaved U/b register reset.

This is a local move audit, not a gluing census.  It checks arbitrary-arity
subset splits, both legal switch forests, the single-radial stellar copy,
retained class-edge tethers, and the nonparallel tree-slit successor.
"""
import json
import sys
from collections import defaultdict

try:
    import regina as R
    R.Triangulation3
except AttributeError:
    from regina import engine as R
    sys.modules['regina'] = R

from verify_nested_pair_register_reset import (
    attach, ed, faces, getface, hub_at, mate, new_pair, point, rails, ring, transfer,
)
from verify_stellar_router_pooling import State, pick_edge


def subset_split(t, ports, who):
    """Replace one hub by r sectors and one opposite cone centre."""
    assert len(ports) >= 2
    cuts = []
    for port in ports:
        i, f, abc = getface(t, port, who)
        order = (*abc, f)
        other = mate(t, (i, f))
        perm = t.tetrahedron(i).adjacentGluing(f)
        cuts.append([((i, f), order),
                     (other, tuple(perm[j] for j in order))])
    for pair in cuts:
        i, f = pair[0][0]
        t.tetrahedron(i).unjoin(f)
    donor_ids = sorted({point(t, loc[0], order[2])
                        for pair in cuts for loc, order in pair})
    assert len(donor_ids) == len(ports)
    cap_by_donor = defaultdict(list)
    cap_by_port = []
    for pair in cuts:
        caps = []
        for (i, f), order in pair:
            donor = point(t, i, order[2])
            j = t.size()
            t.newTetrahedron()
            attach(t, (j, 3), (i, f), order)
            caps.append(j)
            cap_by_donor[donor].append(j)
        cap_by_port.append(caps)
    for one, two in cap_by_port:
        attach(t, (one, 2), (two, 2), range(4))
    for pair in cap_by_donor.values():
        assert len(pair) == 2
        for f in (0, 1):
            attach(t, (pair[0], f), (pair[1], f), range(4))
    assert t.isValid() and t.isSphere()
    centre = cap_by_port[0][0], 3
    donors = [(cap_by_donor[d][0], 2) for d in donor_ids]
    return centre, donors


def occurrence_split(t, ports, who, face_frames=None, *, require_sphere=True):
    """Cap any connected cut graph, using actual boundary radial components.

    Unlike subset_split, the two radial pairings need not coincide.  The
    caller must prove that its cut graph is a tree or parallel-arc graph.
    """
    cuts = []
    selected_faces = face_frames if face_frames is not None else [
        getface(t, port, who) for port in ports]
    for i, f, abc in selected_faces:
        order = (*abc, f)
        perm = t.tetrahedron(i).adjacentGluing(f)
        cuts.append([((i, f), order),
                     (mate(t, (i, f)), tuple(perm[j] for j in order))])
    for pair in cuts:
        i, f = pair[0][0]
        t.tetrahedron(i).unjoin(f)
    # Freeze all keys before attaching anything.  These are physical edge
    # components of the CUT complex, not endpoint-name pairs.
    keyed = [[(loc, order,
               ed(t, loc[0], order[0], order[2]).index(),
               ed(t, loc[0], order[1], order[2]).index())
              for loc, order in pair] for pair in cuts]
    ku, zu = defaultdict(list), defaultdict(list)
    cap_pairs = []
    for pair in keyed:
        caps = []
        for (i, f), order, k_key, z_key in pair:
            j = t.size()
            t.newTetrahedron()
            attach(t, (j, 3), (i, f), order)
            caps.append(j)
            ku[k_key].append(j)
            zu[z_key].append(j)
        cap_pairs.append(caps)
    for one, two in cap_pairs:
        attach(t, (one, 2), (two, 2), range(4))
    for facet, groups in ((1, ku), (0, zu)):
        for pair in groups.values():
            assert len(pair) == 2
            attach(t, (pair[0], facet), (pair[1], facet), range(4))
    centres = {(j, 3) for pair in cap_pairs for j in pair}
    assert len({point(t, *x) for x in centres}) == 1
    assert t.isValid()
    if require_sphere:
        assert t.isSphere()
    return cap_pairs[0][0], 3


def star_split_by_pillows(t, ports, who):
    """Independent factorization for distinct K leaves and one z centre."""
    w = occurrence_split(t, ports[:1], who)
    for port in ports[1:]:
        i, f, (k, z, u) = getface(t, port, who)
        axis = ed(t, i, z, u)
        target = t.tetrahedron(i).triangle(f).index()
        candidates = faces(t, axis, point(t, *w))
        assert len(candidates) == 1
        j, g, _ = candidates[0]
        centre = t.tetrahedron(j).triangle(g).index()
        corners = {e.simplex().triangle(e.vertices()[3]).index(): ix
                   for ix, e in enumerate(axis.embeddings())}
        assert t.zeroTwoMove(axis, corners[target], corners[centre])
        assert t.isValid() and t.isSphere()
    return w


def archive_edge_star(t, u, w, diagonal_ends=None, private_info=None, *,
                      axis_ref=None, fan_radial=None):
    """Replace the parameter (Uw)*cycle by U*polygon + w*polygon.

    Every old boundary face map is copied, including pairings between
    two boundary occurrences of the removed star itself.
    """
    axis = axis_ref if axis_ref is not None else pick_edge(t, point(t, *u), point(t, *w))
    edge = ed(t, *axis)
    first = edge.embedding(0)
    i = first.simplex().index()
    axis_corners = [first.vertices()[0], first.vertices()[1]]
    u_corner, = [j for j in axis_corners if point(t, i, j) == point(t, *u)]
    w_corner, = [j for j in axis_corners if point(t, i, j) == point(t, *w)]
    a, b = [j for j in range(4) if j not in (u_corner, w_corner)]
    cycle = []
    while True:
        cycle.append((i, (u_corner, w_corner, a, b)))
        tet = t.tetrahedron(i)
        perm = tet.adjacentGluing(a)
        i = tet.adjacentTetrahedron(a).index()
        u_corner, w_corner, a, b = perm[u_corner], perm[w_corner], perm[b], perm[a]
        if i == cycle[0][0]:
            assert (u_corner, w_corner, a, b) == cycle[0][1]
            break
    n = len(cycle)
    assert n == edge.degree() and n >= 3
    removed = {i for i, frame in cycle}
    assert len(removed) == n
    out = R.Triangulation3()
    survivors = {}
    for tet in t.tetrahedra():
        if tet.index() not in removed:
            survivors[tet.index()] = out.size()
            out.newTetrahedron()
    if diagonal_ends is None:
        centre = 0
        if fan_radial is not None:
            radial = ed(t, *fan_radial).index()
            centre, = [j for j, (old, frame) in enumerate(cycle)
                       if ed(t, old, frame[0], frame[2]).index() == radial]
        triangles = [(centre, (centre+j) % n, (centre+j+1) % n)
                     for j in range(1, n-1)]
    else:
        radial_ids = [ed(t, *ref).index() for ref in diagonal_ends]
        positions = []
        for radial in radial_ids:
            hits = [j for j, (old, frame) in enumerate(cycle)
                    if ed(t, old, frame[0], frame[2]).index() == radial]
            assert len(hits) == 1
            positions.append(hits[0])
        p, q = positions
        assert p != q
        triangles = []
        for centre, start, end in ((n, p, q), (n+1, q, p)):
            arc = [start]
            while arc[-1] != end:
                arc.append((arc[-1]+1) % n)
            triangles += [(centre, arc[j], arc[j+1]) for j in range(len(arc)-1)]
            triangles.append((centre, end, start))
    new = {}
    for side in (0, 1):
        for j, tri in enumerate(triangles):
            new[side, j] = out.size()
            out.newTetrahedron()
    if diagonal_ends is not None and private_info is not None:
        for name, vertex in (('a', n), ('b', n+1)):
            j = next(j for j, tri in enumerate(triangles) if vertex in tri)
            private_info[name] = (new[1, j], triangles[j].index(vertex)+1)
    # The two cones share their actual polygon disks.
    for j in range(len(triangles)):
        attach(out, (new[0, j], 0), (new[1, j], 0), range(4))
    occurrences = defaultdict(list)
    for j, tri in enumerate(triangles):
        for pos in range(3):
            endpoints = tuple(sorted(tri[h] for h in range(3) if h != pos))
            occurrences[endpoints].append((j, pos+1))
    for endpoints, incident in occurrences.items():
        if len(incident) == 2:
            (j, f), (k, g) = incident
            for side in (0, 1):
                perm = {0: 0, f: g}
                for endpoint in endpoints:
                    perm[triangles[j].index(endpoint)+1] = triangles[k].index(endpoint)+1
                attach(out, (new[side, j], f), (new[side, k], g),
                       [perm[x] for x in range(4)])
    boundary = {}
    for p, (old, frame) in enumerate(cycle):
        endpoints = tuple(sorted((p, (p+1) % n)))
        ((j, facet),) = occurrences[endpoints]
        for side in (0, 1):
            old_facet = frame[1-side]
            perm = {frame[side]: 0, old_facet: facet,
                    frame[2]: triangles[j].index(p)+1,
                    frame[3]: triangles[j].index((p+1) % n)+1}
            boundary[old, old_facet] = (new[side, j], facet, perm)

    def mapped(old, facet):
        if old in survivors:
            return survivors[old], facet, dict(enumerate(range(4)))
        return boundary.get((old, facet))

    for tet in t.tetrahedra():
        old = tet.index()
        for facet in range(4):
            target = tet.adjacentTetrahedron(facet).index()
            perm = tet.adjacentGluing(facet)
            other_facet = perm[facet]
            if (old, facet) > (target, other_facet):
                continue
            left, right = mapped(old, facet), mapped(target, other_facet)
            if left is None:
                assert right is None
                continue
            assert right is not None
            i, f, a_map = left
            j, g, b_map = right
            inverse = {value: key for key, value in a_map.items()}
            attach(out, (i, f), (j, g),
                   [b_map[perm[inverse[x]]] for x in range(4)])
    assert out.isValid() and out.isSphere()
    assert out.size() == t.size() + (n-4 if diagonal_ends is None else n+4)
    return out, (new[0, 0], 0), (new[1, 0], 0), survivors


def fixture(lengths, clone=False):
    """lengths gives numbers of virgin slots on each q-to-g and g-to-q arc."""
    r = len(lengths)
    names = []
    for i, (left, right) in enumerate(lengths):
        names.append(f'q{i}')
        names += [f'a{i}.{j}' for j in range(left)]
        names.append(f'g{i}')
        names += [f'b{i}.{j}' for j in range(right)]
    ports = {name: (2*i+1, 0, 1) for i, name in enumerate(names)}
    t = ring(len(names))
    w, us = subset_split(t, [ports[f'q{i}'] for i in range(r)], (0, 2))
    v, bs = subset_split(t, [ports[f'g{i}'] for i in range(r)], (0, 3))
    # Fix the old donor at each guard before the first merger.  Afterwards
    # a previously merged donor also appears there through the v face.
    guard_us = [hub_at(t, ports[f'g{i}'], us) for i in range(r)]
    assert len({point(t, *u) for u in guard_us}) == r
    for i in range(r):
        guard = ports[f'g{i}']
        old_u = guard_us[i]
        assert point(t, *v) != point(t, *old_u)
        transfer(t, guard, v, old_u)
    virgin = [name for name in names if name[0] in ('a', 'b')]
    assert len({rails(t, ports[name], v) for name in virgin}) == 1
    selected_bs = [hub_at(t, ports[f'q{i}'], bs) for i in range(r)]
    assert len({point(t, *b) for b in selected_bs}) == r
    for i, b in enumerate(selected_bs):
        getface(t, ports[f'q{i}'], w)
        getface(t, ports[f'q{i}'], b)

    if clone:
        state = State.__new__(State)
        state.t = t
        state.vr = {'K': (0, 0), 'U': v, 'receipt': w}
        state.vr.update({f'bank{i}': b for i, b in enumerate(selected_bs)})
        state.er = dict(ports)
        state.er['copy_axis'] = pick_edge(t, point(t, 0, 0), point(t, *w))
        degree, surplus = state.star('copy_axis', 'K', 'router')
        assert degree == surplus == 2*r
        t, ports, v, w = state.t, state.er, state.vr['U'], state.vr['receipt']
        router = state.vr['router']
        selected_bs = [state.vr[f'bank{i}'] for i in range(r)]
    else:
        router = w

    for i, b in enumerate(selected_bs):
        q = ports[f'q{i}']
        assert point(t, *router) != point(t, *b)
        getface(t, q, router)
        getface(t, q, b)
        transfer(t, q, router, b)
    u_rails = {rails(t, ports[name], v) for name in virgin}
    b_rails = {rails(t, ports[name], router) for name in virgin}
    assert len(u_rails) == 1
    if clone:
        assert point(t, *w) != point(t, *router)
        assert len({a for a, b in b_rails}) == 1
        assert len({b for a, b in b_rails}) == r
        assert t.size() == 2*len(names) + 6*r
    else:
        assert len(b_rails) == 1
        assert t.countVertices() == 4
        assert t.size() == 2*len(names) + 4*r
        assert t.isoSig() == ring(len(names) + 2*r).isoSig()
    assert t.isValid() and t.isSphere()
    return dict(arity=r, original_slots=len(names), clone=clone,
                tetrahedra=t.size(), live_U_rails=len(u_rails),
                live_b_K_rails=len({a for a, b in b_rails}),
                live_b_z_rails=len({b for a, b in b_rails}),
                doubled_ring=(not clone))


def tethered_write(r, successor=False, factorized=False, archive=False):
    """Retain actual short/long b identity edges, paying r working K rails."""
    names = ['q']
    for i in range(r-1):
        names += [f'l{i}', f'a{i}', f'r{i}', f'd{i}', f'p{i}', f'e{i}']
    names += [f'l{r-1}', f'a{r-1}', f'r{r-1}']
    ports = {name: (2*i+1, 0, 1) for i, name in enumerate(names)}
    t = ring(len(names))
    selected = ['q'] + [f'p{i}' for i in range(r-1)]
    w, donors = subset_split(t, [ports[x] for x in selected], (0, 2))
    working_b = (0, 3)
    bridges = []
    for i in range(r-1):
        # Old donor references can already name the same merged vertex.
        distinct = list({point(t, *ref): ref for ref in donors}.values())
        guards = [ports[f'd{i}'], ports[f'e{i}']]
        old_u = [hub_at(t, g, distinct) for g in guards]
        assert point(t, *old_u[0]) != point(t, *old_u[1])
        v, banks = subset_split(t, guards, working_b)
        outer = hub_at(t, ports['q'], banks)
        inner = next(b for b in banks if point(t, *b) != point(t, *outer))
        # Both selected faces use the common physical Kv edge.  The
        # resulting b_inner--b_outer edge is opposite Kv in the new cells.
        axis = t.edge(rails(t, guards[0], v)[0])
        bridges.append(new_pair(t, axis, inner, outer))
        for guard, u in zip(guards, old_u):
            transfer(t, guard, v, u)
        working_b = outer

    untouched = [ports[f'a{i}'] for i in range(r)]
    u_rails = [rails(t, p, v) for p in untouched]
    b_rails = [rails(t, p, working_b) for p in untouched]
    assert len({a for a, b in u_rails}) == r
    assert len({b for a, b in u_rails}) == 1
    assert len(set(b_rails)) == 1
    edges = [(point(t, i, a), point(t, i, b)) for i, a, b in bridges]
    vertices = {x for edge in edges for x in edge}
    assert len(vertices) == r and all(a != b for a, b in edges)
    seen = {next(iter(vertices))}
    while True:
        expanded = seen | {b for a, b in edges if a in seen} | {
            a for a, b in edges if b in seen}
        if expanded == seen:
            break
        seen = expanded
    assert seen == vertices and len(edges) == len(vertices)-1
    for name in selected:
        getface(t, ports[name], w)
        axis = ed(t, *ports[name])
        assert sum(bool(faces(t, axis, b)) for b in vertices) == 1
    assert t.isValid() and t.isSphere()
    assert t.size() == 2*len(names) + 8*r-6
    result = dict(arity=r, tethered=True, tetrahedra=t.size(),
                  added_tetrahedra=8*r-6, retained_identity_edges=len(edges),
                  live_U_K_rails=r, live_U_z_rails=1, live_b_rails=1)
    if successor:
        old_vertices = t.countVertices()
        splitter = star_split_by_pillows if factorized else occurrence_split
        next_w = splitter(t, untouched, v)
        assert t.countVertices() == old_vertices+1
        assert point(t, *next_w) != point(t, *v)
        # The same actual old U corners stay together; no separate sector
        # U vertices are introduced by a tree cut.
        assert len({point(t, *ref) for ref in donors}) == 1
        receipt_rails = [rails(t, p, next_w) for p in untouched]
        assert len({a for a, b in receipt_rails}) == r
        assert len({b for a, b in receipt_rails}) == 1
        endpoints = {point(t, *v), point(t, *next_w)}
        assert sum({edge.vertex(j).index() for j in (0, 1)} == endpoints
                   for edge in t.edges()) == 1
        remaining = [ports[f'{side}{i}'] for i in range(r) for side in ('l', 'r')]
        live = [rails(t, p, v) for p in remaining]
        assert len({a for a, b in live}) == r
        assert len({b for a, b in live}) == r
        # Every old K bank has two sides after its chosen leaf edge is cut.
        for i in range(r):
            left, right = (rails(t, ports[f'{side}{i}'], v) for side in ('l', 'r'))
            assert left[0] == right[0] and left[1] != right[1]
        assert len({rails(t, p, working_b) for p in remaining}) == 1
        assert [(point(t, i, a), point(t, i, b)) for i, a, b in bridges] == edges
        for name in selected:
            getface(t, ports[name], w)
        assert t.size() == 2*len(names) + 10*r-6
        result.update(tree_successor=True, successor_added=2*r,
                      tetrahedra=t.size(), factorized=factorized,
                      successor_U_K_rails=r, successor_U_z_rails=r,
                      successor_receipt_K_rails=r, successor_receipt_z_rails=1)
        if archive:
            before = t.size()
            t, next_u, archived_w, remap = archive_edge_star(t, v, next_w)
            ports = {name: (remap[i], a, b) for name, (i, a, b) in ports.items()}
            old_w = remap[w[0]], w[1]
            for name in selected:
                getface(t, ports[name], old_w)
            for i in range(r):
                getface(t, ports[f'a{i}'], archived_w)
                getface(t, ports[f'l{i}'], next_u)
                getface(t, ports[f'r{i}'], next_u)
            ends = {point(t, *next_u), point(t, *archived_w)}
            assert not any({edge.vertex(j).index() for j in (0, 1)} == ends
                           for edge in t.edges())
            assert t.size() == before + 2*r-4
            result.update(archived=True, tetrahedra=t.size(),
                          archive_extra=2*r-4, write_plus_archive=4*r-4)
    return result


if __name__ == '__main__':
    profiles = [[(1, 2), (2, 1)],
                [(1, 1), (2, 3), (3, 1)],
                [(1, 2), (2, 1), (1, 3), (2, 2)]]
    checks = [fixture(p, clone) for p in profiles for clone in (False, True)]
    checks += [tethered_write(r) for r in (2, 3, 4)]
    checks += [tethered_write(r, successor=True) for r in (2, 3, 4)]
    checks += [tethered_write(r, successor=True, factorized=True) for r in (2, 3, 4)]
    checks += [tethered_write(r, successor=True, archive=True) for r in (2, 3, 4)]
    print(json.dumps(checks, indent=2))
