"""Regenerate and reuse a true target gate; check both the spatial and planar word readings."""

from argparse import ArgumentParser
from collections import defaultdict
from verify_single_rail_path_writes import other, pillow_wings
from verify_socket_hopf_band import R, fold


def triangle_join(size):
    """Join a triangle boundary to the long polygon."""
    tri = R.Triangulation3()
    tri.newTetrahedra(3 * size)
    pending = {}
    for i in range(3):
        for j in range(size):
            index = i * size + j
            labels = (i, 3 + (j + 1) % size, (i + 1) % 3, 3 + j)
            for f in range(4):
                names = tuple(labels[h] for h in other(f))
                key = frozenset(names)
                if key not in pending:
                    pending[key] = index, f, names
                    continue
                k, g, peer = pending.pop(key)
                by_label = dict(zip(peer, other(g)))
                perm = [g if v == f else by_label[labels[v]] for v in range(4)]
                tri.tetrahedron(index).join(f, tri.tetrahedron(k), R.Perm4(*perm))
    assert not pending and tri.isValid()
    return tri


def edge_flag(edge):
    em = edge.embedding(0)
    return em.simplex().index(), em.vertices()[0], em.vertices()[1]


def read_path(tri, flags, start):
    near = defaultdict(set)
    for cell, a, b in flags:
        tet = tri.tetrahedron(cell)
        u, v = tet.vertex(a).index(), tet.vertex(b).index()
        near[u].add(v)
        near[v].add(u)
    trail = [start]
    previous = None
    while ahead := near[trail[-1]] - {previous}:
        (nxt,) = ahead
        previous = trail[-1]
        trail.append(nxt)
        assert len(trail) <= len(near)
    assert len(trail) == len(near)
    return trail


def link_flags(tri, x, material):
    vertex = tri.vertex(x)
    link, inc = vertex.buildLink(), vertex.buildLinkInclusion()
    cells = {inc.tetImage(j): j for j in range(link.size())}
    flags = {}
    for v in material:
        flags[v] = next(
            (t.index(), j)
            for t in link.triangles()
            for j in range(3)
            if tri.tetrahedron(inc.tetImage(t.index()))
            .vertex(inc.facePerm(t.index())[j])
            .index()
            == v
        )
    return link, inc, cells, flags


def planar_inverse(link, roles, groups, expected, root, initial_flags):
    """All inputs to this decoder are two-dimensional, including the noncrossing groups."""
    private = set()
    bridge = {}
    for groups_here in groups.values():
        for group in groups_here:
            by_index = defaultdict(dict)
            for face_id, _, apex in group:
                av = link.triangle(face_id).vertex(apex)
                batch = {em.simplex().index() for em in av.embeddings()}
                assert private.isdisjoint(batch)
                private.update(batch)
                for t in batch:
                    side, index, frame = roles[t]
                    if index is not None:
                        by_index[index][side] = (t, frame)
            for halves in by_index.values():
                (a, fa), (b, fb) = halves[0], halves[1]
                orient = R.Perm3(*(fb.index(v) for v in fa))
                bridge[a] = b, orient
                bridge[b] = a, orient.inverse()

    def across(j, h):
        t = link.triangle(j)
        g = t.adjacentGluing(h)
        p = t.adjacentTriangle(h).index()
        seen = set()
        while p in private:
            assert p not in seen
            seen.add(p)
            mate, swap = bridge[p]
            mt = link.triangle(mate)
            face = swap[g[h]]
            g = mt.adjacentGluing(face) * swap * g
            p = mt.adjacentTriangle(face).index()
        return p, g

    old_root, new_root, initial = root
    mapping = {old_root: (new_root, initial)}
    queue = [old_root]
    for j in queue:
        p, m = mapping[j]
        ot = expected.triangle(j)
        for h in range(3):
            q, gl = across(p, m[h])
            old_neigh = ot.adjacentTriangle(h).index()
            update = gl * m * ot.adjacentGluing(h).inverse()
            if old_neigh in mapping:
                assert mapping[old_neigh] == (q, update)
            else:
                mapping[old_neigh] = (q, update)
                queue.append(old_neigh)
    assert len(mapping) == expected.size() == link.size() - len(private)
    found = []
    for old, j in initial_flags:
        p, m = mapping[old]
        found.append(link.triangle(p).vertex(m[j]).index())
    return found


def check_planar_inverse(tri, x, packets, initial):
    """Extract a planar annotation and check the promised noncrossing pairing budget."""
    old, oldroot, rootcell, rootcoords, flags = initial
    link, inc, cells, _ = link_flags(tri, x, [])
    actual = cells[rootcell]
    f = inc.facePerm(actual)
    order = R.Perm3(*(next(j for j in range(3) if f[j] == v) for v in rootcoords))
    roles = {}
    groups = defaultdict(list)
    for root, d, symbol_flag in packets:
        half = d + 10
        lab = tri.tetrahedron(symbol_flag[0]).vertex(symbol_flag[1]).index()
        tags = []
        for side in (0, 1):
            seen = {}
            for index in range(half):
                c = root + side * half + index
                if c not in cells:
                    continue
                j = cells[c]
                g = inc.facePerm(j)
                te = tri.tetrahedron(c)
                coords = [g[i] for i in range(3)]
                roles[j] = (side, index if index < d else None, coords)
                ap = coords.index(3)
                apex = link.triangle(j).vertex(ap).index()
                for b in range(3):
                    if te.vertex(g[b]).index() == lab:
                        seen.setdefault(apex, (j, b, ap))
            apexes = {
                link.triangle(cells[c])
                .vertex(next(i for i in range(3) if inc.facePerm(cells[c])[i] == 3))
                .index()
                for c in range(root + side * half, root + (side + 1) * half)
                if c in cells
            }
            assert set(seen) == apexes
            tags.extend(seen.values())
        at = {link.triangle(j).vertex(b).index() for j, b, ap in tags}
        (v,) = at
        groups[v].append(tags)
    for v, blocks in groups.items():
        owner = {(j, b): i for i, group in enumerate(blocks) for j, b, _ in group}
        ordered = []
        for em in link.vertex(v).embeddings():
            location = (em.simplex().index(), em.vertex())
            if location in owner:
                ordered.append(owner[location])
        assert len(ordered) == len(owner)
        for a in range(len(blocks)):
            for b in range(a):
                two = [i for i in ordered if i in (a, b)]
                assert sum(i != two[(j + 1) % len(two)] for j, i in enumerate(two)) <= 2
    return planar_inverse(link, roles, groups, old, (oldroot, actual, order), flags)


def certify(recognise):
    size = 21
    first_time = 4
    tri = triangle_join(size)
    tri.tetrahedron(2 * size).setDescription("fixed third pole")

    def get_x():
        (tet,) = [t for t in tri.tetrahedra() if t.description() == "fixed third pole"]
        return tet.vertex(0).index()

    def tip(slot):
        return tri.tetrahedron(slot).vertex(3).index()

    def pair(edge):
        return frozenset(edge.vertex(h).index() for h in (0, 1))

    def true_edge(u, v):
        (found,) = [e for e in tri.edges() if pair(e) == {u, v}]
        return found

    time_slots = list(range(first_time, size - 1, 2))
    for s in time_slots:
        w = tri.tetrahedron(s).vertex(2).index()
        vertices = {w, get_x(), tip(s + 1)}
        (face,) = [
            f
            for f in tri.triangles()
            if {f.vertex(j).index() for j in range(3)} == vertices
        ]
        assert tri.pachner(face)
    timeline = [edge_flag(true_edge(tip(s), tip(s + 2))) for s in time_slots]
    alphabet = [(s, 3, 1) for s in range(first_time - 1)]
    spokes = []
    alphabet_tips = [tip(i) for i in range(first_time)]
    foot_tips = [tip(i + 1) for i in time_slots]
    initial_link, initial_inc, _, initial_rays = link_flags(
        tri, get_x(), alphabet_tips + foot_tips
    )
    oldroot = 0
    rootcell = initial_inc.tetImage(oldroot)
    rootperm = initial_inc.facePerm(oldroot)
    init = (
        initial_link,
        oldroot,
        rootcell,
        [rootperm[j] for j in range(3)],
        [initial_rays[v] for v in alphabet_tips + foot_tips],
    )
    packets = []
    cases = [
        (2, 2, (4, 11, 15, 78, 81, 145)),
        (0, 0, (2, 21, 24, 79, 90, 213)),
        (3, 3, (7, 26, 75, 99, 130, 280)),
        (1, 1, (0, 35, 72, 106, 137, 348)),
        (0, 7, (29, 45, 48, 102, 111, 417)),
    ]
    for step, (symbol, destination, faces) in enumerate(cases):
        source = time_slots[step]
        foot = source + 1
        # At the fifth write, slot 7 is the foot of the second write.
        # Before any fold it was a distinct vertex from every alphabet vertex.
        assert tip(destination) == tip(symbol)
        working = tri.tetrahedron(source).edge(0, 2)
        assert tri.tetrahedron(destination).edge(0, 2) == working
        wings = pillow_wings(tri, source, destination)
        tet = tri.tetrahedron(source)
        O, W, U = [tet.vertex(v).index() for v in (0, 2, 3)]
        G = tip(destination)
        K = tip(foot)
        x = get_x()
        rr = [tri.tetrahedron(c).edge(v[0], v[2]).index() for c, v in wings]
        c, (_, u, _, g) = wings[0]
        readout = [
            true_edge(U, K).index(),
            tri.tetrahedron(c).edge(u, g).index(),
            true_edge(x, G).index(),
            true_edge(x, K).index(),
        ]
        start = tri.size()
        fold(tri, faces, rr, readout, (O, x, W, U, G, K))
        packets.append((start, len(faces), (destination, 3)))
        restored = check_planar_inverse(tri, get_x(), packets, init)
        alphabet_rays = restored[:first_time]
        decoded_in_link = [
            alphabet_rays.index(v) for v in restored[first_time : first_time + step + 1]
        ]
        assert decoded_in_link == [row[0] for row in cases[: step + 1]]
        spokes.append((source, 3, 1))
        assert tip(foot) == tip(symbol)
        assert len({tri.tetrahedron(s).edge(0, 2).index() for s in range(size)}) == 1
        clock = read_path(tri, timeline, tip(first_time))
        dictionary = read_path(tri, alphabet, tip(0))
        marked = {}
        for c, a, b in spokes:
            tet = tri.tetrahedron(c)
            t, v = tet.vertex(a).index(), tet.vertex(b).index()
            assert t not in marked
            marked[t] = v
        decoded = [dictionary.index(marked[t]) for t in clock if t in marked]
        assert decoded == [row[0] for row in cases[: step + 1]]
        # Every material path edge and spoke still has a triangle to x.
        # Each symbol has one x ray. Some time directions split at an inner ear.
        x = get_x()
        for v in dictionary:
            true_edge(x, v)
        split_times = sum(
            sum(pair(e) == {x, v} for e in tri.edges()) > 1 for v in clock
        )
        assert split_times == (0, 0, 1, 2, 2)[step]
        radial = {
            frozenset(f.vertex(j).index() for j in range(3)) for f in tri.triangles()
        }
        for c, a, b in timeline + alphabet + spokes:
            tet = tri.tetrahedron(c)
            assert (
                frozenset((x, tet.vertex(a).index(), tet.vertex(b).index())) in radial
            )
        if recognise:
            copy = R.Triangulation3(tri)
            copy.simplify()
            assert copy.isSphere()
        print(
            f"Slot {destination} writes symbol {symbol}, decoded {decoded} "
            f"from material paths and the planar inverse, {split_times} split time directions, {tri.size()} tetrahedra",
            flush=True,
        )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--recognise", action="store_true")
    certify(parser.parse_args().recognise)
