"""Match an eight-face annulus on true edges and renew directions to its target."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations

from verify_regenerated_polygon_alias import triangle_join
from verify_single_rail_path_writes import pillow_wings
from verify_socket_hopf_band import R, fold


def vertices(simplex, n):
    return tuple(simplex.vertex(i).index() for i in range(n))


def directions(tri, a, b):
    return [e.index() for e in tri.edges() if set(vertices(e, 2)) == {a, b}]


def remember(tri, names):
    """Keep material flags away from the two tetrahedra removed by each flip."""
    for tet in tri.tetrahedra():
        if not tet.description():
            tet.setDescription(f"stage-{tri.size()}-{tet.index()}")
    return {
        name: [
            (em.simplex().description(), em.vertex())
            for em in tri.vertex(v).embeddings()
        ]
        for name, v in names.items()
    }


def lookup(tri, references):
    cells = {t.description(): t for t in tri.tetrahedra() if t.description()}
    return {
        key: next(cells[t].vertex(a).index() for t, a in row if t in cells)
        for key, row in references.items()
    }


def native_flip(tri, facet, opposite):
    for f in tri.triangles():
        if set(vertices(f, 3)) != set(facet):
            continue
        ends = {em.simplex().vertex(em.face()).index() for em in f.embeddings()}
        if ends == set(opposite) and tri.pachner(f):
            return
    raise ValueError("The requested source Pachner move has no material support")


def prepare(tri, src, dst, x):
    a, b = tri.tetrahedron(src), tri.tetrahedron(dst)
    o, k, w, u = vertices(a, 4)
    g = b.vertex(3).index()
    assert len({o, k, w, u, g, x}) == 6
    before = len(directions(tri, x, g))
    flags = remember(tri, dict(zip("OkWuGx", [o, k, w, u, g, x])))
    pillow_wings(tri, src, dst)
    p = lookup(tri, flags)
    native_flip(tri, (p["O"], p["W"], p["u"]), (p["G"], p["k"]))
    p = lookup(tri, flags)
    native_flip(tri, (p["O"], p["u"], p["k"]), (p["G"], p["x"]))
    p = lookup(tri, flags)
    assert len(directions(tri, p["x"], p["G"])) == before + 1
    return flags, before


def panels(tri, roles, helpers=None):
    """Enumerate embeddings of this specific template, including every true edge test."""
    by_triple = defaultdict(list)
    for f in tri.triangles():
        v = vertices(f, 3)
        if len(set(v)) == 3:
            edges = {
                frozenset([v[a], v[b]]): f.edge(3 - a - b).index()
                for a, b in combinations(range(3), 2)
            }
            by_triple[frozenset(v)].append((f.index(), edges))
    # OW on the G and H faces are different. The k/u side uses the new xG edge.
    recipe = ("xku", "xGu", "OxG", "OWG", "WxG", "OWH", "WxH", "OxH")
    for h in helpers if helpers is not None else range(tri.countVertices()):
        if h in roles.values():
            continue
        p = {**roles, "H": h}
        assigned = {}
        row = []

        def match(i):
            if i == len(recipe):
                rr = [assigned["OW"], assigned["HWOrim"]]
                jj = [assigned[z] for z in ("ku", "Gu", "Gxold", "kx")]
                yield tuple(row), rr, jj, h
                return
            face = recipe[i]
            for fid, edges in by_triple[frozenset(p[c] for c in face)]:
                extra = {}
                for c, d in combinations(face, 2):
                    label = "".join(sorted([c, d]))
                    if label == "OW" and "H" in face:
                        label = "HWOrim"
                    if label == "Gx" and "W" in face:
                        label = "Gxold"
                    edge = edges[frozenset([p[c], p[d]])]
                    if label in assigned:
                        if assigned[label] != edge:
                            break
                    elif edge in assigned.values() or edge in extra.values():
                        break
                    else:
                        extra[label] = edge
                else:
                    assigned.update(extra)
                    row.append(fid)
                    yield from match(i + 1)
                    row.pop()
                    for key in extra:
                        del assigned[key]

        yield from match(0)


def stock(size):
    tri = triangle_join(size)
    for tet in tri.tetrahedra():
        tet.setDescription(f"join{tet.index()}")
    return tri


def root_cell(tri, index):
    return next(tet for tet in tri.tetrahedra() if tet.description() == f"join{index}")


def access(tri, size, source_slot, destination_slot, helpers):
    x = root_cell(tri, size * 2).vertex(0).index()
    src = root_cell(tri, source_slot).index()
    dst = root_cell(tri, destination_slot).index()
    hs = remember(tri, {v: root_cell(tri, v).vertex(3).index() for v in helpers})
    flags, before = prepare(tri, src, dst, x)
    roles = lookup(tri, flags)
    sentinels = lookup(tri, hs)
    choices = {v: h for h, v in sentinels.items()}
    ids = tuple(roles[c] for c in "OxWuGk")
    for row, rr, jj, h in panels(tri, roles, choices):
        yield flags, before, row, rr, jj, ids, choices[h]


def apply_chart(tri, size, source, dest, helpers, recognise=False):
    for flags, before, row, rr, jj, ids, h in access(tri, size, source, dest, helpers):
        out = R.Triangulation3(tri)
        fold(out, row, rr, jj, ids)
        p = lookup(out, flags)
        assert p["G"] == p["k"] and len(set(p.values())) == 5
        assert len(directions(out, p["O"], p["W"])) == 1
        after = len(directions(out, p["x"], p["G"]))
        assert after == before + 2
        if recognise:
            simplified = R.Triangulation3(out)
            simplified.simplify()
            assert simplified.isSphere()
        yield h, before, after, out


def main():
    parser = ArgumentParser()
    parser.add_argument("--recognise", action="store_true")
    args = parser.parse_args()
    for size, source, dest in [(9, 4, 1), (15, 7, 1), (31, 16, 2)]:
        tri = stock(size)
        helpers = set(range(size)) - {source, source + 1, dest}
        h, before, after, out = next(
            apply_chart(tri, size, source, dest, helpers, args.recognise)
        )
        assert out.size() == 3 * size + 40
        print(
            f"Polygon {size}, write {source} to {dest} through {h}, "
            f"{before} to {after} true target directions, {out.size()} tetrahedra",
            flush=True,
        )

    # Slots 10 and 7 are genuinely distinct before the first fold. The third
    # print uses the slot-10 gate left by the first identification.
    size = 26
    tri = stock(size)
    cases = [(9, 7, 5, 7), (13, 4, 0, 4), (17, 10, 15, 7), (21, 4, 19, 4)]
    contacts = []
    for source, gate, helper, letter in cases:

        def alphabet_tip(slot):
            return root_cell(tri, size + slot).vertex(3).index()

        assert alphabet_tip(gate) == alphabet_tip(letter)
        h, before, after, tri = next(
            apply_chart(tri, size, source, gate, [helper], args.recognise)
        )
        contacts.append((source + 1, letter))
        for foot, chosen in contacts:
            assert alphabet_tip(foot) == alphabet_tip(chosen)
        assert len({alphabet_tip(4), alphabet_tip(7)}) == 2
        assert tri.size() == 3 * size + 40 * len(contacts)
        print(
            f"Repeated write at {source} via gate {gate} and helper {h}, "
            f"{before} to {after} true directions for target {letter}",
            flush=True,
        )


if __name__ == "__main__":
    main()
