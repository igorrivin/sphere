"""Native distinct-carrier lune writes on arbitrary fresh source guards.

The default run records every requested pair, including three crossed writes
requiring two further link fillings. The program checks admissibility at each
stage; universal admissibility is a separate question.
"""

from ast import literal_eval
from verify_reciprocal_run_coalescence import opposite_corners
from verify_filtered_lookup_run_repairs import rings, seed, rake
from verify_independent_book_page_cuts import FaceTable, R
from verify_link_source_propagation import incident_edges
from verify_shared_class_carrier import tetra_roles
from verify_transport_packet_on_rank_carrier import glue
from verify_filtered_lookup_run_repairs import carve, change_hub
from verify_opposite_triangle_slope import triangle_cap
from itertools import product


def flip(T, rf, e, a, b):
    table = FaceTable(T, rf)
    old_count = len(incident_edges(T, table, a, b))
    lab = tetra_roles(T, rf)
    for ax in (0, 1):
        K = R.Triangulation3(T)
        for t in K.tetrahedra():
            t.setDescription(repr(lab[t.index()]))
        if not K.move44(K.edge(e), ax):
            continue
        rr = {}
        for t in K.tetrahedra():
            if t.description():
                for j, z in enumerate(literal_eval(t.description())):
                    rr[z] = t.index(), j
        ft = FaceTable(K, rr)
        if len(incident_edges(K, ft, a, b)) == old_count + 1:
            return K, rr
    raise ValueError("No requested physical diagonal")


def assemble_banks(T, rf, common, objects):
    ft = FaceTable(T, rf)
    lab = tetra_roles(T, rf)
    out = []
    for z in objects:
        for f in ft.lookup((*common, z)):
            out.append(opposite_corners(T, lab, f))
    return out


def rereg(T, rf, pole, middle, olds, pairs, owner, splitmap):
    # splitmap maps each potential outgoing role to a short list of names
    lab = tetra_roles(T, rf)
    panels = assemble_banks(T, rf, (pole, middle), olds)
    box = {}
    for banks, ends in panels:
        for e, z in zip(ends, banks):
            box[e] = z
        T.tetrahedron(banks[0][0]).unjoin(banks[0][1])

    def nub(z):
        i, f, l = z
        return i, f, tuple(owner if t in olds else t for t in l)

    for a, b in pairs:
        glue(T, nub(box[a]), nub(box[b]))
    out = {}
    mp = {}
    for i, l in lab.items():
        for k, z in enumerate(l):
            if z in olds:
                z = owner
            eid = T.tetrahedron(i).vertex(k).index()
            group = mp.setdefault(z, {})
            if eid not in group:
                choices = splitmap.get(z, [z])
                group[eid] = choices[len(group)]
            out[group[eid]] = i, k
    return out, {z: list(r.values()) for z, r in mp.items()}


def trycaps(T, rf, apex, roles, ft=None):
    if ft is None:
        ft = FaceTable(T, rf)
    for fs in product(
        *[ft.lookup((apex, roles[i - 2], roles[i - 1])) for i in range(3)]
    ):
        if any(
            ft.edge_id(fs[i], apex, roles[i - 1])
            != ft.edge_id(fs[(i + 1) % 3], apex, roles[i - 1])
            for i in range(3)
        ):
            continue
        S = R.Triangulation3(T)
        triangle_cap(S, rf, apex, roles, fs)
        if (
            S.countVertices() == T.countVertices()
            and S.isValid()
            and S.tetrahedron(rf[apex][0]).vertex(rf[apex][1]).linkEulerChar() == 2
        ):
            yield S


def epoch(
    T,
    rf,
    ss,
    v,
    x,
    i,
    target,
    receipts,
    *,
    target_first=False,
    require_common_far=True,
    polygonal_repair=None,
    renewable=None,
):
    q, w = 0, 2
    m = (len(ss) - 3) // 12
    poles = (0, 2) if i == 0 else (2, 0)
    front, back = poles
    p = ss[9 * i : 9 * i + 9]
    tar = ss[9 * m + 3 * target : 9 * m + 3 * target + 3]
    if renewable is not None:
        tar = renewable[target]
    base = 20000 + 30 * i
    u = base + 2
    for block, h in zip((p[3:6], tar), (base, base + 1)):
        a, y, b = block
        if renewable is None:
            carve(T, rf, v, front, back, a, b, y, h)
        else:
            # The fresh middle uniquely specifies the two selected rim edges.
            cells = [
                j
                for j, row in tetra_roles(T, rf).items()
                if v in row
                and y in row
                and (a in row or b in row)
                and (q in row or w in row)
            ]
            assert len(cells) == 4
            change_hub(T, rf, v, h, cells, (q, a, w, b))
    rake(T, rf, front, v, [base, base + 1], u)
    pairs = [ends for _, ends in assemble_banks(T, rf, (front, u), [v])]
    rf, mp = rereg(T, rf, back, u, [v], pairs, v, {v: [base + 3, base + 4]})
    vs = mp[v]
    pair_receipts = []
    for g in vs:
        while True:
            ft = FaceTable(T, rf)
            eds = incident_edges(T, ft, u, g)
            if not eds:
                break
            edge = T.edge(next(iter(eds)))
            sides = {
                ft.names[eb.simplex().vertex(eb.vertices()[2]).index()]
                for eb in edge.embeddings()
            }
            a, b = sides - {q, w}
            assert edge.degree() == 4
            T, rf = flip(T, rf, edge.index(), a, b)
            assert (
                len(set((a, b)) & set(p[3:6:2]))
                == len(set((a, b)) & set(tar[::2]))
                == 1
            )
            pair_receipts.append((a, b))
    assert len(pair_receipts) == 2
    receipts.extend(pair_receipts)
    for j, (a, b) in enumerate((p[1:3], p[6:8])):
        ft = FaceTable(T, rf)
        (e,) = incident_edges(T, ft, a, b)
        (g,) = set(rings(T, rf, a, b)[0]) & set(vs)
        T, rf = flip(T, rf, e, x, g)
        if j == 0:
            ft = FaceTable(T, rf)
            (aa,) = ft.lookup((q, g, a))
            (bb,) = ft.lookup((q, g, b))
            assert ft.edge_id(aa, q, g) == ft.edge_id(bb, q, g)
            assert T.move02(*ft.site(aa, q, g), *ft.site(bb, q, g))
    prs = ((p[1], p[7]), (p[2], p[6]))
    v = base + 5
    xx = [base + 6, base + 7]
    # Regroup q and W simultaneously so per-bank intermediate copies do not influence role map.
    lab = tetra_roles(T, rf)
    all_banks = [assemble_banks(T, rf, (pole, x), vs) for pole in (q, w)]

    def nub(z):
        a, b, rr = z
        return a, b, tuple(v if y in vs else y for y in rr)

    for panels in all_banks:
        box = {}
        for banks, ends in panels:
            if not set(ends) <= set(p[1:3]) | set(p[6:8]):
                continue
            for end, side in zip(ends, banks):
                box[end] = side
            T.tetrahedron(banks[0][0]).unjoin(banks[0][1])
        for a, b in prs:
            glue(T, nub(box[a]), nub(box[b]))
    newrf = {}
    corr = {}
    for a, row in lab.items():
        for b, z in enumerate(row):
            if z in vs:
                z = v
            if z == x:
                idx = T.tetrahedron(a).vertex(b).index()
                if idx not in corr:
                    corr[idx] = xx[len(corr)]
                z = corr[idx]
            newrf[z] = a, b
    rf = newrf
    assert T.countVertices() == len(rf)
    assert T.isValid()
    # Flip bookmarks that are clean before filling. This does not touch either W lookup.
    for xxv in xx:
        ft = FaceTable(T, rf)
        eds = incident_edges(T, ft, v, xxv)
        if len(eds) != 1:
            continue
        (ee,) = eds
        e = T.edge(ee)
        if e.degree() != 4:
            continue
        slots = set(rings(T, rf, v, xxv)[0])
        a, b = slots - {q, w}
        if not T.isClosed():
            continue
        T, rf = flip(T, rf, ee, a, b)
    if not T.isClosed() and polygonal_repair is not None:
        T, rf = polygonal_repair(T, rf, ss, i, v)
    elif not T.isClosed():
        ft = FaceTable(T, rf)
        assert {
            (ft.names[a.index()], a.linkEulerChar())
            for a in T.vertices()
            if a.isIdeal()
        } == {(q, 0), (v, 0)}
        (far,) = (
            set(rings(T, rf, *ss[9 * (i + 1) + 1 : 9 * (i + 1) + 3])[0]) - {q, w, v}
            if i + 1 < m
            else [xx[0]]
        )
        good = None
        # target regularizer at a material corner of an old or new source, arranged by proximity.
        for xcap in [far, *[j for j in xx if j != far]]:
            for a in [p[j] for j in (1, 7, 0, 8, 2, 6, 3, 5)]:
                for S in trycaps(T, rf, v, (q, a, xcap)):
                    tabS = FaceTable(S, rf)
                    # Use spent positions so no future square needs a split vertex germ.
                    current_ends = (tar[0], tar[2]) if target_first else ()
                    for b in dict.fromkeys(
                        [
                            *current_ends,
                            ss[0],
                            p[0],
                            p[8],
                            p[1],
                            p[2],
                            p[6],
                            p[7],
                            *ss[: 9 * (i + 1)],
                            *tar,
                        ]
                    ):
                        for K in trycaps(S, rf, q, (v, b, xcap), tabS):
                            if K.isClosed() and K.homology().isTrivial():
                                P = R.Triangulation3(K)
                                P.simplify()
                                if P.isSphere():
                                    good = K, a, b, xcap
                                    break
                        if good:
                            break
                    if good:
                        break
                if good:
                    break
            if good:
                break
        if not good:
            raise ValueError("no two caps")
        T, a, b, xcap = good
        print(
            f"Crossed write {i}: triangular fills at stations {a}, {b}, using far pole {xcap}",
            flush=True,
        )
    # neither q nor w has appeared as a virgin station or true receipt endpoint.
    if i + 1 < m:
        (x,) = set(rings(T, rf, *ss[9 * (i + 1) + 1 : 9 * (i + 1) + 3])[0]) - {q, w, v}
    if renewable is not None:
        from verify_single_active_guard_harvests import subdivide_edge

        landmark = tar[0]
        (marked,) = [pair for pair in pair_receipts if landmark in pair]
        (source_end,) = set(marked) - {landmark}
        (ring,) = rings(T, rf, landmark, source_end)
        assert len(ring) == len(set(ring)) == 4
        fresh = 8500000 + 2 * i
        T, rf = subdivide_edge(T, rf, landmark, source_end, fresh + 1)
        T, rf = subdivide_edge(T, rf, landmark, fresh + 1, fresh)
        renewable[target] = (landmark, fresh, fresh + 1)
        receipts.remove(marked)
        receipts.extend(
            ((landmark, fresh), (fresh, fresh + 1), (fresh + 1, source_end))
        )
        for pole in (q, w):
            circles = rings(T, rf, pole, v)
            for left, middle, right in renewable.values():
                assert any(
                    middle == value
                    and {ring[j - 1], ring[(j + 1) % len(ring)]} == {left, right}
                    for ring in circles
                    for j, value in enumerate(ring)
                )
    ft = FaceTable(T, rf)
    tr = {}
    mids = [ss[9 * j + 4] for j in range(i + 1, m)] + [
        ss[9 * m + 3 * j + 1]
        for j in (range(m) if renewable is None else ())
        if all(ss[9 * m + 3 * j] not in pair for pair in receipts)
    ]
    for y in mids:
        fg = ft.lookup((q, v, y))
        fx = ft.lookup((q, x, y))
        if i + 1 < m:
            assert len(fg) == len(fx) == 1
        elif not fg or not fx:
            continue
        coords = (
            tuple(sorted(ft.edge_id(f, q, v) for f in fg)),
            tuple(sorted(ft.edge_id(f, q, x) for f in fx)),
        )
        tr.setdefault(coords, []).append(y)
    if i + 1 < m:
        if require_common_far:
            assert len({physical for _, physical in tr}) == 1
        assert all(len(physical) == 1 for _, physical in tr)
    labels = tetra_roles(T, rf)
    crossing_ends = {
        frozenset(opposite_corners(T, labels, face)[1])
        for names, faces in ft.faces.items()
        if w in names
        for face in faces
    }
    for k in range(i + 1):
        packet = ss[9 * k : 9 * k + 9]
        for left in (0, 1, 2, 3, 4, 5, 7):
            assert incident_edges(T, ft, packet[left], packet[left + 1])
        bypass = (packet[1], packet[7])
        assert incident_edges(T, ft, *bypass) or frozenset(bypass) in crossing_ends
    assert all(incident_edges(T, ft, a, b) for a, b in receipts)
    assert all(
        incident_edges(T, ft, a, b)
        for a, b in zip(ss[9 * m : 12 * m], ss[9 * m + 1 : 12 * m])
    )
    for j in range(m - 1):
        assert incident_edges(T, ft, ss[9 * j + 8], ss[9 * j + 9])
    return T, rf, v, x


def run(order, *, target_first=False, require_common_far=True, polygonal_repair=None):
    assert sorted(order) == list(range(len(order)))
    receipts = []
    m = len(order)
    T, rf, ss = seed(12 * m + 3)
    v, x = 1, 3
    for i, targ in enumerate(order):
        T, rf, v, x = epoch(
            T,
            rf,
            ss,
            v,
            x,
            i,
            targ,
            receipts,
            target_first=target_first,
            require_common_far=require_common_far,
            polygonal_repair=polygonal_repair,
        )
    assert T.isSphere()
    print(f"{m} permanent registered pairs in {T.size()} tetrahedra")
    return T, rf, ss


if __name__ == "__main__":
    import sys

    run(list(map(int, sys.argv[1:])) if len(sys.argv) > 1 else [5, 3, 6, 7, 2, 1, 4, 0])
