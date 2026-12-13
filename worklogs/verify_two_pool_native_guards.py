"""Material two-pool PF/WF guards and the V_(i-1) V_i chronological edges."""

from dataclasses import dataclass
from argparse import ArgumentParser
from itertools import permutations
from verify_two_pool_coned_cut_handlebody import build, R


def face(t, ref):
    return t.tetrahedron(ref[0]).triangle(ref[1])


def edge(t, ref):
    return t.tetrahedron(ref[0]).edge(ref[1], ref[2])


def v_id(t, ref):
    return t.tetrahedron(ref[0]).vertex(ref[1]).index()


def endpoints(edge):
    return {edge.vertex(0).index(), edge.vertex(1).index()}


def unique(seq):
    values = list(seq)
    assert len(values) == 1, values
    return values[0]


@dataclass(frozen=True)
class Flank:
    tet: int         # corner order W, F, P, V_z
    label: int

    @property
    def pfw(self):
        return (self.tet, 3)

    @property
    def wf(self):
        return (self.tet, 0, 1)

    @property
    def pw(self):
        return (self.tet, 0, 2)

    @property
    def fp(self):
        return (self.tet, 1, 2)

    @property
    def vertex_v(self):
        return (self.tet, 3)


@dataclass(frozen=True)
class Pocket:
    station: int
    left: Flank
    right: Flank
    receipt: tuple

    @property
    def pw(self):
        return self.left.pw


def insert_hub_bigon(t, z, source, wfp):
    """Cone the two-faced WF bigon, retaining the uncut tetrahedron indices."""
    tet = t.tetrahedron(source[0])
    opp = source[1]
    nbr = tet.adjacentTetrahedron(opp)
    glu = tet.adjacentGluing(opp)
    perm = wfp + [opp]
    tet.unjoin(opp)
    left, right = t.newTetrahedra(2)
    left.join(3, tet, R.Perm4(*perm))
    right.join(3, nbr, R.Perm4(*[glu[j] for j in perm]))
    # Common PWV and PFV. Both WFV facets remain on the boundary.
    for side in (0, 1):
        left.join(side, right, R.Perm4())
    return (Flank(left.index(), z), Flank(right.index(), z))


def sectors(t, axis, hub_v):
    """Save an old WP corner strictly inside each gap, including the wrap gap."""
    positions = {}
    refs = []
    label_by_vertex = {v_id(t, flank.vertex_v): z for z, flank in hub_v.items()}
    for i, em in enumerate(axis.embeddings()):
        tet, order = em.simplex(), em.vertices()
        refs.append((tet.index(), order[0], order[1]))
        z = label_by_vertex.get(tet.vertex(order[2]).index())
        if z is not None:
            assert z not in positions
            positions[z] = i
    n = len(positions)
    assert set(positions) == set(range(n))
    cyclic = sorted(positions, key=positions.get)
    start = cyclic.index(0)
    cyclic = cyclic[start:] + cyclic[:start]
    if n == 2 or cyclic[1] == n-1:
        direction = -1
    else:
        direction = 1
    assert cyclic == [direction*i % n for i in range(n)]
    saved = {}
    angular_period = len(refs)
    for i in range(n):
        lo = positions[(i-1) % n]
        hi = positions[i]
        width = (direction*(hi-lo)) % angular_period
        assert width >= 3
        saved[i] = refs[(lo + direction * (width//2)) % angular_period]
    return saved


def prepare(t, signatures):
    """Append cells in place. Return pockets 1..g and the untouched wrap flanks.

    The input signatures are the dictionary from the native coned handlebody.
    The output references use persistent tetrahedron corners throughout.
    """
    g = len(signatures)-1
    assert g >= 1 and set(signatures) == set(range(g+1))
    base = t.tetrahedron(0)
    f_id, p_id = (base.vertex(j).index() for j in (2, 3))
    root_face = t.triangle(signatures[0][0])
    w_id = unique(v.index() for v in (root_face.vertex(j) for j in range(3))
                  if v.index() not in (f_id, p_id))
    wfp_ids = [w_id, f_id, p_id]
    hubs = {}
    sources = {}
    for z, (face_idx, wf_idx) in signatures.items():
        em = t.triangle(face_idx).embedding(0)
        tet = em.simplex()
        wfp = [unique(j for j in range(4) if j != em.face() and
                      tet.vertex(j).index() == name) for name in wfp_ids]
        assert tet.edge(*wfp[:2]).index() == wf_idx
        sources[z] = ((tet.index(), em.face()), wfp)
    count = t.size()
    for z in range(g+1):
        hubs[z] = insert_hub_bigon(t, z, *sources[z])
    assert t.isValid() and t.isOrientable()
    for first, second in hubs.values():
        assert edge(t, first.wf) != edge(t, second.wf)
        assert edge(t, first.wf).isBoundary() and edge(t, second.wf).isBoundary()
        assert face(t, (first.tet, 1)) == face(t, (second.tet, 1))
    saved = sectors(t, edge(t, hubs[0][0].pw), {i: pair[0] for i, pair in hubs.items()})
    receipts = {}
    for i in range(1, g+1):
        active = edge(t, saved[0])
        assert active == edge(t, saved[i])
        endpoints_v = {v_id(t, hubs[z][0].vertex_v) for z in (i-1, i)}
        slots = [j for j, em in enumerate(active.embeddings())
                 if em.simplex().vertex(em.vertices()[2]).index() in endpoints_v]
        assert len(slots) == 2
        tid = t.size()
        assert t.move02(active, *slots)
        assert t.isValid() and edge(t, saved[0]) != edge(t, saved[i])
        new = t.tetrahedron(tid)
        ab = [j for j in range(4) if new.vertex(j).index() in endpoints_v]
        assert len(ab) == 2 and new.edge(*ab).degree() == 2
        receipts[i] = (tid, *ab)
    assert t.size() == count + 4*g + 2
    pockets = {}
    for i in range(1,g+1):
        sides = [unique(f for f in hubs[z] if edge(t, f.pw) == edge(t, saved[i]))
                 for z in (i-1, i)]
        pockets[i] = Pocket(i, *sides, receipts[i])
    wrap = tuple(unique(f for f in hubs[z] if edge(t, f.pw) == edge(t, saved[0]))
                 for z in (g, 0))
    return pockets, wrap


def check(order):
    t, signatures, primitive = build(order, compression_data=True)
    g = len(order)
    # Every subsequent primitive compression uses these exact old face pairings.
    def pairings():
        result = []
        for record in primitive.values():
            for i, f in record[0]:
                tetrahedron = t.tetrahedron(i)
                p = tetrahedron.adjacentGluing(f)
                result.append((tetrahedron.adjacentTetrahedron(f).index(),
                               tuple(p[j] for j in range(4))))
        return result
    saved = pairings()
    pockets, wrap = prepare(t, signatures)
    assert saved == pairings()
    pairs = [wrap] + [(p.left, p.right) for p in pockets.values()]
    assert len({edge(t, a.pw).index() for a, b in pairs}) == g+1
    assert all(edge(t, a.pw) == edge(t, b.pw) for a, b in pairs)
    assert len({edge(t, f.fp).index() for pair in pairs for f in pair}) == 1
    assert len({edge(t, f.wf).index() for pair in pairs for f in pair}) == 2*(g+1)
    assert len({face(t, f.pfw).index() for pair in pairs for f in pair}) == 2*(g+1)
    for p in pockets.values():
        assert endpoints(edge(t, p.receipt)) == {v_id(t, f.vertex_v) for f in (p.left, p.right)}
        assert edge(t, p.left.wf).isBoundary() and edge(t, p.right.wf).isBoundary()
    assert t.isConnected() and t.isOrientable() and t.isValid()
    assert t.countBoundaryComponents() == 1 and t.boundaryComponent(0).eulerChar() == 2-2*g
    assert t.homology().rank() == g and t.homology().countInvariantFactors() == 0
    return t.size()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, help="test every permutation through this genus")
    args = parser.parse_args()
    if args.through is not None:
        for g in range(1, args.through + 1):
            tested = 0
            for order in permutations(range(1, g + 1)):
                assert check(order) == 24*g + 4
                tested += 1
            print(f"genus {g}, {tested} orders, {24*g+4} tetrahedra", flush=True)
    else:
        for order in [(1,), (2, 1), (1, 3, 2), (2, 4, 1, 3), (4, 1, 6, 2, 5, 3)]:
            size = check(order)
            print(f"order {order}, {size} tetrahedra, {len(order)} private guarded pockets and receipts")
