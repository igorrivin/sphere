"""Check three-pool face rotations, native first-meridian cuts and packet clocks."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import permutations

try:
    import regina as R
    R.Triangulation2
except AttributeError:
    from regina import engine as R


def perm(cycles):
    return {a: b for row in cycles for a, b in zip(row, row[1:] + row[:1])}


def inv(p):
    return {v: u for u, v in p.items()}


def mul(p, q):
    return {u: p[v] for u, v in q.items()}


def orbits(p):
    remaining = set(p)
    result = []
    while remaining:
        u = min(remaining)
        row = []
        while u in remaining:
            remaining.remove(u)
            row.append(u)
            u = p[u]
        result.append(row)
    return result


def source(packets, y_clock, x_clock=None):
    ids = sorted(y_clock)
    assert ids == sorted(i for packet in packets for i in packet)
    sites = [(bank, i) for bank in 'xzy' for i in ids]
    x_packets = [[('x', i) for i in row] for row in packets]
    z_packets = [[('z', i) for i in row] for row in packets]
    x_faces = x_packets if x_clock is None else [
        [site for c in x_clock for site in x_packets[c]]]
    t = perm(x_faces + z_packets + [[('y', i) for i in y_clock]])
    a = {v: v for v in sites}
    a.update(perm(x_packets))
    r = perm([[('x', i), ('z', i), ('y', i)] for i in ids])
    p = mul(inv(a), r)
    u = mul(a, inv(t))
    w = mul(inv(r), u)
    assert w == inv(mul(t, p))
    return t, a, p, w


def cut_surface(t, p, omitted):
    # The native normal-corner mesh here covers the version with separate X faces.
    # Coordinate 0=B, 1=W, 2=F on both signs, and neighbouring charts reverse orientation.
    identity = {i: i for i in t}
    maps = (inv(t), identity, p)  # WF, BF, BW respectively
    pre = tuple(inv(m) for m in maps)
    paired = defaultdict(list)
    surface = R.Triangulation2()
    for positive in (True, False):
        for site in t:
            # Both signed triangles at an X site contain the small white turn.
            # Each Z/Y site instead contains the small black turn.
            crossed_corner = 1 if site[0] == 'x' else 0
            other1, other2 = [j for j in range(3) if j != crossed_corner]
            end = {f: (f, site if positive else pre[f][site]) for f in range(3)}
            facing = {f: ('mid', end[f]) for f in (other1, other2)}
            lo, hi = facing[other1], facing[other2]
            # Records distinguish true parallel edges of the signed surface.
            subs = [(crossed_corner, lo, hi),
                    (lo, other2, other1), (lo, other1, hi)]
            outer = {}
            for f, edge in end.items():
                a1, a2 = [v for v in range(3) if v != f]
                vertices = [a1, facing[f], a2] if f in facing else [a1, a2]
                for aa, bb in zip(vertices, vertices[1:]):
                    outer[frozenset((aa, bb))] = ('edge', edge)
            owner = site[1] if positive else pre[2][site][1]
            for labels in subs:
                tri = surface.newTriangle()
                for f in range(3):
                    pair = frozenset(v for j, v in enumerate(labels) if j != f)
                    if pair == frozenset((lo, hi)) and owner not in omitted:
                        continue
                    key = outer.get(pair, ('cell', positive, site))
                    paired[key, pair].append((tri.index(), f, labels))
    for sides in paired.values():
        (i, f, aa), (j, h, bb) = sides
        bij = [h if q == f else bb.index(aa[q]) for q in range(3)]
        surface.triangle(i).join(f, surface.triangle(j), R.Perm3(*bij))
    assert surface.isValid() and surface.isConnected() and surface.isOrientable()
    return surface


def check(packets, y_clock, x_clock=None, *, native=True):
    t, a, p, w = source(packets, y_clock, x_clock)
    n, k = len(y_clock), len(packets)
    assert len(orbits(p)) == k
    assert len(orbits(t)) == (2*k+1 if x_clock is None else k+2)
    assert all(a['z', i] == ('z', i) and a['y', i] == ('y', i) for i in y_clock)
    for row in packets:
        # Oriented B and F rotations at the Z spokes, as seen on the plus side.
        # At B three applications of P^{-1} take one Z spoke to the next.
        b = inv(p)
        for u, v in zip(row, row[1:] + row[:1]):
            assert b[b[b['z',u]]] == ('z', v)
            assert t['z',u] == ('z', v)
    sigma = perm(packets)
    tau = perm([y_clock])
    prod = mul(tau, sigma)
    if x_clock is not None:
        roots = [packets[c][0] for c in x_clock]
        rho = {i: i for row in packets for i in row}
        rho.update(perm([roots]))
        prod = mul(prod, rho)
    c = len(orbits(prod))
    assert c == len(orbits(w))
    genus2 = 3*n+2 - len(orbits(p)) - len(orbits(t)) - c
    residual2 = genus2 - 2*(n-k)
    assert residual2 == (n + 1 - k - c if x_clock is None else n-c)
    assert residual2 >= 0 and residual2 % 2 == 0
    if native and x_clock is None:
        cut = cut_surface(t, p, {row[0] for row in packets})
        assert cut.countBoundaryComponents() == 2*(n-k)
        assert 2-cut.eulerChar()-cut.countBoundaryComponents() == residual2
    return residual2//2


def reverse_packets(packets, order):
    return [i for c in order for i in packets[c][:1] + packets[c][:0:-1]]


def main():
    arg = ArgumentParser(description=__doc__)
    arg.add_argument('--native-through', type=int, default=5)
    opts = arg.parse_args()
    for n in range(2, opts.native_through + 1):
        for k in {1, min(2, n-1)}:
            packets = [list(range(i, n, k)) for i in range(k)]
            counts = defaultdict(int)
            for tail in permutations(range(1,n)):
                counts[check(packets, [0,*tail])] += 1
            print('sites', n, 'classes', k, 'orders by residual genus', dict(sorted(counts.items())))
    for k in range(2, 7):
        packets = [[3*c+j for j in range(3)] for c in range(k)]
        rho = list(range(k))
        counts = defaultdict(int)
        for tail in permutations(range(1,k)):
            eta = [0,*tail]
            y_clock = reverse_packets(packets, eta)
            assert check(packets, y_clock, native=False) == 0
            genus = check(packets, y_clock, rho, native=False)
            assert 2*genus == k-len(orbits(mul(perm([eta]),perm([rho]))))
            counts[genus] += 1
        print('clocked classes', k, 'orders by residual genus', dict(sorted(counts.items())))


if __name__ == '__main__':
    main()
