"""Check the two-window axis links and compute homology from the arc-to-axis presentation."""

from collections import Counter
from itertools import permutations

from verify_calibrated_dihedral_sphere_covers import check
from verify_duplicate_matching_graph_homology import invert, multiply, power, product, twist
from verify_induced_matching_clock import inverse, involution
from verify_parallel_lane_sphere_clocks import conjugate, cycles
from verify_unit_annular_dihedral_gates import compose


def window_action(p, q):
    h = len(p)
    n = 15*h
    identity = tuple(range(h))
    rows = [p]*3 + [identity]*3 + [q]*3 + [identity]*6
    matching = tuple((15*rows[x%15][x//15] + x%15 + 1) % n for x in range(n))
    z = involution(3*n, ((x, n+x) for x in range(n)))
    x = involution(3*n, ((j, 2*n+y) for j, y in enumerate(matching)))
    clock = (tuple(2*n+j for j in range(n)) + tuple(range(n, 2*n)) +
             tuple((j+1) % n for j in range(n)))
    time = tuple(k*n+(j+1) % n for k in range(3) for j in range(n))
    return matching, z, x, clock, time


def link_genera(a, b):
    # The local triple is a,b,(a*b)^-1. Work orbit by orbit.
    perms = a, b, compose(a, b)
    unseen = set(range(len(a)))
    genera = []
    while unseen:
        start = unseen.pop()
        orbit = {start}
        todo = [start]
        while todo:
            i = todo.pop()
            for j in (a[i], b[i]):
                if j in unseen:
                    unseen.remove(j)
                    orbit.add(j)
                    todo.append(j)
        counts = []
        for perm in perms:
            remaining = orbit.copy()
            count = 0
            while remaining:
                point = next(iter(remaining))
                while point in remaining:
                    remaining.remove(point)
                    point = perm[point]
                count += 1
            counts.append(count)
        twice = 2 + len(orbit) - sum(counts)
        check(twice >= 0 and twice % 2 == 0, "invalid vertex Euler characteristic")
        genera.append(twice//2)
    return genera


def filled_rank(data, reference, gated):
    matching, z, x, clock, time = data
    n = len(matching)
    size = 3*n
    a = involution(size, ((j, 2*n+(-j % n)) for j in reference))
    packet = compose(a, clock)
    old = [(perm, tuple(1 << (i*size+j) for j in range(size)))
           for i, perm in enumerate((z, x, a, packet, time))]
    post = old[:4]
    if gated:
        twist(post, 0, 3, 6)
        twist(post, 1, 2, -4)
    twist(post, 2, 2, 2)
    stable = old[4]
    basis = {}
    def attach(word):
        perm, chains = word
        for orbit in cycles(perm):
            row = 0
            for i in orbit:
                row ^= chains[i]
            while row:
                pivot = row.bit_length()
                if pivot not in basis:
                    basis[pivot] = row
                    break
                row ^= basis[pivot]

    for i in (0, 2, 3):
        relation = product(stable, old[i], invert(stable), invert(post[i]))
        check(relation[0] == tuple(range(size)), "punctured slit relation")
        attach(relation)
    for meridian in old[:4]:
        attach(meridian)
    attach(product(stable, old[1], invert(stable), invert(post[1])))
    attach(multiply(stable, power(product(*old[:4]), 2)))
    return 4*size+1-len(basis)


def full_cycles(h):
    for tail in permutations(range(1, h)):
        orbit = (0,)+tail
        p = [0]*h
        for j, x in enumerate(orbit):
            p[x] = orbit[(j+1) % h]
        yield tuple(p)


def check_links(data, h):
    matching, z, x, clock, time = data
    rim = compose(z, compose(x, clock))
    meridian = compose(time, compose(rim, rim))
    other = conjugate(inverse(rim), meridian)
    check(not any(link_genera(meridian, inverse(other))), "axis vertex genus")
    check(not any(link_genera(x, conjugate(time, x))), "matching vertex genus")
    for r in range(5):
        # theta^3 returns one R-lane to itself.
        start = [2*15*h + 15*j+r for j in range(h)]
        ret = [meridian[meridian[meridian[i]]] for i in start]
        coarse = tuple((i-2*15*h)//15 for i in ret)
        check(len(list(cycles(coarse))) == (1 if r in (0, 4) else h), "coarse slope return")
    return len(list(cycles(rim)))


if __name__ == "__main__":
    for h, expected in ((3, 1), (5, 8), (7, 180)):
        coarse_shift = tuple((j+1) % h for j in range(h))
        betti = Counter()
        rims = Counter()
        for p in full_cycles(h):
            q = compose(inverse(coarse_shift), inverse(p))
            if len(list(cycles(q))) != 1:
                continue
            data = window_action(p, q)
            rims[check_links(data, h)] += 1
            matching = data[0]
            active = [j for j, y in enumerate(matching) if y == -j % len(matching)]
            ungated = filled_rank(data, (), False)
            gated = filled_rank(data, active, True)
            check(ungated == h-1 and gated >= ungated-len(active), "small homology check")
            betti[gated] += 1
        check(sum(rims.values()) == expected, "factorization count")
        print(f"h={h} full/full factorizations={expected}, rim cycles={dict(sorted(rims.items()))}, "
              f"gated F2 Betti numbers={dict(sorted(betti.items()))}", flush=True)

    # This progression-free bank set gives a literal instance of the original
    # matching-and-inverse clock as well as the fixed graph.
    h = 13
    p = tuple((j+1) % h for j in range(h))
    q = tuple((j-2) % h for j in range(h))
    data = window_action(p, q)
    matching = data[0]
    n = len(matching)
    jumps = {(1+15*j) % n for j in (0, 1, h-2)}
    check(all((y-j) % n in jumps for j, y in enumerate(matching)), "allowed offsets")
    check(all((2*a-b) % n not in jumps for a in jumps for b in jumps if a != b),
          "progression-free support")
    full_reference = [j for j in range(n) if -2*j % n in jumps]
    check_links(data, h)
    print(f"h=13 full progression-free reference, gated F2 Betti number="
          f"{filled_rank(data, full_reference, True)}")
