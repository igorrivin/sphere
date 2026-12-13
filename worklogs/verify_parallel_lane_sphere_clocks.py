"""Replay the coarse and resolved clocks and check the exceptional lane exactly."""

from collections import Counter

from verify_calibrated_dihedral_sphere_covers import check
from verify_induced_matching_clock import inverse, involution, lifted_matchings, replay
from verify_unit_annular_dihedral_gates import compose


def cycles(perm):
    unseen = set(range(len(perm)))
    while unseen:
        orbit = []
        j = min(unseen)
        while j in unseen:
            unseen.remove(j)
            orbit.append(j)
            j = perm[j]
        yield orbit


def conjugate(p, q):
    return compose(compose(p, q), inverse(p))


def cable(h, b, offsets, sigma):
    n = h * b
    z = involution(3*n, ((2*j, 2*n+j) for j in range(n)))
    pi = tuple(b*sigma[j//b] + j%b for j in range(n)) if sigma is not None else None
    x = involution(3*n, ((2*j, 2*v+1) for j, v in enumerate(pi or ())))
    fine_offsets = {b*j for j in offsets}
    a = involution(3*n, ((2*j, 2*(-j % n)+1) for j in range(n) if -2*j % n in fine_offsets))
    clock = tuple((i+1) % (2*n) for i in range(2*n)) + tuple(range(2*n, 3*n))
    packet = compose(a, clock)
    time = (tuple((i+2) % (2*n) for i in range(2*n)) +
            tuple(2*n+(j+1) % n for j in range(n)))
    return pi, (conjugate(z, x), z, x, a, packet, time)


def phase(h, offsets, s, matching):
    return {x for x in range(h) if matching[x] == (2*s-x) % h
            and (matching[x]-x) % h in offsets}


def verify(h, b, offsets):
    n = h*b
    fine_offsets = {b*j for j in offsets}
    shift = tuple((j+1) % h for j in range(h))
    counts = Counter()
    for sigma in lifted_matchings(h, 1, offsets):
        pi, (y, z, x, a, packet, time) = cable(h, b, offsets, sigma)
        kappa = compose(conjugate(shift, sigma), inverse(sigma))
        before = conjugate(time, x)
        changes = [j for j in range(3*n) if x[j] != before[j]]
        check(all(j < 2*n and (j//2) % b == 0 for j in changes), "outside exceptional lane")
        check(len(changes) == 2*sum(j != k for j, k in enumerate(kappa)), "defect support")
        expected = n-h + sum(1 for _ in cycles(kappa))
        product = compose(before, x)
        check(sum(1 for _ in cycles(product)) == n+2*expected, "alternating cycles")
        rim = compose(z, compose(a, packet))
        check(len(list(cycles(rim))) == 1 and compose(compose(rim, rim), rim) == time, "slope")
        for s in range(n):
            coarse = phase(h, offsets, s//b, sigma)
            check(phase(n, fine_offsets, s, pi) == {b*j+s%b for j in coarse}, "lane gate")
        replay(n, fine_offsets, pi, merged=True)
        counts[len(changes)] += 1
    return counts


if __name__ == "__main__":
    for h, b, offsets in ((5, 3, {0, 1}), (7, 3, {0, 1, 3}), (7, 5, {0, 1, 3})):
        checks = verify(h, b, offsets)
        print(f"h={h} lanes={b} covers={sum(checks.values())} mismatched sheet counts={dict(checks)}")
