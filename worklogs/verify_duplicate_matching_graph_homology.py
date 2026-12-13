"""Compute mod-two homology by lifting a presentation of the fixed branched graph."""

from collections import Counter
from functools import reduce

from verify_calibrated_dihedral_sphere_covers import check
from verify_induced_matching_clock import inverse, lifted_matchings
from verify_parallel_lane_sphere_clocks import cable, conjugate, cycles, phase
from verify_unit_annular_dihedral_gates import compose


# A word stores its permutation and the mod-two cellular 1-chain of its lift
# from every sheet. Each bit indexes an oriented generator edge in the cover.
def multiply(a, b):
    p, first = a
    q, second = b
    return compose(p, q), tuple(path ^ first[target] for path, target in zip(second, q))


def invert(word):
    perm, chains = word
    rev = inverse(perm)
    return rev, tuple(chains[i] for i in rev)


def product(*words):
    return reduce(multiply, words)


def power(word, exponent):
    if exponent < 0:
        return power(invert(word), -exponent)
    size = len(word[0])
    answer = tuple(range(size)), (0,)*size
    for _ in range(exponent):
        answer = multiply(answer, word)
    return answer


def twist(words, start, width, exponent):
    sector = words[start:start+width]
    collar = power(product(*sector), exponent)
    words[start:start+width] = [product(collar, w, invert(collar)) for w in sector]


def seam_complement(words):
    y, z, x, a, packet = words[:5]
    return [product(y, z, x, invert(z)), z, a, packet]


def homology(h, b, offsets, matching, *, gate=True, half=0):
    _, perms = cable(h, b, offsets, matching)
    size = 3*h*b
    old = [(p, tuple(1 << (i*size+j) for j in range(size))) for i, p in enumerate(perms)]
    time = old[-1]
    post = old[:5]
    if gate:
        twist(post, 1, 3, 6)
        twist(post, 2, 2, -4)
    twist(post, 3, 2, 2)
    left, z, x = post[:3]
    right = product(z, x, invert(z))
    for _ in range(abs(half)):
        if half > 0:
            left, right = product(left, right, invert(left)), left
        else:
            left, right = right, product(invert(right), left, right)
    post[:3] = [left, z, product(invert(z), right, z)]

    basis = {}
    def kill_orbit_relations(word):
        perm, chains = word
        for orbit in cycles(perm):
            row = 0
            for point in orbit:
                row ^= chains[point]
            while row:
                pivot = row.bit_length()
                if pivot not in basis:
                    basis[pivot] = row
                    break
                row ^= basis[pivot]

    for before, after in zip(seam_complement(old), seam_complement(post)):
        relation = product(time, before, invert(time), invert(after))
        check(relation[0] == tuple(range(size)), "exterior HNN relation")
        kill_orbit_relations(relation)
    # Complete the five punctures, then the joining edge, then the axis.
    for meridian in old[:5]:
        kill_orbit_relations(meridian)
    kill_orbit_relations(product(time, old[0], invert(time), invert(post[0])))
    axis_slope = multiply(time, power(product(*old[:5]), -3))
    check(axis_slope[0] == tuple(range(size)), "short primitive filling")
    kill_orbit_relations(axis_slope)
    # The lifted bouquet has 6*size edges, size vertices and one component.
    return 5*size+1-len(basis)


if __name__ == "__main__":
    for h, offsets in ((5, {0, 1}), (7, {0, 1, 3}), (11, {0, 1, 3})):
        shift = tuple((j+1) % h for j in range(h))
        check(homology(h, 3, offsets, None) == 0, "unbranched duplicate control")
        histogram = Counter()
        for sigma in lifted_matchings(h, 1, offsets):
            kappa = compose(conjugate(shift, sigma), inverse(sigma))
            d = h-len(list(cycles(kappa)))
            a = len(phase(h, offsets, 0, sigma))
            bare = homology(h, 1, offsets, sigma, gate=False)
            check(bare == 2+d, "small ungated rank")
            for half in (0, 1):
                rank = homology(h, 1, offsets, sigma, half=half)
                check(rank >= d-a, "geometric rank bound")
                check(homology(h, 3, offsets, sigma, half=half) == rank, "parallel test")
                histogram[half, rank] += 1
        print(f"h={h} matches={sum(histogram.values())//2} "
              f"F2 ranks before/after a duplicate half twist={sorted(histogram.items())}")
