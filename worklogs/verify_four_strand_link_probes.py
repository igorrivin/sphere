"""Check anonymous directed sheet recovery and the independent three-strand colouring calculation."""

from collections import defaultdict
from itertools import combinations, islice
from math import gcd
from random import Random

from verify_calibrated_dihedral_sphere_covers import check
from verify_induced_matching_clock import compose, involution, lifted_matchings


def read_anonymous(rows, rng):
    degree = len(rows[0])
    colours = len(rows)
    names = list(range((colours+1)*degree))
    rng.shuffle(names)
    neighbours = defaultdict(dict)
    for colour, row in enumerate(rows):
        for start, finish in enumerate(row):
            data = names[(colour+1)*degree+start]
            for sheet, weight in ((start, 3*colour+1), (finish, 3*colour+2)):
                vertex = names[sheet]
                neighbours[data][vertex] = neighbours[data].get(vertex, 0)+weight
                neighbours[vertex][data] = neighbours[data][vertex]
    sheets = sorted(u for u in neighbours if len(neighbours[u]) >= 3)
    rank = {u: i for i, u in enumerate(sheets)}
    reconstructed = [[None]*len(sheets) for _ in rows]
    for u, contacts in neighbours.items():
        if u in rank:
            continue
        if len(contacts) == 1:
            (start, weight), = contacts.items()
            finish = start
            colour, remainder = divmod(weight-3, 6)
            check(remainder == 0, "invalid fixed-point weight")
        else:
            (start, p), (finish, q) = sorted(contacts.items(), key=lambda pair: pair[1])
            colour, remainder = divmod(p-1, 3)
            check(remainder == 0 and q == p+1, "invalid directed weights")
        check(reconstructed[colour][rank[start]] is None, "second image of one source")
        reconstructed[colour][rank[start]] = rank[finish]
    check(len(sheets) == degree, "lost a sheet")
    for colour, row in enumerate(rows):
        check(sorted(reconstructed[colour]) == list(range(degree)), "row is not a permutation")
        for start, finish in enumerate(row):
            check(reconstructed[colour][rank[names[start]]] == rank[names[finish]],
                  "decoded action disagrees under the sheet renumbering")


def check_clock(rng):
    count = 0
    for n, blocks, offsets in ((5, 1, {0, 1}), (7, 1, {0, 1, 3}), (11, 1, {0, 1, 3}),
                               (7, 2, {0, 1, 3})):
        sites = n*blocks
        size = 3*sites
        z = involution(size, ((2*u, 2*sites+u) for u in range(sites)))
        partial = involution(size, ((2*n*b+2*x, 2*n*b+2*((-x) % n)+1)
                                    for b in range(blocks) for x in range(n) if (-2*x) % n in offsets))
        shift = tuple((u+1) % (2*sites) for u in range(2*sites))+tuple(range(2*sites, size))
        merged = compose(partial, shift)
        matchings = lifted_matchings(n, blocks, offsets)
        for perm in islice(matchings, 120):
            x = involution(size, ((2*i, 2*j+1) for i, j in enumerate(perm)))
            read_anonymous((z, x, partial, merged), rng)
            count += 1
    return count


def check_sublink(max_power):
    # Three integral arc colours, one relation (outgoing = 2*over - incoming)
    # at a crossing. Closing the braid identifies output with input.
    rows = [[int(i == j) for j in range(3)] for i in range(3)]
    trace_before, trace = 2, -14
    for n in range(1, max_power+1):
        for position in (0, 1):
            for _ in range(4):
                left, right = rows[position:position+2]
                rows[position:position+2] = [[2*x-y for x, y in zip(left, right)], left]
        rel = [[entry-int(i == j) for j, entry in enumerate(row)] for i, row in enumerate(rows)]
        divisor = 0
        for a, b in combinations(range(3), 2):
            for c, d in combinations(range(3), 2):
                divisor = gcd(divisor, rel[a][c]*rel[b][d]-rel[a][d]*rel[b][c])
        check(divisor == abs(2-trace), f"three-strand determinant failed at power {n}")
        trace_before, trace = trace, -14*trace-trace_before


if __name__ == "__main__":
    rng = Random(5127)
    for b in (3, 4, 7):
        for degree in range(1, 21):
            rows = [rng.sample(range(degree), degree) for _ in range(b)]
            read_anonymous(rows, rng)
    clock_count = check_clock(rng)
    check_sublink(32)
    print(f"Decoded 60 arbitrary actions and {clock_count} four-strand clock actions; "
          "checked integral sublink determinants through power 32.")
