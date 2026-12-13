"""Check even clock periods using one reflection representative for each tested difference."""

from itertools import islice

from verify_calibrated_dihedral_sphere_covers import check
from verify_induced_matching_clock import involution, twist
from verify_unit_annular_dihedral_gates import component_shapes, compose


def clock(n, blocks, small):
    sites = n*blocks
    degree = 3*sites
    leaves = involution(degree, ((2*x, 2*sites+x) for x in range(sites)))
    shift = tuple((u+1) % (2*sites) for u in range(2*sites)) + tuple(range(2*sites, degree))
    controlled = [(n*b+(-r) % n, n*b+r % n) for b in range(blocks) for r in small]
    tested = involution(degree, ((2*x, 2*y+1) for x, y in controlled))
    merged = compose(tested, shift)
    phases = [{((x+s) % sites, (y+s) % sites) for x, y in controlled} for s in range(n)]
    whole = set.union(*phases)
    check(len(whole) == len(small)*sites, "two phases share an edge")
    jumps = {(2*r-n) % sites for r in small}
    check(all((y-x) % sites in jumps for x, y in whole), "wrong lifted integer jump")
    for phase in phases:
        check(all(x == u or (x, v) not in whole for x, y in phase for u, v in phase),
              "cross edge inside phase")
    rows = [{y for u, y in whole if u == x} for x in range(sites)]
    check(all(len(row) == len(small) for row in rows), "irregular difference graph")
    return leaves, tested, merged, phases, rows


def perfect(rows, prefix=(), taken=frozenset()):
    if len(prefix) == len(rows):
        yield prefix
        return
    for v in sorted(rows[len(prefix)]-taken):
        yield from perfect(rows, prefix+(v,), taken | {v})


def run(n, blocks, small, limit):
    leaf, tested, merged, phases, rows = clock(n, blocks, small)
    count = 0
    for image in islice(perfect(rows), limit):
        edges = set(enumerate(image))
        matcher = involution(len(leaf), ((2*x, 2*y+1) for x, y in edges))
        initial = [leaf, matcher, tested, merged]
        output = initial.copy()
        visits = set()
        for phase in phases:
            covered = phase & edges
            check(not visits & covered, "handle activated twice")
            for local in (output[:3], output[1:3]):
                outside = len(local) == 3
                totals = 0
                for _, chi, degrees in component_shapes(local):
                    if chi == 0:
                        check(tuple(degrees) == ((1,2) if outside else (1,1)), "annulus degrees")
                        totals += 1
                    else:
                        check(chi == 1 and len(degrees) == 1, "unexpected gate component")
                check(totals == len(covered), "annulus count")
            visits |= covered
            before = output.copy()
            twist(output, 0, 3, 6)
            twist(output, 1, 2, -4)
            check(output == before, "gate changed an input row")
            twist(output, 2, 2, 2)
        check(output == initial and visits == edges, "incomplete lifted return")
        count += 1
    check(count > 0, "empty matching stock")
    print(f"n={n}, p={blocks}, {count} matching actions passed")


if __name__ == "__main__":
    for case in ((8, 1, {1,2}, 40), (12, 1, {1,2,4}, 45),
                 (14, 1, {1,2,4}, 40), (8, 2, {1,2}, 35)):
        run(*case)
