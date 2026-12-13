"""Replay sparse clock mismatches, their dihedral links and three prescribed returns."""

from itertools import islice

from verify_even_period_matching_clock import perfect
from verify_induced_matching_clock import inverse, involution, twist
from verify_unit_annular_dihedral_gates import component_shapes, compose, product_permutation


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def orbit_lengths(p):
    seen = set()
    lengths = []
    for i in range(len(p)):
        if i in seen:
            continue
        j = i
        size = 0
        while j not in seen:
            seen.add(j)
            j = p[j]
            size += 1
        lengths.append(size)
    return sorted(lengths)


def candidates(m, jumps):
    rows = [{(x+j) % m for j in jumps} for x in range(m)]
    return (p for p in perfect(rows) if orbit_lengths(p) == [m])


def clock_components(n, pi, strip_groups):
    size = 3*n
    leaf = involution(size, ((2*x, 2*n+x) for x in range(n)))
    matching = involution(size, ((2*x, 2*y+1) for x, y in enumerate(pi)))
    step = tuple((u+1) % (2*n) for u in range(2*n)) + tuple(range(2*n, size))
    tests = [involution(size, ((2*x, 2*y+1) for x, y in group)) for group in strip_groups]
    remaining = compose(inverse(product_permutation(tests)), step)
    packet = [*tests, remaining]
    require(product_permutation(packet) == step, "central cycle product")
    require(sum(2*n-len(orbit_lengths(p[:2*n])) for p in packet) == 2*n-1, "initial clock disk")
    return [leaf, matching, *packet]


def verify_clock(n, pi, strips):
    initial = clock_components(n, pi, [strips])
    rows = initial.copy()
    desired = set(enumerate(pi))
    visited = set()
    for phase in range(n):
        edges = {((x+phase) % n, (y+phase) % n) for x, y in strips}
        actual = {(x, (rows[2][2*x]-1)//2) for x in range(n) if rows[2][2*x] != 2*x}
        require(actual == edges, "time or chart selected the wrong test")
        hits = desired & edges
        require(not (hits & visited), "band used twice")
        visited.update(hits)
        for chart, boundary in ((rows[:3], (1,2)), (rows[1:3], (1,1))):
            annuli = 0
            for _, chi, degrees in component_shapes(chart):
                if chi == 0:
                    require(tuple(degrees) == boundary, "noncalibrated annular return")
                    annuli += 1
                else:
                    require(chi == 1 and len(degrees) == 1, "unexpected gate surface")
            require(annuli == len(hits), "wrong annulus total")
        before = rows.copy()
        twist(rows, 0, 3, 6)
        twist(rows, 1, 2, -4)
        require(rows == before, "gate fails to lift")
        twist(rows, 2, len(rows)-2, 2)
    require(rows == initial and visited == desired, "period or Hopf activation failure")
    return initial


def verify_defect(rows, m, pieces):
    x = rows[1]
    n = len(x)//3
    time = tuple((u+2) % (2*n) for u in range(2*n)) + tuple(2*n+(i+1) % n for i in range(n))
    shifted = compose(compose(time, x), inverse(time))
    third = inverse(compose(x, shifted))
    require([k for k in orbit_lengths(third) if k>1] == [m]*(2*pieces), "third meridian")
    require(sum(a != b for a,b in zip(x,shifted)) == 2*m*pieces, "discrepancy support")
    # Removing the third branch value leaves a disk with two punctures. Its
    # active components are annuli; capping their two boundary circles gives spheres.
    active = [tuple(degrees) for orbit, chi, degrees in component_shapes([x, shifted])
              if len(orbit)>2 and chi == 0]
    require(active == [(m,m)]*pieces, "dihedral vertex links")


def two_pieces(p, b, jumps):
    m = len(p)
    n = 2*b*m
    sigma = tuple(2*p[u//2] if u%2 == 0 else u for u in range(2*m))
    pi = tuple(b*sigma[j//b]+j%b for j in range(n))
    strips = {(int(-b*r) % n, b*r % n) for r in {0, *jumps}}
    rows = verify_clock(n, pi, strips)
    verify_defect(rows, m, 2)


def three_pieces(p, b, jumps):
    m = len(p)
    n = b*m
    backwards = inverse(p)
    pi = []
    for j in range(n):
        u, i = divmod(j,b)
        if i == b-1:
            next_u = (u+3) % m
        elif i < (b-1)//2:
            next_u = p[u]
        else:
            next_u = backwards[u]
        pi.append(b*next_u + (i+1) % b)
    tau = tuple((j+1) % n for j in range(n))
    require(orbit_lengths(pi) == [n] and orbit_lengths(compose(pi,tau)) == [n], "bank cycles")

    offsets = {1+b*sign*d for d in jumps for sign in (-1,1)} | {1+2*b}
    half = pow(2,-1,n)
    strips = {((-d*half)%n, (d*half)%n) for d in offsets}
    rows = verify_clock(n, pi, strips)
    verify_defect(rows, m, 3)
    rim = product_permutation(rows)
    require(orbit_lengths(rim) == [n,2*n], "boundary sizes before stabilization")
    y = involution(3*n, [(0, 2*pi[0]+1)])
    require(orbit_lengths(compose(y,rim)) == [3*n], "single binding after joining")


def three_returns(p):
    m = len(p)
    return all(orbit_lengths(tuple((y+r)%m for y in p)) == [m] for r in (-2,0,2))


def check_role_library():
    # Collision profiles on a small nonabelian alphabet test the forward,
    # backward and stride-three products without assuming commutativity.
    from itertools import permutations, product
    from math import gcd
    m = 7
    h = 19
    alphabet = [tuple(row) + tuple(range(3,m)) for row in permutations(range(3))]
    groups = {}
    for indices in product(range(len(alphabet)), repeat=6):
        word = tuple(alphabet[k] for k in indices)
        classes = [product_permutation(word[k::3][::-1]) for k in range(3)]
        if len(set(classes)) != 1:
            continue
        profile = classes[0], product_permutation(word), product_permutation(word[::-1])
        groups.setdefault(profile, []).append(word)
    total = 0
    # Sample up to 4 genuinely different pairs in each profile cell.
    for words in groups.values():
        for q in words[1:5]:
            block = [*words[0], *(inverse(g) for g in reversed(q))]
            jumps = [tuple((x+2)%m for x in range(m))] * (h-1)
            jumps[2:h-5] = block
            jumps.append(tuple((x+3)%m for x in range(m)))
            p = tuple(h*jumps[i][u] + (i+1)%h for u in range(m) for i in range(h))
            for r in (-2,0,2):
                transport = tuple((v+r)%(h*m) for v in p)
                for u in range(m):
                    j = h*u
                    for _ in range(h):
                        j = transport[j]
                    require(j == h*((u+15+r)%m), "incorrect coarse return")
                require(orbit_lengths(transport) == [h*m//gcd(m,15+r)]*gcd(m,15+r), "cycle count")
            total += 1
    require(total > 0, "no unequal product collisions")
    print(f"Verified three translations on {total} unequal pairs of permutation words")


if __name__ == "__main__":
    check_role_library()
    for m, jumps in ((9,{1,4}), (15,{1,4})):
        inputs = list(islice(candidates(m,jumps), 8))
        require(inputs, "empty two-orbit test library")
        for p in inputs:
            two_pieces(p, 2, jumps)
        print(f"M={m}: verified {len(inputs)} full cycles with two exceptional orbits")
    m, jumps = 35, {1,8}
    inputs = [p for p in candidates(m,jumps) if three_returns(p) and
              len({(y-x)%m for x,y in enumerate(p)}) > 1]
    require(inputs, "empty three-orbit nontranslation library")
    for p in inputs[:3]:
        three_pieces(p, 5, jumps)
    print(f"H={m}: verified {len(inputs[:3])} nontranslations over the fixed four-strand word")
