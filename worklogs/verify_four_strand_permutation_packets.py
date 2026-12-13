"""Check the packet residues, induced graph lifts and two cyclic changes of row."""

from itertools import product
from math import isqrt
from random import Random


def require(condition, description):
    if not condition:
        raise ValueError(description)


def digit_colours(k):
    bits = (k-1).bit_length()
    exponent = isqrt(bits)
    if exponent*exponent < bits:
        exponent += 1
    low_base = 1 << exponent
    digit_count = (bits+exponent)//(exponent+1)
    colours = []
    for r in range(k):
        high_halves = squared_norm = 0
        remaining = r
        for i in range(digit_count):
            remaining, digit = divmod(remaining, 2*low_base)
            high, low = divmod(digit, low_base)
            high_halves += high << i
            squared_norm += low**2
        require(remaining == 0, "incorrect digit width")
        colours.append((high_halves, squared_norm))
    return colours


def ternary_tag(index):
    result = 0
    place = 1
    while index:
        index, digit = divmod(index, 2)
        result += digit * place
        place *= 3
    return result+1


def transversal(k):
    colours = digit_colours(k)
    tags = {colour: ternary_tag(i) for i, colour in enumerate(sorted(set(colours)))}
    return [3*k*tags[colour]+r for r, colour in enumerate(colours)]


def representatives(k):
    u = transversal(k)
    a = [6*u[(i*pow(6,-1,k)) % k] for i in range(k)]
    scale = (2*max(a)-6)//(6*k)+1
    h = 6*(k*scale+1)
    require(2*max(a)<h<=2*max(a)+6*k, "incorrect separating scale")
    b = [1+h*u[((j-1)*pow(h,-1,k)) % k] for j in range(k)]
    odd_factor = max(b)//k+1
    if odd_factor % 2 == 0:
        odd_factor += 1
    n = 3*k*odd_factor
    require(3*max(b)<n<=3*max(b)+6*k, "incorrect period rounding")
    return a, b, n


def check_transversal(k):
    colours = digit_colours(k)
    u = transversal(k)
    require(all(x % k == r for r,x in enumerate(u)), "incorrect transversal residues")
    doubled = {2*x for x in u}
    for i in range(k):
        for j in range(i):
            if (i+j) % 2 == 0:
                require(not (colours[i] == colours[j] == colours[(i+j)//2]),
                        "integer progression within a digit colour")
            require(u[i]+u[j] not in doubled, "integer progression in the transversal")
    interval = k//3
    if interval:
        largest = max(set(colours[:interval]), key=colours[:interval].count)
        cyclic = {r for r in range(interval) if colours[r] == largest}
        require(not any((2*x-y) % k in cyclic for x in cyclic for y in cyclic if x!=y),
                "interval class wrapped to a new progression")


def check_packets(k, p, rng):
    a, b, n = representatives(k)
    sites = n*p
    rows = sites//k
    require(n % 2 == 1 and n % (3*k) == 0, "invalid common target")
    offsets = {v-u for u,v in product(a,b)}
    require(len(offsets)==k*k, "repeated edge difference")
    require(all(d % 6 == 1 and 0 < d < n//3 for d in offsets), "unusable offset")
    inv2 = (n+1)//2
    # Extend the class-one prescribed set by a small progression-free class-zero set.
    augmented = offsets | {0, 3, 9}
    for u in augmented:
        for v in augmented:
            w = ((u+v)*inv2) % n
            require(u==v or w not in augmented, "modular progression")
    checks = 0
    sample = {0, 1, rows-2, rows-1, n//k-1, n//k}
    sample.update(rng.randrange(rows) for _ in range(30))
    for t0 in sample:
        t = t0 % rows
        perm = rng.sample(range(k), k)
        for i, j in enumerate(perm):
            x = (a[i]+k*t) % sites
            y = (b[j]+k*t) % sites
            input_row, input_col = divmod(x,k)
            packet_row = (input_row-(a[input_col]-input_col)//k) % rows
            delivered = (packet_row+(b[j]-j)//k) % rows
            require(input_col==i and packet_row==t and k*delivered+j==y, "row shift inverse")

            d = b[j]-a[i]
            u = (n-d)//2
            s = (x-u) % n
            base = (x-u-s) % sites
            require(base % n == 0 and 0 < u < n, "missing original strip")
            require(((-2*u) % n)==d, "wrong tested strip")
            require((base+n-u+s) % sites==y, "endpoint landed in a different block")
            require((x+y) % n==2*s % n, "incorrect clock phase")
            checks += 1
    return checks


if __name__ == "__main__":
    for k in (5, 7, 11, 13, 31, 67, 129, 257, 521):
        check_transversal(k)
    rng = Random(4617)
    total = sum(check_packets(k,p,rng) for k in (5,7,11,13) for p in (1,2,3,41))
    print(f"{total} lifted packet edges and both physical row registrations verified")
