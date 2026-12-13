"""Finite checks of the two modular-subgroup decoders and trefoil basing."""

from itertools import permutations, product


def require(test, description):
    if not test:
        raise ValueError(description)


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)


def projective(matrix):
    return matrix if next(x for x in matrix if x) > 0 else tuple(-x for x in matrix)


def test_bridge_basis():
    a = (1, 1, 0, 1)
    b = (1, 0, -1, 1)
    v = multiply(a, b)
    s = multiply(v, a)
    require(s == multiply(b, multiply(a, b)), "trefoil braid relation")
    require(projective(multiply(s, s)) == (1, 0, 0, 1), "order-two factor")
    require(projective(multiply(multiply(v, v), v)) == (1, 0, 0, 1), "order-three factor")
    require(projective(multiply(multiply(v, v), s)) == a, "first bridge")
    require(projective(multiply(s, multiply(v, v))) == b, "second bridge")


def dihedral_views(pairs):
    # Compress maximal binary runs. Changing the first run, reading orientation,
    # and interchanging the free-product signs generate the full quotient.
    runs = [(letter, size) for pair in pairs for letter, size in enumerate(pair)]
    for order in (runs, list(reversed(runs))):
        for invert in (0, 1):
            marked = [(letter ^ invert, size) for letter, size in order]
            for start in range(len(marked)):
                yield marked[start:] + marked[:start]


def period_is_primitive(runs):
    return all(runs != runs[n:] + runs[:n] for n in range(1, len(runs)))


def header_inverse(view):
    letters = {letter for letter, size in view if size > 1}
    require(len(letters) == 1, "an ambiguous payload letter")
    digits = [size for letter, size in view if letter in letters]
    start = digits.index(1)
    step = 1 if digits[(start + 1) % len(digits)] == 2 else -1
    return tuple(digits[(start + i*step) % len(digits)] for i in range(len(digits)))


def zero_linking_readings(view, multiplier):
    require(all(size % multiplier == 0 for _, size in view), "missing winding factor")
    long_runs = [(letter, size // multiplier) for letter, size in view if size > multiplier]
    switches = [i for i, (letter, _) in enumerate(long_runs) if long_runs[i-1][0] != letter]
    require(len(switches) == 2, "long runs fail to separate the two halves")
    readings = set()
    for start in switches:
        ordered = long_runs[start:] + long_runs[:start]
        word = tuple(size for letter, size in ordered if letter == ordered[0][0])
        readings.update((word, word[::-1]))
    return readings


def test_blocks(width, blocks):
    labels = tuple(range(3, width + 3))
    reference = labels * blocks
    checked = 0
    for ordering in product(permutations(labels), repeat=blocks):
        payload = sum(ordering, ())
        digits = (1, 2) + payload
        header = [(1, a) for a in digits]
        for view in dihedral_views(header):
            require(header_inverse(view) == digits, "header lost a permutation")
        for extra_pair in ([], [(1, 1)]):
            # A common factor checks recognition after simultaneous winding.
            scale = 60
            pairs = [(1, a) for a in payload] + [(b, 1) for b in reference] + extra_pair
            require(sum(p - q for p, q in pairs) == 0, "nonzero trefoil linking")
            scaled = [(scale*p, scale*q) for p, q in pairs]
            views = dihedral_views(scaled)
            require(period_is_primitive(next(views)), "nonprimitive cyclic reading")
            for view in views:
                readings = zero_linking_readings(view, scale)
                require(payload in readings and len(readings) <= 4, "zero-linking inverse")
        checked += 1
    return checked


if __name__ == "__main__":
    test_bridge_basis()
    total = sum(test_blocks(k, h) for k, h in [(2, 4), (3, 3), (4, 2), (5, 1)])
    print(f"Checked the trefoil matrices and both subgroup decoders on {total} ordered block tuples.")
