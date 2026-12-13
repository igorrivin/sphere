"""Check the finite-register arithmetic and unordered tree-vertex readout."""

from itertools import combinations, permutations
from math import comb, factorial


def require(condition, description):
    if not condition:
        raise ValueError(description)


def check_register(prime, degree):
    base = 1 + degree * (prime - 1)
    multiplier = 2 * (degree // 2 + 1)
    blocks = [
        [base ** (j - 1)] + [0] * j + [prime * base ** (j - 1)]
        for j in range(1, degree + 1)
    ]
    weights = []
    for name in range(prime):
        direct = [1] + [pow(name, j, prime) for j in range(1, degree + 1)]
        observed = sum(block[-2] for block in blocks)
        expected = sum(base ** (j - 1) * direct[j] for j in range(1, degree + 1))
        require(observed == expected, "register output")
        weights.append(1 + multiplier * observed)
        for block in blocks:
            old = block.copy()
            for k in range(1, len(old) - 1):
                coeffs = [comb(k, u) for u in range(k + 1)]
                carry = sum(c * r for c, r in zip(coeffs, direct)) // prime
                require(0 <= carry <= 2**k, "carry outside template set")
                block[k] = sum(c * x for c, x in zip(coeffs, old)) - carry * old[-1]
    return weights, base, multiplier


def read_incident_names(value, prime, base, multiplier):
    packed, count = divmod(value, multiplier)
    powers = []
    elementary = [1]
    for k in range(1, count + 1):
        packed, digit = divmod(packed, base)
        powers.append(digit % prime)
        numerator = sum(
            (-1) ** (j - 1) * elementary[k - j] * powers[j - 1]
            for j in range(1, k + 1)
        )
        elementary.append((numerator * pow(k, -1, prime)) % prime)
    roots = []
    for name in range(prime):
        value_at_name = 1
        for k in range(1, count + 1):
            value_at_name = (name * value_at_name + (-1) ** k * elementary[k]) % prime
        if value_at_name == 0:
            roots.append(name)
    return tuple(roots)


def check_subsets():
    checked = 0
    for prime, degree in [(11, 2), (17, 3), (19, 4)]:
        weights, base, multiplier = check_register(prime, degree)
        for size in range(1, degree + 1):
            for names in combinations(range(prime), size):
                value = sum(weights[i] for i in names)
                require(read_incident_names(value, prime, base, multiplier) == names,
                        "Newton inverse lost an edge name")
                checked += 1
    return checked


def check_paths():
    weights, _, _ = check_register(11, 2)
    total = 0
    for length in range(2, 9):
        records = {}
        for path in permutations(range(length)):
            internal = [weights[i] + weights[j] for i, j in zip(path, path[1:])]
            reading = tuple(sorted([weights[path[0]], weights[path[-1]], *internal]))
            canonical = min(path, path[::-1])
            require(records.setdefault(reading, canonical) == canonical,
                    "two distinct unoriented paths have the same reading")
        require(len(records) == factorial(length) // 2, "wrong full path count")
        total += len(records)
    return total


if __name__ == "__main__":
    print(f"Verified {check_subsets()} incident subsets and {check_paths()} unordered path records.")
