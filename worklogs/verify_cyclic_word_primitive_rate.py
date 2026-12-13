"""Certify growth using cyclic words whose one-vertex letters avoid the old joins."""

from argparse import ArgumentParser
from fractions import Fraction

from verify_infinite_primitive_sphere_rate import check_rate, down, evaluate
from verify_prefix_pruning_sphere_rate import enriched_library
from verify_primitive_window_sphere_rate import (
    BINARY, COLLAR, ENDPOINT, FIRST_UNKNOWN, TERNARY, calibrated_stock, reassemble,
)


# Exact inverse-automorphism weights of the enlarged three-vertex template stock.
UNARY = {4: Fraction(1, 2), 5: 2, 6: Fraction(51, 2), 7: 170,
         8: Fraction(2621, 2), 9: 9695, 10: 81221}
LAST_LINEAR_SIZE = 19


def restore_words(primitive, weights, *, cutoff):
    h = {}
    lists = [0] * (cutoff + 1)
    for n in range(1, cutoff + 1):
        # L=x^2 H+2xL+x^2 H L is a nonempty list of filled centres.
        lists[n] = (h.get(n - 2, 0) + 2 * lists[n - 1]
                    + sum(h[i] * lists[n - 2 - i] for i in range(1, n - 2)))
        h[n] = (primitive.get(n, 0) + 12 * 2**(n - 1)
                + 9 * lists[n] + 12 * lists[n - 1])
    return reassemble(h, weights, cutoff=cutoff)


def run(one_vertex, unrestricted, *, added_profiles=None):
    floors, profiles, coarse = enriched_library(LAST_LINEAR_SIZE)
    for profile, flags in (added_profiles or {}).items():
        profiles[profile] = profiles.get(profile, 0) + flags
    weights = COLLAR.copy()
    for arity, library in enumerate((UNARY, BINARY, TERNARY), start=1):
        weights.update({(k, arity): fraction for k, fraction in library.items()})
    assert LAST_LINEAR_SIZE < 2 * FIRST_UNKNOWN + 4
    primitive = calibrated_stock(weights, floors, assembly=restore_words, cutoff=LAST_LINEAR_SIZE,
                                 nonnegative=True)

    def h_lower(t):
        t = min(t, ENDPOINT)
        p = evaluate(primitive, t) + 12 * t / (1 - 2 * t)
        h = p
        for _ in range(45):
            # Truncating a lower estimate for the entry keeps a positive
            # denominator on every iterate, including after an escape.
            entry = min(Fraction(99, 100), t*t*h / (1 - 2*t))
            h = down(p + (9 + 12*t) * entry / (1 - entry))
        return h

    check_rate(h_lower, profiles, coarse, one_vertex, unrestricted, join_weights=weights)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--one-vertex", type=Fraction, default=Fraction("10.72"))
    parser.add_argument("--unrestricted", type=Fraction, default=Fraction("10.925"))
    args = parser.parse_args()
    run(args.one_vertex, args.unrestricted)
