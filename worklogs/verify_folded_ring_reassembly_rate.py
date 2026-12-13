"""Certify sphere growth by counting every native placement of folded ring templates."""

from argparse import ArgumentParser
from fractions import Fraction

from verify_cyclic_word_primitive_rate import UNARY
from verify_infinite_primitive_sphere_rate import check_rate, evaluate
from verify_nonplanar_octad_sphere_rate import FLAGS, PROFILE
from verify_prefix_pruning_sphere_rate import enriched_library
from verify_primitive_window_sphere_rate import (
    BINARY, COLLAR, ENDPOINT, TERNARY, calibrated_stock, reassemble,
)

# Rooted gap balls by tetrahedron count. The frame selects an entry and orders
# the two rim corners there. The single snapped tetrahedron has one frame orbit.
GAPS = {1: 1, 3: 2, 4: 2, 5: 36, 6: 154}
CUTOFF = 10
MAX_TEMPLATE = 20
MAX_CENTRES = 6


def gap_series():
    # D = K + 2 K D. An additional gap ball requires one misaligned seam.
    runs = [0] * MAX_TEMPLATE
    for n in range(1, MAX_TEMPLATE):
        runs[n] = GAPS.get(n, 0) + 2 * sum(
            count * runs[n-i] for i, count in GAPS.items() if i < n
        )
    return [0, *runs]  # One extra tetrahedron for the centre of this letter.


def weights():
    result = COLLAR.copy()
    for arity, stock in enumerate((UNARY, BINARY, TERNARY), 1):
        for size, mass in stock.items():
            result[size, arity] = mass
    letters = gap_series()
    power = [1] + [0] * MAX_TEMPLATE
    for centres in range(1, MAX_CENTRES + 1):
        power = [sum(power[n-i] * letters[i] for i in range(2, n+1))
                 for n in range(MAX_TEMPLATE + 1)]
        for n, count in enumerate(power):
            if count:
                key = n, centres
                result[key] = result.get(key, 0) + Fraction(count, 4 * centres)
    return result


def calibrated_assembly(primitive, templates, *, cutoff):
    # Pure cycles of single folded tetrahedra with all seams misaligned.
    primitive = {i: primitive.get(i, 0) + 12 * 2**(i-1) for i in range(1, cutoff+1)}
    return reassemble(primitive, templates, cutoff=cutoff)


def run(one_vertex, unrestricted):
    template_mass = weights()
    # enriched_library asks for the old primitive floors up to 15.
    floors, profiles, coarse = enriched_library(19)
    profiles[PROFILE] = profiles.get(PROFILE, 0) + FLAGS
    stock = calibrated_stock(template_mass, floors, assembly=calibrated_assembly,
                             cutoff=CUTOFF, nonnegative=True)

    def primitive_lower(t):
        t = min(t, ENDPOINT)
        return evaluate(stock, t) + 12*t/(1-2*t)

    check_rate(primitive_lower, profiles, coarse, one_vertex, unrestricted,
               join_weights=template_mass)


def check_gap_balls():
    from collections import Counter
    from regina import engine as regina
    from verify_binary_sphere_template_catalogue import has_four_connected_dual
    from verify_embedded_and_dunce_cyclic_series import population

    for n in range(2, max(GAPS) + 1):
        automorphisms = Counter()

        def visit(ball, order):
            if ball.countVertices() != 3:
                return
            ends = [f for f in ball.triangles() if f.isBoundary()]
            if len({ends[0].vertex(i).index() for i in range(3)}) != 2:
                return
            # Restore the extra dual edge without making any topological
            # assumption about the closed face identification chosen here.
            first, last = (f.embedding(0) for f in ends)
            capped = regina.Triangulation3(ball)
            i, j = first.vertices()[3], last.vertices()[3]
            match = regina.Perm4(i, j) if i != j else regina.Perm4()
            capped.tetrahedron(first.simplex().index()).join(
                i, capped.tetrahedron(last.simplex().index()), match)
            if has_four_connected_dual(capped):
                automorphisms[order] += 1

        population(n, True, visit)
        frames = sum(Fraction(4*count, order) for order, count in automorphisms.items())
        if frames != GAPS.get(n, 0):
            raise ArithmeticError(f"Unexpected framed ball count at size {n}: {frames}")
        print(f"{n} tetrahedra: {frames} rigid gap frames")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check-gaps", action="store_true")
    parser.add_argument("--one-vertex", type=Fraction, default=Fraction("11.65"))
    parser.add_argument("--unrestricted", type=Fraction, default=Fraction("11.87"))
    options = parser.parse_args()
    if options.check_gaps:
        check_gap_balls()
    run(options.one_vertex, options.unrestricted)
