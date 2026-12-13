"""Count private vertices inside a subdivided unary snapped ring in the all-sphere census."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product

from regina import engine as regina
from verify_aligned_three_cell_sphere_words import SEAMS
from verify_embedded_and_dunce_cyclic_series import population
from verify_folded_ring_template_counts import induced_table


def verify_rate_bound():
    one_vertex = Fraction("11.6945")
    target = Fraction("11.944")
    snapped = (2 + 12 / (1 - 2 / target) ** 2) / target
    midpoints = (6 + 36 * one_vertex / target) / target ** 2
    gap = one_vertex ** 2 + 4 + snapped + midpoints - target ** 2
    if gap <= Fraction(8, 1000):
        raise ArithmeticError("Insufficient margin in the combined lower bound")
    print(f"Unrestricted rate > {target}, squared-rate margin {float(gap):.8f}")


def split_balls(size):
    signatures = {}
    for middle in product((2, 3), repeat=size-2):
        old = (1, *middle, 1)
        for split in range(1, size):
            digits = (*old[:split], 1, *old[split:])
            ball = regina.Triangulation3()
            shell = ball.newTetrahedra(size+1)
            for chamber in shell[1:]:
                chamber.join(2, chamber, regina.Perm4(2, 3))
            for left, right, digit in zip(shell, [*shell[1:], shell[0]], digits, strict=True):
                left.join(0, right, SEAMS[digit])
            sig = ball.isoSig()
            if sig in signatures:
                continue
            interior = [vertex for vertex in ball.vertices() if not vertex.isBoundary()]
            if (not ball.isBall() or ball.countVertices() != 4 or len(interior) != 1
                    or interior[0].degree() != 2):
                raise ValueError("Expected a ball with one private degree-two vertex")
            signatures[sig] = len(ball.findAllIsomorphisms(ball))
    frames = sum(Fraction(12, order) for order in signatures.values())
    if frames != 3*(size-1)*2**(size-2):
        raise ValueError(f"Unexpected number of subdivided unary ring frames at {size}")
    return signatures


def run_around(sphere, vertex):
    if vertex.degree() != 2:
        return None
    support = {emb.simplex().index() for emb in vertex.embeddings()}
    if len(support) != 2:
        return None
    reached = set()
    frontier = list(support)
    while frontier:
        chamber = frontier.pop()
        if chamber in reached:
            continue
        reached.add(chamber)
        tet = sphere.tetrahedron(chamber)
        next_chambers = [tet.adjacentTetrahedron(f).index() for f in range(4)
                         if tet.adjacentTetrahedron(f) != tet]
        if len(next_chambers) == 2:
            frontier.extend(index for index in next_chambers if index not in reached)
        elif chamber in support:
            return None
    if len(reached) == sphere.size() or len(reached) < 3:
        return None
    return induced_table(sphere, reached)


def verify(through):
    stock = {k: split_balls(k) for k in range(2, max(6, through-1))}
    total, found = Counter(), Counter()
    for n in range(1, through+1):
        def visit(sphere, order):
            v = sphere.countVertices()
            mass = Fraction(1, order)
            total[n, v] += mass
            for vertex in sphere.vertices():
                ball = run_around(sphere, vertex)
                if ball is None:
                    continue
                k = ball.size()-1
                if k in stock and ball.countBoundaryTriangles() == 2 and ball.isoSig() in stock[k]:
                    found[n, v, k] += mass
        population(n, False, visit)
    for n, v in total:
        for k in stock:
            m = n-k-1
            predicted = 6*(k-1)*2**(k-2)*m*total[m,v-1] if m > 0 else 0
            if found[n, v, k] != predicted:
                raise ValueError(f"At {(n,v,k)} found {found[n,v,k]}, predicted {predicted}")
    print(f"Subdivided ring frames verified through {max(stock)}")
    print(f"Private ring-vertex mass verified by tetrahedra and vertices through {through}")
    print(f"At size {through}, positive inverse masses by (vertices, old ring size):",
          {(v,k): x for (n,v,k), x in sorted(found.items()) if n == through and x})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=5)
    through = parser.parse_args().through
    verify_rate_bound()
    verify(through)
