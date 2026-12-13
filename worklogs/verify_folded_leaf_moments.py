"""Replay occurrence moments on actual one-vertex sphere tables, including overlapping candidate pairs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

from regina import engine as regina
from verify_embedded_and_dunce_cyclic_series import population
from verify_folded_ring_template_counts import induced_table, ring_ports


def run():
    weights = {2: Fraction(1, 4), 3: Fraction(1, 2)}
    balls = {k: set() for k in weights}
    gaps = {}
    counts = Counter()
    forward = Counter()
    backward = Counter()
    histograms = {k: Counter() for k in weights}
    for size in range(1, 6):
        def visit(sphere, order):
            if sphere.countVertices() != 1:
                if size in weights:
                    for ports in ring_ports(sphere, gaps):
                        if len(ports) == 1:
                            chamber, facet = ports[0]
                            opened = regina.Triangulation3(sphere)
                            opened.tetrahedron(chamber).unjoin(facet)
                            balls[size].add(opened.isoSig())
                return
            flags = Fraction(24*size, order)
            counts[size] += flags
            distinct_faces = sum(f.embedding(0).simplex() != f.embedding(1).simplex()
                                 for f in sphere.triangles())
            native_forward = sum(sphere.hasPachner(f) for f in sphere.triangles())
            if distinct_faces != native_forward or native_forward < size-1:
                raise AssertionError("Parameter bipyramid eligibility failed")
            forward[size] += Fraction(native_forward, order)
            backward[size] += Fraction(sum(sphere.hasPachner(e) for e in sphere.edges()), order)
            for k in weights:
                number = 0
                if k < size:
                    for support in combinations(range(size), k):
                        table = induced_table(sphere, support)
                        if table.countBoundaryTriangles() == 2 and table.isoSig() in balls[k]:
                            number += 1
                histograms[k][size, number] += flags
        population(size, False, visit)

    for size in range(1, max(counts)):
        if forward[size] != backward[size+1]:
            raise AssertionError(f"Inverse Pachner masses disagree at {size}: "
                                 f"{forward[size]} versus {backward[size+1]}")
    print("Pachner incidence masses at sizes 1 through 4:", [forward[n] for n in range(1, 5)])

    for k, omega in weights.items():
        if not balls[k] or (k == 2 and balls[k] != {"cHibbaf"}):
            raise AssertionError(f"Unexpected {k}-tetrahedron pattern stock: {balls[k]}")
        checks = 0
        for size in counts:
            for j in range(1, size//k+2):
                observed = sum(flags*comb(number, j) for (n, number), flags in histograms[k].items()
                               if n == size and number >= j)
                m = size-k*j
                predicted = 0 if m < 1 else (12*omega)**j * Fraction(2*size, 2*m+j) * comb(2*m+j, j)*counts[m]
                if observed != predicted:
                    raise AssertionError(f"k={k}, N={size}, j={j}: measured {observed}, expected {predicted}")
                checks += 1
        print(f"size-{k} unary rings: {checks} factorial moments matched through N=5; "
              f"N=5 flag histogram {sorted((number, int(v)) for (n, number), v in histograms[k].items() if n==5)}")


if __name__ == "__main__":
    run()
