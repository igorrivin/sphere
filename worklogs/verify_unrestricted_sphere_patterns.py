"""Compare compatible sets of inverse pillow and stellar moves to all-size sphere insertions."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

from regina import engine as regina
from verify_embedded_and_dunce_cyclic_series import population
from verify_folded_ring_template_counts import induced_table


def pillow_vertex(sphere, vertex, chambers, signature):
    if vertex.degree() != 2 or len(chambers) != 2:
        return False
    for occurrence in vertex.embeddings():
        tetrahedron = occurrence.simplex()
        apex = occurrence.vertices()[0]
        if tetrahedron.adjacentTetrahedron(apex).index() in chambers:
            return False
    return induced_table(sphere, chambers).isoSig() == signature


def compatible_counts(supports, closed_neighbourhoods):
    counts = Counter({0: 1})

    def extend(start, used, count):
        for i in range(start, len(supports)):
            if not used.isdisjoint(supports[i]):
                continue
            counts[count + 1] += 1
            extend(i + 1, used | closed_neighbourhoods[i], count+1)
    extend(0, set(), 0)
    return counts


def verify(through):
    pillow = regina.Triangulation3()
    left, right = pillow.newTetrahedra(2)
    for facet in range(3):
        left.join(facet, right, regina.Perm4())
    signature = pillow.isoSig()
    total = Counter()
    observed = {2: Counter(), 3: Counter()}
    pachner_up = Counter()
    pachner_down = Counter()

    for n in range(1, through+1):
        def visit(sphere, order):
            mass = Fraction(1, order)
            total[n] += mass
            supports = {2: [], 3: []}
            for vertex in sphere.vertices():
                chambers = {emb.simplex().index() for emb in vertex.embeddings()}
                if sphere.hasPachner(vertex):
                    if vertex.degree() != 4 or len(chambers) != 4:
                        raise ValueError("Unexpected stellar inverse support")
                    supports[3].append(chambers)
                if pillow_vertex(sphere, vertex, chambers, signature):
                    supports[2].append(chambers)
            neighbourhoods = []
            for piece in supports[2]:
                neighbours = {sphere.tetrahedron(i).adjacentTetrahedron(f).index()
                              for i in piece for f in range(4)}
                neighbourhoods.append(piece | neighbours)
            for k, conflicts in ((2, neighbourhoods), (3, supports[3])):
                for j, multiplicity in compatible_counts(supports[k], conflicts).items():
                    observed[k][n, j] += mass*multiplicity
            legal_faces = sum(sphere.hasPachner(f) for f in sphere.triangles())
            distinct = sum(f.embedding(0).simplex() != f.embedding(1).simplex()
                           for f in sphere.triangles())
            if legal_faces != distinct or distinct < n-1:
                raise ValueError("Physical Pachner face eligibility")
            pachner_up[n] += mass*legal_faces
            pachner_down[n] += mass*sum(sphere.hasPachner(e) for e in sphere.edges())
        population(n, False, visit)

    for k, b in ((2, 2), (3, 1)):
        for n in total:
            for j in range(n+1):
                m = n-k*j
                expected = total[m]*comb(b*m, j) if m > 0 and b*m >= j else 0
                if observed[k][n, j] != expected:
                    raise ValueError(f"Size {n}, k={k}, j={j}: {observed[k][n,j]} vs {expected}")
        print(f"Size-{k} compatible-set identity verified through {through}")
    for n in range(1, through):
        if pachner_up[n] != pachner_down[n+1]:
            raise ValueError(f"Unrestricted inverse Pachner masses disagree at size {n}")
    print("All-vertex inverse Pachner masses:", [pachner_up[n] for n in range(1, through)])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=5)
    verify(parser.parse_args().through)
