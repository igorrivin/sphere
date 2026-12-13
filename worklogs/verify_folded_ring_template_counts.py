"""Count the framed ring coefficients directly in the Regina closed-sphere census."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations

from regina import engine as regina
from verify_embedded_and_dunce_cyclic_series import population
from verify_folded_ring_reassembly_rate import MAX_TEMPLATE, gap_series
from verify_primitive_window_sphere_rate import reassemble


def induced_table(sphere, indices):
    table = regina.Triangulation3()
    labels = {index: i for i, index in enumerate(sorted(indices))}
    table.newTetrahedra(len(indices))
    for index in labels:
        tetrahedron = sphere.tetrahedron(index)
        for facet in range(4):
            other = tetrahedron.adjacentTetrahedron(facet).index()
            match = tetrahedron.adjacentGluing(facet)
            if other in labels and (index, facet) < (other, match[facet]):
                table.tetrahedron(labels[index]).join(
                    facet, table.tetrahedron(labels[other]), match)
    return table


def inseparability_classes(sphere):
    """Refine the partition by all actual two-dual-edge deletions."""
    indices = list(range(sphere.size()))
    edges = [tuple(e.simplex().index() for e in face.embeddings())
             for face in sphere.triangles()]
    patterns = [0] * len(indices)
    for first, last in combinations(range(len(edges)), 2):
        groups = indices.copy()
        for k, (a, b) in enumerate(edges):
            if k not in (first, last) and groups[a] != groups[b]:
                before, after = groups[a], groups[b]
                groups = [after if site == before else site for site in groups]
        if len(set(groups)) > 1:
            # The connected even dual splits into two components.
            patterns = [2*old + int(group == groups[0])
                        for old, group in zip(patterns, groups)]
    classes = defaultdict(list)
    for i, pattern in enumerate(patterns):
        classes[pattern].append(i)
    return classes.values()


def ring_ports(sphere, known_gap):
    """Return the selected centre facets for each admissible portal set."""
    size = sphere.size()
    arity, remainder = divmod(sphere.countVertices()-1, 2)
    if remainder or arity < 1 or 2*arity > size:
        return
    classes = inseparability_classes(sphere)
    if len(classes) < 2:
        return
    candidates = {}
    for indices in classes:
        gap = induced_table(sphere, indices)
        if gap.countBoundaryTriangles() != 2:
            return
        signature = gap.isoSig()
        if signature not in known_gap:
            known_gap[signature] = gap.isBall() and gap.countVertices() == 3 and all(
                len({f.vertex(i).index() for i in range(3)}) == 2
                for f in gap.triangles() if f.isBoundary())
        if not known_gap[signature]:
            return
        if len(indices) > 1:
            # At our exhaustively checked sizes every possible nonsingleton
            # gap has at most four chambers. There are no rigid size-two gaps.
            if len(indices) == 2:
                return
            continue
        if signature != "bGab":
            return
        index = indices[0]
        tetrahedron = sphere.tetrahedron(index)
        facet = next(f for f in range(4) if tetrahedron.adjacentTetrahedron(f) == tetrahedron)
        match = tetrahedron.adjacentGluing(facet)
        if match != regina.Perm4(facet, match[facet]):
            return
        triangle = tetrahedron.triangle(facet)
        names = {triangle.vertex(i).index() for i in range(3)}
        if len(names) == 3:
            candidates[index] = facet, names

    for sequence in combinations(candidates, arity):
        selected = set(sequence)
        adjacent_centres = any(
            tetrahedron.adjacentTetrahedron(facet).index() in selected
            and tetrahedron.adjacentTetrahedron(facet) != tetrahedron
            for i in selected for tetrahedron in [sphere.tetrahedron(i)]
            for facet in range(4))
        if adjacent_centres:
            continue
        if len(set.union(*(candidates[i][1] for i in selected))) == 2*arity+1:
            yield [(i, candidates[i][0]) for i in sequence]


def run():
    through = 5
    gaps = {}
    unary_balls = set()
    weighted = Counter()
    all_flags = Counter()
    primitive = Counter()

    # All arities visible among the unfilled templates through five.
    # In filled spheres of size <=5 only unary rings can occur.
    for size in range(1, through+1):
        one_vertex = []

        def visit(sphere, order):
            if sphere.countVertices() == 1:
                one_vertex.append((regina.Triangulation3(sphere), order))
                return
            for ports in ring_ports(sphere, gaps):
                weighted[size, len(ports)] += Fraction(1, order)
                if len(ports) == 1:
                    raw = regina.Triangulation3(sphere)
                    i, facet = ports[0]
                    raw.tetrahedron(i).unjoin(facet)
                    unary_balls.add(raw.isoSig())

        population(size, False, visit)
        for sphere, order in one_vertex:
            flags = Fraction(24*size, order)
            all_flags[size] += flags
            edges = [tuple(e.simplex().index() for e in f.embeddings()) for f in sphere.triangles()]
            supports = []
            for length in range(2, size):
                for choice in combinations(range(size), length):
                    selected = set(choice)
                    if sum((a in selected) != (b in selected) for a, b in edges) != 2:
                        continue
                    if induced_table(sphere, selected).isoSig() in unary_balls:
                        if any(selected & old for old in supports):
                            raise ArithmeticError("Overlapping genuine unary rings")
                        supports.append(selected)
            if not supports:
                primitive[size] += flags

    letters = gap_series()
    expected = Counter()
    power = [1] + [0] * MAX_TEMPLATE
    for arity in range(1, through//2+1):
        power = [sum(power[n-i]*letters[i] for i in range(2, n+1))
                 for n in range(MAX_TEMPLATE+1)]
        for size in range(2, through+1):
            if power[size]:
                expected[size, arity] = Fraction(power[size], 4*arity)
    if expected != weighted:
        raise ArithmeticError(f"Template mismatch: {expected} versus {weighted}")

    output = reassemble(primitive, weighted, cutoff=through)
    if output[1:] != [all_flags[i] for i in range(1, through+1)]:
        raise ArithmeticError(f"Primitive reconstruction failed: {output} versus {all_flags}")
    print("Direct unfilled template weights:", dict(sorted(weighted.items())))
    print("Ring-free one-vertex flag counts:", dict(sorted(primitive.items())))
    print("Recovered all one-vertex flags:", output[1:])


if __name__ == "__main__":
    run()
