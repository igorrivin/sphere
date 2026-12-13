"""Verify the marked lune-midpoint insertion on every small sphere triangulation."""

from argparse import ArgumentParser
from itertools import combinations_with_replacement

from regina import engine as R
from verify_all_vertex_preserving_move_counts import peel_lune
from verify_embedded_and_dunce_cyclic_series import population


def lune_axis(table, n):
    cells = {n, n + 1}
    axis, = [e for e in table.edges() if e.degree() == 2 and
             {emb.simplex().index() for emb in e.embeddings()} == cells]
    return axis


def bisect(table, axis):
    """Subdivide each local occurrence, including when the two ends coincide globally."""
    ends = {em.simplex().index(): tuple(em.vertices()[j] for j in (0, 1))
            for em in axis.embeddings()}
    out = R.Triangulation3()
    boundary = {}
    inner = {}
    midpoint = None
    for tet in table.tetrahedra():
        i = tet.index()
        endpoints = ends.get(i, ())
        for replaced in endpoints or (None,):
            symbols = [4 if j == replaced else j for j in range(4)]
            child = out.newTetrahedron()
            if replaced is not None:
                midpoint = child, replaced
            for facet in range(4):
                face = frozenset(symbols[:facet] + symbols[facet + 1:])
                support = (face - {4}) | (set(endpoints) if 4 in face else set())
                port = child, facet, symbols
                if len(support) == 4:
                    inner.setdefault(i, []).append(port)
                else:
                    old_facet, = set(range(4)) - support
                    boundary[i, old_facet, face] = port

    def join(left, right, transform):
        tet, facet, word = left
        other, target, image = right
        if tet.adjacentTetrahedron(facet) is None:
            tet.join(facet, other, R.Perm4(*[
                target if j == facet else image.index(transform(word[j])) for j in range(4)]))

    for left, right in inner.values():
        join(left, right, lambda x: x)
    for (i, facet, face), left in boundary.items():
        old = table.tetrahedron(i)
        g = old.adjacentGluing(facet)
        def transport(x):
            return 4 if x == 4 else g[x]
        key = old.adjacentTetrahedron(facet).index(), g[facet], frozenset(map(transport, face))
        join(left, boundary[key], transport)
    child, corner = midpoint
    return out, child.vertex(corner)


def verify(donor, counts):
    n = donor.size()
    for edge in donor.edges():
        sites = [(f.index(), j) for f in donor.triangles() for j in range(3) if f.edge(j) == edge]
        assert len(sites) == edge.degree()
        for first, second in combinations_with_replacement(sites, 2):
            lune = R.Triangulation3(donor)
            assert lune.move02(lune.triangle(first[0]), first[1], lune.triangle(second[0]), second[1])
            out, mid = bisect(lune, lune_axis(lune, n))
            assert out.size() == n + 4 and out.countVertices() == donor.countVertices() + 1
            assert out.isValid() and out.isSphere()
            link = mid.buildLink()
            assert link.size() == 4 and sorted(v.degree() for v in link.vertices()) == [2, 2, 4, 4]
            axes = [e for e in out.edges() if e.degree() == 2 and mid in (e.vertex(0), e.vertex(1))]
            assert len(axes) == 2
            for e, other in (axes, axes[::-1]):
                decoded = R.Triangulation3(out)
                germ = decoded.edge(other.index()).front()
                survivor, local = germ.simplex(), germ.face()
                assert decoded.collapseEdge(decoded.edge(e.index()))
                names = peel_lune(decoded, survivor.edge(local))
                assert decoded == donor and names == (first, second)
            counts[0] += 1
            counts[1] += first == second


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the verification assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=3)
    args = parser.parse_args()
    for n in range(1, args.through + 1):
        counts = [0, 0]
        donors = population(n, False, lambda t, aut: verify(t, counts))
        print(f'n={n} donors={donors} sites={counts[0]} repeated={counts[1]}', flush=True)


if __name__ == '__main__':
    main()
