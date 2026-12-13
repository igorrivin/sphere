"""Cone a dual tree and reconstruct the original face pairings from its marked vertex."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations

from verify_embedded_and_dunce_cyclic_series import R, population


def join(left, right, permutation):
    tet, facet = left
    if tet.adjacentTetrahedron(facet) is None:
        tet.join(facet, right[0], permutation)


def join_by_names(a, b):
    left, f, names = a
    right, g, other = b
    p = R.Perm4(*(g if j == f else other.index(v) for j,v in enumerate(names)))
    join((left,f), (right,g), p)


def old_gluings(donor, interface):
    for (i,f), (cell, facet, roles) in interface.items():
        old = donor.tetrahedron(i)
        j, p = old.adjacentTetrahedron(f).index(), old.adjacentGluing(f)
        target, new_f, other = interface[j,p[f]]
        chart = R.Perm4(*(new_f if h == facet else other.index(p[roles[h]]) for h in range(4)))
        join((cell,facet), (target,new_f), chart)


def outside(donor, removed, result):
    interface = {}
    for tet in donor.tetrahedra():
        if tet.index() not in removed:
            new = result.newTetrahedron()
            for f in range(4):
                interface[tet.index(),f] = new, f, tuple(range(4))
    return interface


def cone(donor, selected):
    picked = {c for pair in selected for c,_ in pair}
    ids = {c:i for i,c in enumerate(sorted(picked))}
    ball = R.Triangulation3()
    ball.newTetrahedra(len(ids))
    for (i, f),(j, _) in selected:
        ball.tetrahedron(ids[i]).join(f, ball.tetrahedron(ids[j]), donor.tetrahedron(i).adjacentGluing(f))
    result = R.Triangulation3()
    interface = outside(donor, picked, result)
    sides = defaultdict(list)
    for i, loc in ids.items():
        old = ball.tetrahedron(loc)
        for f in range(4):
            if old.adjacentTetrahedron(f) is not None:
                continue
            tet = result.newTetrahedron()
            names = [-1 if h == f else old.vertex(h).index() for h in range(4)]
            interface[i,f] = tet, f, tuple(range(4))
            for h in range(4):
                if h != f:
                    key = frozenset(names[:h]+names[h+1:])
                    sides[key].append((tet,h,names))
            center = tet, f
    for pair in sides.values():
        join_by_names(*pair)
    old_gluings(donor, interface)
    assert result.size() == donor.size()+len(ids)+2
    assert result.countVertices() == donor.countVertices()+1
    assert result.isValid() and result.isClosed()
    return result, center[0].vertex(center[1])


def invert(tri, center):
    link, inc = center.buildLink(), center.buildLinkInclusion()
    edges = {frozenset(e.vertex(j).index() for j in (0,1)) for e in link.edges()}
    cells = [corners for corners in combinations(range(link.countVertices()),4)
             if all(frozenset(pair) in edges for pair in combinations(corners,2))]
    assert len(cells)*2+2 == link.size()
    removed = {inc.tetImage(j) for j in range(link.size())}
    assert len(removed) == link.size()
    result = R.Triangulation3()
    interface = outside(tri, removed, result)
    sides = defaultdict(list)
    for names in cells:
        tet = result.newTetrahedron()
        for h in range(4):
            sides[frozenset(names[:h]+names[h+1:])].append((tet,h,names))
    internal = 0
    for pair in sides.values():
        if len(pair) == 2:
            join_by_names(*pair)
            internal += 1
    assert internal == len(cells)-1
    for face in link.triangles():
        key = [face.vertex(j).index() for j in range(3)]
        (tet,f,names), = sides[frozenset(key)]
        p = inc.facePerm(face.index())
        roles = tuple(p[3] if j == f else p[key.index(v)] for j,v in enumerate(names))
        interface[inc.tetImage(face.index()), p[3]] = tet, f, roles
    old_gluings(tri, interface)
    return result


def count_trees(donor):
    candidates = []
    for face in donor.triangles():
        pair = tuple((e.simplex().index(),e.face()) for e in face.embeddings())
        if pair[0][0] != pair[1][0]:
            candidates.append(pair)
    runs = 0
    for k in range(2, donor.size()+1):
        for tree in combinations(candidates, k-1):
            vertices = {c for pair in tree for c,f in pair}
            if len(vertices) != k:
                continue
            reach = {next(iter(vertices))}
            for _ in range(k-1):
                for (i,_),(j,_) in tree:
                    if i in reach or j in reach:
                        reach.update((i,j))
            if reach != vertices:
                continue
            new, center = cone(donor, tree)
            assert invert(new, center).isoSig() == donor.isoSig()
            runs += 1
    return runs


def main():
    runs = []
    for n in (2,3):
        population(n, False, lambda t, _: runs.append(count_trees(t)))
    simplex = R.Example3.simplicialSphere()
    runs.append(count_trees(simplex))
    print(f'{sum(runs)} dual tree configurations recovered')
    q, l = Fraction('11.9454'), Fraction('11.6945')
    lower = l*l + 4 + (2+12/(1-2/q)**2)*(1/q+1/q**3)
    lower += (6+36*l/q)/q**2 + 2/(q*(q-1))
    assert lower-q*q > Fraction(1,1000)
    print(f'Certified unrestricted rate > {float(q):.4f}, squared margin {float(lower-q*q):.9f}')


if __name__ == '__main__':
    main()
