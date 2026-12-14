"""Replay two exterior-archive triangulations through the prescribed short pivots."""

import json
from argparse import ArgumentParser
from pathlib import Path

from verify_arbitrary_length_pole_routes import lift_banks
from verify_bulk_permutation_edge_registers import R, at, between, compress, cyclic
from verify_native_permutation_path_fillings import face_flag
from verify_two_pole_polygon_resolution import fold_bank_pairs


def verify(case, recognise):
    tri = R.Triangulation3.fromIsoSig(case['degree_signature'])
    qf, hf, df, rf, uf, zf, wf = case['roles']
    letters = case['letters']
    n = len(case['lambda_values'])
    names = [(row[0], row[1]) for row in letters]
    assert tri.size() == 258*n
    assert tri.isValid() and tri.isOrientable() and tri.isConnected()
    genus = (3*n - 1)//2
    for pole in (qf, zf):
        assert tri.vertex(at(tri, pole)).linkEulerChar() == 2 - 2*genus

    def circle(rail):
        return [em.simplex().vertex(em.vertices()[2]).index() for em in rail.embeddings()]

    def reader(first, last, mark, expected):
        rail, = between(tri, at(tri, first), at(tri, last))
        labels = {at(tri, row[mark]): j for j, row in enumerate(letters)}
        word = [labels[v] for v in circle(rail) if v in labels]
        assert len(word) == 3*n and cyclic(word) == cyclic(expected)

    for j, row in enumerate(letters):
        x, y, label = (at(tri, f) for f in row[2:5])
        assert len(between(tri, x, label)) == len(between(tri, y, label)) == 1
    perm = case['permutation']
    reader(hf, rf, 2, list(range(3*n)))
    reader(df, uf, 3, [perm.index(j) for j in range(3*n)])

    def faces(i, side):
        return [tri.tetrahedron(pair[side][0]).triangle(pair[side][1])
                for pair in letters[i][5]]

    def capture(i, side):
        pole = at(tri, (qf, zf)[side])
        w, label = at(tri, wf), at(tri, letters[i][4])
        first, second = faces(i, side)
        banks = lift_banks(tri, [face_flag(tri, first.index(), (pole, w, label)),
                                  face_flag(tri, second.index(), (pole, label, w))])
        return [(k, order[-1]) for ((k, order), _) in banks]

    def attach(i, side):
        pole = at(tri, (qf, zf)[side])
        first, second = faces(i, side)
        start = tri.size()
        compress(tri, pole, at(tri, wf), at(tri, letters[i][4]),
                 first.index(), second.index())
        return start

    def pivot(a, b):
        nonlocal genus
        a_banks = capture(a, 1)
        a_cap = attach(a, 0)
        daughters = sorted(e.degree() for e in between(tri, at(tri, qf), at(tri, wf)))
        assert len(daughters) == 2
        b_banks = capture(b, 0)
        b_cap = attach(b, 1)
        fold_bank_pairs(tri, (b_banks, [(b_cap, 1), (b_cap+1, 1)]))
        fold_bank_pairs(tri, (a_banks, [(a_cap, 1), (a_cap+1, 1)]))
        genus -= 1
        assert tri.isValid() and tri.isOrientable() and tri.isConnected()
        for pole in (qf, zf):
            assert tri.vertex(at(tri, pole)).linkEulerChar() == 2 - 2*genus
        return daughters[0]

    small = [pivot(names.index(('a', i)), names.index(('b', i))) for i in range(n)]
    assert small == [30] + [28]*(n-1)
    remaining = [names.index(('c', i)) for i in range(n)]
    while len(remaining) > 1:
        # Find an interleaving pair from the actual edge circle.
        rail, = between(tri, at(tri, qf), at(tri, wf))
        by_face = {f.index(): i for i in remaining for f in faces(i, 0)}
        order = [by_face[f] for em in rail.embeddings()
                 if (f := em.simplex().triangle(em.vertices()[3]).index()) in by_face]
        a = remaining[0]
        first, last = [j for j, value in enumerate(order) if value == a]
        short = order[first+1:last]
        b = next(i for i in remaining if i != a and short.count(i) == 1)
        pivot(a, b)
        remaining.remove(a)
        remaining.remove(b)

    assert genus == 0 and tri.isClosed()
    assert tri.size() == 258*n + 4*(3*n-1)
    if recognise:
        reduced = R.Triangulation3(tri)
        reduced.simplify()
        assert reduced.isSphere()
    return small, tri.size()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--recognise', action='store_true')
    args = parser.parse_args()
    path = Path(__file__).with_name('short-pivot-exterior-tables.json')
    for data in json.loads(path.read_text()):
        degrees, size = verify(data, args.recognise)
        print(f'{len(degrees)} distinguished pivots, short degrees {degrees}, '
              f'{size} tetrahedra after filling.')
