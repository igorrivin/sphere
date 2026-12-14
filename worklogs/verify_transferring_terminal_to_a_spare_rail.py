"""Transfer a terminal edge and propagate a consecutive station to both angular daughters."""

from argparse import ArgumentParser
from itertools import permutations

from verify_arbitrary_length_pole_routes import R, at, edge, table, vertices
from verify_chronology_on_four_rims import candidate_writes
from verify_nested_four_rail_owners import charts, prepare, write
from verify_two_stationary_directions import fan_lookup, insert_cone, insert_pillow, seed


def preserve(tri, flags, removed, operation):
    """Retag the requested physical vertices across a move which renumbers cells."""
    for cell in tri.tetrahedra():
        cell.setDescription(str(cell.index()))
    saved = {}
    for name, flag in flags.items():
        v = tri.vertex(at(tri, flag))
        saved[name] = next((em.simplex().description(), em.vertex()) for em in v.embeddings()
                           if em.simplex().index() not in removed)
    assert operation()
    numbers = {cell.description(): cell.index() for cell in tri.tetrahedra()}
    return {name: (numbers[description], c) for name, (description, c) in saved.items()}


def transfer(tri, flags, station, center):
    """Move the existing degree-two receipt from XU to a common physical XH."""
    x, h, b, z = [at(tri, flags[key]) for key in ('X', 'H', station, center)]
    old, = [e for e in tri.edges() if set(vertices(e, 2)) == {b, z}]
    assert old.degree() == 2
    em = old.embedding(0)
    k, a, c = em.simplex().index(), em.vertices()[0], em.vertices()[1]
    faces = fan_lookup(tri, x)
    pairs = [(left, right) for left in faces[h, z] for right in faces[h, b]
             if edge(tri, left, 0, 1) == edge(tri, right, 0, 1)]
    assert pairs
    before = tri.size()
    insert_pillow(tri, *pairs[0])
    terminal = tri.tetrahedron(k).edge(a, c)
    assert terminal.degree() == 2 and tri.has20(terminal)
    removed = {em.simplex().index() for em in terminal.embeddings()}
    out = preserve(tri, flags, removed, lambda: tri.move20(terminal))
    assert tri.size() == before
    b, z = [at(tri, out[key]) for key in (station, center)]
    receipt, = [e for e in tri.edges() if set(vertices(e, 2)) == {b, z}]
    assert receipt.degree() == 2
    return out


def flip_with_opposites(tri, flags, face_names, opposite_names):
    material = {key: at(tri, f) for key, f in flags.items()}
    fids = frozenset(material[k] for k in face_names)
    opposites = {material[k] for k in opposite_names}
    face, = [f for f in table(tri)[fids]
             if {em.simplex().vertex(em.face()).index() for em in f.embeddings()} == opposites]
    removed = {em.simplex().index() for em in face.embeddings()}
    return preserve(tri, flags, removed, lambda: tri.pachner(face))


def angular_faces(tri, flags, who):
    x, h, v = [at(tri, flags[k]) for k in ('X', 'H', who)]
    return {edge(tri, f, 0, 1) for f in fan_lookup(tri, x)[h, v]}


def main_edges(tri, a, b):
    return [e for e in tri.edges() if set(vertices(e, 2)) == {a, b}]


def check_successor():
    tri, poles, owners, targets = prepare(6, 9, coupled=True)
    flags = dict(zip('XHUD', poles))
    station, successor = targets[2:4]
    flags.update(B=(station[0], station[2][2]), C=(successor[0], successor[2][2]), M=owners[4])
    spare = angular_faces(tri, flags, 'B')
    port = next(p for i, p in charts(tri, poles, station, owners) if i == 4
                and spare & {edge(tri, p[1], 0, 1), edge(tri, p[0], 0, 2)})
    original = tri.size()
    working = len(main_edges(tri, at(tri, flags['X']), at(tri, flags['U'])))
    flags['Z'], _ = write(tri, port)
    flags = transfer(tri, flags, 'B', 'Z')
    assert len(angular_faces(tri, flags, 'C')) == 1
    flags = flip_with_opposites(tri, flags, 'XHB', 'CZ')
    flags = flip_with_opposites(tri, flags, 'XZB', 'CH')
    assert len(angular_faces(tri, flags, 'C')) == 2
    material = {key: at(tri, f) for key, f in flags.items()}
    for a, b in ('MZ', 'ZB', 'BC'):
        assert main_edges(tri, material[a], material[b])
    assert len(main_edges(tri, material['X'], material['U'])) == working
    assert tri.size() == original + 10
    tri.simplify()
    assert tri.isSphere()


def check_master_batch(order, deferred):
    n = max(order) + 2
    tri, poles, rail_flags = seed(n)
    flags = dict(zip('XHUD', poles))
    primary, secondary = [edge(tri, z, 0, 1) for z in rail_flags]
    first = candidate_writes(tri, poles, {1}, {})[1]
    shape, port, _ = next(q for q in first if edge(tri, q[1][1], 0, 1) == primary
                          and edge(tri, q[1][0], 0, 2) == secondary)
    flags['P'] = insert_cone(tri, shape, port)
    initial = tri.size()

    def viable(j):
        poles = [flags[k] for k in 'XHUD']
        all_ports = candidate_writes(tri, poles, {j}, {0: flags['P']})[j]
        where = angular_faces(tri, dict(flags, target=(j, 3)), 'target')
        return [q for q in all_ports if q[0][-1] == 'YHZ' and edge(tri, q[1][1], 0, 1) in where]

    for j in order:
        polygon, port, _ = viable(j)[0]
        flags[f's{j}'] = (j, 3)
        flags[f'z{j}'] = insert_cone(tri, polygon, port)
        if not deferred:
            flags = transfer(tri, flags, f's{j}', f'z{j}')
    if deferred:
        for j in order:
            flags = transfer(tri, flags, f's{j}', f'z{j}')
    for j in set(range(2, n)) - set(order):
        assert viable(j)
    for j in order:
        z = at(tri, flags[f'z{j}'])
        assert main_edges(tri, z, at(tri, flags['P']))
        assert main_edges(tri, z, at(tri, flags[f's{j}']))
    assert tri.size() == initial + 10*len(order) and tri.isValid()


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--all-orders', action='store_true')
    args = parser.parse_args()
    check_successor()
    orders = permutations((2, 3, 4, 5)) if args.all_orders else [(5, 8, 2, 7, 3, 10)]
    for order in orders:
        for deferred in (False, True):
            check_master_batch(order, deferred)
    print('Both spare daughters reached, all tested receipt transfers and committed edges verified.')
