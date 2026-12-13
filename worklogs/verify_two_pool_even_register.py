"""Census the numerical and prescribed even sites on the common PF edge."""

from argparse import ArgumentParser
from itertools import permutations

from two_pool_even_register import capture, check
from verify_interleaved_comparisons_with_boundary_collapses import (
    boundary_bridge, current_cells, restore_edges, restore_slots, save_edge, save_slots, vertex,
)
from verify_relative_two_site_prisms import attach_comparison
from verify_two_pool_coned_cut_handlebody import build


def verify(order):
    t, _, records = build(order, compression_data=True)
    for te in t.tetrahedra():
        te.setDescription(str(te.index()))
    bank_register = capture(t, records)
    slots = {i: save_slots(t, record) for i, record in records.items()}
    for i in range(1, len(order), 2):
        a, b = (restore_slots(t, slots[j]) for j in (i, i+1))
        black, pole = (vertex(t, a[1][s]) for s in ('B', 'P'))
        te = t.tetrahedron(a[0][2][0])
        corners = [te.vertex(k).index() for k in range(4)]
        old = save_edge(te.edge(corners.index(black), corners.index(pole)))
        attach_comparison(t, a, b)
        for te in t.tetrahedra():
            if not te.description():
                te.setDescription(f'{i}.{te.index()}')
        daughters = restore_edges(old, current_cells(t))
        assert len(daughters) == 2
        for state in boundary_bridge(t, vertex(t, a[1]['P']), vertex(t, a[1]['C']), daughters):
            e, = restore_edges(state, current_cells(t))
            assert t.collapseEdge(t.edge(e))
        assert len(restore_edges(old, current_cells(t))) == 1
    return check(t, bank_register, order)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=3, metavar='RANK')
    args = parser.parse_args()
    for r in range(1, args.through+1):
        count = 0
        for odd in permutations(range(1, 2*r, 2)):
            for even in permutations(range(2, 2*r+1, 2)):
                verify(odd+even)
                count += 1
        print(f'rank {r}, both orders and both cap edges verified on {count} inputs', flush=True)
