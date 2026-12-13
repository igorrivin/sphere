"""Check the connected binding, extra braid, and signed jumps on actual lifted banks."""

from collections import Counter
from itertools import islice
from math import gcd

from verify_calibrated_dihedral_sphere_covers import check
from verify_induced_matching_clock import inverse, involution, lifted_matchings, twist
from verify_unit_annular_dihedral_gates import component_shapes, compose, product_permutation


def cycle_partition(perm):
    labels = [-1] * len(perm)
    lengths = []
    for start in range(len(perm)):
        if labels[start] >= 0:
            continue
        v = start
        length = 0
        while labels[v] == -1:
            labels[v] = len(lengths)
            length += 1
            v = perm[v]
        check(v == start, "input was not a permutation")
        lengths.append(length)
    return labels, lengths


def check_extra_gate(placement, verify_braid=True):
    sites = len(placement)
    degree = 3 * sites
    edges = [(2*i, 2*j+1) for i, j in enumerate(placement)]
    z = involution(degree, ((2*i, 2*sites+i) for i in range(sites)))
    x = involution(degree, edges)
    c = tuple((u+1) % (2*sites) for u in range(2*sites)) + tuple(range(2*sites, degree))
    old = product_permutation([z, x, c])
    labels, lengths = cycle_partition(old)
    tau = tuple((i+1) % sites for i in range(sites))
    _, left = cycle_partition(placement)
    _, right = cycle_partition(compose(placement, tau))
    check(Counter(lengths) == Counter([2*j for j in left] + right), "wrong axis profile")

    # Greedily take a spanning tree in the boundary-cycle graph.
    parent = list(range(len(lengths)))
    def leader(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    tree = []
    for lft, rgt in edges:
        a, b = leader(labels[lft]), leader(labels[rgt])
        if a != b:
            parent[a] = b
            tree.append((lft, rgt))
    check(len(tree) == len(lengths)-1, "binding-cycle graph disconnected")
    y = involution(degree, tree)
    moved_z = product_permutation([x, z, x])
    new = product_permutation([y, x, moved_z, c])
    check(new == compose(y, old), "Hurwitz change altered the old boundary")
    check(cycle_partition(new)[1] == [degree], "new binding disconnected")
    if verify_braid:
        original = [y, x, moved_z]
        rows = original.copy()
        for restricted, orders in ((rows[:2], [1, 1]), (rows, [1, 2])):
            pieces = component_shapes(restricted)
            check(all(chi in (0, 1) for _, chi, _ in pieces), "unexpected local topology")
            annuli = [d for _, chi, d in pieces if chi == 0]
            check(annuli == [orders] * len(tree), "wrong annulus count or boundary degrees")
        twist(rows, 0, 3, 6)
        twist(rows, 0, 2, -4)
        check(rows == original, "extra 44 crossings changed the based tuple")
    return lengths


def check_roles(n, blocks, jumps):
    sites = n * blocks
    period = 3 * n
    bank = 3 * sites
    check(gcd(sites, 12) == 1, "requires odd sites coprime to three")
    residues = {j % period for a in jumps for j in (1, 1+3*a, 7-3*a)}
    check(all(x == z or (x+z-2*y) % period for x in residues
              for y in residues for z in residues), "progression in offset stock")
    # Read actual displacements from the ungauged partial reflection.
    actual = {(-u % period)-u for u in range(period) if -2*u % period in residues}
    expected = {d for a in jumps for d in (1, 1+3*a, 7-3*a)}
    check(actual == expected, "wrong signed representative on a cyclic lift")

    # Entire jump classes can act independently on every residue mod 11.
    count = 0
    for seed in range(5):
        p = tuple((x+jumps[(seed+x % 11) % len(jumps)]) % sites for x in range(sites))
        pinv = inverse(p)
        check(len(set(p)) == sites, "test action is not a perfect matching")
        result = [None] * bank
        for x in range(sites):
            result[3*x:3*x+3] = (3*p[x]+1, 3*x+2, 3*((pinv[x]+3) % sites))
        check(all((y-x) % bank in {a % bank for a in actual} for x, y in enumerate(result)),
              "placement uses an edge outside its lifted clock")
        tau = tuple((i+1) % bank for i in range(bank))
        for move, step in ((result, 3), (compose(tau, result), 4)):
            for x in range(sites):
                check(move[move[move[3*x]]] == 3*((x+step) % sites), "wrong role return")
        check(sorted(check_extra_gate(result, False)) == [bank, 2*bank],
              "two original binding components required")
        count += 1
    return count


if __name__ == "__main__":
    ordinary = 0
    for n, p, s in ((5, 1, {0, 1}), (7, 1, {0, 1, 3}), (11, 1, {0, 1, 3}),
                    (7, 2, {0, 1, 3})):
        for perm in islice(lifted_matchings(n, p, s), 120):
            check_extra_gate(perm)
            ordinary += 1
    roles = sum(check_roles(451, p, [14, 36, 80]) for p in (1, 5, 7))
    print(f"{ordinary} matching gates and spanning-tree bindings checked")
    print(f"{roles} three-role actions checked at degrees up to {9*451*7}")
