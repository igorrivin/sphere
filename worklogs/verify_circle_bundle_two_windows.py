"""Compare the actual two-window branch-orbit presentation with the circle-bundle group."""

from itertools import permutations

from regina import engine as R
from verify_two_window_axis_covers import window_action, cycles, compose, inverse


def add(group, word):
    relation = R.GroupExpression()
    for letter in word:
        relation.addTermLast(abs(letter)-1, 1 if letter > 0 else -1)
    group.addRelation(relation)


def raw_group(p, q):
    # Collapse the baseline disk. Each oriented L_j -> R_pi(j) has one
    # generator and the transported time arrow is the same on every sheet.
    pi, z, x, clock, time = window_action(p, q)
    n = len(pi)
    reverse_pi = inverse(pi)
    rim = compose(z, compose(x, clock))
    theta = compose(time, compose(rim, rim))
    reverse_time = inverse(time)
    discrepancy = compose(time, compose(x, compose(reverse_time, x)))
    group = R.GroupPresentation(1+n)

    def cross(sheet):
        if sheet < n:
            return (2+sheet,)
        if sheet >= 2*n:
            return (-(2+reverse_pi[sheet-2*n]),)
        return ()

    def seam(start):
        return cross(start)+(-1,)+cross(reverse_time[x[start]])+(1,)

    def axis(start):
        return cross(clock[start])+cross(clock[rim[start]])+(1,)

    for perm, letter_word in ((discrepancy, seam), (theta, axis)):
        for orb in cycles(perm):
            add(group, tuple(k for s in orb for k in letter_word(s)))
    return group


def circle_group(g, e):
    group = R.GroupPresentation(2*g+1)
    boundary = []
    for i in range(g):
        a, b = 2*i+2, 2*i+3
        for y in (a, b):
            add(group, (1, y, -1, -y))
        boundary.extend((a, b, -a, -b))
    add(group, tuple(boundary)+(-1,)*e)
    return group


def signature(group, index_two):
    group.simplify()
    base = group.abelianisation().str()
    children = sorted(cover.abelianisation().str() for cover in group.enumerateCovers(2)) if index_two else []
    return base, children


def check(h):
    shift = tuple((j+1) % h for j in range(h))
    profiles = {}
    totals = {}
    for p in permutations(range(h)):
        q = compose(inverse(shift), inverse(p))
        g = (h+1-len(list(cycles(p)))-len(list(cycles(q))))//2
        if g not in profiles:
            profiles[g] = signature(circle_group(g, 9*h), True)
        assert signature(raw_group(p, q), True) == profiles[g]
        totals[g] = totals.get(g, 0)+1
    print(f"h={h} genus counts={dict(sorted(totals.items()))}; "
          f"base and all index-two abelianisations agree", flush=True)


if __name__ == "__main__":
    for h in (1, 3, 5):
        check(h)
