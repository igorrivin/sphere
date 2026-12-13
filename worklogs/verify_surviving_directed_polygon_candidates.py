"""Verify the cap-ten mixture and per-vertex random-order survival inequalities."""

from fractions import Fraction as F
from itertools import permutations
from math import factorial

from verify_extra_directed_polygon_recoveries import require


def p(r):
    return F(1, (r+1)*(r+2))


def c(d):
    return F(7, 60)-p(min(d, 10)) if d >= 3 else F(0)


def arithmetic():
    mu = {1: F(1, 30), 10: F(0)}
    for j in range(2, 10):
        mu[j] = (p(j)-p(j+1))/2
    weights = {j: mu[j]-mu[j+1] for j in range(1, 10)}
    require(all(weight >= 0 for weight in weights.values()))
    for d in range(2, 11):
        for r in range(1, d+1):
            correction = sum(w*((d+j+1-2*r)*(r <= j)-(j+1)) for j, w in weights.items())
            require(p(r) <= F(1, 6)-c(d)/2+correction)

    harmonic, two, three = (F(n, 455) for n in (312, 76, 67))
    ratio = F(4204, 455)
    require(harmonic+two+three == 1)
    require(ratio/(3*(1+ratio)) == F(4204, 13977))
    slacks = []
    for d in range(3, 11):
        f = F(1, d)
        if d <= 5:
            f += F(1, (d-1)*d*(d+2))
        a = 1-harmonic*f-two*(d == 3)/2-three*(d <= 4)/3
        slacks.append(ratio*c(d)-a)
    require(slacks == [0, 0, 0, F(2603, 95550), F(13639, 286650),
                       F(1249, 20475), F(5266, 75075), F(383, 5005)])
    require(ratio*c(10)-1 == F(199, 25025))


def all_orders(outgoing, eligible, take_last):
    vertices = range(len(outgoing))
    witness = {}
    for v in eligible:
        pairs = sorted((w, z) for w in outgoing[v] for z in outgoing[w]
                       if z != v and z not in outgoing[v])
        witness[v] = pairs[-1 if take_last else 0]

    candidates = [0]*len(outgoing)
    conflicts = [0]*len(outgoing)
    for order in permutations(vertices):
        rank = {v: i for i, v in enumerate(order)}
        first = {v for v in vertices if all(rank[v] < rank[w] for w in outgoing[v])}
        selected = set()
        for v, (w, z) in witness.items():
            if rank[z] < rank[w] < rank[v] and all(rank[v] < rank[u] for u in outgoing[v]-{w}):
                selected.add(v)
                candidates[v] += 1
        retained = set(first)
        for v in selected:
            w, _ = witness[v]
            if w in selected:
                conflicts[v] += 1
            else:
                retained.add(v)
        require(all(rank[v] < rank[w] for v in retained for w in outgoing[v] & retained))

    total = factorial(len(outgoing))
    for v in eligible:
        k = len(outgoing[v])
        require(candidates[v]*k*(k+1)*(k+2) == total)
        require(conflicts[v]*(k+3) <= candidates[v])
    return total, sum(conflicts)


if __name__ == "__main__":
    arithmetic()
    six = range(6)
    examples = [
        [{(v+1) % 6} for v in six],
        [{(v-1) % 6, (v+1) % 6} for v in six],
        [{(v+1) % 6, (v+2) % 6} for v in six],
        [{(v+s) % 6 for s in ({1} | extra)}
         for v, extra in enumerate((set(), {2}, {2, 3}, {2, 3, 4}, {4}, set()))],
    ]
    orders = 0
    conflicts = 0
    for graph in examples:
        for eligible in (set(six), {0, 1, 2, 4}):
            for take_last in (False, True):
                n, hits = all_orders(graph, eligible, take_last)
                orders += n
                conflicts += hits
    require(conflicts > 0)
    print(f"Exact cap-ten mixture and {orders} vertex orders verified; {conflicts} candidate conflicts.")
