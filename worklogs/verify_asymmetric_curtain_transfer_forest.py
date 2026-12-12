"""Cut, transfer, preserve a lateral clone bridge, then undo physical forest transfers."""

import random
from dataclasses import dataclass

from verify_staggered_two_lane_book import R, join


@dataclass(frozen=True)
class Segment:
    a: int
    v: int
    lo: int = 2
    hi: int = 3

    def flip(self):
        return Segment(self.a, self.v, self.hi, self.lo)


@dataclass(frozen=True)
class Bank:
    lo: int
    hi: int
    edges: tuple

    def flip(self):
        return Bank(self.hi, self.lo, tuple(e.flip() for e in self.edges[::-1]))


CAP = ('A', 'C', 'T', 'w')


def branch(tri, a, b):
    i, f, v = a
    j, g, u = b
    join((tri.tetrahedron(i), v, f), (tri.tetrahedron(j), u, g))


def capface(index, omitted):
    return index, CAP.index(omitted), CAP


def edge_page(edge, outer, tip_corner):
    labels = [outer, 'C', 'o', 'o']
    labels[tip_corner] = 'w'
    return edge.a if outer == 'A' else edge.v, 5 - tip_corner, tuple(labels)


def end(bank, left):
    edge, cap, tip = ((bank.edges[0], bank.lo, bank.edges[0].lo) if left else
                      (bank.edges[-1], bank.hi, bank.edges[-1].hi))
    return [capface(cap, 'C'), capface(cap, 'A'), edge_page(edge, 'V', tip)]


def weld(tri, left, right):
    for a, b in zip(end(left[-1], False), end(right[0], True)):
        branch(tri, a, b)
    return left + right


def new_bank(tri, length):
    edges = []
    for _ in range(length):
        e = Segment(tri.newTetrahedron().index(), tri.newTetrahedron().index())
        raw = ('q', 'C', 'l', 'r')
        branch(tri, (e.a, 0, raw), (e.v, 0, raw))
        if edges:
            for outer in ('A', 'V'):
                branch(tri, edge_page(edges[-1], outer, 3), edge_page(e, outer, 2))
        edges.append(e)
    lo, hi = (tri.newTetrahedron().index() for _ in range(2))
    branch(tri, capface(lo, 'w'), capface(hi, 'w'))
    branch(tri, capface(lo, 'T'), edge_page(edges[0], 'A', 2))
    branch(tri, capface(hi, 'T'), edge_page(edges[-1], 'A', 3))
    return Bank(lo, hi, tuple(edges))


def split(tri, banks, n):
    for j, b in enumerate(banks):
        if n > len(b.edges):
            n -= len(b.edges)
            continue
        if n == len(b.edges):
            assert j + 1 < len(banks)
            for i, f, _ in end(b, False):
                tri.tetrahedron(i).unjoin(f)
            return banks[:j + 1], banks[j + 1:], ()
        assert 0 < n < len(b.edges)
        tri.tetrahedron(b.lo).unjoin(3)
        a, c = b.edges[n - 1], b.edges[n]
        for outer in ('A', 'V'):
            i, f, _ = edge_page(a, outer, a.hi)
            tri.tetrahedron(i).unjoin(f)
        left, right = (tri.newTetrahedron().index() for _ in range(2))
        for old, appended, edge, tip in [(b.lo, left, a, a.hi), (b.hi, right, c, c.lo)]:
            branch(tri, capface(old, 'w'), capface(appended, 'w'))
            branch(tri, edge_page(edge, 'A', tip), capface(appended, 'T'))
        return (banks[:j] + [Bank(b.lo, left, b.edges[:n])],
                [Bank(right, b.hi, b.edges[n:])] + banks[j + 1:], (left, right))
    raise AssertionError('cut is outside the rail')


def length(banks):
    return sum(len(b.edges) for b in banks)


def flipped(banks):
    return [b.flip() for b in banks[::-1]]


def all_balls(tri, count):
    assert tri.isValid() and tri.countComponents() == count
    assert all(c.isBall() for c in tri.triangulateComponents())


def frozen_face(bank):
    return bank.edges[0].a, 1, ('A', 'C', 'outside', 'cut')


def transfer(tri, first, second, rank):
    old_size = tri.size()
    old_sig = tri.isoSig()
    lp, ls, acaps = split(tri, first, rank)
    rp, rs, bcaps = split(tri, second, 1)
    ca, cb = new_bank(tri, 1), new_bank(tri, 1)
    # The dormant collar points away from its old cut. The active collar points
    # toward its old cut, so identify their endpoints in reversed rail order.
    weld(tri, rp, [ca])
    right = weld(tri, [cb], rs)
    i, f, labels = frozen_face(ca)
    j, g, roles = frozen_face(cb)
    branch(tri, (i, f, labels), (j, g, (roles[0], roles[1], roles[3], roles[2])))
    main = weld(tri, flipped(lp), right)
    assert length(ls) == length(first) - rank and length(main) == length(second) + rank
    assert tri.tetrahedron(ca.lo).component() == tri.tetrahedron(cb.lo).component()
    assert tri.tetrahedron(ls[0].lo).component() != tri.tetrahedron(main[0].lo).component()
    return ls, main, (first, second, lp, ls, rp, rs, ca, cb, acaps, bcaps, old_size, old_sig)


def reverse_split(tri, left, right, caps):
    if not caps:
        weld(tri, left, right)
        return
    lc, rc = caps
    for i in (lc, rc):
        for f in (2, 3):
            tri.tetrahedron(i).unjoin(f)
    branch(tri, capface(left[-1].lo, 'w'), capface(right[0].hi, 'w'))
    for outer in ('A', 'V'):
        a, b = left[-1].edges[-1], right[0].edges[0]
        branch(tri, edge_page(a, outer, a.hi), edge_page(b, outer, b.lo))


def reverse(tri, record):
    _, _, lp, ls, rp, rs, ca, cb, acaps, bcaps, old_size, old_sig = record
    # These are the actual splicing and bridge flags supplied to this inverse.
    for side, is_left in [(cb, True), (cb, False), (ca, True)]:
        for i, f, _ in end(side, is_left):
            tri.tetrahedron(i).unjoin(f)
    i, f, _ = frozen_face(ca)
    tri.tetrahedron(i).unjoin(f)
    reverse_split(tri, lp, ls, acaps)
    reverse_split(tri, rp, rs, bcaps)
    for i in range(tri.size() - 1, old_size - 1, -1):
        tri.removeTetrahedronAt(i)
    assert tri.isoSig() == old_sig


def trial(k, depth):
    tri = R.Triangulation3()
    slots = [[new_bank(tri, 10)] for _ in range(k)]
    far_tags = [b[0].hi for b in slots]
    rng, history = random.Random(73), []
    for stage in range(depth):
        for s in range(k):
            t = s ^ (1 << (stage % (k.bit_length() - 1)))
            if s > t:
                continue
            if rng.randrange(2):
                s, t = t, s
            if length(slots[s]) < 2 or length(slots[t]) < 2:
                continue
            r = rng.randint(1, min(4, length(slots[s]) - 1))
            slots[s], slots[t], record = transfer(tri, slots[s], slots[t], r)
            history.append(record)
        all_balls(tri, k)
        for tag, banks in zip(far_tags, slots):
            assert banks[-1].hi == tag
    for record in history[::-1]:
        reverse(tri, record)
    all_balls(tri, k)
    return len(history)


if __name__ == '__main__':
    print(f'{trial(8, 6)} asymmetric transfers over eight named balls, reversed through their supplied material splices.')
