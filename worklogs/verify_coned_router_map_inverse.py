"""Invert a planar coned route using only its final map and last source bud."""

import argparse
from collections import deque
from itertools import permutations


def rotate(row, first):
    pos = row.index(first)
    return row[pos:]+row[:pos]


def between(row, first, last):
    around = rotate(row, first)
    return around[1:around.index(last)]


class RouterMap:
    def __init__(self, m):
        self.rotation = {0: []}
        self.roles = {0: 'rail'}
        self.next_id = 1
        for i in range(2*m):
            bud = ('bud', i)
            self.rotation[0].append(bud)
            self.rotation[bud] = [0]
            self.roles[bud] = 'bud'

    def vertex(self, role):
        label = self.next_id
        self.next_id += 1
        self.roles[label] = role
        return label

    def turn(self, vertex, previous, shift):
        around = self.rotation[vertex]
        return around[(around.index(previous)+shift) % len(around)]

    def route(self, s, t):
        pending = deque([s])
        parent = {s: None}
        while t not in parent:
            curr = pending.popleft()
            for v in self.rotation[curr]:
                if v not in parent:
                    parent[v] = curr
                    pending.append(v)
        path = []
        curr = t
        while curr is not None:
            path.append(curr)
            curr = parent[curr]
        return path[::-1]

    def write(self, s, t):
        s, t = ('bud', s), ('bud', t)
        path = self.route(s, t)
        old = path[1:-1]
        banks = {v: (self.vertex(self.roles[v]), self.vertex(self.roles[v])) for v in old}
        left_fan, right_fan, bridge = [self.vertex('hub') for _ in range(3)]
        redirected = {}
        local = {}
        for i, v in enumerate(old):
            prev, nxt = path[i], path[i+2]
            left, right = banks[v]
            row = self.rotation[v]
            lpart, rpart = between(row, prev, nxt), between(row, nxt, prev)
            for z in lpart:
                redirected[z, v] = left
            for z in rpart:
                redirected[z, v] = right
            lw = [banks.get(prev,(prev,prev))[0], *lpart, banks.get(nxt,(nxt,nxt))[0]]
            rw = [banks.get(nxt,(nxt,nxt))[1], *rpart, banks.get(prev,(prev,prev))[1]]
            if self.roles[v] == 'rail':
                lw.append(left_fan)
                rw.append(right_fan)
            if nxt == t:
                lw[lw.index(t)] = bridge
                rw[rw.index(t)] = bridge
            local[left] = lw
            local[right] = [z for z in rw if z != s]
        for v in old:
            del self.rotation[v]
        for v, row in self.rotation.items():
            self.rotation[v] = [redirected.get((v,z),z) for z in row]
        self.rotation.update(local)
        lrails = [banks[v][0] for v in old if self.roles[v] == 'rail']
        rrails = [banks[v][1] for v in old if self.roles[v] == 'rail']
        self.rotation[left_fan] = lrails
        self.rotation[right_fan] = rrails[::-1]
        self.rotation[bridge] = [lrails[-1], t, rrails[-1]]
        self.rotation[t] = [bridge]
        self.rotation[s] = [lrails[0]]
        return len(lrails)-1

    def undo(self, source):
        s = ('bud', source)
        sl, = self.rotation[s]
        lf = self.turn(sl, s, -1)
        tl = self.turn(lf, sl, -1)
        bridge = self.turn(tl, lf, -1)
        t = self.turn(bridge, tl, 1)
        tr = self.turn(bridge, t, 1)
        rf = self.turn(tr, bridge, -1)
        assert self.roles[t] == 'bud' and rotate(self.rotation[bridge],tl) == [tl, t, tr]
        left = rotate(self.rotation[lf], sl)
        right = rotate(self.rotation[rf], tr)[::-1]
        pairs = []
        for i, (a,b) in enumerate(zip(left,right,strict=True)):
            pairs.append((a,b))
            if i+1 != len(left):
                pairs.append((self.turn(a,lf,-1), self.turn(b,rf,1)))
        merge = {v:a for a,b in pairs for v in (a,b)}
        local = {}
        for i, (a,b) in enumerate(pairs):
            prev = s if i == 0 else pairs[i-1][0]
            nxt = t if i+1 == len(pairs) else pairs[i+1][0]
            lp = s if i == 0 else pairs[i-1][0]
            rp = rf if i == 0 else pairs[i-1][1]
            ln = bridge if i+1 == len(pairs) else pairs[i+1][0]
            rn = bridge if i+1 == len(pairs) else pairs[i+1][1]
            local[a] = [prev, *between(self.rotation[a],lp,ln), nxt,
                        *between(self.rotation[b],rn,rp)]
        for v in [lf,rf,bridge,*merge]:
            del self.rotation[v]
        for v,row in self.rotation.items():
            self.rotation[v] = [merge.get(z,z) for z in row]
        self.rotation.update(local)
        self.rotation[s], self.rotation[t] = [pairs[0][0]], [pairs[-1][0]]
        return t[1]

    def code(self):
        # A rooted oriented traversal. Old internal vertex IDs are immaterial.
        root = ('bud',0)
        ids, pending = {root:0}, deque([(root, self.rotation[root][0])])
        code = []
        while pending:
            v, first = pending.popleft()
            row = rotate(self.rotation[v], first)
            for w in row:
                if w not in ids:
                    ids[w] = len(ids)
                    pending.append((w,v))
            role = v if self.roles[v] == 'bud' else self.roles[v]
            code.append((role, tuple(ids[w] for w in row)))
        return tuple(code)

    def check_disk(self, m):
        seen, marked, faces = set(), [], 0
        for u, row in self.rotation.items():
            for v in row:
                if (u,v) in seen:
                    continue
                p, q = u, v
                buds = []
                while (p,q) not in seen:
                    seen.add((p,q))
                    if self.roles[q] == 'bud':
                        buds.append(q[1])
                    p, q = q, self.turn(q,p,1)
                if buds:
                    marked.append(buds)
                faces += 1
        assert len(marked) == 1 and rotate(marked[0],0) == list(range(2*m))
        assert len(self.rotation)-len(seen)//2+faces == 2


def check(m, sources, targets):
    shape = RouterMap(m)
    codes, lengths = [], []
    for s, t in zip(sources, targets, strict=True):
        codes.append(shape.code())
        lengths.append(shape.write(s, m+t))
        shape.check_disk(m)
    for s, t, old in zip(reversed(sources), reversed(targets), reversed(codes), strict=True):
        assert shape.undo(s) == m+t
        assert shape.code() == old
    return lengths


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=4)
    args = parser.parse_args()
    count = 0
    for n in range(1,args.through+1):
        for s in permutations(range(n)):
            for t in permutations(range(n)):
                check(n,s,t)
                count += 1
    print(f'{count} full schedules inverted')
    print('Six increasing writes:', check(6,range(6),range(6)))
