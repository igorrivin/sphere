"""Replay the four- and five-strand clocks on all perfect matchings of small progression-free graphs."""

from itertools import islice

from verify_calibrated_dihedral_sphere_covers import check
from verify_unit_annular_dihedral_gates import component_shapes, compose, product_permutation


def involution(size, pairs):
    image = list(range(size))
    for u, v in pairs:
        check(u != v and image[u] == u and image[v] == v, "overlapping transpositions")
        image[u], image[v] = v, u
    return tuple(image)


def inverse(perm):
    result = [0]*len(perm)
    for i, j in enumerate(perm):
        result[j] = i
    return tuple(result)


def twist(rows, start, width, count):
    """Full twist via elementary positive or negative Hurwitz generators."""
    def swap(i, sign):
        a, b = rows[i:i+2]
        if sign > 0:
            rows[i:i+2] = (compose(compose(a,b),inverse(a)), a)
        else:
            rows[i:i+2] = (b, compose(compose(inverse(b),a),b))
    for _ in range(abs(count)*width):
        indices = range(start, start+width-1)
        for i in indices if count>0 else reversed(indices):
            swap(i, count)


def replay(n, offsets, perm, merged, blocks=1):
    sites = n*blocks
    size = 3*sites
    all_strips = [(2*n*k+2*x, 2*n*k+2*((-x) % n)+1)
                  for k in range(blocks) for x in range(n)]
    r = involution(size, [pair for x,pair in enumerate(all_strips) if (-2*x) % n in offsets])
    rest = involution(size, [pair for x,pair in enumerate(all_strips) if (-2*x) % n not in offsets])
    b = tuple([(-u) % (2*sites) for u in range(2*sites)]+list(range(2*sites,size)))
    z = involution(size, ((2*x,2*sites+x) for x in range(sites)))
    edges = {(2*x, 2*y+1) for x,y in enumerate(perm)}
    x_meridian = involution(size, edges)
    clock = tuple([(u+1) % (2*sites) for u in range(2*sites)]+list(range(2*sites,size)))
    h = compose(r, clock)
    if blocks == 1:
        check(h == compose(rest,b), "merged packet product")
    if not merged:
        check(blocks == 1, "multipacket test requires a merged strand")
    first = [z,x_meridian,r,h] if merged else [z,x_meridian,r,rest,b]
    check(product_permutation(first[2:]) == clock,
          "central clock order")
    rows = first.copy()
    if merged:
        for _ in range(3):
            left, right = rows[:2]
            rows[:2] = (compose(compose(left,right),inverse(left)), left)
        check(rows == first, "merging the first two strands changed the tuple")
    used = set()
    for s in range(n):
        r_s = rows[2]
        observed = {(u,r_s[u]) for u in range(0,2*sites,2) if r_s[u] != u}
        target = {((u+2*s) % (2*sites), (v+2*s) % (2*sites))
                  for u,v in all_strips if ((v-1-u)//2) % n in offsets}
        check(observed == target, "incorrect induced matching at current phase")
        active = edges & target
        check(not used & active, "twice-charged handle")
        used.update(active)
        for system in (rows[:3], rows[1:3]):
            shapes = component_shapes(system)
            for _, chi, degrees in shapes:
                degrees = tuple(degrees)
                if chi == 1:
                    allowed = (1,3,6) if len(system) == 3 else (1,2,4)
                    check(degrees in [(d,) for d in allowed], "inactive lift degree")
                else:
                    check(chi == 0, "positive genus in a local supporting piece")
                    expected = (1,2) if len(system) == 3 else (1,1)
                    check(degrees == expected, "incorrect annulus boundary profile")
            check(sum(chi == 0 for _,chi,_ in shapes)==len(active), "annulus number")
        previous = rows.copy()
        twist(rows,0,3,6)
        twist(rows,1,2,-4)
        check(rows == previous, "gate fails to lift")
        twist(rows,2,len(rows)-2,2)
    check(rows == first and used == edges, "time return or unique handle cancellation failed")


def lifted_matchings(n, blocks, offsets):
    sites = n*blocks
    neighbours = [set() for _ in range(sites)]
    for block in range(blocks):
        for x in range(n):
            if (-2*x) % n not in offsets:
                continue
            for s in range(n):
                u = (block*n+x+s) % sites
                v = (block*n+(-x) % n+s) % sites
                neighbours[u].add(v)
    check(all(len(row)==len(offsets) for row in neighbours), "cover is not regular")

    def fill(prefix, used):
        if len(prefix)==sites:
            yield prefix
            return
        for v in sorted(neighbours[len(prefix)]-used):
            yield from fill((*prefix,v),used | {v})
    yield from fill((),set())


def main():
    cases = 0
    for n, offsets in ((5,{0,1}), (7,{0,1,3}), (11,{0,1,3})):
        check(all(u==v or (2*w-u-v) % n for u in offsets for v in offsets for w in offsets),
              "progression in offset set")
        def extend(prefix, used):
            if len(prefix) == n:
                yield prefix
                return
            x = len(prefix)
            for d in sorted(offsets):
                y = (x+d) % n
                if y not in used:
                    yield from extend((*prefix,y),used | {y})
        count = 0
        for perm in extend((),set()):
            replay(n,offsets,perm,merged=False)
            replay(n,offsets,perm,merged=True)
            count += 1
        print(f"n={n}, {count} perfect matchings, {48*n}/{56*n} four/five-strand braid crossings per matching")
        cases += count
    for n, blocks, offsets in ((5,2,{0,1}), (7,2,{0,1,3}), (5,3,{0,1})):
        checked = 0
        for perm in islice(lifted_matchings(n,blocks,offsets), 40):
            replay(n, offsets, perm, merged=True, blocks=blocks)
            checked += 1
        check(checked > 0, "expected a matching in a regular graph")
        print(f"n={n}, p={blocks}, {checked} multi-block returns")
    print(f"{cases} single-block matchings passed on both braids")


if __name__ == "__main__":
    main()
