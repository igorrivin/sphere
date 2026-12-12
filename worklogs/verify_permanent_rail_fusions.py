"""Exercise persistent polygon fusions and genuine native threshold disks."""

from itertools import pairwise
from random import Random

from verify_independent_book_page_cuts import FaceTable, assemble_cells


def reversed_list(roots):
    def mirror(a):
        return None if a is None else (mirror(a[1]), mirror(a[0]))
    return [mirror(a) for a in reversed(roots)]


def chart(roots):
    lateral, ends = [], [0]

    def descend(subtree, start):
        if subtree is None:
            return start + 1
        mid = descend(subtree[0], start)
        end = descend(subtree[1], mid)
        lateral.append((start, mid, end))
        return end

    for r in roots:
        ends.append(descend(r, ends[-1]))
    lateral.extend((-1, a, b) for a,b in pairwise(ends))
    assert len(lateral) == ends[-1]
    return lateral, ends


def read(lateral, length):
    roots = sorted((a,b) for u,a,b in lateral if u == -1)
    assert roots[0][0] == 0 and roots[-1][1] == length
    splits = {(a,b): c for a,c,b in lateral if a >= 0}

    def inside(a, b):
        if b == a + 1:
            return None
        c = splits.pop((a,b))
        return inside(a,c), inside(c,b)

    result = [inside(a,b) for a,b in roots]
    assert not splits and all(b == c for (_,b),(c,_) in pairwise(roots))
    return result


def native_cut(lateral, length, t):
    cells = [(-2,*tri) for tri in lateral]
    cells += [(-3,-2,i,i+1) for i in range(length)]
    tri, witnesses, _ = assemble_cells(cells)
    assert tri.isBall()
    table = FaceTable(tri, witnesses)
    pairs = []
    for f in ((-1,-2,t),(-3,-2,t)):
        (i,j,_), = table.lookup(f)
        tet = tri.tetrahedron(i)
        pairs.append((i,j,tet.adjacentTetrahedron(j).index(),tet.adjacentGluing(j)))
    for i,j,_,_ in pairs:
        tri.tetrahedron(i).unjoin(j)
    parts = tri.triangulateComponents()
    assert len(parts) == 2 and all(p.isBall() for p in parts)
    for i,j,u,p in pairs:
        tri.tetrahedron(i).join(j, tri.tetrahedron(u), p)
    assert tri.isBall()


def main():
    rng = Random(3319)
    cuts = captures = 0
    for _ in range(12):
        donors = [[[None]*rng.randrange(7, 12)] for _ in range(16)]
        while len(donors) > 1:
            next_generation = []
            for a, b in zip(donors[::2], donors[1::2]):
                output = []
                for left, right in zip(a, b):
                    right = reversed_list(right)
                    rank = len(left)-1
                    all_roots = left + right
                    old_disk, old_ends = chart(all_roots)
                    old_join = old_ends[rank+1]
                    mark = rng.randrange(4) != 0
                    if mark:
                        all_roots[rank:rank+2] = [(left[-1],right[0])]
                    disk, ends = chart(all_roots)
                    if mark:
                        aa,cc,bb = old_ends[rank:rank+3]
                        assert set(old_disk) - set(disk) == {(-1,aa,cc),(-1,cc,bb)}
                        assert set(disk) - set(old_disk) == {(aa,cc,bb),(-1,aa,bb)}
                        captures += 1
                    j = rng.randrange(max(1, len(all_roots)//4),
                                      min(len(all_roots), (3*len(all_roots))//4+1))
                    native_cut(disk, ends[-1], ends[j])
                    outputs = [all_roots[:j], reversed_list(all_roots[j:])]
                    replay = outputs[0] + reversed_list(outputs[1])
                    recovered = read(chart(replay)[0], ends[-1])
                    if mark:
                        recovered[rank:rank+1] = recovered[rank]
                    assert read(old_disk, ends[-1]) == recovered
                    assert chart(recovered)[1][rank+1] == old_join
                    output.extend(outputs)
                    cuts += 1
                next_generation.append(output)
            donors = next_generation
    print(f"{cuts} native threshold cuts across four-level donor hierarchies, "
          f"{captures} zero-cost marked fusions recovered")


if __name__ == '__main__':
    main()
