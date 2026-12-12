"""Repeatedly divide and rejoin bare curtain banks, then read all seam incidences from one terminal."""

from collections import Counter, defaultdict
from itertools import combinations, pairwise
from random import Random

from verify_renewable_outer_pole_disk import mate
from verify_staggered_two_lane_book import NamedBall, join


def refs_on(ball, names):
    target = frozenset(names)
    return [(i, j, ball.cells[i]) for i, j, key in ball.facets() if key == target]


def actual_edge(tri, ref, a, b):
    i, _, names = ref
    return tri.tetrahedron(i).edge(names.index(a), names.index(b))


def actual_face(tri, ref):
    i, f, _ = ref
    return tri.tetrahedron(i).triangle(f)


def cap_flag(ball, i, omit):
    return i, ball.cells[i].index(omit), ball.cells[i]


def cap_station(ball, i):
    tip, = [n for n in ball.cells[i] if n not in ("A", "C", "T")]
    return tip


def read_banks(ball, terminal):
    tri = ball.tri
    banks = []
    left = terminal
    seen = set()
    while left is not None:
        assert left not in seen
        seen.add(left)
        start = cap_station(ball, left)
        curtain = cap_flag(ball, left, start)
        assert not actual_face(tri, curtain).isBoundary()
        right = mate(tri, curtain)[0]
        end = cap_station(ball, right)
        banks.append((start, end, left, right))
        side = cap_flag(ball, right, "C")  # AT-end, distinct from the curtain.
        other = tri.tetrahedron(side[0]).adjacentTetrahedron(side[1])
        left = None if other is None else other.index()
    return banks


def inspect(ball, terminal, order):
    tri = ball.tri
    banks = read_banks(ball, terminal)
    assert [(a, b) for a, b, _, _ in banks] == list(pairwise(order))
    carriers = []
    binding = []
    shared = []
    for a,b,start,end in banks:
        c = cap_flag(ball, start, a)
        edge = actual_edge(tri, c, "A", "C")
        assert not edge.isBoundary() and edge.degree() == (b-a)+2
        carriers.append(edge.index())
        binding.append(tuple(actual_edge(tri, c, i, j).index() for i,j in (("A","T"),("T","C"))))
        shared.append(actual_face(tri, c).index())
        assert actual_face(tri, c) == actual_face(tri, cap_flag(ball, end, b))
    assert len(set(carriers)) == len(set(shared)) == len(banks)
    assert len(set(binding)) == 1
    edge_at = tri.edge(binding[0][0])
    assert edge_at.isBoundary() and edge_at.degree() == 2*len(banks)
    return banks


def check_disk(tri, refs):
    es = Counter()
    for i,f,_ in refs:
        tet = tri.tetrahedron(i)
        assert tet.adjacentTetrahedron(f) is not None
        for a,b in combinations([v for v in range(4) if v!=f],2):
            es[tet.edge(a,b).index()] += 1
    assert sorted(es.values()) == [1]*5+[2]*2
    assert all(tri.edge(e).isBoundary() == (n==1) for e,n in es.items())


def split_and_weld(ball, order, terminal, w):
    tri = ball.tri
    initial = tri.size()
    banks = inspect(ball,terminal,order)
    a,_,left,right = next(bank for bank in banks if bank[0] < w < bank[1])
    page = [cap_flag(ball,left,a), refs_on(ball,("A","C",w))[0],
            refs_on(ball,("V","C",w))[0]]
    check_disk(tri,page)
    banks_of_faces = [(ref,mate(tri,ref)) for ref in page]
    for i,f,_ in page:
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents()==2
    assert all(k.isBall() for k in tri.triangulateComponents())
    halves = []
    for anchor in (left,right):
        comp = tri.tetrahedron(anchor).component().index()
        own = [next(ref for ref in pair if tri.tetrahedron(ref[0]).component().index()==comp)
               for pair in banks_of_faces]
        cell = ("A","C","T",w)
        new = tri.newTetrahedron()
        ball.cells.append(cell)
        for i,f,names in own[:2]:
            target = next(k for k,c in enumerate(cell) if c not in names[:f]+names[f+1:])
            join((tri.tetrahedron(i),names,f),(new,cell,target))
        halves.append([cap_flag(ball,new.index(),"C"),cap_flag(ball,new.index(),"A"),own[2]])
    assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
    for left_ref,right_ref in zip(*halves):
        i,f,one=left_ref
        j,g,two=right_ref
        join((tri.tetrahedron(i),one,f),(tri.tetrahedron(j),two,g))
    assert tri.isValid() and tri.isBall() and tri.size()==initial+2
    order.append(w)
    order.sort()
    after = inspect(ball,terminal,order)
    for first,last,left_cap,right_cap in banks:
        if first != a:
            assert (first,last,left_cap,right_cap) in after
    # The new seam has the standard three faces, and its cap remembers w.
    regs = halves[0]
    check_disk(tri,regs)


def run(length, seed):
    line=list(range(length+1))
    ball=NamedBall([(a,"C",l,r) for a in ("A","V") for l,r in pairwise(line)])
    left=ball.layer(("A","C","T",0),[("A","C",0)])
    ball.layer(("A","C","T",length),[("A","C",length),("A","C","T")])
    order=[0,length]
    ranks=line[1:-1]
    rng=Random(seed)
    rng.shuffle(ranks)
    for w in ranks:
        split_and_weld(ball,order,left,w)
    # An old seam remains removable after every later split.
    banks=read_banks(ball,left)
    for b in (1,length//2,length-1):
        end=banks[b-1][3]
        seam=[cap_flag(ball,end,"C"),cap_flag(ball,end,"A"),refs_on(ball,("V","C",b))[0]]
        check_disk(ball.tri,seam)
        test=type(ball.tri)(ball.tri)
        for i,f,_ in seam:
            test.tetrahedron(i).unjoin(f)
        assert test.isValid() and test.countComponents()==2
        assert all(k.isBall() for k in test.triangulateComponents())
    return len(ranks)


def enclosing_groups():
    line = list(range(14))
    ball = NamedBall([(a,"C",l,r) for a in ("A","V") for l,r in pairwise(line)])
    first = ball.layer(("A","C","T",0),[("A","C",0)])
    ball.layer(("A","C","T",13),[("A","C",13),("A","C","T")])
    order = [0,13]
    for w in (4,10,7,2):
        split_and_weld(ball,order,first,w)
    parents = []
    old = "T"
    for g in ("G","H","J"):
        using = ball.layer(("A",old,g,0),[("A",old,0)])
        ball.layer(("A",old,g,13),[("A",old,13),("A",old,g)])
        parents.append((using,old,g))
        old = g
    for w in (2,5,10):
        bare = w not in order
        if bare:
            a,b = next((a,b) for a,b in pairwise(order) if a<w<b)
            cap = next(i for i,c in enumerate(ball.cells)
                       if set(c)=={"A","T","C",a} and
                       cap_station(ball,mate(ball.tri,cap_flag(ball,i,a))[0])==b)
            page = [cap_flag(ball,cap,a),refs_on(ball,("A","C",w))[0],
                    refs_on(ball,("V","C",w))[0]]
        else:
            page = [refs_on(ball,(a,b,w))[0] for a,b in (("A","T"),("T","C"),("C","V"))]
        page += [cap_flag(ball,i,0) for i,old,g in parents]
        t = type(ball.tri)(ball.tri)
        counts = Counter()
        for i,f,_ in page:
            tet = t.tetrahedron(i)
            for a,b in combinations([x for x in range(4) if x!=f],2):
                counts[tet.edge(a,b).index()] += 1
        assert sorted(counts.values()) == [1]*8+[2]*5
        assert all(t.edge(e).isBoundary() == (d==1) for e,d in counts.items())
        for i,f,_ in page:
            t.tetrahedron(i).unjoin(f)
        assert t.isValid() and t.countComponents()==2
        assert all(k.isBall() for k in t.triangulateComponents())


def archive_selects_splice(size, rank):
    # The previous native fixture returns the actual root and the separate old
    # leaf, including the two opaque archive triangles and the four free ends.
    from verify_swapped_foreign_leaf_collision import local_patch, rooted_table
    def prepare(mask):
        tri, front, far, back, leaf_cut, old_e, new_e, root = local_patch(size,rank,mask)
        def finish(first, last):
            caps=[]
            for ends in (first,last):
                i,f,raw=ends[0]
                old_face=[v for k,v in enumerate(raw) if k!=f]
                center = size-1 if size-1 in old_face else "U"
                renamed=["A" if v=="A" else "C" if v==center else "tip" for v in raw]
                renamed[f]="outside"
                cell=("A","C","T","tip")
                tet=tri.newTetrahedron()
                join((tri.tetrahedron(i),renamed,f),(tet,cell,2))
                caps.append(tet.index())
            sep=("A","C","T","tip")
            join((tri.tetrahedron(caps[0]),sep,3),(tri.tetrahedron(caps[1]),sep,3))
            windows=[]
            for cap,outside in zip(caps,(first,last)):
                i,f,raw=outside[1]
                old_face=[v for k,v in enumerate(raw) if k!=f]
                center=size-1 if size-1 in old_face else "U"
                row=["V" if v=="V" else "C" if v==center else "tip" for v in raw]
                row[f]="outside"
                windows.append([(cap,1,sep),(cap,0,sep),(i,f,row)])
            return windows
        nearroot,joinroot=finish(back,front)
        foreign,cutend=finish(far,leaf_cut)
        assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
        return tri, nearroot,joinroot,foreign,cutend,old_e,new_e,root

    left,right=prepare(False),prepare(True)
    tri=type(left[0])(left[0])
    offset=tri.size()
    tri.insertTriangulation(right[0])
    result=[]
    for a,b,ad,bd in ((left,right,0,offset),(right,left,offset,0)):
        for (i,f,frame),(j,g,other) in zip(a[2],b[3]):
            join((tri.tetrahedron(ad+i),frame,f),(tri.tetrahedron(bd+j),other,g))
    assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
    for a,b,ad,bd in ((left,right,0,offset),(right,left,offset,0)):
        outer, near = a[1][0], a[6][0]
        # Only the archive extension and the NEW OUTER terminal frame are known here.
        i,f,_=near
        x=tri.tetrahedron(ad+i).vertex(f).index()
        i,f,names=outer
        tet=tri.tetrahedron(ad+i)
        assert tet.vertex(names.index("tip")).index()==x
        unseen_seam_tet=tet.adjacentTetrahedron(names.index("tip"))
        across=tet.adjacentGluing(names.index("tip"))
        bank_tip=unseen_seam_tet.vertex(across[names.index("tip")]).index()
        assert bank_tip != x
        # Validate the direction against the actual far splice. Exclude this
        # seam from the canonical output annotations below.
        seam_ref=a[2][0]
        assert tri.tetrahedron(ad+seam_ref[0])==unseen_seam_tet
        expected_actual=tri.tetrahedron(ad+seam_ref[0]).vertex(seam_ref[2].index("tip")).index()
        assert bank_tip==expected_actual
        known=[(ad+i,f) for p in (a[5],a[6],a[1]) for i,f,_ in p]
        known.extend((bd+i,f) for i,f,_ in b[4])
        result.append(rooted_table(tri,ad+a[7],known))
    return tuple(result)


def fixed_length_group(start,end,depth):
    line=list(range(start,end+1))
    ball=NamedBall([(a,"C",l,r) for a in ("A","V") for l,r in pairwise(line)])
    left=ball.layer(("A","C","T",start),[("A","C",start)])
    ball.layer(("A","C","T",end),[("A","C",end),("A","C","T")])
    old="T"
    layers=[]
    for level in range(depth):
        g=("middle",level)
        cap_a=ball.layer(("A",old,g,start),[("A",old,start)])
        cap_c=ball.layer(("C",old,g,start),[("C",old,start),(old,g,start)])
        ball.layer(("A",old,g,end),[("A",old,end),("A",old,g)])
        ball.layer(("C",old,g,end),[("C",old,end),(old,g,end),("C",old,g)])
        assert ball.tri.isValid() and ball.tri.isBall()
        buried=ball.tri.tetrahedron(cap_a).vertex(ball.cells[cap_a].index(old))
        assert not buried.isBoundary()
        layers.append((old,g,[cap_flag(ball,i,start) for i in (cap_a,cap_c)]))
        old=g
    return ball,left,layers,old


def compress_normalization(cut, sources, first_middle, layers, w, inner_page):
    tri=type(cut)(cut)
    old={i for i,_ in sources}
    boundary={}
    for i,cell in sources:
        tet=tri.tetrahedron(i)
        for f in range(4):
            adj=tet.adjacentTetrahedron(f)
            if adj is not None and adj.index() in old:
                continue
            key=frozenset(cell[:f]+cell[f+1:])
            if adj is None:
                boundary[key]=None
                continue
            p=tet.adjacentGluing(f)
            other=[cell[p.inverse()[k]] for k in range(4)]
            other[p[f]]="external"
            boundary[key]=(adj,other,p[f])
            tet.unjoin(f)
    chain=[first_middle, *(g for _,g,_ in layers)]
    apex=chain[-1]
    rim=[w,*chain[:-1]]
    new_cells=[(a,apex,u,v) for a in ("A","C") for u,v in pairwise(rim)]
    assert len(new_cells)==len(sources)
    first=tri.size()-len(old)
    pairs=defaultdict(list)
    for cell in new_cells:
        tet=tri.newTetrahedron()
        for f in range(4):
            pairs[frozenset(cell[:f]+cell[f+1:])].append((tet,cell,f))
    assert {key for key,refs in pairs.items() if len(refs)==1}==set(boundary)
    for key,refs in pairs.items():
        if len(refs)==2:
            join(*refs)
        elif boundary[key] is not None:
            join(refs[0],boundary[key])
    for i in sorted(old,reverse=True):
        tri.removeTetrahedronAt(i)
    assert tri.isValid() and all(k.isBall() for k in tri.triangulateComponents())
    shortcut=[]
    for a in ("A","C"):
        n=next(k for k,cell in enumerate(new_cells) if set(cell)=={a,apex,w,first_middle})
        cell=new_cells[n]
        shortcut.append((first+n,cell.index(w),cell))
    faces=[*inner_page,*shortcut]
    counts=Counter()
    for i,f,labels in faces:
        tet=tri.tetrahedron(i)
        assert tet.adjacentTetrahedron(f) is not None
        for a,b in combinations([k for k in range(4) if k!=f],2):
            counts[tet.edge(a,b).index()]+=1
    assert sorted(counts.values())==[1]*5+[2]*5
    assert all(tri.edge(e).isBoundary()==(v==1) for e,v in counts.items())
    for i,f,_ in faces:
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents()==3
    assert all(k.isBall() for k in tri.triangulateComponents())


def unequal_group_depths():
    left=fixed_length_group(0,7,3)
    right=fixed_length_group(7,15,1)
    combined=type(left[0].tri)(left[0].tri)
    offset=combined.size()
    combined.insertTriangulation(right[0].tri)
    for e in (("A","middle"),("middle","C"),("C","V")):
        glue=[]
        for (ball,_,_,middle),shift in ((left,0),(right,offset)):
            names=[middle if v=="middle" else v for v in e] + [7]
            i,f,frame=refs_on(ball,names)[0]
            assert ball.tri.tetrahedron(i).adjacentTetrahedron(f) is None
            mapped=["middle" if v==middle else v for v in frame]
            mapped[f]="outside"
            glue.append((combined.tetrahedron(i+shift),mapped,f))
        join(*glue)
    assert combined.isValid() and combined.isBall()
    for (ball,cap,layers,middle),shift,w in ((left,0,3),(right,offset,11)):
        lower=[cap_flag(ball,cap,cap_station(ball,cap)),refs_on(ball,("A","C",w))[0],
               refs_on(ball,("C","V",w))[0]]
        page=lower.copy()
        for old,g,faces in layers:
            page.extend(faces)
        full=[(i+shift,f,names) for i,f,names in page]
        counters=Counter()
        for i,f,_ in full:
            tet=combined.tetrahedron(i)
            for a,b in combinations([k for k in range(4) if k!=f],2):
                counters[tet.edge(a,b).index()]+=1
        assert sorted(counters.values())==[1]*5+[2]*(2+3*len(layers))
        assert all(combined.edge(k).isBoundary()==(n==1) for k,n in counters.items())
        cut=type(combined)(combined)
        copies=[(ref,mate(combined,ref)) for ref in full]
        for i,f,_ in full:
            cut.tetrahedron(i).unjoin(f)
        assert cut.isValid() and cut.countComponents()==2
        initial=cut.size()
        all_sources = {}
        for comp in (0,1):
            built=[]
            own=[next(r for r in pair if cut.tetrahedron(r[0]).component().index()==comp)
                 for pair in copies]
            def add(cell, refs, cut=cut, built=built):
                new=cut.newTetrahedron()
                built.append((new.index(),cell))
                for i,f,names in refs:
                    oldnames=names[:f]+names[f+1:]
                    missing=next(k for k,v in enumerate(cell) if v not in oldnames)
                    join((cut.tetrahedron(i),names,f),(new,cell,missing))
                return {frozenset(cell[:f]+cell[f+1:]):(new.index(),f,cell)
                        for f in range(4) if new.adjacentTetrahedron(f) is None}
            free=add(("A","C","T",w),own[:2])
            for level,(old,g,_) in enumerate(layers):
                fa,fc=own[3+2*level:5+2*level]
                a=add(("A",old,g,w),[fa,free[frozenset(("A",old,w))]])
                c=add(("C",old,g,w),[fc,free[frozenset(("C",old,w))],a[frozenset((old,g,w))]])
                free={**a,**c}
            all_sources[comp]=built[1:]
            assert frozenset(("A",middle,w)) in free and frozenset(("C",middle,w)) in free
        assert cut.isValid() and cut.size()==initial+2+4*len(layers)
        assert all(k.isBall() for k in cut.triangulateComponents())
        if len(layers)>=2:
            refs=[cap_flag(ball,cap,cap_station(ball,cap)),refs_on(ball,("A","C",w-1))[0],
                  refs_on(ball,("C","V",w-1))[0]]
            inner=[(i+shift,f,labels) for i,f,labels in refs]
            cc=cut.tetrahedron(inner[1][0]).component().index()
            compress_normalization(cut,all_sources[cc],"T",layers,w,inner)


if __name__ == "__main__":
    total=sum(run(length,seed) for length,seed in ((9,2),(23,13),(41,37)))
    print(f"{total} material bank subdivisions and joins, with one-flag bank decoding and nine later seam inverses.")
    enclosing_groups()
    print("Two old seams and one ordinary rank remained proper through three enclosing groups.")
    paired = [archive_selects_splice(12,r) for r in range(2,8)]
    assert len(set(paired)) == len(paired)
    print("The opaque archive located every previously unmarked far splice; all six paired ranks were distinguished.")
    unequal_group_depths()
    print("Joined depth 3 to depth 1 on three faces, cut and normalized each operand on the same outer binding.")
    print("After the depth-three cut, a relative fan rotation shortened the next proper cut from nine triangles to five.")
