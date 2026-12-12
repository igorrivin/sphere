"""Compare rooted relative face tables after actually joining each root to the foreign pure leaf."""

from collections import defaultdict

from verify_independent_book_page_cuts import R, assemble_cells
from verify_local_meridian_fan_edits import join


def local_patch(size, rank, extra):
    # Reverse the rail naming from the formula: the input anchor lies at size-1.
    s, anchor, terminal = size - 2, size - 1, size
    old = [(a,"U",j,j+1) for a in ("A","V") for j in range(size)]
    flags = [("A","D",anchor,terminal), ("V","D",anchor,terminal)]
    old += flags
    if extra:
        old.append(("A","D",terminal,"other-seed"))
    tri, _, _ = assemble_cells(old)
    assert tri.isBall()

    def raw_ref(cells, values, tip):
        i, cell = next((i,c) for i,c in enumerate(cells) if set(c)==set(values))
        return i, cell.index(tip), cell
    def side(ref):
        i,f,c = ref
        return tri.tetrahedron(i), c, f

    leaves = [raw_ref(old,(a,"U",rank-1,rank),rank-1) for a in ("A","V")]
    for i,f,_ in leaves:
        tri.tetrahedron(i).unjoin(f)
    assert tri.isValid() and tri.countComponents() == 2
    replaced = {i for i,c in enumerate(old) if "U" in c and c[-2] in range(rank,anchor)}
    replacements = [(a,anchor,j,j-1) for a in ("A","V") for j in range(s,rank,-1)]
    replacements += [(a,anchor,rank,"U") for a in ("A","V")]
    assert len(replaced) == len(replacements)
    rim = {}
    for i in replaced:
        tet, names = tri.tetrahedron(i), old[i]
        for f in range(4):
            adj = tet.adjacentTetrahedron(f)
            if adj is not None and adj.index() in replaced:
                continue
            key = frozenset(names[:f]+names[f+1:])
            if adj is None:
                rim[key] = None
                continue
            p = tet.adjacentGluing(f)
            ref = [names[p.inverse()[j]] for j in range(4)]
            ref[p[f]] = "outside"
            rim[key] = adj, ref, p[f]
            tet.unjoin(f)
    inside = defaultdict(list)
    for cell in replacements:
        tet = tri.newTetrahedron()
        for f in range(4):
            inside[frozenset(cell[:f]+cell[f+1:])].append((tet,cell,f))
    for mark, refs in inside.items():
        if len(refs)==2:
            join(*refs)
        elif rim[mark] is not None:
            join(refs[0],rim[mark])
    for i in sorted(replaced,reverse=True):
        tri.removeTetrahedronAt(i)
    cells = [c for i,c in enumerate(old) if i not in replaced] + replacements
    def ref(mapping, skip):
        return raw_ref(cells,mapping,skip)
    z = rank+1
    for a in ("A","V"):
        i,f,_ = ref((a,anchor,z,rank),z)
        tri.tetrahedron(i).unjoin(f)
    assert all(k.isBall() for k in tri.triangulateComponents()) and tri.countComponents()==3
    for a in ("A","V"):
        old_tet, old_names, old_face = side(ref((a,anchor,rank,"U"),anchor))
        new_tet, new_names, new_face = side(ref((a,anchor,z,rank),anchor))
        left = ["near" if v=="U" else "rim" if v==rank else v for v in old_names]
        right = ["near" if v==rank else "rim" if v==z else v for v in new_names]
        join((old_tet,left,old_face),(new_tet,right,new_face))
    assert all(k.isBall() for k in tri.triangulateComponents()) and tri.countComponents()==2
    front = [ref((a,anchor,s,s-1),s-1) for a in ("A","V")]
    # The foreign leaf's old far end is the original page at station zero.
    far = [ref((a,"U",0,1),1) for a in ("A","V")]
    leaf_cut = [ref((a,"U",rank-1,rank),rank-1) for a in ("A","V")]
    back = [ref((a,anchor,z,rank),z) for a in ("A","V")]
    old_archive = [ref(c,terminal) for c in flags]
    new_patch = [ref((a,anchor,rank,"U"),"U") for a in ("A","V")]
    return tri, front, far, back, leaf_cut, old_archive, new_patch, cells.index(flags[0])


def rooted_table(tri, root, role_faces):
    queue = [(root,tuple(range(4)))]
    seen = {root: (0,queue[0][1])}
    table = []
    for i,frame in queue:
        tet = tri.tetrahedron(i)
        for f in frame:
            adj = tet.adjacentTetrahedron(f)
            if adj is None:
                table.append(None)
                continue
            p = tet.adjacentGluing(f)
            transported = tuple(p[k] for k in frame)
            if adj.index() not in seen:
                seen[adj.index()] = len(queue), transported
                queue.append((adj.index(), transported))
            idx,order = seen[adj.index()]
            table.append((idx,tuple(order.index(k) for k in transported)))
    roles = tuple((seen[i][0],seen[i][1].index(f)) for i,f in role_faces)
    return tuple(table),roles


def paired(size,rank):
    left,right = [local_patch(size,rank,k) for k in (False,True)]
    tri = R.Triangulation3(left[0])
    offset = tri.size()
    tri.insertTriangulation(right[0])
    seams = [[],[]]
    for k,(a,b,ad,bd) in enumerate(((left,right,0,offset),(right,left,offset,0))):
        for (i,f,names),(j,g,others) in zip(a[1],b[2]):
            # The two cone poles and the tip are matched in their parameter roles.
            left_names = [v if v in ("A","V") else "hub" if v==size-1 else "tip" for v in names]
            right_names = [v if v in ("A","V") else "hub" if v=="U" else "tip" for v in others]
            left_names[f],right_names[g] = "outside","outside"
            join((tri.tetrahedron(ad+i),left_names,f),(tri.tetrahedron(bd+j),right_names,g))
            seams[k].append((ad+i,f))
    assert tri.isValid() and tri.countComponents()==2
    assert all(piece.isBall() for piece in tri.triangulateComponents())
    result = []
    with_splice = []
    for k,(a,b,ad,bd) in enumerate(((left,right,0,offset),(right,left,offset,0))):
        # Ordered E_old and E_new patch faces identify the archive corner, receipt
        # and both poles. Supply both oriented terminal half-sockets in addition.
        roles = [(ad+i,f) for p in (a[5],a[6],a[3]) for i,f,_ in p]
        roles += [(bd+i,f) for i,f,_ in b[4]]
        result.append(rooted_table(tri,ad+a[7],roles))
        with_splice.append(rooted_table(tri,ad+a[7],roles+seams[k]))
    return tuple(result),tuple(with_splice)


if __name__ == "__main__":
    size=12
    outcomes,augmented = zip(*(paired(size,r) for r in range(2,size-4)))
    assert len(set(outcomes))==1 and len(set(augmented))==len(augmented)
    print(f"{len(outcomes)} equal-rank choices gave one ordered pair of archive-marked balls; marking the actual splice recovered all {len(augmented)} pairs.")
