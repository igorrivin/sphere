# The old far seam in a homogeneous rotated interval

The [relative fan rotation](writing-a-rank-edge-and-cutting-its-hidden-carriers.md) leaves a material receipt from the old archive corner to the selected tip. In the swapped lateral registration, the archive copy of that tip becomes the penultimate vertex of the new near end. This identifies the selected tip as a **vertex**. Its former numerical rank also depends on where the old far seam falls in the new rail. For two homogeneous input rails, an entire interval of simultaneous changes to the two ranks gives the same pair of output balls, including their products, named archive cells and receipts.

## The relative cell table

Write \(Q=AUV\) for the two-edge binding. Give the input rail the order \(T,C,s_0,\ldots,z,x,\ldots,F\). The old near anchor is \(C\), the selected station is \(x\), its predecessor is \(z\), and the old far end is \(F\). Use interior choices with \(s_0,z,x\) distinct. Assume the only attachment to the homogeneous \(Q*I\) comes through the two-triangle lateral patch on the edge \(TC\). Any additional data connected elsewhere on the rail require their own accounting.

In the central polygon of the root-side sector, each of its two cones has a summand over \(CUx\) and one over each triangle \(Cs_js_{j+1}\) between \(s_0\) and \(x\). Detach the latter cones along \(ACx,VCx\). This splits the occurrences of \(A,V,C,x\) into copies in the two separated pieces. In the detached ball the binding is now \(A C_{\rm clean} V\), and the rail is \([s_0,\ldots,z,x_{\rm clean}]\). Attach the two triangles on its terminal **rail edge** \([z,x_{\rm clean}]\) to the two archive triangles on \([x_{\rm opaque},U_{\rm old}]\), with \(x_{\rm opaque}\mapsto z\) and \(U_{\rm old}\mapsto x_{\rm clean}\). The two original cones on \(CUx\) are still on the archive side. Its edge \(C_{\rm opaque}x_{\rm opaque}\) has a known location there. The topology, attachment and named simplex roles of this archive extension are independent of the number of clean rail edges strictly before \(z\). In particular its named endpoint is always at the same place in the output, one vertex before the near terminal. These are the explicit identifications in the `detach_and_register` check. [Native relative table](verify_outer_pole_rank_receipt.py)

On the other side of the original rank cut, the pure foreign leaf remains a join with its suffix interval. Glue the root's end page at \(s_0\) to the foreign leaf's old far end page. With either fixed permitted orientation, the union of the two joins on the two sides is the join of the common binding with their concatenated rail. This is equality of the simplicial cell tables after renaming the vertices along the interval. The internal page at the gluing has the same incidences as every other interior page in that product.

## A common translation gives identical outputs

For donor \(i\) let \(n_i\) be the distance from \(s_{0,i}\) to the far end in rail edges and \(r_i\) the distance from \(s_{0,i}\) to its cut. The detached root contains \(r_i\) rail edges. The foreign leaf contributes \(n_j-r_j\). Thus the two outgoing rail lengths, in the roles of the two central archives, are

\[
         r_1+n_2-r_2,\qquad r_2+n_1-r_1.
\]

Fixed near-end margins change the input-to-output stock convention by constants. They leave these geometric rail lengths and the common-translation identity intact. For any integer \(d\) keeping both cuts in the interior regime, replace \((r_1,r_2)\) by \((r_1+d,r_2+d)\). Both output rails have their old lengths. For each daughter take the identity on the old opaque material, the role-preserving map on the two archived cones, and the order-preserving map on the homogeneous output rail fixing its binding and endpoints. The last map sends the new penultimate vertex to the corresponding penultimate vertex. The maps therefore agree on the lateral attachment. They also agree with the prescribed old chart at the outer poles and on the enlarged disk carrying the receipt. This gives a simplicial isomorphism of the marked daughter balls, and it extends across any subsequent product built solely from these named disks. The old interior seam changes position under this comparison precisely because its page is not marked.

In particular when \(n_1=n_2=n\) and \(r_1=r_2\), every common choice in the permitted interior band gives the *same* two outputs under these markings. For arbitrary stocks only the difference of the two choices enters the lengths. Knowing the two stock sizes, the whole exterior archive, and which copies of \(C,x,z\) are involved does not resolve this ambiguity.

The [paired face-table verifier](verify_swapped_foreign_leaf_collision.py) uses two width-12 rails with different opaque fillings. It constructs both actual crossed gluings for every common rank from 2 through 7. All six runs have identical pairs of flag-rooted facet tables including the old exterior, enlarged archive patch, receipt and both half-sockets. Supplying the two true splice faces distinguishes all six runs.

## Iterating with fixed registrations

Consider a prescribed merger tree and slot registrations independent of the actual ranks. Start with fixed seed opaque cores and homogeneous rails, allow arbitrary private lengths, and assume every operation returns exactly the form above. Allow also a finite list of local templates, selected by at most a constant number of bits per slot operation. Disk and product triangulations here are functions of the marked opaque charts, these bits, and the known registrations. They never select an interior page of an otherwise homogeneous rail as an additional gluing site.

Inductively one can construct the **relative opaque core alone** from the seed cores by applying the bounded archive extensions and product instructions. All remaining tetrahedra are identified once the outgoing rail length in each slot is supplied, since its only attachment is the fixed terminal lateral patch. This is a statement about isomorphism types, so it allows otherwise unmarked tetrahedra and vertices to be renamed. In particular two histories with the same local template bits and the same final stock vector give isomorphic marked output. With \(M\) slot operations, \(K\) terminal slots and maximum final length \(B\), their number of marked outputs is at most

\[
                       c^M(B+1)^K.
\]

There is also a direct bound from total final rail mass \(J\), valid with unbounded individual lengths. All nonnegative length vectors of total at most \(J\) have count \(\binom{J+K}{K}\le 2^{J+K}\). Hence even before supplying the template bits the final lengths hold only \(O(J+K)\) bits. A variable slot registration may itself carry information. This proof fixes that registration and does not assert that arbitrary labelled leaves are recoverable or that variable registrations are cheap.

Finite local labels on the collapsed output can store at most \(O(N)\) additional bits on \(N\) tetrahedra. The same holds for at most \(O(N)\) independent bounded-size local decorations on \(O(N)\) specified flags, even if an ordered list is allowed at each flag. Encode the lengths by stars and bars and the decoration types by a fixed alphabet. This observation applies when forgetting the decorations recovers the collapsed template and supplying those flag lists reconstructs the decorated result. A material edge joining a known archive event to an independently recoverable old rail location, or an attachment incident with several distinct parts of the core, is outside those hypotheses. A retained seam or an extra pointer with such an incidence would change the inverse problem.
