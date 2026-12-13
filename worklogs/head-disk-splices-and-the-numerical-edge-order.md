# The numerical edge order after shortening the meridian disks

Let $Y$ be the full subcomplex of a registered connector sphere on the vertices other than $G$ and the chronological filling centres. The material edge $qv$ is unique. Consider adjoining one abstract triangular disk $F_i$ along the three true edges of the cap head $q,A_i,v,q$. These are simple three-edge loops in $Y$. The ability to embed all the disks while prescribing the cyclic order on $qu$ can be tested without fixing the individual planar embeddings of the old vertex links.

## A disk at the end of a thickened edge

In an embedding in a three-manifold, take a regular-neighbourhood ball of the edge $qv$, including its endpoints. The face directions on its boundary sphere can be described by removing the $qv$ directions from the two endpoint links and splicing the two remaining half-edges for each triangular face on $qv$. The splice runs along the tube of the regular neighbourhood. In particular $qvD_i$ connects the $qD_i$ direction on the $q$ side to the $vD_i$ direction on the $v$ side. The new face $F_i$ connects the $vA_i$ direction to the $qA_i$ direction. This statement is necessary in any embedding, including ones with completely different rotations at other edges.

Remove a small open disk about the remaining $qu$ direction on the $q$ side of this sphere. On the boundary of the resulting disk the numerical ports $quD_i$ and $quB_j$ occur in the prescribed $qu$ order, up to reversal. Inside the disk take the following path for row $i$.

1. From the $quD_i$ port follow its link edge to the $qD_i$ direction and cross the splice for $qvD_i$.
2. Use the link edge of $vD_iA_i$ to reach the $vA_i$ direction. Cross the splice for $F_i$.
3. Use the link edge of $qA_iB_{\pi(i)}$ to reach $qB_{\pi(i)}$ and then the numerical port $quB_{\pi(i)}$.

Every interior vertex direction of this path has a private station $D_i,A_i$ or $B_{\pi(i)}$ as its other endpoint. The paths for distinct rows are therefore pairwise disjoint. If the prescribed numerical order is $D_1,\ldots,D_n,B_1,\ldots,B_n$, this forces $\pi(i)=n+1-i$. Indeed, any two pairs with $i<i'$ and $\pi(i)<\pi(i')$ have alternating endpoints on the boundary. Two such paths must intersect in the disk. The obstruction also applies when additional germs can occupy arbitrary gaps in the numerical order.

## The characteristic triangles and a relative collapse

Use zero-based indexing in the native table. Write $d$ and $b$ for the stock positions of $D_i$ and $B_{\pi(i)}$, and $s$ for the first of the 64 new structural tetrahedra of this write. The five original faces in the path have the following physical representatives as tetrahedron and opposite corner.

| Face | Representative |
| --- | --- |
| $quD_i$ | $(8d,1)$ |
| $qvD_i$ | $(8d+2,0)$ |
| $vD_iA_i$ | $(s+22,0)$ |
| $qA_iB_{\pi(i)}$ | $(s+1,1)$ |
| $quB_{\pi(i)}$ | $(8b,1)$ |

The two remaining directions come from edge $(1,2)$ in the second and third tetrahedra of the first bank of the cap, whose material labels are respectively $q,A_i$ and $A_i,v$. These are the directions in the attaching loop of $F_i$. The face table agrees at the physical edge of every successive incidence, including the two subpaths ending at $F_i$. The five faces lie in the fixed station and packet charts. Their marked directions persist under later surgeries along faces containing $G$. [Fixed connector packet](connector_three_packet_replacement.py) · [Registered cap construction](verify_pairing_loops_on_the_gu_rim.py)

There is an elementary collapse that removes this particular obstruction when the numerical decoder can be changed. The true edge $A_iB_{\pi(i)}$ has degree two in the ambient sphere. Its two incident tetrahedra are the two $qGA_iB_{\pi(i)}$ tetrahedra of the original pillow, and its two incident triangular faces are $qA_iB_{\pi(i)}$ and $GA_iB_{\pi(i)}$. In $Y$ only the first triangle survives. The new $F_i$ does not contain $A_iB_{\pi(i)}$. Removing $qA_iB_{\pi(i)}$ with its free edge $A_iB_{\pi(i)}$ therefore preserves the homotopy type, before or after adjoining the $F_i$. The $n$ free pairs are disjoint as cells, so they can all be removed. Both edges from $u$ to the midpoint $z_i$ survive this operation, as required for the separate [two-occurrence decoder](independent-pairing-loops-on-the-gu-rim.md). Planarity of the one-edge splice is a local necessary condition. A sphere construction after the collapse still requires compatible rotations at all retained edges and the intended order at the reading edge.
