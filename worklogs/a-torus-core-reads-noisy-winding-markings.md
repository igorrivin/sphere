# One torus core reads knot partners through errors in both winding numbers

A sequence of \(m\) changes of coordinates on nested Heegaard tori in \(S^3\) supplies \(m\) distinguishable weights. A link component can go backwards across those tori, knot itself, or cross a torus in arbitrarily many places. Its ordinary linking number with the inner core adds its contributions at all levels. With two bounded winding errors per component per level, the resulting numbers still recover a whole word on a growing alphabet. The tori, their coordinates, the winding errors and the times need no markings on the final sphere.

For an exact marking the tori and all \(m\) individual excursions together take \(O(m)\) tetrahedra. A single ball with the ends of these excursions on its frontier remains to connect the occurrences of each letter. The usual construction prices that ball at \(O(m(1+\log q))\) for \(q\) letters. The winding criterion also applies to other embeddings with arbitrary endpoint positions on all the intermediate tori.

## The tori and their homology

Start with a solid torus with core \(K\), and use on its boundary the ordered basis consisting of the meridian and the preferred longitude. Choose the signs so their linking numbers with \(K\) are respectively one and zero. Nest \(m\) torus product slabs outside it. In the coordinates of layer \(t\), the map to the original coordinates is \(A^t\), where

\[
           A=\begin{pmatrix}L&L-1\\1&1\end{pmatrix},\qquad L\ge2.
\]

Glue the consecutive slab ends by identical determinant-one maps (choose the bank convention giving this transport). On the far end append the inverse sequence of bank maps and then a complementary solid torus with its meridian on the original preferred longitude. The total space is \(S^3\), since the total torus map is the identity and the two filling meridians intersect once. Costs below are uniform for fixed \(L\). For instance, use one fixed finite triangulated product block realizing the chosen torus homeomorphism in its end charts, and its reverse. Each map can fix one small reference disk pointwise: twist representatives of the two elementary integral shears may use curves in the complementary punctured torus, and they generate the coordinate group. A single constant-size template per direction suffices independently of \(m\).

Define \(s_{-1}=s_0=1\), and \(s_{t+1}=(L+1)s_t-s_{t-1}\). The first row of \(A^t\) is \((s_t,s_t-s_{t-1})\), by multiplication or Cayley–Hamilton. In particular \(s_{t+1}\ge Ls_t\) and the initial weights are \(1,L,L^2+L-1\).

Take any disjoint oriented knots \(C_i\) within the forward stack, transverse to its intermediate interfaces and missing both end surfaces. For every \(i\) and each interface the signed intersection points have total coefficient zero because the torus separates. Choose an integral 1-chain on that torus connecting these points with their signs. In the two adjacent slabs use opposite copies of this same chain to close the pieces of \(C_i\). This defines an integral 1-cycle in each slab; denote its winding vector in the local coordinates by \((b_{it},-a_{it})\). An entire closed component in a slab is included. The cap chains can cross themselves, each other and the knots. They enter only a homology calculation. Summing the capped cycles cancels them as chains and restores \(C_i\). Transport to the inner coordinates therefore gives

\[
           \operatorname{lk}(K,C_i)=\sum_{t=0}^{m-1}
                    \bigl[s_t(b_{it}-a_{it})+s_{t-1}a_{it}\bigr].            \tag{1}
\]

There is an exact check on what the cap freedom buys. Write \(v_t=(b_{it},-a_{it})\) for one component. Changing a cap by a closed class \(z\) on the high-side chart adds \(Az\) to \(v_t\) and \(-z\) to \(v_{t+1}\). Two lists are related by cap changes precisely when their full vectors \(\sum_t A^t v_t\) agree in \(\mathbb Z^2\). For sufficiency adjust the last vector first, propagate its compensating change to the preceding slab, and continue backwards. The common total forces equality at the first slab. The two coordinates of this full vector are the linking numbers with the two cores of the genus-one splitting, with signs chosen once. This follows by applying the same meridian–longitude calculation from the other side of the original standard splitting. The cap assignments certify a given pair of global integers. They can place cancelling formal cycles even at an interface disjoint from the physical knot. Actual visits in the explicit construction below have their own material excursions.

## Reading with bounded errors

Fix any integer \(D\ge0\). For definiteness take \(K_0=6D+1\), \(M=K_0+3D\), \(L=2M+2\). Fix a word \(w\) of length \(m\) on \(q\) letters and an association between letters and components. Suppose the chosen caps satisfy, simultaneously for every \(i,t\),

\[
             |a_{it}|\le D,\qquad |b_{it}-K_0\mathbf1_{w_t=i}|\le D.       \tag{2}
\]

Suppress \(i\) and put \(a_m=0\). Collecting equal weights in (1) gives digits \(d_0=b_0+a_1\) for \(m>1\) and \(d_0=b_0\) for \(m=1\). For \(0<t<m\) the digit is \(d_t=b_t-a_t+a_{t+1}\). Thus all digits are bounded by \(M\). At position \(t\) the absolute contribution of all lesser positions is at most \(M s_t/(L-1)<s_t/2\). Divide the current residual by \(s_t\), round to the nearest integer, and subtract that multiple, working from the largest weight down. This recovers every signed digit exactly. Its distance from \(K_0\mathbf1_{w_t=i}\) is at most \(3D<K_0/2\) when \(D>0\), with exact recovery when \(D=0\). A second rounding therefore recovers the designated letter. The same proof allows an arbitrary \(0/1\) incidence matrix at the levels, so multiple simultaneous positive observations are allowed.

In a family on named letters, prepend \(q\) samples, one for each letter in agreed order. These identify the corresponding components after the component names are erased. For the original matching take the full word \((1,\ldots,j,\pi(1),\ldots,\pi(j))\); the two recovered times for each component associate each chronological target with its source. One may distinguish \(K\) by a finite local role and orient the link or try both signs per component. For sphere counts the entire link as a marked edge subcomplex costs at most \(\exp(O(T))\) choices at \(T\) tetrahedra, since a fixed alphabet of roles and directions per edge and per corner suffices. This loss permits \(T=O(j\log j/\log^*j)\) for the full factorial inventory. The word with a header also works for repeated coarse source classes. [Dense and sparse bounds for the original matching](marking-budget-for-iterated-log-sphere-growth.md)

## Recover every winding coordinate, even with growing errors

A stronger readout uses only the single fixed torus homeomorphism with matrix
\[
                         H=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
\]
At time \(t\) let \(D_t\ge1\) bound the absolute values of both winding coordinates for every component. The forward and inverse torus blocks and both caps cost
\[
                      O\left(m+\sum_t\log(1+D_t)\right).
\]
The constant and this torus cost are independent of the number of output components. From the **single integer** \(\operatorname{lk}(K,C_i)\) one can now read both integral winding coordinates of \(C_i\) at every observation time. The intervening empty blocks need zero net winding in the chosen cap decomposition. The link itself is still charged wherever it requires further geometry.

Here is the explicit choice of times. Put \(\lambda=(3+\sqrt5)/2\), \(D_{-1}=1\), \(k_t=\lceil\log_\lambda(1+256D_{t-1}D_t)\rceil\) and \(r_t=\sum_{u=0}^t k_u\). Give time \(t\) the coordinate frame \(H^{r_t}\). Use \(r_{m-1}\) forward changes and their inverses, with at most one extra marked slab per observation. For the true local vectors \(\delta_t\in[-D_t,D_t]^2\) of one component, its ordinary linking number is
\[
                     \sum_t (1,0)H^{r_t}\delta_t .
\]

Set \(\theta=(\sqrt5-1)/2\), so the unstable eigendirection has vector \((1,\theta)\). For the difference \((p,z)\ne(0,0)\) of two possible digits at time \(t\), both coordinates have size at most \(2D_t\). Its nonzero integral norm \((p+\theta z)(p+(-1-\theta)z)=p^2-pz-z^2\) gives \(|p+\theta z|\ge1/(6D_t)\). The exact spectral expansion is
\[
       (1,0)H^r(p,z)^{\mathsf T}
       =\frac{\lambda^r(p+\theta z)+\lambda^{-r}(\theta^2p-\theta z)}
                    {1+\theta^2}.
\]
At \(r=r_t\) the first term has magnitude at least \(\lambda^{r_t}/(12D_t)\). The second has magnitude at most \(4D_t\lambda^{-r_t}\). Since \(\lambda^{r_t}\ge1+256D_t\), the outcomes for two distinct local vectors are separated by at least \(\lambda^{r_t}/(24D_t)\).

Each single digit has magnitude at most \(2D_t\lambda^{r_t}\) by the Euclidean operator norm. The sum of the absolute earlier contributions through time \(t-1\) is at most \(4D_{t-1}\lambda^{r_{t-1}}\) by induction: the preceding bound through \(t-2\), divided by \(\lambda^{r_{t-1}}\), is at most \(4/(256D_{t-1})\). The gap at \(t\) makes the full preceding sum less than \(\lambda^{r_t}/(48D_t)\), with zero preceding sum at \(t=0\). Thus among all vectors in the box there is a unique nearest value at the largest time. Subtract it and continue. Summing the \(k_t\) proves the stated cost. At uniform \(D\), the spacing is \(2\log_\lambda D+O(1)\) fixed-map layers per observation. For this scalar clock even the mere range of the integer requires \(\lambda^{km}O(D)\ge(2D+1)^{2m}\) when all two-coordinate digit lists must be distinguished at a uniform spacing \(k\). The spacing therefore has its optimal leading coefficient as \(D\) grows.

For example the first winding alone can carry a zero or a one and the other winding can be an arbitrary signed detour as large as \(D_t\). Both are recovered; no amplitude separating the two coordinates is needed. For a word on \(q\) letters at \(m\) times, even a uniform detour bound \(D=q^{o(1)}\) prices the shared clock at \(o(m\log q)\) as \(q\) grows, regardless of how many components have detours. The sharper full iterated-log clock allowance is \(\sum_t\log(1+D_t)=O(m\log q/\log^*m)\) when the right-hand side dominates \(m\). These inequalities account for the coordinate changes and caps. A link realizing sufficiently many such winding arrays inside those tori remains necessary.

## Exact material excursions and their connections

Use one reference disk in all the torus blocks and its forward product ball \(J\). In each layer put one properly embedded excursion outside the interior of \(J\), beginning and ending in adjacent slots of its side. It winds once along the first basis direction when closed across the reference disk. For the exact construction take \(D=0\), \(K_0=1\), \(L=4\). An embedded arc representing a primitive meridian after closure exists on the punctured torus level, by removing a short open interval from a meridian through the disk. It and its endpoints fit in a fixed triangulated template. For fixed larger \(K_0\) one can make the required \(K_0\) parallel passes on nearby levels, joining them inside the template as a single arc. All the excursions outside \(J\), the two filling tori, and the entire inverse stack consequently cost \(O_D(m+1)\). On a marked contour of the ball frontier the two slots of each excursion are consecutive, with the pairs encountered in increasing order of \(t\). The level arcs can end at two nearby heights along one vertical side seam using bounded local adapters in their own slabs.

Inside \(J\), connect the outgoing tip of each occurrence to the incoming tip of the next occurrence of the same letter, cyclically within each letter. This makes one knot per used letter. The connectors can be knotted and the cyclic order within a letter can be changed freely. One explicit relative ball uses a stable binary separation of the ordered pairs by letter at each bit of a binary code; cable each pair or treat its two sites together. In the resulting block of each letter all the joins between successive pairs are adjacent, with one outermost returning arc. Retain its end chart and discard the temporary intermediate role marks. The whole ball takes \(O(m(1+\log q))\) tetrahedra. Thin collars at its two contour charts match the surrounding template. For the homology proof, one may cap the portions in the product disk arbitrarily. In each slab every resulting cycle in the disk pipe has zero winding. Thus (1) for \(C_i\) is simply the sum of the \(s_t\) over that letter's excursions. [Relative stable partitions and ports](adaptive-routing-of-sparse-catalogue-supports.md#relative-port-operations)

This torus construction transfers the geometric task from a prescribed word of mapping classes to the two net winding inequalities (2). For the test with \(D>0\), crossings at an interface can be anywhere on its torus. A cheaper alternative need only realize those winding totals for some analytical choice of caps while keeping enough of the source inventory. The generic connection ball above still takes order \(m\log q\) at the available estimate.

The [integer verifier](verify_torus_core_noisy_winding_markings.py) computes the two-dimensional transport directly, and recovers assignments by signed rounding after both coordinates of every component have been perturbed. It also checks the cancellation of arbitrary changes of the analytical cap classes between two consecutive levels.

## An anonymous knot can recommend a large set of partners

Run the source and target times in disjoint intervals of \(j\) places each. The decoded winding vectors, or any fixed rule on the resulting linking numbers, can specify a subset of each bank for each component. Put the full product of the two subsets in the recommendation relation. Union these products over the anonymous components, giving a list \(L_a\) of candidate targets at each source \(a\). All \(q!\) component permutations preserve this readout. Neither a one-sample-per-name header nor an individual mark at any chosen target is needed in this version.

Suppose on an \(\exp(-Aj)\) fraction of input permutations a sphere of size \(\le T\) reports such lists. For that input let \(G\) be any set of sources with \(\pi(a)\in L_a\), and require
\[
                        \sum_{a\in G}\log(j/|L_a|)\ \ge U.
\]
Then \(\log\sum_{n\le T}S_n\ge U-O_A(j+T)\). For fixed lists take a matrix \(W\) whose \(a\)-th row puts half its probability uniformly on all \(j\) targets and half uniformly on \(L_a\), using a uniform row when \(L_a\) is empty. On a successful input, \(\prod_a j W_{a,\pi(a)}\ge\exp(U-j\log 2)\). The mean of this product over uniform permutations is \(j^j\operatorname{per}(W)/j!\le e^j\): the permanent is at most the product of the row sums by expanding that product over all functions. Markov's inequality and the \(\exp(O(T))\) markings on each bare sphere give the claim. The lists may contain an arbitrary number of intersecting product sets. [General permanent scoring in the original cut banks](deadline-orders-on-the-capped-fixed-knot-banks.md)

Thus at \(T=O(j)\), for any fixed \(\epsilon>0\), even \(j^{1-\epsilon}\) recommended candidates at every source still permit the full iterated-log conclusion if a correct candidate occurs at \(\Omega(j\log^*j/\log j)\) sources on the stated fraction of inputs. The record may advertise \(j^{2-\epsilon}\) pairs. The criterion gives a geometric target for the winding construction; the fixed shell and its individual excursions alone do not supply those correlations with the matching.
