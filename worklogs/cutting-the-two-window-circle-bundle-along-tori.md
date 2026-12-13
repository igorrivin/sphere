# The pairing cost of cutting the circle bundle to a sphere

The ungated 15-lane family gives, for infinitely many odd \(H\), at least
\(\exp(H\log H-O(H\sqrt{\log H}))\) distinct covering actions on a triangulated
circle bundle of base genus \(g=(H-1)/2\) and Euler number \(\pm9H\).
There is a topological operation that removes all the base genus using \(g\)
cuts. Its inverse pairs \(2g\) boundary tori. That costs only
\((\tfrac12+o(1))H\log H\) in the logarithm of the inverse multiplicity, leaving a
positive fraction of the original logarithmic count available for the sphere.
The geometric cost of making the cuts in the three-dimensional triangulation
is essential to this deduction.
[Fixed-graph construction](two-window-matchings-with-spherical-axis-links.md) ·
[Identification of the bundle](the-circle-bundle-of-the-ungated-two-window-cover.md)

## The cut and its counted inverse

Choose \(g\) pairwise disjoint simple closed curves on the base surface with
connected genus-zero complement. Cut the bundle on their vertical preimage
tori. The remaining bundle over a sphere with \(2g\) holes is trivial since
the base retracts onto a graph. Choose a section and use it to fill the boundary
tori by ordinary circle bundles on disks. The section slopes on all the cuffs
give Euler number zero. Adding one fibre turn to the meridian on one cuff
gives Euler number \(1\) up to sign. The result is the Hopf bundle, with
underlying space \(S^3\). The same topological operation works with tori ambient
isotopic, as a collection, to this system.

Here is a precise size parameter for the construction. Realize the tori as
two-sided subcomplexes in a subdivision of the given input, and cap both copies
using the same boundary mesh on opposite copies of a cut. Count all tetrahedra
of the subdivision and all solid-torus caps, including the actual filling slopes.
Let their sum be at most \(K\), uniformly on a subfamily \(\mathcal F\). Then
\[
        \sum_{N\le K} S_N \ \ge\
              \frac{|\mathcal F|}{\exp(O(K))\, (2g-1)!!}.
\]
Here \(S_N\) counts unmarked sphere triangulations. The same bound holds when
working from the linear-size product chart with the horizontal dessin marked:
in that case the reconstructed data are the dessin and its finite cell marking.

Indeed, on the finished sphere a finite palette identifies cap tetrahedra,
cut interfaces, and the subdivided skeleta of the old tetrahedral chart. Use
incidence flags for generalized tetrahedra, or take one uniformly bounded
derived refinement. There are only \(\exp(O(K))\) ways to supply these
marks. Removing the caps recovers the cut source. A perfect matching on its
\(2g\) boundary components has \((2g-1)!!\) choices. For a connected
triangulated torus with \(f\) boundary triangles, a simplicial isomorphism
to a matched copy is determined by the image of one ordered triangle, with
at most \(6f\) possible images. The product over all pairs is exponential
in the total boundary size. After regluing, the old simplex interiors and
their incidences recover the source. In the fixed-graph chart a map to the
fixed triangulated target, nondegenerate on each tetrahedron, is determined
by its value on a single ordered tetrahedron by propagation across faces.
Thus the number of maps from any recovered connected source costs at most a
constant. In the horizontal chart a marked oriented dessin with one face is
rooted by choosing one of \(O(H)\) flags, which recovers its cyclic sheet
coordinates. All these factors fit the stated bound.

For the full stock \(\log((2g-1)!!)=\tfrac12 H\log H+O(H)\) by Stirling's
formula. In particular a subfamily of logarithmic count at least
\((\tfrac12+\delta)H\log H\) for some fixed \(\delta>0\) suffices if
\(K=o(H\log H)\). The specific allowance
\(K=O(H\log H/\log^*H)\) gives an \(\Omega(N\log^*N)\) lower bound on
the log count along an unbounded sequence of sizes. Use the largest summand
in the displayed inequality, losing at most \(\log(K+1)\), and use
\(N\le K\) and \(\log^*K=\log^*H+O(1)\).

## The distinction between a surface mesh and a three-dimensional cut

For cuts drawn on the given horizontal dessin and then pulled back vertically,
write \(L\) for their total number of passages, with incidences charged as in
the surface overlay. The cut surface is planar and connected. Its capped
cellular chart, including which faces are cuffs, has an exponential code in
\(H+L\); pairing its cuffs and choosing origins then recovers the input
dessin. Consequently at most \(\exp(O(H+L))(2g-1)!!\) inputs admit such an
overlay of length at most \(L\). This is the planar, single-piece case of the
[multicurve counting theorem](multicurve-piece-registration-and-the-refined-genus-budget.md).
On the large subfamilies specified above such drawings therefore require
length of order at least \(H\log H\) somewhere in each family.

The geometric quantity in the three-dimensional inequality is different.
It counts a simultaneous realization of the tori and their caps in the
**original fixed-graph cover**, and requires no horizontal dessin to appear in
that realization. The circle-bundle classification supplies the isotopy types.
A uniform subentropy realization in that chart would give the claimed gain.
