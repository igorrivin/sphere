# Counting sphere triangulations after cutting the last handles

Let \(S_n\) count unmarked generalized triangulations of \(S^3\) on \(n\) tetrahedra. One can afford to leave one handle for every class of repeated sites in a matching construction. The cost in the counted inverse depends on the number of remaining handles, even when the site record itself is much larger.

## A bound with an explicit cost for forgetting the disk pairings

Consider a family of distinct marked triangulated genus-\(k\) handlebodies. The markings are incidence flags from a fixed finite palette. Assume each has a complete system of disjoint proper disks in a triangulated refinement with at most \(t\) tetrahedra. If the input is to be recovered before subdivision, also assume the old simplex interiors can be recognized from finite incidence marks in that refinement. Then the family has size at most
\[
               C^t(2k-1)!!\sum_{n\le 5t} S_n
\]
for an absolute \(C\) once the palette is fixed. Equivalently, a collection of site records distinguished in such handlebodies gives the same lower bound on the cumulative sphere count after division by \(C^t(2k-1)!!\).

Cut open the disks. The resulting connected ball \(B\) has the same tetrahedra and two boundary copies of each disk. Cone its whole boundary to one new vertex, giving a sphere with at most \(5t\) tetrahedra since \(B\) has at most \(4t\) boundary triangle occurrences. The unmarked sphere has at most \(\exp(O(t))\) ways to flag this cap, the input roles, and the disk faces and their incidences on its complement. The two copies of each disk are disjoint from all other disk copies in the cut boundary. There are \((2k-1)!!\) matchings of these \(2k\) disks. On a matched pair of triangulated disks with \(f\) triangles, an identification is determined by the image of one ordered triangle, giving at most \(6f\) possibilities. Propagation across internal edges gives this conclusion for connected disk triangulations with parallel edges as well. The product of these factors is \(\exp(O(t))\) by summing the disk areas. The data reconstruct the original marked handlebody and hence its site record. This is the disk version of the [inverse for cutting along tori](cutting-the-two-window-circle-bundle-along-tori.md).

The pairing factor is sharp up to an exponential in \(k\) for arbitrary registered handlebodies. Start with a ball having \(2k\) disjoint boundary triangles in retrievable order. For example, take a prism over a disk with \(2k\) marked spots around an interior polygon and an edge path visiting the spots in order. Use disjoint triangular neighbourhoods of the spots on the top disk and bounded vertical collars, with one short marked spoke per triangle to the ordered path on a middle level. These charts take \(O(k)\) tetrahedra. Identify the top triangles in pairs by orientation-reversing maps. This adds \(k\) handles. The glued triangles are a complete disk system, and cutting them restores the original ball. In the handlebody the two marked spokes at each glued triangle give its pair of positions on the marked path. A finite palette with one starting flag suffices. Thus all \((2k-1)!!\) choices occur at linear size. The cost in the upper estimate can really be spent on the handles alone. For an earlier factorial family of simplicial handlebodies, see [Benedetti, §2.3, Corollary 2.3.5](https://www.math.miami.edu/~bruno/Bruno.PhD.pdf#page=47).

## A lower-bound target requiring only three equal homology classes at a time

Take \(g=sk\) sites in cyclic order and partition them into \(k\) anonymous classes of size \(s\). There are
\[
             L_{k,s}=\frac{(sk)!}{(s!)^k k!}
\]
partitions before forgetting the origin and direction of the cycle. Forgetting these costs at most \(2g\). Suppose that, for each partition, a rank-\(k\) handlebody as above retains the site order and one identifiable loop per site. It suffices that two loops give the same class in \(H_1(-;\mathbb F_2)\) exactly when their sites belong to the same part. Equality is invariant under every change of homology basis. A different geometric test that recovers the same partition works equally well.

For fixed \(s\), the logarithmic count after forgetting the disk pairings and all flags is therefore at least
\[
               (s-2)k\log k-O_s(k)-O(t).
\]
In particular **three sites per remaining handle suffice** if \(t=o(k\log k)\). For a linear mesh one gets a positive \(n\log n\) lower exponent along an unbounded sequence. The largest summand loses at most \(\log(5t+1)\); its size is at most \(5t\). The permitted cost \(t=O(k\log k/\log^*k)\) instead gives \(\log S_n=\Omega(n\log^*n)\) along a sequence. The argument also permits losing \(\exp(o(k\log k))\) of the three-site inventory.

There is a useful allowance when an arbitrary registration has to be paid **once per class**. Suppose the complete disk refinement and all site tests take \(O(ks\,p(s)+k\log(2+k))\) tetrahedra for some fixed polynomial \(p\). Take \(s=\lceil\log\log(k+3)\rceil\). From \(\log(g!)\ge g\log g-g\), \(\log(s!)\le s\log s\) and \(\log(k!)\le k\log k\) we obtain \(\log L_{k,s}\ge (s-1)k\log k-ks\). The disk pairing loses at most \(k\log(2k)\), while \(s\,p(s)=o(\log k)\). The resulting logarithmic count per tetrahedron would grow at least on the order of \(\log\log k\). This allowance applies to a single \(k\)-item registration and bounded-polynomial work inside each class.

There is an important distinction between boundary and interior records here. If the site order, the loops, and the complete set of meridian boundaries are all specified by a finite marking on one boundary triangulation of \(O(t)\) triangles, there are at most \(C^t(2k-1)!!\) different records, even with the homology test. Cut the boundary surface on those meridians and cap the \(2k\) circles by marked disks. The result is a marked triangulated two-sphere of \(O(t)\) triangles. Its number of types is exponential in \(t\): open a rooted plane map along a spanning tree, recording its ordered tree, the insertion corners of the remaining half-edges and their noncrossing pairing on the disk. Each choice costs \(O(t)\) bits. The capped sphere, a pairing of the marked disks and a boundary-circle identification on each pair recover the marked source surface. Choosing the cyclic identifications costs only \(\exp(O(t))\) altogether. Finally \(H_1\) of the handlebody is \(H_1\) of the surface modulo the span of its meridians, so the class tests add no choices. The proposed interior paths through the paired disk spots allow the site order and the class witnesses to occupy different parts of the three-dimensional triangulation.

## A source with the required disk words

Use one fixed site \(f_c\) for each class \(c\) and sites \(x_i,y_i\) for each of the \(g\) occurrences. Let \(R\) exchange \(x_i,y_i\) and fix the \(f_c\). Make one \(U\)-cycle per class, starting with \(f_c\) followed by its \(x\)'s. Fix every \(y\) under \(U\). The permutation \(A\) is one cycle on \(f_1,\ldots,f_k\) followed by the \(y\)'s in the desired site order, fixing every \(x\). Use
\[
              T=U^{-1}A,\qquad P=A^{-1}R,\qquad K=RU .
\]
Here \(P,K,T\) give the black, white and face orders. The \(P\)-cycle follows the reversed \(A\)-cycle with an \(x_i\) inserted after each \(y_i\). Every white cycle has order \(f_c,y_{i_1},x_{i_1},\ldots,y_{i_s},x_{i_s}\). The single face follows \(A\), inserting the reversed \(x\)-packet of each \(U\)-cycle immediately before its \(f_c\). Thus the dessin has \(k+1\) vertices, \(2g+k\) edges, one face, and genus \(g\). The face matching for \(A\) is noncrossing because its moving sites occur in \(A\) order on the face and all other sites are singletons. The \(g\) transposition curves have the two short turns of the [two-hub construction](factorial-dessins-with-many-identity-crossings-at-their-vertices.md#geometrically-dual-loops-for-all-inputs-in-the-second-family).

These disjoint curves form a complete first disk system. In the surface dual-edge presentation their homology vectors are \(p_{x_i}+p_{y_i}\). The white vertex relations are the sums within their separate classes, each containing its private \(p_{f_c}\); the black relation is their sum. Thus the \(g\) vectors are independent. Disjoint homologically independent oriented curves have connected cut surface: a disconnected cut would give a nonempty signed sum of the cut curves bounding a union of components. The connected cut has genus zero. Filling the cuts gives the first handlebody, with one free generator \(h_i\) per paired disk spot.

For each class choose one of its leaves \(j\) as anchor. Orient the generators using radial paths \(BF_{x_i}\). Each such path crosses just disk \(i\), once, while a fixed-site \(BF\) path crosses none. Cutting to a ball shows that a loop going out along \(BF_{x_i}\) and returning along \(BF_{x_j}\), with roundings in the vertex disks, reads \(h_i h_j^{-1}\) up to base-path conjugacy and the orientation convention. Imposing these \(s-1\) relations per class leaves exactly \(F_k\). The original \(h_i\)'s then have equal mod-two homology class precisely within the chosen classes. At the face vertex the \(x\)-sites of one class are consecutive, so the paths to parallel copies of its anchor can be nested there. The opposite ends at the black vertex occur in the freely prescribed order.

The comparison of a single pair has a material test. Its two radial paths make a quadrilateral after subdivision at the two meridian crossings. The native construction opens eight old faces and attaches a triangulated prism, adding 18 tetrahedra. In the one-white-vertex input the cellular verifier tests every choice of an input order and unordered pair through genus four. For all 164 cases it reads both surviving edges of every old spot loop from the final triangulation. Reducing their edge chains modulo the actual triangular boundary chains over \(\mathbb F_2\) identifies exactly the selected pair, and the remaining \(g-1\) classes are independent. This includes the tests of validity, orientability, boundary genus and integral homology. [Single-pair construction and PL proof](comparing-two-crossing-sites-in-a-coned-dessin-handlebody.md) · [Cellular verification](verify_relative_two_site_prisms.py)

To apply the counting bound, many comparisons must coexist while the ordered \(y\)-packet and a small complete disk system survive. The single-pair calculation establishes the class test after one surgery. It leaves the simultaneous geometric construction to be proved.

## Paying for the last disk pairings with extra input orders

There is a sharper calculation when both the numerical order and the permuted order remain readable. Use the one-white-vertex source with \(g=2r\). Fix the numerical pairs \((1,2),(3,4),\ldots,(2r-1,2r)\). Let \(\mathcal M\) be a stock of perfect matchings of the *positions* in a rooted \(y\)-packet. Every matching has exactly \(2^r r!\) different input orders projecting to it: assign the numerical pairs to its chords, then orient each chord. Suppose the comparisons of the fixed numerical pairs retain both orders and their correspondence on all these inputs, and leave genus \(r\) at cut size \(t\). The first inequality in this note then gives
\[
     \sum_{n\le5t}S_n\ \ge\
        C^{-t}\frac{2^r r!}{(2r-1)!!}\,|\mathcal M|
        = C^{-t}\frac{4^r}{\binom{2r}{r}}\,|\mathcal M|.
\]
The factorial loss for closing the remaining handles is already covered by the assignments and orientations. In the original coned chart, the numerical order is visible around \(PW\) and the permuted order around \(PF\). At every site the two marked faces use the same physical midpoint on \(WF_{y_i}\). Thus the hypothesis is about preserving a specified incidence, with no numerical name required at an output site. If only a fraction of the assignments and orientations survive with the same cost, their fraction multiplies the right-hand side.

For perspective, suppose only \(r\) disjoint prescribed pairs among \(g\) labelled sites are compared, and the two endpoints of every comparison must be noncrossing in the black order. There are exactly \(g!\,\mathrm{Cat}_r/(2r-1)!!\) eligible inputs, by uniformity of the induced matching on the \(2r\) occupied positions. In this model the residual rank is \(g-r\). Its disk-pairing allowance gives the exact quotient
\[
  \frac{g!\,\mathrm{Cat}_r}{(2r-1)!!(2(g-r)-1)!!}
    =\frac{2^g\binom{g}{r}}{(r+1)\binom{2(g-r)}{g-r}}\le 4^g .
\]
For this estimate the numerical pair-assignment multiplicity alone therefore pays for the last handles. Genuine gains remain available from admitting crossing matchings without erasing the two orders.
