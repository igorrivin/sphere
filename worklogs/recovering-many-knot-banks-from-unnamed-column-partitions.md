# Recovering partner permutations from unnamed equality classes in each column

Write the many-bank data as \(r\) permutations \(\sigma_t\) of \(g\) columns. At column \(a\) record only the partition \(P_a\) of the \(r\) times by equality of \(\sigma_t(a)\). Class names are discarded independently at every column. There are two ways to use these observations. A sparse set of physical connections suffices to reconstruct the actual block forest for arbitrary inputs. For a large permutation family the equality observations themselves already recover all the partners.

## A sparse material completion

Use column-major numerical order \((a,t)\) for the sites, so \(P=\bigsqcup_a P_a\) is a partition of one ordered bank with no class crossing between columns. Let \(L\) be the size of a ball carrying this partition by disjoint class trees attached to the standard rail. There can be one joint witness for all columns. Write \(s=\sum_a |P_a|\). Then the full partition by the true values \(\sigma_t(a)\), with every value identified by an extra numbered header, has a forest ball of size
\[
                         O\bigl(L+rg+s\log(2+g)\bigr).
\]
One may prescribe time-major order on its final rail.

Choose one representative occurrence per local class. In an exterior rim collar add a spur at its terminal and expose these \(s\) new tips in numerical order. Keep an additional copy of the terminal as the original numbered leaf, splitting in a private boundary patch. Each existing class tree now has one outgoing spur. In a disjoint adjacent ball stably group the \(s\) tips by their actual value in \([g]\); the binary bucket construction uses \(O(s(1+\log g))\) cells. Cap each packet by one tree and a further header tip. This connects exactly the local class trees with that value. The central packet tree and its arms have one attachment per former class tree, so every output component is a tree. Extra collars can insert the ordered \(g\) header tips at the end of the numerical rail, using the same order as the sorted packets. To transpose \((a,t)\) to \((t,a)\), append a rectangular transpose on the \(rg\) occurrence tips and bypass the headers. The disjoint row and column paths on a rectangular slab give this fixed port for \(O(rg)\), independently of the input permutations. Opening the resulting rail in the sphere gives the stated forest ball. This is a separate sphere realization of precisely the same numerical partner data as in the guarded construction. [Numerical forest ball](../edge-partition-forest-routing.md) · [Sparse grouped terminals](registering-repeated-socket-runs-after-peripheral-cuts.md) · [Rectangular ports](prepared-strands-for-composition-and-cabling.md) · [Many-bank surgery and link readings](one-unknot-reads-many-partners-on-the-fixed-knot-banks.md)

If \(d\mid g\) and the rows preserve fixed consecutive groups of \(d\) columns, each word uses at most \(d\) different values. Restrict the grouping ports to individual \(d\)-column blocks and concatenate their output header lists. The extra cost beyond \(O(L+rg)\) is now only \(O(gd\log(2+d))\), regardless of \(g\). In particular the completion costs \(O(L+rg)\) for \(r\ge d\log(2+d)\). After completion one ordinary edge of a triangulated sphere can read the entire partition in the prescribed rail order, with only \(12N\) possible choices of edge, start and direction at size \(N\). [Native single-edge readout](../edge-partition-forest-routing.md#chord-diagrams-already-capture-all-sphere-tables)

## Individual class names can often be inferred without the completion

Build a graph with one vertex for each class of each \(P_a\). Join any two distinct vertices of one column. For each time \(t\), make the \(g\) vertices containing \(t\) in the different columns a clique. A proper colouring of this graph in \(g\) named colours is exactly a tuple of permutations realizing the observed partitions. The column cliques enforce distinct names for distinct classes, and the time cliques enforce the permutation condition. In particular the chromatic polynomial at \(g\) counts the exact fibre. For fixed \(d\)-column blocks use \(d\) colours and form this graph within each block. A known identity header at time zero fixes the common relabelling in each block.

**Theorem.** For \(d\ge2\) let \(r\) rows be independently uniform in \(S_d\). If \(r\ge1440(d-1)\log d\), their \(d\) unnamed column partitions recover all rows up to one common permutation of their output names with probability at least \(1-1/(d^2-1)\). One can include an additional known identity row in the record to recover all named permutations with the same probability. The proof works even when some column has not seen all \(d\) values.

Any other set of rows with the same partitions comes from permutations \(\alpha_a\in S_d\) of the output names separately at each column \(a\). Indeed the names used in that column admit a bijection from the old observed classes to the new ones, which can be extended to the unused names. Define \(D=\min_{\beta\in S_d}\sum_a d_H(\alpha_a,\beta)\), where \(d_H\) is the number of differing positions. We prove that a single uniform permutation \(\sigma\) remains a permutation after the changes with probability at most
\[
                        \exp\{-D/[288(d-1)]\}.
\]

Put \(y_a=\alpha_a(\sigma(a))\), \(n_y=|\{a:y_a=y\}|\), \(X=\sum_y\binom{n_y}{2}\), and \(Z=\sum_y\lfloor n_y/2\rfloor\). The last variable counts a maximum collection of collisions on disjoint pairs of columns. For a pair \(a,b\) the number of allowed ordered distinct values of \(\sigma(a),\sigma(b)\) producing the same new value equals \(d_H(\alpha_a,\alpha_b)\). Hence
\[
            \mathbb E X=\frac{\sum_{a<b}d_H(\alpha_a,\alpha_b)}{d(d-1)}
                         \ \ge\ \frac{D}{2(d-1)}.
\]
For each particular pair collision at output \(y\), condition on its two input values. Each further coordinate has at most one eligible input among the remaining \(d-2\), so the expected number of further hits at \(y\) is at most one. There are none for \(d=2\). Markov's inequality gives conditional probability at least \(2/3\) that \(n_y\le4\). On \(2\le n_y\le4\), \(\lfloor n_y/2\rfloor\ge\binom{n_y}{2}/3\). Summing the retained pair indicators gives \(\mathbb E Z\ge 2\mathbb E X/9\).

Apply Talagrand's convex-distance inequality for a uniform permutation to the set \(A\) on which all the new values are distinct. If \(A\) is empty the probability estimate already holds. His function \(f(A,\sigma)\) is the minimum squared Euclidean norm on the convex hull of the coordinate disagreement indicators with permutations in \(A\), allowing extra marked disagreements. For any realization of \(\sigma\), its \(Z\) disjoint colliding pairs must each be hit by at least one disagreement. The two coordinates of every such pair therefore sum to at least one on that convex hull, contributing at least \(1/2\) to the squared norm. Thus \(f(A,\sigma)\ge Z/2\). The inequality \(\mathbb E\exp(f/16)\le1/\Pr(A)\) and Jensen's inequality give \(\Pr(A)\le\exp(-\mathbb E Z/32)\), which proves the claim. [Talagrand, *Concentration of measure and isoperimetric inequalities in product spaces*, Theorem 5.1](https://arxiv.org/html/math/9406212)

Postcompose all \(\alpha_a\) with the inverse of a minimizing \(\beta\). There are now \(D\) nonidentity cells in the \(d\)-by-\(d\) table \((\alpha_a(x))\). Recording their positions and new values takes at most \(\binom{d^2}{D}d^D\le d^{3D}\) choices. Independence across rows and the union bound give failure probability at most \(\sum_{D\ge1}d^{3D}\exp(-rD/[288(d-1)])\le1/(d^2-1)\). Outside this event every compatible change is common to all columns. Adding the identity header forces that common permutation to fix each value. This proves the theorem. Row and column indices are supplied numerically; its conclusion concerns all output names.

For \(g/d\) independent blocks and an extra fixed identity row, at least
\[
              (d!)^{rg/d}\left(1-\frac1{d^2-1}\right)^{g/d}
\]
different inputs can consequently be recovered *exactly* from these local partitions with zero cross-column identifications in the output. For example one can take \(d=2^{\lceil\log^*g\rceil}\) along powers of two \(g\) and \(r\asymp d\log d\) satisfying the theorem. The log count is \(\Theta(rg\log^*g)\). Any sphere exposing the numbered local partitions at \(O(rg)\) volume on a sufficiently large subfamily would preserve the target gain. The physical completion above may alternatively be applied at that same order above the cost of the local forest. A generic stable grouping at every column supplies all local forests for \(O(rg\log d)\), and the saving in that local geometry is still required. For counting alone, even on the exceptional arrays the elementary bound of \((d!)^g\) on the independently unnamed fibre already limits the entropy loss. The rigidity theorem gives an exact inverse on the stated large family.

The [finite checker](verify_unnamed_column_partition_rigidity.py) compares observed fibres to explicit graph colouring with a fixed header and enumerates relabellings to check the collision count and its distance bound.

## Independent class names after adaptive erasures

The same source has a quantitative inverse when some numerical sites are omitted. For \(r\ge92160(d-1)\log d\) and any fixed integer \(e\ge0\), with probability at least \(1-1/(d^2-1)\) the following holds for **every** choice of at most \(e\) erased sites in the \(r\)-by-\(d\) array. Record the column equality partitions on the remaining times. If another permutation array realizes that reading, its values on the observed sites are obtained by column relabellings within total Hamming distance
\[
                         D\le 2304(d-1)e/r
\]
of a single common relabelling. The distance counts moved entries in the \(d\)-by-\(d\) tables of names. It does not count all occurrences of those names. The erased entries and their locations can depend on the input.

Here is a lower-tail estimate for the same one-row variable \(Z\). Write \(\mu=\mathbb E Z\). For \(A_j=\{Z\le j\}\), any permutation in \(A_j\) must disagree with at least \(Z-j\) columns of the \(2Z\) disjoint witnesses in the original row, when this quantity is positive. The corresponding sum over these coordinates stays at least \(Z-j\) on the convex hull. Its squared norm is at least \((Z-j)_+^2/(2Z)\ge Z/2-j\), with lower bound zero when \(Z=0\). Talagrand's inequality and Jensen's inequality give \(\Pr(A_j)\le\exp(j/16-\mu/32)\). Empty \(A_j\)'s satisfy the estimate as well.

Summing this bound on cumulative probabilities yields
\[
 \mathbb E e^{-Z/8}
  =(1-e^{-1/8})\sum_{j\ge0}e^{-j/8}\Pr(A_j)
   \le(1+e^{-1/16})e^{-\mu/32}.
\]
For \(\mu\ge64\) this is at most \(e^{-\mu/64}\). For \(0\le\mu\le64\),
\[
  1-\mathbb E e^{-Z/8}\ge(1-e^{-1/8})(1-e^{-\mu/32})
       \ge (1-e^{-1/8})(1-e^{-2})\mu/64\ge\mu/1024 .
\]
In particular \(\mathbb E e^{-Z/8}\le e^{-\mu/1024}\) in all cases. For a fixed tuple of changes, if erased sites render the new outputs injective on the surviving part of each row, they must destroy at least \(\sum_t Z_t\) disjoint collisions. Independence across rows, exponential Markov and \(\mu\ge D/[9(d-1)]\) give
\[
       \Pr\bigl(\sum_t Z_t\le e\bigr)
                  \le \exp\{e/8-rD/[9216(d-1)]\}.
\]
For \(D>2304(d-1)e/r\) this is at most \(\exp\{-rD/[18432(d-1)]\}\). The same \(d^{3D}\) count of changes and a sum over \(D\ge1\) prove the claim simultaneously for all masks. To compare two realizations, extend the bijections of the observed class names at each column to permutations of the full alphabet. These extensions pass the injectivity test on every surviving row. Recording the erased positions is unnecessary for this probability argument. If their locations must be guessed when reading the sphere, \(\sum_{j\le e}\binom{rd}{j}\) bounds the extra number of readings.

For a particular numbered mask and partial equality reading coming from a good array, all its realizations together number at most
\[
    d!\ d^e\sum_{j=0}^{\min(d^2,\lfloor2304(d-1)e/r\rfloor)}
                   \binom{d^2}{j}d^j .
\]
Choose the common relabelling, the moved cells of the relative relabelling table with their values, and the entries at the erased sites. This inverse permits loss of whole occurrences at both common and rare symbols.
