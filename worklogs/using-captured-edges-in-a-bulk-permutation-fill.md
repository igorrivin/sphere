# Reusing a captured edge as a reference in a bulk permutation filling

In the many-guard bead construction, a completed relation supplies three true reference faces on the captured data edge. Using those faces finishes all 720 six-letter permutations with six four-tetrahedron attachments. Requiring every attachment to use the original physical reference edge finishes 711 of the same 720, even when the schedule may work in separate cells. The two rules have the same final group relations. Their physical lookup faces differ. [Initial construction and compression](bulk-permutation-on-two-exterior-edge-registers.md)

## An exact recursion on the two edge rotations

Use the positively oriented link of the ideal vertex. At each direction to the material vertex \(H\) or \(D\), keep the cyclic list of registered triangle germs. Thus a physical germ belongs to one row and one column. The two unspent germs of every real label are consecutive in the same order in both lists. They remain in one cell until that label is chosen, since a cut at other germs never enters the interval between them.

For an initial presentation of the two words, use numerical order \(0,p-1,\ldots,1\). Each datum occupies two consecutive entries in both lists. There are two boundary guards \(s,t\), together with \(p-1\) host guards and \(p-1\) donor guards. In the host word, start at \(s\), list all host data pairs with one host guard between consecutive pairs, pass \(t\), and finish with the donor guards in reverse donor order. Interchange host and donor for the second word, naming donor position \(j\) by its matched host datum \(\pi^{-1}(j)\). The boundary guards are the two banks of the single transversely matched seam. Each other guard is an uncut seam within one of the books. Its position relative to the other seams reverses on passing from the central book edge to the opposite tip direction. The native verifier walks both oriented edge circles to check this convention.

Let \(f\) be a fresh face and \(g\) a reference face in its cell. Write the old row as \((f,A,g,B)\) and the old column as \((f,C,g,D)\). One attachment replaces them by
\[
\begin{aligned}
 &(f_+,A,g_+),\quad(g_-,B,f_-) &&\text{in the rows},\\
 &(f_-,C,g_-),\quad(g_+,D,f_+) &&\text{in the columns}.
\end{aligned}
\]
The loop leaves the row vertex along \(f\) and returns to it along \(g\). At the column vertex the outgoing and returning germs exchange roles. This gives the displayed pairing of daughter sectors. Every unused dart retains its position on its own side. The original data mate survives, while the selected bank produces \(f_+,f_-\). The unused mate therefore reaches one of the two off-diagonal children. Choosing the other original bank exchanges these off-diagonal possibilities.

The compact core retracts to its initial theta graph. By induction all earlier captured edges represent the original reference path from \(H\) to \(D\). Attaching along \(f\) and any one face of that class identifies the fresh edge with the same path. This kills a free generator. The curve is nonseparating in the current ideal link, since its image in the first homology of the core was nonzero. Hence each step removes one genus. After \(p\) steps the link is spherical and the resulting orientable closed manifold is simply connected, giving \(S^3\).

A cell containing an untouched datum and no reference has no direct move within it. Every future cut in a different cell can only refine its two directions. It also cannot create a reference in that cell, since the two new banks and the newly captured mate are daughters of the operated cell. Thus the recursion may reject such states immediately. A reference in a cell containing no unused dart can likewise be discarded. This argument permits many active cells at once.

## Moving the two-face cap to another guard

After compressing \(f\) against \(g\), switch the two copies of the cut guard face. The two original ambient faces pair exactly as they did before the compression. The two new tetrahedron faces pair to one another, forming a single seam on the separate short reference fragment. Switching that seam with a current face \(s\) of the principal reference restores the four-tetrahedron cap attached along \(f,s\). The cap side at \(f\) stayed fixed throughout. All faces outside these attachments retain their original bank pairings. If the arcs at \(f\) and \(s\) originally shared both lookup directions, this gives exactly the direct four-tetrahedron compression at \(f,s\), with the shore convention fixed by orientation.

For the ordinary fixed-reference scheduling rule the order \((1,0,3,5,2,4)\) fails exhaustively. With captured edges admitted, its six successive relations use the pairs
\[
(5,*),\ (2,5),\ (4,5),\ (3,*),\ (1,*),\ (0,*),
\]
where \(*\) is the material guard. The exterior reader still recovers both cyclic orders after every attachment. The verifier replays the exact native bank choices for this example and for the eight-letter order \((3,7,0,4,1,2,5,6)\). Regina recognizes the final 168- and 224-tetrahedron tables after simplification. A bound on the number of admissible permutations as \(p\) grows still requires a construction or an analysis of the recursion. [Exact recursion and native checks](verify_captured_permutation_faces.py)
