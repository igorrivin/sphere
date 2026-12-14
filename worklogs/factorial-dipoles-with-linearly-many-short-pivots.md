# Factorially many two-face dipoles with linearly many short pivots

For odd $n$, there are at least $2(n-1)!/[n(n+1)]$ oriented relative orders on $n$ distinguished edges of a dipole with $3n$ edges and a single facial walk. In its dual surface bouquet, $n$ consecutive paired compressions each isolate just two unspent germs on the short side of the first band. One of them belongs to the distinguished partner for that compression. Thus the two numerical vertex rotations of these dipoles retain superexponential freedom even under this local restriction on every distinguished pivot.

## Two facial orders

Write $s=(0\,1\,\ldots\,n-1)$ and choose a permutation $\lambda$ for which both $\lambda$ and $s\lambda$ are $n$-cycles. Use the following cyclic vertex rotation of an oriented one-vertex ribbon graph. First place the $n$ blocks
\[
                  a_i\ b_i\ c_i\ A_i
\]
in index order. Follow them by $n$ pairs $B_j\,C_j$, also in index order. Pair $a_i$ with $A_i$, $b_i$ with $B_i$, and $c_i$ with $C_{\lambda(i)}$. Label the bands $b_i$ as distinguished. Write the vertex rotation as $e_0,o_0,e_1,o_1,\ldots,e_{3n-1},o_{3n-1}$, and let $v$ pair $e_t$ to $o_{v(t)}$. Then
\[
 v(2i)=2i+1,\qquad v(2i+1)=2n+\lambda(i),\qquad v(2n+i)=2i.
\]

Turning to the next dart after crossing the band gives face successor $v^{-1}$ on odd darts and $Sv$ on even darts, where $S$ shifts the $3n$ indices by one. The odd successor has one circuit since $v^3$ on the tail acts by $\lambda$. Its restriction to distinguished band occurrences, read by first return, is $\lambda^{-1}$. For the even successor, starting at a tail position $2n+i$ first reaches $2i+1$, then the tail position indexed by $(s\lambda)(i)$. At the one wrap through zero this also traverses the whole string of the $n$ small even indices. Thus $Sv$ has one circuit; on the distinguished occurrences its first return is $s\lambda$.

The two-face surface therefore has genus $(3n-1)/2$. Every band has one occurrence on each face. Its dual is the desired dipole, with one vertex for each face and one facial walk. Restricted to the distinguished bands its oriented vertex rotations are $\lambda^{-1},s\lambda$.

The number of admissible labelled $\lambda$ is exactly $2(n-1)!/(n+1)$ for odd $n$. Indeed, $\lambda\mapsto(s\lambda,\lambda^{-1})$ is a bijection to ordered factorizations of the fixed long cycle $s$ into two long cycles. This is equation (6) of Richard Stanley's [Factorization of permutations into $n$-cycles](https://www-math.mit.edu/~rstan/pubs/pubfiles/47.pdf).

A simultaneous relabelling of the two oriented restricted rotations must conjugate their product $(s\lambda)\lambda^{-1}=s$ to itself. This allows only the $n$ rotations of $s$. Exchanging the two vertex roles or forgetting orientations introduces at most a constant further factor by choosing the roles and orienting the cycles first.

A partial matching in the final sphere would suffice. Suppose at size at most $M$ the final table with finite colours determines the relative permutation of $t$ surviving distinguished bands in their inherited orders. The missing positions in the two runs can be supplied in at most $\binom nt^2$ ways and the other correspondences in at most $(n-t)!$ ways. Choosing origins and directions costs only a polynomial. Thus if every input above can be filled with such a readout, there are, at some size at most $M$, at least
$$
\frac{n!}{(n-t)!}\exp\bigl(-O(n+M)\bigr)
$$
unmarked spheres. The estimate includes the finite colours and the choice of size. For $M=O(n)$ and $t=\lceil n\log^* n/\log n\rceil$, the logarithm is at least $(1-o(1))n\log^* n$. The surviving subset may be different for every input. The geometric issue is keeping those $t$ actual correspondences through the later cuts.

## Short paired cuts

Cap $a_i$ on one pole and $b_i$ on the other and apply the two reciprocal folds. In the active cyclic word the operation changes $a\,I\,b\,J\,A\,K\,B\,L$ to $J\,I\,L\,K$. As long as the block for $i$ is intact, $I$ is empty and $J$ consists only of $c_i$. Up to rotating the circle, this deletes the whole four-dart block and puts $c_i$ in the former position of $B_i$. Every unspent four-dart block remains consecutive with the same internal order. Induction proves the asserted short active sector throughout all $n$ distinguished pivots. At the end the remaining cyclic word consists of $c_i,C_i$ at the successive positions previously occupied by $B_i,C_i$.

The sector statement counts active band germs. A bound on the number of tetrahedra incident to its actual polar edge also needs control of any extra faces introduced while installing physical registers. One further active germ $c_i$ remains on this side of each cut. A proposed matching wire routed around the short daughter must survive the later operation on that germ. The construction above counts dipoles; obtaining sphere multiplicity needs a recoverable record after those operations. [Native symbolic check](verify_short_pivot_dipoles.py) · [Two-pole resolution](a-linear-two-pole-resolution-of-every-polygon-schema.md) · [Exterior registers](printing-a-permutation-on-two-exterior-edge-circles.md)
