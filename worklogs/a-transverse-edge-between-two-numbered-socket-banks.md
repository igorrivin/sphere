# A transverse edge between two numbered socket banks

Assign \(m\) of the \(2m\) positions on a rooted circle to sources and the other \(m\) to targets. For every noncrossing partial matching of \(k\) distinct source–target pairs, a triangulated \(S^3\) with
\[
1453m+294+26k
\]
tetrahedra stores the matching as a set of \(k\) true edges. One end of each edge is a numbered target vertex. At the other end a single marked source edge leads to the source's occurrence on the same numerical rail. The stock depends only on the static choice of roles. In particular, any one of the \(m^2\) individual assignments costs 26 tetrahedra. For alternating roles all \(\mathrm{Cat}_m\) noncrossing perfect matchings are realizable and distinguishable with the indicated marks. Every chord of a noncrossing perfect matching has an even number of intervening positions, so its endpoints have opposite parity. [Native construction and unordered decoder](verify_transverse_socket_edge.py)

## Numbering the two ends

Use the stock of \(1453m+294\) tetrahedra with quadrilateral receiver sockets at the chosen target positions and ordinary ears at the sources. Installing a socket is a local operation at its guard position and has the same cost at every position. Each position contributes a fixed block to the cyclic order of the separate numerical rail. Mark one occurrence of the registered vertex \(G_j\) in each target block. The attaching disk identifies \(G_j\) with the fourth corner on the registered side of the receiver gate. [Socket stock and face tables](verify_guard_binding_forest.py)

For a source use the other tetrahedron of its prepared ear. Its fourth corner \(U\) has the four distinct neighbours \(O,x,W,K\). There is one true edge \(UK\), and the source block has one occurrence of \(K\) on the numerical rail. These are local incidences of the repeated guard block. They can be checked in the two tetrahedra of the prepared ear and the star of its fourth corner. In building a longer stream, the faces used to join blocks are outside this private corner. The circular sector word of the numerical rail concatenates the words of the individual blocks. Mark \(UK\) for every source, and root and orient the rail. In the final chart the rail gives the two lists of target tips and source feet in their prescribed circular positions. The marks require a bounded set of colours. [Guard stream construction](verify_mixed_cyclic_guard.py) · [Preparation of an ear](verify_renewable_midpoint_spares.py)

## The write

1. Reflect the two distinct \(OxW\) gate faces for \(s,r\). They share \(OW,xW\) and have different \(Ox\) sides, so they form an embedded disk. Perform the receiver's ordinary three local restorations. The outer quadrilateral reflection adds no cells. The middle and inner bigon fillings add eight each. The two fresh receipt faces now share the same true \(Ox\) and \(xW\), and their \(OW\) sides lie on different rails. The cross-gluing pairs the tetrahedron with fourth corner \(U_s\) to the receiver tetrahedron with fourth corner \(G_r\) across one receipt face. This uses the opposite source flank and the registered target flank at every pair of positions. The reflection pairs opposite banks, and fresh source and receiver packets always have these same bank orientations. [Local restorations](two-writes-in-a-cyclic-receiver.md)
2. At the \(OW\) side of this face, apply a \(0\to2\) move between its two neighbouring faces \(OWU_s\) and \(OWG_r\). The two added tetrahedra contain the new true edge \(U_sG_r\). They split this \(OW\) into two daughters. The small daughter contains the selected receipt face. The intervening old sector consists solely of the two incident tetrahedra, so no unused gate is on this daughter.
3. Cut and fill the bigon formed by the two receipt faces. Their ordered vertices are \(O,x,W\), their \(Ox\) and \(xW\) sides agree, and their \(OW\) sides are distinct. Filling identifies the small daughter from step 2 with the other receipt's \(OW\). The fill adds eight tetrahedra. Its support misses \(U_s,G_r,K_s\) and the interior of the printed edge. The sphere survives since the local reflections and fillings replace neighbourhoods of embedded disks by balls, and the pillow is a \(0\to2\) move. The size increment is \(16+2+8=26\). [Bigon filling](verify_folding_an_embedded_bigon.py)

A reader starts at the specially coloured print. One endpoint occurs in the target list. The other is the far end of exactly one marked source spoke, whose foot occurs in the source list. This proves the readout without reconstructing any cut face.

## Remaining gates after a write

Initially the working gates appear in numerical order at their common \(OW\). Each of the two open intervals cut out by the selected target and source lies on one final \(OW\), in its old cyclic order up to reversal. If both intervals are nonempty their rails are distinct. All unused gates share one true \(xW\). In particular an adjacent choice on the circle leaves all unused gates on common working rails.

To see the \(OW\) assertion, trace the link circle of that edge. Reflecting at the two gates cuts it at their occurrences and closes the two intervening words. The receiver's outer slit and middle bigon affect only the used packet in these words. The inner bigon omits \(O\). The pillow detaches only the two sectors immediately at the selected receipt and the last fill joins that small sector to the opposite rail. Thus no interval of unused gates passes from one rail to the other. The initial order is the guard order since installing a socket inserts its new gates into its own guard interval. [Packet order](two-numbered-ends-in-a-star-of-guard-sockets.md)

For \(xW\), just before the gate write the two receiver reset rays bracket the entire fresh receiver packet. Its selected gate divides the part between the rays into two local words. The source gate divides the complementary part into two outside words, which together contain all unused gates. The gate reflection splits the circle at the two gate sites. The outer and middle repairs omit \(x\). The inner repair then splices at the two receiver reset rays, putting the local words together between the two receipt faces on one side, and the outside words together on the other. The \(OW\) pillow uses two faces omitting \(x\). Consequently, when the last bigon is cut through \(x\), its two receipt faces delimit a side containing only the used packet, and all unused gates stay together on the other side.

## Simultaneous edge readout

Draw the prescribed disjoint chords in a disk. After each write every complementary region containing unused slots has its own true \(OW\), and the gates on it occur in boundary order, up to reversal. All unused gates share \(xW\). A fresh receiver's packet still occupies one interval with its own two reset rays, since previous operations used only the gates and reset faces of their selected slots. These statements hold in the initial book.

The next prescribed chord has both endpoints in one current region, in any order of processing. Its two gates therefore have the common \(OW,xW\) required in step 1. Their local bank orientations are unchanged. Every earlier disk slit has connected complement, so its original tetrahedra inherit the same relative orientations. The unused receiver still has its original local table for the three restorations. The preceding link calculation splits precisely the chosen region's \(OW\) word and leaves all unused gates on one \(xW\). The other regions' \(OW\) words have no cut face. A fresh receiver different from the two selected positions lies wholly inside an outside word and keeps its two reset rays around the packet. This proves the induction.

Later disk interiors contain only the working poles and private vertices of their new receiver. They miss the earlier print endpoints and the earlier source spokes. The source–target copies joined by the print thus remain the same material endpoints throughout. In the final triangulation read all specially coloured edges in any order. Each gives one pair by the single-edge readout above.

To extend this to crossing chords one needs an operation across two different live \(OW\) edges that retains the earlier printed edges and their numerical identifications. The induction gives the region in which an ordinary next write is available.

The verifier checks the rooted clock, compares the final unordered set of read edges with the requested matching, and checks every intermediate region's true rails and cyclic order. For example, with Regina available,

```sh
python3 worklogs/verify_transverse_socket_edge.py --width 3 --all-pairs
python3 worklogs/verify_transverse_socket_edge.py --width 5 --target-slots 0 2 4 6 8 --jobs 7:2 3:6 9:0 1:8 5:4 --recognise
```

The first command tests all nine single contacts. The second writes a five-edge matching in distinct nested and disjoint regions and requests independent sphere recognition. Jobs in this command use numerical slot indices.

## How many arbitrary pair records would suffice

On a stock of at least $m!\exp(-Am)$ permutations of two numbered banks, suppose a size-$Cm$ sphere recovers any $r$ correct source–target pairs from its input. The subset may depend on the input. For any given reading, at most $(m-r)!$ permutations complete its reported pairs. Finite local colours, a rooted edge and a subset of the at most $6Cm$ true edges together cost $\exp(O(m))$ choices. Consequently
\[
     \log\sum_{n\le Cm} S_n \ \ge\ \log\frac{m!}{(m-r)!}-O(m).
\]
For $r=\lceil m\log^*m/\log m\rceil$ this gives $\Omega(m\log^*m)$. With a uniform construction at every sufficiently large width, padding gives the same order at every large exact tetrahedron count. The geometric hypothesis is simultaneous recovery of that many pairs on the stated stock. The noncrossing construction by itself supplies the Catalan stock described above. [Exact-size padding](integrating-the-ranks-of-short-receiver-contacts.md)
