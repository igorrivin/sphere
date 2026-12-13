# A numbered pair survives later crossings in a sphere

Consider the cyclic receiver construction with one common numerical edge \(ux\). The marked vertex directions around this edge give the sheet numbers. The working faces have vertices \(O,x,W\). For \(d=8,12,16\), prepare separate receivers using the first receipts \(i\to i-1\pmod d\) for even \(i\), and complete one self-loop in each receiver. The experiments below pair the even sources in the first half of the circle with their diametrical partners. The alternating endpoint order forces the later jobs across the earlier ones. [Cyclic receiver construction](two-writes-in-a-cyclic-receiver.md) · [Verifier](verify_padded_crossing_receiver_pairs.py)

| Sheets | Completed three-gate jobs | Tetrahedra | Earlier high sources joined by one bridge face | Latest source pair |
| ---: | ---: | ---: | --- | --- |
| 8 | 2 | 7,094 | 4, 6 | 2, 6 |
| 12 | 3 | 10,642 | 6, 8 | 4, 10 |
| 16 | 4 | 14,190 | 8, 10 | 6, 14 |

The same rooted 12-sheet host also admits a different permutation of the **same three** high sources. Keep the low list \((0,2,4)\), prepare all six terminal receivers in fixed numerical order, and in the second run pair with \((8,10,6)\) in place of \((6,8,10)\). The same four tetrahedra for the last transverse panel are inserted in each case. The last job in the rotated schedule has both gate faces on a common \(W\), where it uses an ordinary two-face gate. The archive reads \((8,10)\) and the terminal reads \((4,6)\). Both outputs have 10,642 tetrahedra. The first has 1,489 degree-two edges and the rotated output has 1,485. Thus even after forgetting the rank root and all other choices of flags these outputs are non-isomorphic. The checker runs the same decoding function on both.

## Crossing between two different working vertices

A job has two anonymous receivers \(a,b\) with numerical owners \(i,h\). Before any job, insert a degree-two pillow at the working face of each receiver's self-loop. There are then two usable gate faces per receiver. First join one face of \(a\) to one of \(b\), and restore the \(x\) half of the first receipt at \(a\). Next join the unused external gate of \(i\) to the other face of \(b\), and restore the \(O\) half of the first receipt at \(b\). Finally join the unused external gate of \(h\) to the remaining face of \(a\). Each half restoration subdivides its ten tetrahedra at the numerical edge, adding ten tetrahedra.

After this third join there are two working vertices \(W_+,W_-\). The two gate faces in the external ear of \(h\) contain both vertices on the same \(Ox\) edge. Open a pillow between them. Its opposite diagonal is a true degree-two \(W_+W_-\) edge. Subdivide this edge at \(Z\), at a total cost of four tetrahedra including the pillow. The four faces with vertices \(O W_\pm Z\) and \(x W_\pm Z\) form the middle of the next crossing.

At the second job the two \(O\)-arms reach their chosen gates. One \(x\)-arm reaches its gate through the two triangles of an old bridge. Extend the other arm by opening a two-tetrahedron pillow about its own \(xW\), using the \(xW\) faces immediately on the two sides of its gate. The two copies of the first of these flanks give a two-face bridge of the same length. Reflect the resulting ten-triangle disk. Its two end triangles are the gate faces, four triangles come from the transverse pillow, and two come from each of the matched side extensions. The next two gates require six faces each. At the third and fourth jobs both pairs of arms already reach their corresponding gates. The initial crossing takes six faces and the remaining two gates take four each.

All these assertions refer to physical edge and face classes after the preceding gluings. The checker verifies that every disk used for a gate is embedded with the prescribed two-edge boundary. A disk reflection is supported in a regular-neighbourhood ball. The change replaces the triangulated ball with a ball having its boundary identified by the same outside chart. Edge subdivisions and pillow insertions also preserve the ambient sphere. Regina independently recognises the final triangulations with the option below.

## The material readout

Root and orient \(ux\). Delete the pole, working and original row vertices specified in the verifier, leaving the numerical mark in each row available. In the resulting graph of true edges, precisely two numerical marks lie in a common component. Their numbers appear in the fourth column of the table. Deleting also the centres of the available two-face bridges separates all the numerical marks again.

An oriented face of the \(x\)-half left behind by the first job records the order of these two numbers. For each of the first source ear's two \(x\)-half flags at the **high** receiver restoration, inspect the vertices opposite the two sides of the final physical triangle. Use the components after deletion of bridge centres to read the number at each tip. The source-ear side reads the first high number, and the opposite side reads the second. The attachment uses two distinct tetrahedra incident to the same true face. In particular, the two extra later crossings at width 16 leave the two old high numbers individually readable through a face that was already marked at the first job.

One oriented face from each of the three latest gates gives a second independent read. In the graph before bridge centres are removed, the first face joins two distinct anonymous receiver components. The other two faces have their receiver tips in these two respective components. Their tips on the opposite sides reach distinct numerical roots even after the extra centres are removed. This yields the last column of the table. At width eight the prescribed first two low sources are 0 and 2, so the two archived high numbers determine both ordered input pairs. At width twelve the two earlier high numbers and the newest gate give all three pairs. At width sixteen this certifies the first two pairs and the last pair. The marked low sources are prescribed in numerical order.

The experiments use a single asymmetric padding operation. The later crossings preserve its two registered high sources and create no additional group of numerical roots in the graph. A divergent counting rate would require a growing supply of separately recoverable records with controlled total size and independently variable choices.

Run the checks with Regina's Python module available.

```sh
python3 worklogs/verify_padded_crossing_receiver_pairs.py --compare --recognise
python3 worklogs/verify_padded_crossing_receiver_pairs.py --jobs 2 --recognise
python3 worklogs/verify_padded_crossing_receiver_pairs.py --jobs 3 --recognise
python3 worklogs/verify_padded_crossing_receiver_pairs.py --jobs 4 --recognise
```
