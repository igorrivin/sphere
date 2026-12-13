# The surface carried by a pair of dihedral matching corrections

Consider the duplicated pair of branch values in the [one-step parallel-lane cover](parallel-lanes-and-one-step-defect-fillings.md). In a slit chart where their two meridians agree, take a disk containing just that pair. Until the selective gates are installed, the braid preserves the disk. At the time seam join its two branch junctions by the discrepancy edge. Write \(X,X'\) for the incoming and outgoing perfect matching involutions on the two affected banks. Both preserve the bipartition as transposition matchings between banks. Time acts transitively on each bank and preserves them individually. The exterior connects the two boundary tori, as it does after removing the two disjoint solid tubes in the baseline source. Interchanging which affected bank consists of calibration leaves just renames one shore.

The cover over this disk and the time circle has a surface quotient. For the doubled-row family below this gives explicit surviving homology classes even when every geometrically diagonal odd-row band receives a surgery. It also tests which proposed further surgery curves and matching marks carry those classes. The paired junctions themselves have [bounded branch-graph complexity](two-dihedral-branch-balls-for-factorial-sphere-matching-families.md).

## The annuli meet the junction tori in primitive longitudes

On an alternating orbit of \(X,X'\) of size \(2j\), the cover of a junction ball is a ball. Its boundary covers the three-point sphere with permutation deficits \(j,j,2j-2\), giving Euler characteristic two by Riemann–Hurwitz. A transverse disk midway along the joining edge lifts to two disks since \(XX'\) has two \(j\)-cycles. The two lifted junction balls joined along these disk collars form a solid torus. This includes \(j=1\).

On the boundary of this solid torus, the incoming hemisphere sees two equal branch labels \(X,X\) at opposite junctions; its preimage consists of \(j\) annuli. The outgoing hemisphere gives \(j\) annuli for \(X',X'\). Every such annulus core is a primitive longitude, meaning its homology class generates the solid torus. Indeed represent it by a lift of the hemisphere rim encircling the two equal branch points. A base path goes around the first point, runs to the second, goes around that point and returns. Its two trips between the vertex balls use sheet labels \(s\) and \(X(s)\) for the incoming hemisphere. They lie on the two distinct cycles of \(XX'\), since these cycles are the alternating shores. After retracting to the graph of the two balls and two intervening disk collars, the loop runs once around that graph. The outgoing argument uses \(X'\) in place of \(X\).

These annuli thus give the sides of a circle-fibred solid torus over a polygonal disk, with one side per annulus. The individual seam disks in this quotient are joined by the ordinary annulus cylinders from the smooth part of the movie. Equivalently attach one rectangle to the base for each ordinary matching pair. The result is a circle bundle over a compact surface \(F\); any boundary twists in the annulus gluings affect the fibre parametrizations only. To obtain the bundle, isotope the annulus gluings to fibre-preserving ones relative to their boundary circles as sets; every annulus homeomorphism admits this isotopy. The two exterior tori project to the two boundary circles, one for each time orbit of sheet labels on the two banks. Orient the fibres using the rim lifts based on the first bank. In a seam torus each such rim passes from the first vertex ball to the second over the same one of the two edge disks and back over the other, when the base rim encircles the two punctures in their fixed order. The ordinary annulus cylinders preserve the oriented page rim on that bank. This gives a coherent fibre orientation for the displayed seam and hence an oriented base. All that follows about mod-two homology is independent of orientations.

For \(n\) matching pairs and \(n-d\) alternating orbits one has \(\chi(F)=-d\). The surface is connected because time is transitive on each bank and \(X\) connects the banks. In the following quotient send both boundary circles of \(F\) and the entire exterior to the same point. This defines a surjection on fundamental groups from the closed manifold to \(F/\partial F\), also for an exterior with additional axis fillings. The pointed quotient retains one generator for a path from the first boundary to the second. This convention matters when discussing a matching receipt that connects different banks.

## The remaining classes when every odd row is cut

There are \(2m\) rows of \(b\ge1\) consecutive lanes. At the coarse scale put
\[
       \sigma(2x)=2P(x),\qquad \sigma(2x+1)=2x+1,\qquad x\in\mathbb Z/m.
\]
A matching sends lane \(i\) of row \(u\) to the same lane of \(\sigma(u)\). Let time increment the fine index by one on each bank. On the exceptional lane the seam compares \(\sigma\) with its conjugate by the coarse increment. On the other lanes each seam orbit is a doubled edge. Suppress their degree-two base disks and the subdivisions of the intervening strips. The spine of \(F\) now has two vertices \(E_C,O_C\) for each cycle \(C\) of \(P\). If \([x]\) denotes the cycle containing \(x\), its row strips are
\[
        e_{2x}:E_{[x]}\longrightarrow O_{[x]},\qquad
        e_{2x+1}:O_{[x]}\longrightarrow E_{[x+1]}.
\]
Indeed incoming and outgoing copies at an even exceptional seat are grouped by the cycle of \(P\) there, and at an odd exceptional seat by the translated copy of that same cycle. Following the first-bank rim advances one row at a time.

In \(F/\partial F\), take the transverse interval of a strip \(e_u\) as a one-cell \(d_u\); its ends on the two banks now agree at the quotient point. The vertex disks give the two-cells. Their boundary coefficients are the signed incidences of the strip edges in the displayed spine, with opposite signs at the two ends. This is the cell structure dual to the strip decomposition relative to the boundary. In particular all \(b\) lane cross-sections in a row give the same class. The following calculation can equivalently be made over \(\mathbb F_2\) without signs.

Suppose each added surgery circle projects in homology to a multiple of an odd \(d_{2x+1}\), or to zero. This includes the selective Hopf twists supported on the diagonal odd-row matching bands: the band crossing is a transverse interval in the duplicate-pair annulus, and its return in the clock disk and calibration chart lies in the collapsed exterior. Twists along fibre curves also project to zero. There is no restriction on surgery framing. Compose the homology map with the operation of setting every odd \(d_{2x+1}\) to zero, even if some such surgeries were omitted. On a drilled circle the meridian maps to zero and the longitude maps to the image of the circle. Thus the resulting homomorphism factors through every indicated filling. Surjectivity survives because loops can be moved off the surgery circles.

For a given cycle \(C\), the only remaining edges incident to \(E_C,O_C\) are the \(|C|\) parallel even strips between them. The only remaining relation on those variables is their signed sum, the other endpoint giving its negative. Hence the closed manifold surjects in first homology onto
\[
                   \bigoplus_C \mathbb Z^{|C|-1}
                    \cong \mathbb Z^{m-\#\operatorname{cyc}(P)} .
\]
Allowing all odd surgeries has used no estimate on their number. In particular if \(P\) is a fixed-point-free involution the rank of this quotient is exactly \(m/2\).

## What one copy of a transposition records

Work modulo two, and write \(C=\{a,b'\}\) for one transposition to distinguish its second member from the lane count. The \(E_C\) base disk is a quadrilateral with two opposite even sides and two opposite odd sides. Around the alternating seam orbit the incoming and outgoing annuli alternate. Its two first-bank corners are opposite. An arc in the solid torus joining these first-bank seats projects, up to homotopy of its endpoints in their intervals, to a path across the quadrilateral. Following either half of its boundary uses one even and one odd side. Closed by the first-bank order in the exterior, this receipt has image
\[
                         d_{2a}=d_{2b'}\ne0
\]
in the factor for \(C\). The same calculation holds at \(O_C\), where the incoming and outgoing row parities are exchanged. One retained seat-connecting arc per pair, at either of the two seam tori, together with the entire connected ordered bank therefore surjects onto the rank-\(m/2\) quotient. A collection of disjoint reducing spheres whose cut-and-capped components are all homology spheres must intersect this marked graph. Indeed the first homology of the original is then detected by intersections with the cutting spheres, and all such intersections vanish on a disjoint graph.

The two parallel even strips suggest a short loop from \(E_C\) to \(O_C\) and back. It has **zero** image in this quotient modulo two. Move the trip along each strip to its first-bank side. The connecting arc at each endpoint now goes between the two opposite first-bank corners. Each contributes \(d_{2a}\), while the first-bank sides themselves collapse. Their sum is zero. Fibre push-offs have the same image. Surgery on any number of these two-strip loops therefore preserves the entire mod-two quotient, for the same meridian-and-longitude reason as above. This calculation works with a single lane per row.

These statements concern the bank-preserving two-junction channel, its exterior fillings, the specified odd and fibre surgeries, and the specified short candidate curves. They do not describe the full prime decomposition of the filled source. A different operation that crosses the marked region and affects the even dual classes requires its own topology and matching recovery argument.
