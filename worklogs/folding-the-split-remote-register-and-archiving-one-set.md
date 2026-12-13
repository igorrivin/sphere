# Folding the split remote register and archiving one set

A 12-tetrahedron fold puts both remote high lookup intervals back on one operative edge. The high-to-low material path that existed immediately before the fold can be cut by it. The [native verifier](verify_folding_remote_registers.py) compares fully rooted tables and records a concrete loss of all order information for three successive choices.

The program starts with the [paired register](paired-remote-lookups-and-the-two-surviving-meridian-intervals.md). It writes a fixed pair with one station below all numerical lows and one above all numerical highs. A plain two-stock write at gap 30 takes a route through station 32 from the first pole, and a route from the other pole through the station just beyond the low reservoir. The local register bank and all the numerical lows lie between these auxiliary stations. At a source gap inside that interval both true meridian classes contain the local controls and lows; one of them also contains the highs. In this class the source and target flags can come from different original pole sheets.

For a data pair, use the same two operating sequences as in the earlier register with their roles exchanged. Take the next low in decreasing order and a selected high. Between the earlier comparison gap and the next local source, the two large meridian classes have the same actual pole and the same actual edge to $U$. Their two actual $PG$ edges differ. The new high path starts $h-L-Z-E-s$. The four faces

$$
PGZ,\qquad PGL,\qquad PZL,\qquad GZL
$$

bound a bigon on those $PG$ edges when the indicated outer edges of the triangles coincide. The verifier checks the actual edges at all five internal seams. The four material vertices are distinct, and the two $PG$ edges are different. Consequently the disk is embedded and its two internal vertices are $Z,L$. Apply the [bigon fold](merging-the-two-pole-edges-across-an-embedded-bigon.md). It costs $2(4+2)=12$ tetrahedra and preserves the sphere. The complete data pair costs $352+12=364$ tetrahedra.

In a seven-choice sweep with high ranks $2,5,0,3,6,1,4$, the same operations work without changing the control order. Before each later pair both poles retain every remaining low, and one retains every remaining high. The verifier implements these tests for any supplied order and size. They are finite computations; an induction for every order and size is a separate statement.

The two halves of a record can end on opposite banks of the disk. At rank three all six programs produce **one identical decorated rooted face table**. The root is an ordered exterior tetrahedron. Every newly added tetrahedron keeps its position among the 364 additions to its data job, reused as a colour in every job, and the two cone-apex roles have distinct colours. The verifier compares the complete canonical rooted tables as byte strings. No hash is used. The input order in this family therefore gives no factor of six at rank three, even with these marks.

### One archived set

Root the cyclic link of the fully operative $PG$ edge in a partial batch. For the three high choices $2,6,4$ out of eight, one interval in this link contains the high-side cone apices in numerical high order. Other live high faces are interspersed with them. The complementary interval contains a second copy of every unused high, with its actual $PH$ radial edge completing its meridian to the operative $PU$. On the first interval each selected high flanks its own high-side cap. Only the high-side cap apices are marked; they are not given individual names.

Use the two faces $PGx,PGy$ at the numerical guards just before and just after the high reservoir to open a degree-two pillow. Select the sides for which the daughter containing the high-side cap apices is separate from the operative $PG$ edge. This costs two tetrahedra. One private edge now contains precisely the high-side cap marks of this batch and none of its low-side cap marks. Reading the marked cap occurrences and their neighbouring high stations recovers the selected set. In the nine-high certificate, all six unused highs and all six unused lows still have true meridians at the operative pole immediately after archiving three choices. Two further data jobs retain the same private edge for the first batch and continue to offer every unused high. A subsequent archive would require another simultaneously usable interval of the remaining highs.

Run these checks with Regina available.

```sh
python worklogs/verify_folding_remote_registers.py --count 7 --order 2 5 0 3 6 1 4
python worklogs/verify_folding_remote_registers.py --fibres
python worklogs/verify_folding_remote_registers.py --count 9 --order 2 6 4 0 7 --archive-after 3 --recognise
```

The last run produces 3,176 tetrahedra. It retains the first three high cap marks on their own common edge, distinct from the current working edge. A superexponential deduction needs an unbounded number of simultaneously recoverable independent sets, or a way to recover the individual high-to-low associations.

### Two separately readable crossing pairs

A second way to archive selected highs works with the short interval around a single high cap. At a spent high the two $PGh$ occurrences straddle its cap. Subdivide the two guard faces stellarly, creating distinct private guard vertices $x,y$, and open a degree-two pillow across their $PGx,PGy$ faces. One daughter is a private $PG$ edge of degree 27 in the verified charts. The other daughter carries the remaining working directions. The subdivisions and pillow add ten tetrahedra. The edge from either guard to $h$ can carry a common mark.

For each of two chosen highs, the private daughter and the live edge now bound a two-face disk via one private guard. The faces share the same true edges from that guard to $P$ and $G$. The disks have distinct interior vertices and meet along the live edge. Their union is a four-face disk bounded by the two private daughters. Fold it for twelve further tetrahedra. The two chosen high caps now lie on one common private edge. The guard omitted from each comparison disk still lies in the link of that edge, with its marked edge to its numerical high. Thus a distinct pair archive costs 32 tetrahedra on top of the two folded data jobs.

The [pair decoder and native certificate](verify_pairing_parked_caps.py) uses eight numerical highs. It archives $\{2,6\}$, then writes and archives $\{0,4\}$. Their endpoints alternate on the untouched numerical high path. In the final sphere there are two distinct marked true archive edges. For each edge, intersect its cyclic link with the set of all marked private guard vertices; the result is exactly its two guards. Follow each marked guard edge to the numerical high. The two recovered pairs thus require no pairing tags on their four endpoints. The verifier checks the decoded pairs after each additional job, the exact volume 2,794 tetrahedra, and sphere recognition with `--recognise`.

After the first archive one working pole still supports all six unspent highs and all six unspent lows. After the second, the same prescribed next gap supports all four remaining lows and one of the four remaining highs. The certificate supplies two recoverable crossing pairs; it gives no uniform branching estimate for a growing number of pair archives.
