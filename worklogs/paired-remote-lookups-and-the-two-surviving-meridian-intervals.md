# Paired remote lookups and the two surviving meridian intervals

Let the stock be the join of the four-cycle $(P,U,Q,G)$ with the directed $n$-cycle on stations $0,\ldots,n-1$. Use the original long edge inside a register as a source for a [two-pole write](a-two-pole-sweep-with-factorial-programs.md). A station has an original meridian $U\! -\! j\! -\! G$ in each of the two pole links. The lookup requires the actual radial edges at both ends and at the station. Counting just the physical vertices can give a larger pool.

**Single-pair transfer.** For any two distinct $h_1,h_2\in[17,n-1]$, one can add 352 tetrahedra, leave the target path $17,\ldots,n-1$ intact, and connect $h_1$ and $h_2$ by a material path whose open edges can be marked with a fixed palette. The output is a triangulation of $S^3$. For every untouched exterior edge $e=[d,d+1]$, $17\le d<n-1$, its original four cells still form an octahedron with four distinct equatorial vertices. The two operative meridian pools for unused target positions $j$ are exactly

\[
\{j:(j<h_1)=(d<h_1)\},\qquad
\{j:(j<h_2)=(d<h_2)\}.
\]

Here equality compares truth values. The first pool has original $P$-meridians and the second original $Q$-meridians. In particular a source between the two selected positions sees both exterior tails, on different poles. This distinction matters when the next pair encloses the first one.

### The paired path

Write $D$ for the old source edge $(d,d+1)$. In each row use the listed stations in their given cyclic order in the initial stock.

| job | $b$ | intermediate $i$ | auxiliary $t$ | gap $d$ | donor $j$ | reset station $r$ | local endpoint $s$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| first | 1 | 2 | 3 | 4 | 6 | 7 | 16 |
| second | 8 | 9 | 10 | 11 | 13 | 14 | 15 |

An ordinary write at $D$ gives $h-L-M-j$. Apply the [six-sector replacement](alternating-the-pole-of-a-material-receipt.md) at the donor midpoint $M$, and use the resulting root for a new write. On its small pole take the longer path through $s$ and the new private vertex $Z$. On its other pole take the lookup through $i$. Call the resulting midpoints $E,C$ on the small and large sides. The edges $LZ,ZE,Es$ are present. Apply the same replacement at $C$ and perform the next long-path write through $t$ on one side and $b$ on the other. Its small midpoint $F$ has a genuine four-tetrahedron edge $Ft$. Spend this edge by the octahedron exchange and perform an ordinary write through $r$ and the old endpoint $t$. The endpoint path of interest is

\[
h-L-Z-E-s.
\]

Use the orientations `FIRST` and `SECOND` in the [verifier](verify_paired_remote_lookups.py) for the two rows. Their paths meet opposite ends of the surviving original edge $15\! -\!16$. Their union with this edge is a simple path. On a finitely decorated table it can be followed from one target to the other. A directed mark on the intact target clock fixes the numerical coordinates. The entire paired path does not lift to a path of the same material vertices in either terminal link.

The ordinary writes cost 38 tetrahedra each, including the final one. Each six-sector replacement costs six, and each ensuing long-path write costs 44. The octahedron exchanges preserve volume. Each row therefore adds $38+6+44+6+44+38=176$ tetrahedra. The replacements, exchanges, splits and paired-wing returns all preserve the sphere by their relative-ball constructions.

### Exterior sectors and a finite proof for all widths

The finite part of the proof is an exhaustive computation with tetrahedral face pairings. For each ordered pair of distinct targets in the exterior of a cyclic stock with 2, 3, 4 or 5 exterior stations, the verifier builds both jobs. It checks the paired path, its missing terminal-link lifts, the exact tetrahedron count, every exterior gap star and both true pool formulas. The test of sheet identity uses the original station face in the $P,U$ or $U,Q$ row. Two faces with the same material labels must still agree at their true radial station edge. There are $2+6+12+20=40$ templates.

To reduce an arbitrary pool query to those templates, retain the seventeen register stations and the exterior set $\{h_1,h_2,d,d+1,j\}$. Delete repetitions from this set. The omitted exterior regions are intervals of unmarked station meridians. Inserting a station back replaces a long edge of the original four-cycle join by two long edges with the same four boundary sectors. In either pole link this inserts a parallel meridian at the specified gap in the ordered interval. During each split, every such inserted sector follows the side of that interval. The split curve uses only the listed meridians and its private closing edge. The auxiliary ball replacements and the two source exchanges are supported in the named register cells or the newly added tetrahedra. The folds identify only the specified pole and terminal edges. Consequently expanding a sector commutes with these operations relative to the old marked flags. In the expanded table an old sector may have two occurrences of the same physical pole; its four parameter tetrahedra and their boundary maps still give precisely this subdivision. For the query gap itself its two already-consecutive endpoints were retained. This proves the tested pool identities at every queried position and width. The same argument transports the marked path, whose interior vertices in the register are disjoint from the inserted sectors.

Run `python worklogs/verify_paired_remote_lookups.py --templates --recognise` with Regina available. All 40 resulting face tables also pass sphere recognition.

A second register can use the middle interval. At width 108 the first register writes $48\leftrightarrow82$. Translating the local block by 55, with the indicated orientations interchanged, then writes $37\leftrightarrow95$. Both vertex-disjoint material paths survive in 1,136 tetrahedra. The option `--middle-register --recognise` checks this second placement. The sector theorem starts in the four-cycle join. Its iteration would require control of the true meridian classes after multiple register placements and the number of target clock components cut by their source gaps.
