# Two numbered endpoints on one side of the source disk

Place three consecutive source stations in the order \(R,A,D\), and place a fourth station \(B\) in the target bank. The four-station replacement writes \(AB\) and \(AR\) across two successive \(qG\) choices, then \(AD\) across the \(uv\) diagonal. Folding the source pages adds the last cells. Each of the two versions replaces 16 tetrahedra by 102. The distinction is the helper, \(u\) or \(v\), used for the second write. In the reference cusp, two physical \(Avc\) faces separate the link of \(A\) into sectors of six and twenty-eight tetrahedra. Both \(AB\) and \(AR\) lie in the latter, while \(AD\) lies in the former. The intended numerical readout is \(R-A-B\). [Relative construction and bank checks](connector_four_station_replacement.py)

For the input order \((3,0,2,1)\), the first two writes use the \(u\) version with a two-edge filling and the last two use the \(v\) version with a four-edge filling. This gives a 512-tetrahedron sphere. At each stage the verifier checks the physical edges of all preceding receipts, the order of the marked stations on one \(qu\) edge, and sphere recognition. [Reproducible sphere history](verify_four_station_receipt_history.py)

## What the rotation models certify

Require common physical \(qu,qv,Gv\) at the four inputs. On \(Gu\), either all four agree, or \(R,A,D\) agree and \(B\) uses another direction. Enumerate directed four-cycles on each common rail. The split \(Gu\) permits either directed three-cycle on \(R,A,D\) fixing \(B\). Of the \(6^3(6+2)\) angular combinations, twelve cone closures have spherical old hub links. All twelve old models are recognized spheres. The replacements have the following results.

| Input \(Gu\) | Old spherical models | Helper \(u\) | Helper \(v\) |
| --- | ---: | --- | --- |
| Common | 6 | Solid torus | Solid torus |
| Split | 6 | Ideal links of genera 1 and 2 | Solid torus |

The model is built from the actual side identifications. In the split case of the \(v\) version, there is a constraint on a sphere slope supported entirely in the packet. Take the two exterior tetrahedral sectors at \(B\) on its \(Gv\) rail, one at each original \(B\)-port containing \(Gv\). Suppose the cap has to leave these two exterior germs on the same physical \(Gv\). In the angular circle cut at the interiors of both sectors. Any simple cap circle through this direction must enter and exit within the same resulting interval. Thus its packet-supported part can be tested in a graph made by splitting that direction into two vertices. The graph retains all link edges whose triangles belong to at least one replacement tetrahedron, including its port faces.

Take the nonzero binary cohomology class of the solid torus and its restriction to the cusp. On the split graph the verifier constructs a binary potential at every vertex, whose difference across each edge equals the restricted cocycle. This holds in each of the six models. Every permitted closed walk therefore has even intersection with a meridian. In particular a single packet-supported simple circle preserving both exterior germs cannot give a sphere filling. A circle using the actual exterior or one allowed to split these germs has extra possibilities. This accounts for the distinction between recognizing each individual solid-torus cusp and preserving the common rail through an arbitrary sequence of writes. [Rotation and cocycle certificate](verify_four_station_rotation_fillings.py)
