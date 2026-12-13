# Synchronized-planarity census of the marked heads

The thin three-edge permutation register accepts precisely the following inputs through four strands. For each input the test asks whether there is an orientable thickening of the whole marked triangle complex. A positive answer gives an \(S^3\) after filling its boundary spheres, by the simple-connectivity argument for the register. The counts distinguish input permutations; they do not identify triangulations obtained by choosing different witnesses. [Register and topology](three-edge-meridians-for-the-full-permutation-register.md)

| Strands | Inputs tested | Compatible | Accepted word |
|---:|---:|---:|---|
| 1 | 1 | 1 | 0 |
| 2 | 2 | 1 | 10 |
| 3 | 6 | 1 | 210 |
| 4 | 24 | 1 | 3210 |

For a mesh with oriented edge endpoints and cyclic triangle boundaries, make the link graph of each material vertex. Edge \(e\) has separate tail and head directions, labelled \(2e,2e+1\), even for a loop. Each triangle corner joins the incoming side's endpoint to the outgoing side's start in the corresponding link. The same side occurrence \(3f+j\) identifies one dart at each end of its physical edge. A pipe pairs the two directions and asks for opposite cyclic orders under this identification. Each feasible solution embeds all the vertex links on their own spheres. Joining the sphere neighbourhoods by tubes in opposite disk orientations aligns the incident sheets, which can then be extended across the triangle disks. [Synchronized Planarity](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2021.19)

The decision uses OGDF SyncPlan's reduction, reduced-instance solver and embedding restoration. Subdividing each link edge privately handles parallel edges and loops. Degree-zero, one and two pipes have unique cyclic orders and can be omitted. OGDF defines the input bijection by matching the first adjacency at the first endpoint to the last at the other. We initialize the two lists in increasing and decreasing occurrence order to obtain the required identity. Independently, the Python verifier checks that every corner dart appears exactly once, that all requested pipes reverse their orders, and that \(V-E+F=2\) on every connected link component. It reads \(F\) by circulating the face permutation; isolated directions contribute one face. [OGDF implementation](https://github.com/ogdf/ogdf/blob/foxglove-202510/src/ogdf/cluster/sync_plan/utils/Bijection.cpp) · [Native solver](syncplan_link_rotations.cpp) · [Independent witness verifier](syncplan_link_rotations.py)

## The obstruction at 01

Just two edge pipes on 35 of the original 234 triangles suffice. In the exported \(01\) mesh, edge 8 joins vertices 1 and 4, and edge 10 joins vertices 3 and 4. On the indicated subcomplex both pipes have degree four. Suppress degree-two paths in the three relevant vertex links and name the spoke contacts by their triangle indices in the full mesh.

* At vertex 1 a four-spoke wheel places the edge-8 contacts in cyclic order \(71,140,85,174\), up to reversal. Contacts 71 and 85 must be opposite.
* At vertex 4 four internally disjoint paths join the directions of edges 8 and 10. They carry the correspondences \(71\mapsto228,\ 140\mapsto229,\ 85\mapsto87,\ 174\mapsto176\). A planar embedding transports the opposite pair to \(228,87\) at edge 10.
* At vertex 3 two loops meet in the direction of edge 10. Their ends are paired \(87,228\) and \(176,229\). The end pairs cannot alternate in a sphere. Thus 87 and 228 must be adjacent.

Reversing the two pipe orders preserves oppositeness. The contradiction proves the negative decision directly from the triangulation. Dropping either of these two pipe requirements makes their partial instance feasible. On all 33 full meshes in the table, imposing only the two exported pipes 8 and 10 reproduces every full decision. This is a finite census observation. The certificate script verifies the three displayed graphs and all names from the original triangle list using only the Python standard library. [Subcomplex and certificate](verify_crossing_head_obstruction.py)

## Reproduction

The solver uses release headers and a linkable OGDF library. One local installation option on a platform with a matching binary wheel is

~~~sh
python3 -m venv /tmp/sphere-ogdf
/tmp/sphere-ogdf/bin/python -m pip install ogdf-wheel==2025.10
prefix=/tmp/sphere-ogdf
c++ -std=c++17 -O2 -DNDEBUG -I"$prefix/include/ogdf-release" -I"$prefix/include" \
  worklogs/syncplan_link_rotations.cpp -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" \
  -lOGDF -o "$prefix/link-solver"
~~~

With a Python interpreter that has Regina's bindings, the census writes one mesh per input and its decision, including full side-occurrence orders on every positive. To check the crossing directly, use
~~~sh
python worklogs/census_head_register_rotations.py 1 2 3 4 --jobs 2 \
  --solver /tmp/sphere-ogdf/link-solver --output /tmp/sphere-head-rotations
python worklogs/verify_crossing_head_obstruction.py /tmp/sphere-head-rotations/0-1.mesh.json
~~~

The input generator removes the specified free target face and edge before adding the rim marks. The census table uses that convention. [Generator](verify_three_edge_permutation_register.py) · [Census driver](census_head_register_rotations.py)
