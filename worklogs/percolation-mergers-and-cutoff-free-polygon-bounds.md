# One-sided percolation mergers and cutoff-free polygon bounds for sphere triangulations

Let $H_N$ denote the number of unlabelled generalized triangulations of closed rational homology three-spheres with $N$ tetrahedra, and let $S_N \le H_N$ denote the corresponding count for the three-sphere $S^3$.

**Theorem 1.** *At the native tetrahedron count $N$,*
$$
\log S_N \;\le\; \log H_N \;\le\; \gamma_*\,N\log N + O(N\log\log N),
$$
*where*
$$
\gamma_* \;=\; \frac{6\beta E_*}{E_* + D} \;=\; \frac{575640\,(3 + 64\log 2)}{143148992\log 2 - 3563607} \;=\; 0.285001142484652983\ldots,
$$
*with*
$$
E_* \;=\; \frac{95940}{319529} \;=\; 0.300254436999458578\ldots, \qquad \beta \;=\; \frac{3 + 64\log 2}{972}, \qquad D \;=\; 7\beta - \frac{1}{3}.
$$

This lowers the residual external-bundle fraction from $E = \frac{4204}{13977} = 0.300779852615010\ldots$ (and $\frac{4060}{13467} = 0.301477686195886\ldots$) to $E_* = \frac{95940}{319529} = 0.300254436999458\ldots$ and lowers the tetrahedron-scale leading coefficient from $\gamma = 0.285013665025551\ldots$ (and $0.285030231112319\ldots$) to $\gamma_* = 0.285001142484652\ldots$. The improvement comes from replacing the degree-capped single-root first-occurrence bound on the residual quotient links with a cutoff-free infinite greedy series and a collision-free pointwise active-component cherry merger cancellation, which requires inactivity only at the earlier neighbours of the indexed vertex rather than at both merged vertices. Section 3 also extends directed Brooks polygon recovery from $k \in \{2, 3\}$ to every fixed $k \ge 2$ and surviving-candidate random-order recovery from block cap $5$ to any fixed $M_{\mathrm{blk}} \ge 5$ ($M_{\mathrm{blk}} = 6$ already attaining the $M_{\mathrm{blk}} = \infty$ optimum), combining the resulting bounds algebraically across all degrees $d \ge 3$ without truncation. Section 4 constructs cubic bridge-trees where every connected single-root order has leading coefficient at least $2/15$ and the exact random-order component count has leading coefficient $11/90$. It also gives abstract $2m$-row ladder matrices on which fixed-pivot recovery with block cap $B_{\max}\le m$ retains at most half the rows. The latter tests what can be inferred from the matrix degree and dicolouring assumptions. Realization as a polygon minor of a triangulation is a separate question. [Surviving directed candidates](surviving-candidates-in-the-directed-polygon-bound.md) · [Directed polygon dependencies](directed-polygon-dependencies-in-the-sphere-upper-bound.md) · [Signed polygon walks](signed-polygon-walks-for-the-sphere-upper-bound.md) · [Original-size patch inverse](patch-potentials-and-external-bundles.md) · [Standalone verifier](verify_percolation_mergers_and_cutoff_free_polygon_bounds.py)

---

## 1. Pointwise active-component overcount and one-sided percolation mergers

Start from a complete meridian diagram of genus $g$ with nonsingular rational red–blue intersection matrix, red degree at most $D_{\mathrm{red}}$, blue circuit length at most three, patch size limit $B$, at most $b$ bad blue circuits, and simple split patch graph $G$ as in [patch-potentials-and-external-bundles.md](patch-potentials-and-external-bundles.md) and [signed-polygon-walks-for-the-sphere-upper-bound.md](signed-polygon-walks-for-the-sphere-upper-bound.md). Keep one good oriented three-patch blue triangle per occupied unordered triple of original patches. Iteratively peel any bundle row of triangle-degree $1$ together with its unique good triangle (which restores that bundle in reverse once the other two sides of its triangle are installed), and set aside and seed the $e_0$ resulting zero-row bundles. Write $b' := b - e_0 \ge 0$ (since deleting $b$ bad columns leaves row corank at most $b$, each degree-$1$ peeling preserves row corank, and the $e_0$ zero rows contribute $e_0$ directly to row corank), $e = \sum_{d \ge 2} e_d$ for the remaining residual bundles partitioned by residual triangle-degree $d_i \ge 2$, and $M$ for the residual bundle-by-triangle incidence matrix of row corank at most $b'$.

Refine the vertices of $G$ by splitting each patch vertex into the connected components of its residual local quotient link (on the $e$ remaining residual bundles), omitting empty vertices, to obtain the residual split graph $G^{\bullet}$ on $K$ vertices. Explicitly, because there is at most one bundle between any unordered pair $\{P, Q\}$ of original patches, a residual bundle $i$ on $\{P, Q\}$ of residual triangle-degree $d_i \ge 2$ lies in $d_i$ selected residual triangles on pairwise distinct third original patches $R_1, \dots, R_{d_i} \notin \{P, Q\}$. At the $P$-endpoint of $i$, those $d_i$ triangles join $i$ to the $d_i$ pairwise distinct residual bundles on $\{P, R_1\}, \dots, \{P, R_{d_i}\}$, whose opposite endpoints lie in the pairwise distinct original patches $R_1, \dots, R_{d_i}$ (all distinct from $P$). Furthermore, every component $C \in V(G^{\bullet})$ resides in a single original patch $P$, no external bundle joins two pieces of the same original patch, at most one bundle joins any unordered pair $\{P, Q\}$ of distinct original patches, and each residual triangle connects its two incident sides at all three corners and thus remains a $3$-cycle in $G^{\bullet}$. Consequently:

1. Every residual local link component $C \in V(G^{\bullet})$ is a connected **simple** graph in which each local bundle occurrence $u \in V(C)$ has degree $\deg_C(u) = d_u \ge 2$ equal to its residual triangle-degree;
2. $G^{\bullet}$ is itself a **simple** graph on $K$ vertices with $e$ edges, in which for every $C \in V(G^{\bullet})$ the $|V(C)|$ vertices of $C$ correspond bijectively to $|V(C)|$ pairwise distinct neighbours of $C$ in $G^{\bullet}$ (all distinct from $C$);
3. Every connected component of $G^{\bullet}$ has at least four vertices (an edge of $G^{\bullet}$ lies in at least two residual triangles using distinct third patches), and vertex potentials on $G^{\bullet}$ annihilate every triangle column, so the $c$ connected components of $G^{\bullet}$ satisfy $K - c \le e - \operatorname{rank}(M) \le b'$ and $c \le K/4$, giving $K \le \frac{4}{3}b'$ (including the empty-core case $e = 0$, where $K = c = 0$).

Under any vertex order $\pi$ on $V(G^{\bullet})$, at each $C \in V(G^{\bullet})$ call a local vertex $u \in V(C)$ *active* if its opposite neighbour in $G^{\bullet}$ precedes $C$ in $\pi$, and write $C_{\mathrm{act}}(\pi)$ for the induced subgraph of $C$ on its active vertices. Seeding the $e_0$ zero-row bundles together with one bundle from each connected component of $C_{\mathrm{act}}(\pi)$ for every $C \in V(G^{\bullet})$ installs all residual bundles by induction along $\pi$ via residual good triangles and then all peeled degree-$1$ bundles in reverse, using zero walk instructions. Thus any upper bound on $e_0 + \mathbb{E}_{\pi}\bigl[\sum_{C \in V(G^{\bullet})} b_0(C_{\mathrm{act}}(\pi))\bigr]$ under a uniform random permutation $\pi$ of $V(G^{\bullet})$ bounds the minimum seed count $s$ of the walk-and-seed decoder under any nonnegative walk budget.

**Lemma 1 (Pointwise active-component overcount and one-sided cherry mergers).** *Fix $C \in V(G^{\bullet})$ and any total order $\prec_C$ on $V(C)$. For each $x \in V(C)$, put $N_{\prec_C}^-(x) := \{u \in N_C(x) : u \prec_C x\}$, $R_C(x) := |N_{\prec_C}^-(x)|$, and let $E_x(\pi)$ be the event that $x$ is active and every $u \in N_{\prec_C}^-(x)$ is inactive. Write $\mathcal{F}(\pi) := \{x \in V(C) : E_x(\pi)\}$, and for $b \in \mathcal{F}(\pi)$ let $K(b) \in \pi_0(C_{\mathrm{act}}(\pi))$ denote the active connected component containing $b$.*

*(i) For every permutation $\pi$ of $V(G^{\bullet})$,*
$$
b_0\bigl(C_{\mathrm{act}}(\pi)\bigr) \;=\; \sum_{x \in V(C)} \mathbf{1}_{E_x(\pi)} \;-\; \Bigl|\bigl\{b \in \mathcal{F}(\pi) : \exists\,a \in V(K(b)) \text{ with } a \prec_C b\bigr\}\Bigr|.
$$

*(ii) Suppose $S_{\mathrm{idx}}(C) \subseteq V(C)$ is an index subset and to each $b \in S_{\mathrm{idx}}(C)$ we assign a single event $\mathcal{E}_b(\pi) := \{A_b \text{ all active},\; I_b \text{ all inactive}\}$ such that $A_b, I_b \subseteq V(C)$ satisfy $A_b \cap I_b = \emptyset$, $b \in A_b$, $N_{\prec_C}^-(b) \subseteq I_b$, and $C[A_b]$ contains a path from $b$ to at least one vertex $a \in A_b$ with $a \prec_C b$. Then pointwise for every $\pi$,*
$$
b_0\bigl(C_{\mathrm{act}}(\pi)\bigr) \;\le\; \sum_{x \in V(C)} \mathbf{1}_{E_x(\pi)} \;-\; \sum_{b \in S_{\mathrm{idx}}(C)} \mathbf{1}_{\mathcal{E}_b(\pi)},
$$
*and under a uniform random permutation $\pi$ of $V(G^{\bullet})$,*
$$
\mathbb{P}_{\pi}\bigl[E_x(\pi)\bigr] \;=\; p\bigl(R_C(x)\bigr) \;:=\; \frac{1}{(R_C(x) + 1)(R_C(x) + 2)}, \qquad \mathbb{P}_{\pi}\bigl[\mathcal{E}_b(\pi)\bigr] \;=\; \frac{|A_b|!\,|I_b|!}{(|A_b| + |I_b| + 1)!},
$$
*with $p(0) = \frac{1}{2}$ at the $\prec_C$-minimum vertex $r_C$ (where $R_C(r_C) = 0$).*

*(iii) In particular, given $a \prec_C b \prec_C y$ in $V(C)$ with $a \sim_C y$, $b \sim_C y$, and $a \not\sim_C b$, the **one-sided $3$-vertex cherry** $\mathcal{M}_3(y;\; a, b)$ indexed at $b$ with $A_b := \{a, b, y\}$ ($|A_b| = 3$) and $I_b := N_{\prec_C}^-(b)$ ($|I_b| = R_C(b)$) satisfies the hypotheses of (ii) with*
$$
\mathbb{P}_{\pi}\bigl[\mathcal{M}_3(y;\; a, b)\bigr] \;=\; q\bigl(R_C(b)\bigr), \qquad q(m) \;:=\; \frac{6}{(m + 1)(m + 2)(m + 3)(m + 4)}.
$$

*Proof.* For (i), every active component $K \in \pi_0(C_{\mathrm{act}}(\pi))$ is non-empty and its $\prec_C$-minimum $x_{\min}(K) := \min_{\prec_C} V(K)$ lies in $V(K) \cap \mathcal{F}(\pi)$: any $u \in N_{\prec_C}^-(x_{\min}(K))$ satisfies $u \prec_C x_{\min}(K)$ and $u \sim_C x_{\min}(K)$, so $u$ cannot be active without belonging to $V(K)$ and contradicting minimality of $x_{\min}(K)$. Conversely, every $b \in \mathcal{F}(\pi)$ is active and belongs to a unique active component $K(b) \in \pi_0(C_{\mathrm{act}}(\pi))$, with $b \neq x_{\min}(K(b))$ if and only if $V(K(b))$ contains some vertex $a \prec_C b$. Summing $|V(K) \cap \mathcal{F}(\pi)| - 1$ over $K \in \pi_0(C_{\mathrm{act}}(\pi))$ gives (i).

For (ii), if $\mathcal{E}_b(\pi)$ holds then $b$ is active and $N_{\prec_C}^-(b) \subseteq I_b$ is inactive, so $b \in \mathcal{F}(\pi)$; moreover $A_b \subseteq V(C_{\mathrm{act}}(\pi))$ and the path in $C[A_b]$ from $b$ to $a \in A_b$ places $a \prec_C b$ in $V(K(b))$. Because at most one event $\mathcal{E}_b$ is indexed by each distinct vertex $b \in S_{\mathrm{idx}}(C)$, $\sum_{b \in S_{\mathrm{idx}}(C)} \mathbf{1}_{\mathcal{E}_b(\pi)}$ is a sum of indicators over a subset of $\{b \in \mathcal{F}(\pi) : \exists\,a \in V(K(b)),\, a \prec_C b\}$, proving the pointwise inequality (no disjointness between $A_b \cup I_b$ for distinct $b$ is required). Since $G^{\bullet}$ is simple, the opposite neighbours in $G^{\bullet}$ of any disjoint subsets $A, I \subseteq V(C)$ together with $C$ itself form $|A| + |I| + 1$ pairwise distinct vertices of $V(G^{\bullet})$. Under uniform $\pi$, all $(|A| + |I| + 1)!$ relative orderings of these vertices are equally likely, and exactly $|A|!\,|I|!$ of them place all of $A$ before $C$ and all of $I$ after $C$. Taking $(A, I) = (\{x\}, N_{\prec_C}^-(x))$ and $(A, I) = (A_b, I_b)$ yields the two probability formulas.

For (iii), in $\mathcal{M}_3(y;\; a, b)$ we have $|A_b| = 3$ since $a \prec_C b \prec_C y$; $b \notin N_{\prec_C}^-(b)$ by irreflexivity, $y \notin N_{\prec_C}^-(b)$ since $b \prec_C y$, and $a \notin N_{\prec_C}^-(b)$ since $a \not\sim_C b$; and $b - y - a$ is a path in $C[A_b]$ to $a \prec_C b$. Thus $\mathbb{P}_{\pi}[\mathcal{M}_3(y;\; a, b)] = \frac{3!\,R_C(b)!}{(R_C(b) + 4)!} = q(R_C(b))$. $\square$

---

## 2. Cutoff-free greedy series, the universal high-vertex identity, and guaranteed mergers

On each connected simple component $C \in V(G^{\bullet})$ (where $\deg_C(v) \ge 2$ for all $v \in V(C)$), choose a root $r_C \in V_{\ge 3}(C) := \{v \in V(C) : \deg_C(v) \ge 3\}$ whenever $V_{\ge 3}(C) \neq \emptyset$, and choose $r_C \in V(C)$ arbitrarily if $V_{\ge 3}(C) = \emptyset$. Construct the total order $\prec_C$ by greedy maximum-adjacency growth from $r_C$: at each step, append an unchosen vertex maximizing the number of neighbours in the current prefix. Since $C$ is connected, every non-root vertex $u \in X_C := V(C) \setminus \{r_C\}$ satisfies $1 \le r_u \le d_u$, where we abbreviate $r_u := R_C(u)$ and $d_u := \deg_C(u)$.

For every integer $t \ge 1$, recall from [homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md](homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md) and [signed-polygon-walks-for-the-sphere-upper-bound.md](signed-polygon-walks-for-the-sphere-upper-bound.md) that greedy maximum-adjacency growth satisfies
$$
\Sigma_t \;:=\; -\sum_{u \in X_C} G_t(d_u, r_u) \;\ge\; 0, \qquad G_t(d, r) \;:=\; (d + t + 1 - 2r)\,\mathbf{1}_{r \le t} - (t + 1).
$$
Instead of truncating at $t = 6$ or $t = 8$ and capping high degrees, define the infinite weight sequence
$$
\mu_1 \;:=\; \frac{1}{30}, \qquad \mu_t \;:=\; \frac{p(t) - p(t + 1)}{2} \;=\; \frac{1}{(t + 1)(t + 2)(t + 3)} \quad (t \ge 2), \qquad \lambda_t \;:=\; \mu_t - \mu_{t + 1} \;>\; 0 \quad (t \ge 1).
$$
For any fixed $(d, r)$ with $1 \le r \le d$, $G_t(d, r) = d - 2r$ is independent of $t$ for all $t \ge r$, and $\sum_{t = r}^{\infty} \lambda_t = \mu_r$ telescopes identically (on the finite graph $C$, $\Sigma_t = \sum_{u \in X_C}(2r_u - d_u)$ is likewise constant for all $t \ge \max_{u \in X_C} r_u$). Define
$$
F_\infty(d, r) \;:=\; p(1) - p(r) + \sum_{t = 1}^{\infty} \lambda_t\,G_t(d, r).
$$

**Lemma 2 (Cutoff-free greedy identity and universal high-vertex bound).**

*(i) For every integer $d \ge 2$ and every $1 \le r \le d$,*
$$
F_\infty(d, r) \;=\;
\begin{cases}
\dfrac{d - 2}{30} & (r = 1), \\[8pt]
\dfrac{7}{120} - \dfrac{1}{2}\,p(r) + (d - r)\,\mu_r & (r \ge 2).
\end{cases}
$$
*Putting $c_2 := 0$ and $c_d := \frac{7}{60} - p(d)$ for all $d \ge 3$, we have $\Delta F_\infty(d, r) := F_\infty(d, r) - \frac{1}{2}c_d \ge 0$ for all $d \ge 2$ and $1 \le r \le d$, with $\Delta F_\infty(2, 2) = \frac{1}{60}$ and $\Delta F_\infty(d, 1) \ge \frac{d - 3}{40}$ for all $d \ge 4$. Consequently,*
$$
\sum_{u \in X_C} p(r_u) \;=\; \sum_{u \in X_C}\Bigl(\frac{1}{6} - \frac{1}{2}\,c_{d_u}\Bigr) - S_{\mathrm{greedy}}(C), \qquad
S_{\mathrm{greedy}}(C) \;:=\; \sum_{u \in X_C} \Delta F_\infty(d_u, r_u) + \sum_{t = 1}^{\infty} \lambda_t \Sigma_t \;\ge\; \frac{1}{60}\,\Sigma_1 + \frac{1}{60}\,n_{2, 2} + \frac{1}{40}\,S_{\ge 4}^{(1)},
$$
*where $A_r := \{u \in X_C : r_u = r\}$, $A_{\ge 3} := \{u \in X_C : r_u \ge 3\}$, $n_{2, 2} := |\{u \in A_2 : d_u = 2\}|$, and $S_{\ge 4}^{(1)} := \sum_{u \in A_1,\, d_u \ge 4} (d_u - 3)$.*

*(ii) Every greedy maximum-adjacency order $\prec_C$ on $C$ satisfies the exact identity*
$$
|X_C \cap V_{\ge 3}(C)| + 3\,\Sigma_2 + S_{\ge 4}^{(1)} + 3\sum_{u \in A_2,\, d_u \ge 4}(d_u - 3) \;=\; 6\,|A_{\ge 3}| + 2\,\Sigma_1 + 2\,n_{2, 2},
$$
*and therefore*
$$
|X_C \cap V_{\ge 3}(C)| + S_{\ge 4}^{(1)} \;\le\; 6\,|A_{\ge 3}| + 2\,\Sigma_1 + 2\,n_{2, 2}.
$$

*Proof.* For (i), at $r = 1$ we have $G_t(d, 1) = d - 2$ for all $t \ge 1$, so $F_\infty(d, 1) = (d - 2)\sum_{t = 1}^{\infty} \lambda_t = (d - 2)\mu_1 = \frac{d - 2}{30}$. At $r = 2$, $G_1(d, 2) = -2$ and $G_t(d, 2) = d - 4$ for all $t \ge 2$, giving $F_\infty(d, 2) = \frac{1}{6} - \frac{1}{12} - 2\lambda_1 + (d - 4)\mu_2 = \frac{1}{12} - \frac{1}{30} + (d - 4)\cdot\frac{1}{60} = \frac{1}{60} + (d - 2)\mu_2 = \frac{7}{120} - \frac{1}{2}p(2) + (d - 2)\mu_2$. For $2 \le r < d$, comparing $r + 1$ with $r$ term-by-term gives $G_t(d, r + 1) - G_t(d, r) = 0$ for $t < r$, $-(r + 1) - (d - 2r) = -(d - r + 1)$ for $t = r$, and $(d - 2r - 2) - (d - 2r) = -2$ for $t \ge r + 1$; hence
$$
F_\infty(d, r + 1) - F_\infty(d, r) \;=\; \bigl(p(r) - p(r + 1)\bigr) - (d - r + 1)\lambda_r - 2\mu_{r + 1} \;=\; 2\mu_r - (d - r + 1)(\mu_r - \mu_{r + 1}) - 2\mu_{r + 1} \;=\; -(d - r - 1)\lambda_r \;\le\; 0.
$$
Since $\bigl(-\frac{1}{2}p(r + 1) + (d - r - 1)\mu_{r + 1}\bigr) - \bigl(-\frac{1}{2}p(r) + (d - r)\mu_r\bigr) = \mu_r + (d - r - 1)\mu_{r + 1} - (d - r)\mu_r = -(d - r - 1)\lambda_r$, induction on $r$ proves the closed form for all $2 \le r \le d$ as well as monotonicity $F_\infty(d, r) \ge F_\infty(d, d)$ for $2 \le r \le d$. At $d = 2$, $F_\infty(2, 1) = 0 = \frac{1}{2}c_2$ and $F_\infty(2, 2) = \frac{1}{60}$, so $\Delta F_\infty(2, 2) = \frac{1}{60}$. For $d \ge 3$, $F_\infty(d, d) = \frac{7}{120} - \frac{1}{2}p(d) = \frac{1}{2}c_d$, so $\Delta F_\infty(d, r) \ge 0$ for all $2 \le r \le d$. At $r = 1$, $\Delta F_\infty(3, 1) = \frac{1}{30} - \frac{1}{30} = 0$, and for $d \ge 4$,
$$
\Delta F_\infty(d, 1) \;=\; \frac{d - 2}{30} - \frac{7}{120} + \frac{1}{2}p(d) \;=\; \frac{4d - 15}{120} + \frac{1}{2(d + 1)(d + 2)} \;\ge\; \frac{d - 3}{40},
$$
by direct check at $d = 4$ ($\frac{1}{120} + \frac{1}{60} = \frac{1}{40}$) and $d = 5$ ($\frac{5}{120} + \frac{1}{84} = \frac{15}{280} > \frac{14}{280} = \frac{2}{40}$), and $\frac{4d - 15}{120} - \frac{3d - 9}{120} = \frac{d - 6}{120} \ge 0$ for $d \ge 6$. Rearranging $p(1) - p(r_u) = \frac{1}{2}c_{d_u} + \Delta F_\infty(d_u, r_u) - \sum_{t = 1}^{\infty} \lambda_t G_t(d_u, r_u)$, summing over $u \in X_C$, and noting $\lambda_1 = \frac{1}{30} - \frac{1}{60} = \frac{1}{60}$ and $\lambda_t \Sigma_t \ge 0$ for $t \ge 2$ yields the bound on $S_{\mathrm{greedy}}(C)$.

For (ii), observe that $-G_1(d, r)$ equals $2 - d$ if $r = 1$ and $2$ if $r \ge 2$, while $-G_2(d, r)$ equals $2 - d$ if $r = 1$, $4 - d$ if $r = 2$, and $3$ if $r \ge 3$. We verify
$$
\mathbf{1}_{d \ge 3} + 3\bigl(-G_2(d, r)\bigr) + (d - 3)\mathbf{1}_{r = 1,\, d \ge 4} + 3(d - 3)\mathbf{1}_{r = 2,\, d \ge 4} \;=\; 6\,\mathbf{1}_{r \ge 3} + 2\bigl(-G_1(d, r)\bigr) + 2\,\mathbf{1}_{d = 2,\, r = 2}
$$
across all pairs $(d \ge 2, 1 \le r \le d)$:
- $r = 1,\, d = 2$: $0 + 0 + 0 + 0 = 0 + 0 + 0$;
- $r = 1,\, d = 3$: $1 + 3(-1) + 0 + 0 = -2 = 0 + 2(-1) + 0$;
- $r = 1,\, d \ge 4$: $1 + 3(2 - d) + (d - 3) + 0 = 4 - 2d = 0 + 2(2 - d) + 0$;
- $r = 2,\, d = 2$: $0 + 3(2) + 0 + 0 = 6 = 0 + 2(2) + 2$;
- $r = 2,\, d = 3$: $1 + 3(1) + 0 + 0 = 4 = 0 + 2(2) + 0$;
- $r = 2,\, d \ge 4$: $1 + 3(4 - d) + 0 + 3(d - 3) = 4 = 0 + 2(2) + 0$;
- $r \ge 3,\, d \ge 3$: $1 + 3(3) + 0 + 0 = 10 = 6 + 2(2) + 0$.

Summing this identity over all $u \in X_C$ gives the exact equality in (ii), and dropping the nonnegative terms $3\Sigma_2 \ge 0$ and $3\sum_{u \in A_2,\, d_u \ge 4}(d_u - 3) \ge 0$ from the left-hand side gives the inequality. $\square$

---

We now extract guaranteed one-sided mergers from $A_{\ge 3}$. For every $v \in A_2 \sqcup A_{\ge 3}$, write $a_1(v) := |N_{\prec_C}^-(v) \cap A_1|$ for the number of its earlier neighbours in $A_1$, and put $P_j := \{v \in A_2 \sqcup A_{\ge 3} : a_1(v) = j\}$.

**Lemma 3 (Greedy structure on $A_{\ge 3}$ and guaranteed one-sided mergers).** *Under any greedy maximum-adjacency order $\prec_C$ on $C$:*

*(i) Every $v \in A_2 \sqcup A_{\ge 3}$ satisfies $a_1(v) \le 2$, so $A_2 \sqcup A_{\ge 3} = P_0 \sqcup P_1 \sqcup P_2$, and*
$$
\Sigma_1 \;\ge\; 2\,|P_0| + |P_1| \;\ge\; \bigl|A_{\ge 3} \cap (P_0 \sqcup P_1)\bigr|.
$$

*(ii) For every $y \in A_{\ge 3} \cap P_2$, let $x_1(y) \prec_C x_2(y)$ be the two elements of $N_{\prec_C}^-(y) \cap A_1$. Then every remaining earlier neighbour $w \in N_{\prec_C}^-(y) \setminus A_1$ (at least one exists since $r_y \ge 3$) satisfies*
$$
x_1(y) \;\prec_C\; x_2(y) \;\prec_C\; w \;\prec_C\; y.
$$
*In particular $w \in X_C \setminus A_1$, $r_w \ge 2$, and $d_w \ge r_w + 1 \ge 3$.*

*(iii) Partition $A_{\ge 3} \cap P_2 = A_{\ge 3}^{(\mathrm{hi1})} \sqcup A_a \sqcup A_{bc}$, where $A_{\ge 3}^{(\mathrm{hi1})} := \{y \in A_{\ge 3} \cap P_2 : \max(d_{x_1(y)}, d_{x_2(y)}) \ge 4\}$, $A_a := \{y \in (A_{\ge 3} \cap P_2) \setminus A_{\ge 3}^{(\mathrm{hi1})} : x_1(y) \not\sim_C x_2(y)\}$, and $A_{bc} := \{y \in (A_{\ge 3} \cap P_2) \setminus A_{\ge 3}^{(\mathrm{hi1})} : x_1(y) \sim_C x_2(y)\}$. Then $|A_{\ge 3}^{(\mathrm{hi1})}| \le 3\,S_{\ge 4}^{(1)}$, and there exists a collision-free one-sided cherry assignment $\{\mathcal{E}_b\}_{b \in S_{\mathrm{idx}}(C)}$ satisfying Lemma 1(ii)–(iii) such that for every target credit $w_* \in \bigl[0, \frac{1}{20}\bigr]$,*
$$
S_{\mathrm{merger}}(C) \;:=\; \sum_{b \in S_{\mathrm{idx}}(C)} \mathbb{P}_{\pi}\bigl[\mathcal{E}_b(\pi)\bigr] \;\ge\; w_*\bigl(|A_a| + |A_{bc}|\bigr) - \sum_{d \ge 3} \max\bigl(0,\; w_* - q(d - 1)\bigr)\,|X_C \cap V_{= d}(C)|.
$$

*Proof.* For (i), if some $v \in A_2 \sqcup A_{\ge 3}$ had three earlier neighbours $x_1 \prec_C x_2 \prec_C x_3$ in $A_1$, then at the step when $x_3$ is chosen, both $x_1$ and $x_2$ already belong to the prefix while $v \succ_C x_3$ is unchosen and has at least two neighbours ($x_1, x_2$) in the prefix, contradicting greedy selection of $x_3$ with $r_{x_3} = 1$. Thus $a_1(v) \le 2$ for all $v \in A_2 \sqcup A_{\ge 3}$. Counting the $d_u - 1$ later neighbours of each $u \in A_1$ gives $\sum_{u \in A_1}(d_u - 1) = e_{\prec}(A_1, A_1) + \sum_{v \in A_2 \sqcup A_{\ge 3}} a_1(v)$, where $e_{\prec}(A_1, A_1)$ is the number of edges inside $A_1$; since each $u' \in A_1$ has at most one earlier neighbour in $A_1$, $e_{\prec}(A_1, A_1) \le |A_1|$. Hence
$$
\Sigma_1 \;=\; 2\bigl(|A_2| + |A_{\ge 3}|\bigr) - \sum_{u \in A_1}(d_u - 2) \;=\; \bigl(|A_1| - e_{\prec}(A_1, A_1)\bigr) + \sum_{v \in A_2 \sqcup A_{\ge 3}}\bigl(2 - a_1(v)\bigr) \;\ge\; 2\,|P_0| + |P_1|.
$$

For (ii), let $y \in A_{\ge 3} \cap P_2$ and $w \in N_{\prec_C}^-(y) \setminus A_1$. Note $w \neq x_1(y)$ since $x_1(y) \in A_1$ and $w \notin A_1$. If $w \prec_C x_2(y)$, then at the step when $x_2(y)$ is chosen, both $w$ and $x_1(y)$ already belong to the prefix while $y \succ_C x_2(y)$ is unchosen and adjacent to both $w$ and $x_1(y)$, contradicting greedy selection of $x_2(y)$ with $r_{x_2(y)} = 1$. Therefore $x_1(y) \prec_C x_2(y) \prec_C w \prec_C y$. In particular $w \neq r_C$ (so $w \in X_C \setminus A_1$, forcing $r_w \ge 2$), and because $y \succ_C w$ is a later neighbour of $w$, $d_w \ge r_w + 1 \ge 3$.

For (iii), every $u \in A_1$ with $d_u \ge 4$ has $r_u = 1$ earlier neighbour and $d_u - 1 \le 3(d_u - 3)$ later neighbours in $X_C$, so $|A_{\ge 3}^{(\mathrm{hi1})}| \le \sum_{u \in A_1,\, d_u \ge 4}(d_u - 1) \le 3\,S_{\ge 4}^{(1)}$.

Next we construct a distinct one-sided cherry for every $y \in A_a \sqcup A_{bc}$:
- *On $A_a$:* for each $y \in A_a$, we have $x_1(y) \prec_C x_2(y) \prec_C y$ with $x_1(y) \not\sim_C x_2(y)$ and $x_2(y) \in A_1$, so $\mathcal{M}_3(y;\; x_1(y), x_2(y))$ is a valid cherry indexed at $b(y) := x_2(y) \in A_1$ of probability $q(1) = \frac{1}{20}$. We claim $y \mapsto x_2(y)$ is **injective** on $A_a$. Suppose $y_1 \neq y_2$ in $A_a$ shared $b := x_2(y_1) = x_2(y_2) \in A_1$. Since $d_b \le 3$ and $b$ has one earlier neighbour $u_0 \prec_C b$ and two distinct later neighbours $y_1, y_2 \succ_C b$, we have $N_C(b) = \{u_0, y_1, y_2\}$. Immediately before $b$ is selected with $r_b = 1$, greedy maximality implies every unchosen vertex has at most $1$ neighbour in the prefix, while $y_1$ and $y_2$ already have $x_1(y_1)$ and $x_1(y_2)$ in the prefix; appending $b$ raises the prefix-neighbour count of $y_1$ and $y_2$ to $2$ and leaves all other unchosen vertices at $\le 1$, forcing the very next greedy step to select $y_1$ or $y_2$ with $r = 2$, contradicting $y_1, y_2 \in A_{\ge 3}$.
- *On $A_{bc}$:* for each $y \in A_{bc}$, we have $d_{x_1(y)} \le 3$, $d_{x_2(y)} \le 3$, and $x_1(y) \sim_C x_2(y)$. Since $x_1(y) \in A_1$ has one earlier neighbour $u_0 \prec_C x_1(y)$ and two distinct later neighbours $x_2(y) \prec_C y$, we have $d_{x_1(y)} = 3$ and $N_C(x_1(y)) = \{u_0, x_2(y), y\}$. In particular, $x_1(y)$ is the unique earlier neighbour of $x_2(y)$ and $y$ is the unique neighbour of $x_1(y)$ outside $\{u_0, x_2(y)\}$, so $y \mapsto x_2(y)$ is injective on $A_{bc}$. Put $w(y) := \min_{\prec_C}(N_{\prec_C}^-(y) \setminus A_1) \in X_C \setminus A_1$. By (ii), $x_1(y) \prec_C x_2(y) \prec_C w(y) \prec_C y$, so $w(y) \notin \{u_0, x_2(y), y\} = N_C(x_1(y))$, i.e., $x_1(y) \not\sim_C w(y)$. Thus $\mathcal{M}_3(y;\; x_1(y), w(y))$ is a valid cherry indexed at $b(y) := w(y) \in X_C \setminus A_1$; since $y \succ_C w(y)$ is a later neighbour of $w(y)$, $r_{w(y)} \le d_{w(y)} - 1$ and its probability is $q(r_{w(y)}) \ge q(d_{w(y)} - 1)$. Moreover, $y \mapsto w(y)$ is **injective** on $A_{bc}$: if $y_1 \neq y_2$ in $A_{bc}$ shared $w := w(y_1) = w(y_2)$, then by injectivity of $x_2$ on $A_{bc}$ we may assume $x_2(y_1) \prec_C x_2(y_2)$, and (ii) applied to $y_2$ gives $x_1(y_1) \prec_C x_2(y_1) \prec_C x_2(y_2) \prec_C w \prec_C y_1$; at the step when $x_2(y_2) \in A_1$ is selected with $r_{x_2(y_2)} = 1$, both $x_1(y_1)$ and $x_2(y_1)$ already lie in the prefix while unchosen $y_1$ is adjacent to both, contradicting greedy maximality.

Because $b(y) \in A_1$ for $y \in A_a$ and $b(y) \in X_C \setminus A_1$ for $y \in A_{bc}$, the index map $y \mapsto b(y)$ is injective on the entire union $A_a \sqcup A_{bc}$. For any $w_* \in \bigl[0, \frac{1}{20}\bigr]$, each $y \in A_a$ contributes $\frac{1}{20} \ge w_*$ and each $y \in A_{bc}$ contributes at least $q(d_{w(y)} - 1) \ge w_* - \max\bigl(0, w_* - q(d_{w(y)} - 1)\bigr)$ at its distinct vertex $w(y) \in X_C \cap V_{\ge 3}(C)$, proving (iii). $\square$

---

**Theorem 2 (Cutoff-free merger-canceled seed bound).** *For any target credit $w_* \in \bigl[0, \frac{1}{20}\bigr]$, put $c_2(w_*) := 0$ and, for every integer $d \ge 3$,*
$$
c_d(w_*) \;:=\; \frac{7}{60} - p(d) + 2\min\Bigl(\frac{1}{680},\; \frac{w_*}{6}\Bigr) - 2\max\bigl(0,\; w_* - q(d - 1)\bigr).
$$
*In particular, at $w_* := \frac{187}{47970} \in \bigl(\frac{1}{280}, \frac{1}{140}\bigr)$, writing $c_d^* := c_d\bigl(\frac{187}{47970}\bigr)$ gives $c_2^* = 0$ and*
$$
c_d^* \;=\;
\begin{cases}
\dfrac{7}{60} - p(d) + \dfrac{187}{143910} & (d \in \{3, 4\}), \\[8pt]
\dfrac{31709}{287820} - p(d) + 2\,q(d - 1) & (d \ge 5).
\end{cases}
$$
*Under any nonnegative walk budget (in particular with zero walk instructions), the minimum seed count $s$ satisfies the explicit degree-cap-free bound*
$$
s \;\le\; \frac{1}{3}\,e \;-\; \sum_{d \ge 3} c_d(w_*)\,e_d \;+\; b \qquad \bigl(\text{and in particular } s \;\le\; \frac{1}{3}\,e \;-\; \sum_{d \ge 3} c_d^*\,e_d \;+\; b\bigr).
$$

*Proof.* Fix $w_* \in \bigl[0, \frac{1}{20}\bigr]$ and set $\delta(w_*) := \min\bigl(\frac{1}{680}, \frac{w_*}{6}\bigr)$. At $w_* = \frac{187}{47970}$, we have $q(4) = \frac{1}{280} < \frac{187}{47970} < \frac{1}{140} = q(3) < q(2) = \frac{1}{60} < \frac{1}{20}$ and $\frac{w_*}{6} = \frac{187}{287820} < \frac{1}{680}$, so the piecewise formula for $c_d^*$ agrees with $c_d(w_*)$ at $d \in \{3, 4\}$ (where $w_* < q(d - 1)$) and at $d \ge 5$ (where $q(d - 1) \le q(4) < w_*$ and $\frac{7}{60} + \frac{187}{143910} - \frac{374}{47970} = \frac{33579 + 374 - 2244}{287820} = \frac{31709}{287820}$).

Fix any component $C \in V(G^{\bullet})$. Combining Lemma 2(ii) with Lemma 3(i),(iii) gives
$$
|X_C \cap V_{\ge 3}(C)| + S_{\ge 4}^{(1)} \;\le\; 6\bigl(\Sigma_1 + 3\,S_{\ge 4}^{(1)} + |A_a| + |A_{bc}|\bigr) + 2\,\Sigma_1 + 2\,n_{2, 2},
$$
so
$$
|X_C \cap V_{\ge 3}(C)| \;\le\; 8\,\Sigma_1 + 2\,n_{2, 2} + 17\,S_{\ge 4}^{(1)} + 6\bigl(|A_a| + |A_{bc}|\bigr).
$$
Multiply by $\delta(w_*)$. Since $8\delta(w_*) \le \frac{8}{680} < \frac{1}{60}$, $2\delta(w_*) \le \frac{2}{680} < \frac{1}{60}$, $17\delta(w_*) \le \frac{17}{680} = \frac{1}{40}$, and $6\delta(w_*) \le w_*$, Lemma 2(i) and Lemma 3(iii) give
$$
S_{\mathrm{greedy}}(C) + S_{\mathrm{merger}}(C) \;\ge\; \sum_{d \ge 3}\Bigl(\delta(w_*) - \max\bigl(0,\; w_* - q(d - 1)\bigr)\Bigr)\,|X_C \cap V_{= d}(C)| \;=\; \sum_{u \in X_C} \frac{1}{2}\bigl(c_{d_u}(w_*) - c_{d_u}\bigr).
$$
By Lemma 1(ii) and Lemma 2(i),
$$
\mathbb{E}_{\pi}\bigl[b_0(C_{\mathrm{act}}(\pi))\bigr] \;\le\; \frac{1}{2} + \sum_{u \in X_C} p(r_u) - S_{\mathrm{merger}}(C) \;\le\; \frac{1}{2} + \sum_{u \in X_C}\Bigl(\frac{1}{6} - \frac{1}{2}\,c_{d_u}(w_*)\Bigr).
$$
For every $w_* \in \bigl[0, \frac{1}{20}\bigr]$ and every $d \ge 2$, we have $c_d(w_*) < \frac{7}{60} + \frac{2}{680} < \frac{1}{6}$, so including the root $r_C$ inside the vertex sum adds $\frac{1}{2} - \bigl(\frac{1}{6} - \frac{1}{2}c_{d_{r_C}}(w_*)\bigr) = \frac{1}{3} + \frac{1}{2}c_{d_{r_C}}(w_*) < \frac{5}{12}$. Summing over all $K \le \frac{4}{3}b'$ components $C \in V(G^{\bullet})$, recalling that each residual bundle of degree $d$ has two endpoints of degree $d$ across $\bigsqcup_{C \in V(G^{\bullet})} V(C)$, and adding the $e_0$ zero-row seeds ($b' = b - e_0 \ge 0$) gives
$$
s \;\le\; e_0 + \sum_{C \in V(G^{\bullet})} \mathbb{E}_{\pi}\bigl[b_0(C_{\mathrm{act}}(\pi))\bigr] \;\le\; \frac{1}{3}\,e - \sum_{d \ge 3} c_d(w_*)\,e_d + e_0 + \frac{5}{12}\,K \;\le\; \frac{1}{3}\,e - \sum_{d \ge 3} c_d(w_*)\,e_d + b,
$$
since $e_0 + \frac{5}{12}\cdot\frac{4}{3}(b - e_0) = e_0 + \frac{5}{9}(b - e_0) \le b$. $\square$

---

## 3. All-$k$ directed Brooks, block-six surviving candidates, and the combined exponent

We first note that both the directed Brooks polygon bound of [directed-polygon-dependencies-in-the-sphere-upper-bound.md](directed-polygon-dependencies-in-the-sphere-upper-bound.md) and the surviving-candidate random-order bound of [surviving-candidates-in-the-directed-polygon-bound.md](surviving-candidates-in-the-directed-polygon-bound.md) extend to general fixed degree cutoffs.

**Proposition 3 (All-$k$ directed Brooks and all-$M_{\mathrm{blk}}$ surviving-candidate recovery).** *Write $h := \sum_{d \ge 3} e_d$.*

*(i) For every fixed integer $k \ge 2$, under a two-phase linear walk budget of at most $\bigl(3\max(3, k + 1) + 3\bigr)g = O_k(g)$ steps,*
$$
s \;\le\; h \;-\; \frac{1}{k}\sum_{3 \le d \le k + 1} e_d \;+\; O(b).
$$

*(ii) For every fixed integer $M_{\mathrm{blk}} \ge 5$, under a two-phase linear walk budget of at most $(3 M_{\mathrm{blk}} + 3)g = O_{M_{\mathrm{blk}}}(g)$ steps,*
$$
s \;\le\; \sum_{d \ge 3}\bigl(1 - f_d^{(M_{\mathrm{blk}})}\bigr)\,e_d \;+\; O(b), \qquad f_d^{(M_{\mathrm{blk}})} \;:=\; \frac{1}{d} + \frac{\mathbf{1}_{3 \le d \le M_{\mathrm{blk}}}}{(d - 1)\,d\,(d + 2)}.
$$

*Proof.* For (i), put $X_k := \{i : 3 \le d_i \le k + 1\}$. As in [directed-polygon-dependencies-in-the-sphere-upper-bound.md](directed-polygon-dependencies-in-the-sphere-upper-bound.md), the balanced polygon circulations $v_P$ restricted to $X_k$ have rank at least $|X_k| - b'$. Seed all high rows outside $X_k$, choose a full-rank nonsingular square minor on $X_k$, seed the at most $b'$ unmatched rows in $X_k$, match each remaining row $i$ to a distinct pivot polygon via a nonzero determinant term, and form the dependency digraph $D_k$ with arcs $i \to j$ ($i \neq j$) whenever row $i$ has nonzero coefficient in the pivot polygon of $j$. Every vertex of $D_k$ has out-degree at most $k$, and processing the strongly connected components of $D_k$ in topological order makes every diagonal component block nonsingular.

On each strongly connected component $U$ of $D_k$:
- If $U$ admits a $k$-dicolouring (partition into $k$ acyclic induced subdigraphs), keep a largest colour class ($\ge |U|/k$ rows) in topological order and seed the rest; each kept row is then the unique remaining unknown in its pivot circulation and is recovered by a single walk on its polygon support.
- If $U$ is not $k$-dicolourable, take a minimal non-$k$-dicolourable induced subdigraph $U' \subseteq U$. Every vertex of $U'$ has in-degree and out-degree at least $k$ in $U'$ (otherwise a $k$-dicolouring of $U' \setminus \{v\}$ extends to $v$ using a colour absent from its in-neighbours or out-neighbours). Since $\Delta^+(D_k) \le k$, every vertex of $U'$ has out-degree $k$ (hence $\sum_{v \in U'} d_{U'}^-(v) = k|V(U')|$, forcing in-degree $k$ as well) inside $U'$, so no arc of $D_k$ leaves $U'$; strong connectivity of $U$ forces $U' = U$. By the directed Brooks theorem of Aboulker and Aubian (*Discrete Math.* **346** (2023), 113193, Theorem 1.2), for $k = 2$ the component $U$ is a bidirected odd cycle of length $m \ge 3$ (from which at least $(m + 1)/2 > m/2$ rows are recovered using invertible blocks of size at most $3$ as in [directed-polygon-dependencies-in-the-sphere-upper-bound.md](directed-polygon-dependencies-in-the-sphere-upper-bound.md)), while for **every $k \ge 3$** the unique exception is the bidirected clique $\overleftrightarrow{K_{k + 1}}$ on $k + 1$ vertices. Since the diagonal component submatrix on $U$ is invertible, taking the $k + 1$ linear combinations of its $k + 1$ pivot circulations that isolate each pivot recovers **all** $k + 1$ rows of $U$ ($1 > 1/k$), using paths in the union of those $k + 1$ polygon supports of total length at most $(k + 1)$ times the edge count of that union.

Because the balanced polygons use pairwise disjoint sets of at most $g$ triangles ($3g$ bundle incidences), the balanced-component walks take at most $3\max(3, k + 1)g$ steps, and the unbalanced low-degree chords take at most $3g$ steps, after which low-forest leaf peeling and reverse degree-$1$ closure complete the reconstruction without transmitting any dicolouring, minor, or order. Adding the at most $e_0 + 2b' = O(b)$ zero-row, low-chord, and unmatched seeds yields (i).

For (ii), apply the construction of [surviving-candidates-in-the-directed-polygon-bound.md](surviving-candidates-in-the-directed-polygon-bound.md) on a full-rank nonsingular minor of all high bundle rows ($d_i \ge 3$), replacing the small-component block threshold $5$ by $M_{\mathrm{blk}} \ge 5$: recover every strongly connected component of size at most $M_{\mathrm{blk}}$ in full as one invertible diagonal block ($1 > f_d^{(M_{\mathrm{blk}})}$) at balanced-walk cost at most $3 M_{\mathrm{blk}} g$ steps. In any strongly connected component $U$ of size $|U| \ge M_{\mathrm{blk}} + 1$, every row $v \in U$ with $3 \le d_v \le M_{\mathrm{blk}}$ has internal out-degree $k_v := |N_U^+(v)| \le d_v - 1$, so $|\{v\} \cup N_U^+(v)| = k_v + 1 \le d_v \le M_{\mathrm{blk}} < |U|$; strong connectivity of $U$ therefore guarantees a directed path $v \to w_v \to z_v$ in $U$ with $z_v \notin \{v\} \cup N_U^+(v)$ (and $1 \le k_v \le d_v - 1$). Under a uniform random total order of $U$, retaining $I \cup \{v \in J : w_v \notin J\}$ (where $I$ consists of vertices preceding all of $N_U^+(v)$ and $J$ consists of rows $v$ with $3 \le d_v \le M_{\mathrm{blk}}$ for which $z_v, w_v, v$ appear first in that order among $A_v := \{z_v, v\} \cup N_U^+(v)$) induces an acyclic forward subdigraph and recovers $v$ with probability at least $\frac{1}{k_v + 1} + \frac{1}{k_v(k_v + 1)(k_v + 2)}\bigl(1 - \frac{1}{k_v + 3}\bigr) = \frac{1}{k_v + 1} + \frac{1}{k_v(k_v + 1)(k_v + 3)} \ge f_{d_v}^{(M_{\mathrm{blk}})}$, proving (ii). $\square$

---

*Proof of Theorem 1.* Fix the two-phase decoder walk budget at $21g$ steps, so that Theorem 2 ($0$ steps), Proposition 3(ii) at $M_{\mathrm{blk}} = 6$ ($21g$ steps), Proposition 3(i) at $k = 2$ ($12g$ steps), Proposition 3(i) at $k = 3$ ($15g$ steps), and the lifted planar-core estimate ($0$ steps) all bound the same minimum seed count $s$. Combine Proposition 3(ii) at $M_{\mathrm{blk}} = 6$ with weight $\frac{23400}{31709}$, Proposition 3(i) at $k = 2$ with weight $\frac{4784}{31709}$, and Proposition 3(i) at $k = 3$ with weight $\frac{3525}{31709}$ ($\frac{23400 + 4784 + 3525}{31709} = 1$). Since $1 - f_3^{(6)} = \frac{19}{30}$, $1 - f_4^{(6)} = \frac{53}{72}$, $1 - f_5^{(6)} = \frac{111}{140}$, $1 - f_6^{(6)} = \frac{199}{240}$, and $1 - f_d^{(6)} = 1 - \frac{1}{d}$ for $d \ge 7$, this gives
$$
s \;\le\; \sum_{d \ge 3} a_d^*\,e_d \;+\; O(b),
$$
where
$$
a_3^* \;=\; \frac{19562}{31709}, \qquad
a_4^* \;=\; \frac{24359}{31709}, \qquad
a_5^* \;=\; \frac{188033}{221963}, \qquad
a_6^* \;=\; \frac{55423}{63418}, \qquad
a_d^* \;=\; 1 - \frac{23400}{31709\,d} \quad (d \ge 7).
$$

Set $\theta_* := \frac{31709}{287820}$ and use $c_d^* = c_d\bigl(\frac{187}{47970}\bigr)$ from Theorem 2. We verify $c_d^* \ge \theta_*\,a_d^*$ for **every** integer $d \ge 3$:
- At $d = 3$: $c_3^* = \frac{7}{60} - \frac{1}{20} + \frac{187}{143910} = \frac{9594 + 187}{143910} = \frac{9781}{143910} = \frac{19562}{287820} = \theta_*\,a_3^*$.
- At $d = 4$: $c_4^* = \frac{7}{60} - \frac{1}{30} + \frac{187}{143910} = \frac{23985 + 374}{287820} = \frac{24359}{287820} = \theta_*\,a_4^*$.
- At $d = 5$: $c_5^* - \theta_*\,a_5^* = \frac{6728}{71955} - \frac{188033}{2014740} = \frac{188384 - 188033}{2014740} = \frac{351}{2014740} = \frac{1}{5740} > 0$.
- At $d = 6$: $c_6^* = \frac{31709}{287820} - \frac{1}{56} + \frac{1}{252} = \frac{55423}{575640} = \theta_*\,a_6^*$.
- For every $d \ge 7$: $\theta_*\,a_d^* = \frac{31709}{287820} - \frac{23400}{287820\,d} = \frac{31709}{287820} - \frac{10}{123\,d}$. Comparing with $c_d^* = \frac{31709}{287820} - \frac{1}{(d + 1)(d + 2)} + \frac{12}{d(d + 1)(d + 2)(d + 3)}$ cancels $\frac{31709}{287820}$ identically and, putting $u := d - 7 \ge 0$, leaves
  $$
  c_d^* - \theta_*\,a_d^* \;=\; \frac{10\,d^3 - 63\,d^2 - 259\,d + 1536}{123\,d(d + 1)(d + 2)(d + 3)} \;=\; \frac{10\,u^3 + 147\,u^2 + 329\,u + 66}{123\,d(d + 1)(d + 2)(d + 3)} \;>\; 0,
  $$
  since $10(d + 1)(d + 2)(d + 3) - 123d(d + 3) + 1476 = 10d^3 - 63d^2 - 259d + 1536 = 10(u + 7)^3 - 63(u + 7)^2 - 259(u + 7) + 1536 = 10u^3 + 147u^2 + 329u + 66$. (Equality holds simultaneously at $d = 3, 4, 6$ and in the limit $d \to \infty$; explicitly, the four-point dual vector $(y_3, y_4, y_6, y_\infty) = \bigl(\frac{10}{13}, \frac{5}{13}, \frac{10}{1599}, \frac{359}{1599}\bigr)$ gives weight $1$ to Proposition 3(ii) for every $M_{\mathrm{blk}} \ge 6$ and to Proposition 3(i) at $k = 2, 3$, weight $\frac{57}{52} > 1$ at $k = 4$, weight $\frac{18}{13} - \frac{1855}{1599k} \ge \frac{1843}{1599} > 1$ for all $k \ge 5$, and value at most $\frac{31709}{287820} = \theta_*$ across all $w_* \in [0, \frac{1}{20}]$, certifying global linear-programming optimality of $\theta_*$. Even without surviving candidates, combining Theorem 2 at $w_* = \frac{17}{3120}$ with harmonic and $k \in \{2, 3\}$ Brooks gives $E = \frac{3120}{10367} = 0.300954953\ldots$, while $M_{\mathrm{blk}} = 5$ at $w_* = \frac{73}{18720}$ gives $E = \frac{18720}{62347} = 0.300255024\ldots$.)

To check the dual bound uniformly in the credit \(w\), write \(c_\infty(w)=\lim_{d\to\infty}c_d(w)\). The function \(\sum_{j\in\{3,4,6,\infty\}}y_jc_j(w)\) is concave, by the minimum and negative positive-part terms in Theorem 2. On \([q(5),q(3)]=[1/504,1/140]\), its slope is \(\sum_j y_j/3-2(y_6+y_\infty)=0\). This interval contains the chosen \(187/47970\), so the checked value is a global maximum. The fixed block cap six attains the resulting bound.

Taking $\frac{287820}{319529} = \frac{1}{1 + \theta_*}$ times Theorem 2 plus $\frac{31709}{319529} = \frac{\theta_*}{1 + \theta_*}$ times $s \le \sum_{d \ge 3} a_d^*\,e_d + O(b)$ cancels all degree-dependent terms as an upper bound and yields
$$
s \;\le\; E_*\,e \;+\; O(b), \qquad E_* \;=\; \frac{1}{3(1 + \theta_*)} \;=\; \frac{95940}{319529}.
$$

Finally, recall from [homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md](homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md) and [signed-polygon-walks-for-the-sphere-upper-bound.md](signed-polygon-walks-for-the-sphere-upper-bound.md) that the lifted planar-core estimate on the same residual core gives $s \le 6\beta g - D e + O(b)$ with $\beta = \frac{3 + 64\log 2}{972}$ and $D = 7\beta - \frac{1}{3} = \frac{448\log 2 - 303}{972} > 0$. Mixing $s \le E_*\,e + O(b)$ (weight $\frac{D}{E_* + D}$) with $s \le 6\beta g - D e + O(b)$ (weight $\frac{E_*}{E_* + D}$) cancels $e$ and gives
$$
s \;\le\; \gamma_*\,g \;+\; O(b), \qquad
\gamma_* \;=\; \frac{6\beta E_*}{E_* + D} \;=\; \frac{6 \cdot 95940\,(3 + 64\log 2)}{972 \cdot 95940 + 319529\,(448\log 2 - 303)} \;=\; \frac{575640\,(3 + 64\log 2)}{143148992\log 2 - 3563607}.
$$
Choosing red polygon-dissection cap $D_{\mathrm{red}} \asymp \log(2 + N)$ and patch size limit $B \asymp (\log(2 + N))^6$ in the native-size reconstruction of [patch-potentials-and-external-bundles.md](patch-potentials-and-external-bundles.md#consequence-on-the-original-tetrahedron-scale) gives $g = N + O(1 + N/\log N)$, $b = O\bigl(N/(\log N)^2\bigr)$, local chart and walk-instruction cost $O(g\log(2 + B)) = O(N\log\log N)$ bits, and seed-pairing cost $\log(2^s s!) \le s\log N + O(N) \le \gamma_*\,N\log N + O(N\log\log N)$, proving Theorem 1.

**Scope disclosure (Problem 6).** Because $\gamma_* = 0.285001142484652\ldots > 0$, Theorem 1 still bounds $S_N \le H_N$ by a superexponential function $\exp\bigl(\gamma_*\,N\log N + O(N\log\log N)\bigr)$ and does not settle Problem 6 (whether $S_N \le C^N$ for an absolute constant $C$). $\square$

---

## 4. Two exact barriers for single-root estimators and bounded-block recovery

The two propositions below explain why the two ingredients above behave as they do: without merger events, **no** connected single-root first-occurrence order (even non-greedy and without degree truncation) can push the cubic reduction coefficient past $c_3 = \frac{1}{15}$, whereas exact site percolation achieves $c_3^{\mathrm{perc}} = \frac{4}{45}$; and on the polygon side, fixed-pivot principal-block recovery of any bounded block size $B_{\max}$ cannot beat the $2$-dicolouring ratio $\frac{1}{2}$ on $2$-dicolourable degree-$3$ dependencies once the component size exceeds $2 B_{\max}$.

**Proposition 4 (Single-root first-occurrence $\frac{2}{15}$ barrier versus $\frac{11}{90}$ percolation on cubic bridge-trees).** *For every integer $I \ge 0$, build a connected simple cubic graph $T_I$ on $|V(T_I)| = 6I + 10$ vertices by taking a tree of $I$ internal degree-$3$ vertices and $I + 2$ leaves (for $I = 0$, a single bridge joining two leaves) and replacing each leaf by a $5$-vertex cap $Q$ on $\{\ell, b_0, b_1, b_2, b_3\}$ with bridge attachment at $\ell$ and the seven internal edges $\{\ell, b_0\}$, $\{\ell, b_1\}$, $\{b_0, b_2\}$, $\{b_0, b_3\}$, $\{b_1, b_2\}$, $\{b_1, b_3\}$, $\{b_2, b_3\}$.*

*(i) For every root $r \in V(T_I)$ and every connected vertex order $\prec$ on $T_I$ starting at $r$ (every non-root vertex having at least one earlier neighbour),*
$$
\frac{1}{2} + \sum_{u \in V(T_I) \setminus \{r\}} p\bigl(R_{\prec}(u)\bigr) \;\ge\; \frac{2}{15}\,|V(T_I)| + \frac{13}{60},
$$
*with equality attained for every $I \ge 0$ (so no connected single-root first-occurrence estimator without mergers can exceed $c_3 = 2\bigl(\frac{1}{6} - \frac{2}{15}\bigr) = \frac{1}{15}$).*

*(ii) Under a uniform random vertex order $\pi$ (equivalently, threshold-$p$ site percolation integrated over $p \sim \mathrm{Unif}[0, 1]$), the exact expected number of active components of $T_I$ is*
$$
\mathbb{E}_{\pi}\bigl[b_0\bigl((T_I)_{\mathrm{act}}(\pi)\bigr)\bigr] \;=\; \frac{11}{90}\,|V(T_I)| + \frac{11}{45},
$$
*corresponding to $c_3^{\mathrm{perc}} = 2\bigl(\frac{1}{6} - \frac{11}{90}\bigr) = \frac{4}{45} > \frac{1}{15}$.*

*Proof.* For (i), fix any root $r \in V(T_I)$ and connected order $\prec$ from $r$. Deleting the $2I + 1$ bridge edges splits $T_I$ into $I$ isolated internal vertices and $I + 2$ caps. Because every bridge is a cut-edge of $T_I$ and $\prec$ is connected:
- Every internal vertex $u \neq r$ is entered across the unique bridge from the side of $T_I \setminus \{u\}$ containing $r$, before its other two sides are visited, so $R_{\prec}(u) = 1$ and $p(R_{\prec}(u)) = \frac{1}{6}$.
- Every cap $Q$ not containing $r$ is entered first at its bridge vertex $\ell$ across its external bridge ($R_{\prec}(\ell) = 1$). Among the remaining four cap vertices $v_1 \prec v_2 \prec v_3 \prec v_4$ (a permutation of $\{b_0, b_1, b_2, b_3\}$), $v_1$ must be adjacent to $\ell$, so $v_1 \in \{b_0, b_1\}$ and $R_{\prec}(v_1) = 1$. Next, $v_2$ can have earlier neighbours in $Q$ only inside $\{\ell, v_1\}$; since $N_Q(\ell) = \{b_0, b_1\}$ and $b_0 \not\sim_Q b_1$, no vertex of $Q$ is adjacent to both $\ell$ and $v_1$, forcing $R_{\prec}(v_2) = 1$. Since $Q$ has $7$ internal edges, $1 + R_{\prec}(v_2) + R_{\prec}(v_3) + R_{\prec}(v_4) = 7$ gives $R_{\prec}(v_3) + R_{\prec}(v_4) = 5$ with $R_{\prec}(v_3), R_{\prec}(v_4) \le \deg_Q \le 3$, so $\{R_{\prec}(v_3), R_{\prec}(v_4)\} = \{2, 3\}$. Thus every non-root cap contributes identically $3p(1) + p(2) + p(3) = \frac{1}{2} + \frac{1}{12} + \frac{1}{20} = \frac{19}{30}$.
- If $r$ is an internal vertex, all $I + 2$ caps are non-root caps and the sum equals $\frac{1}{2} + (I - 1)\frac{1}{6} + (I + 2)\frac{19}{30} = \frac{4}{5}I + \frac{8}{5} > \frac{4}{5}I + \frac{31}{20}$. If $r$ lies in a cap $Q_0$, the external bridge of $Q_0$ leads to an unvisited component of $T_I \setminus V(Q_0)$, so the four non-root vertices $w_1 \prec w_2 \prec w_3 \prec w_4$ of $Q_0$ satisfy $\sum_{t = 1}^4 R_{\prec}(w_t) = 7$ with $R_{\prec}(w_1) = 1$, $1 \le R_{\prec}(w_2) \le 2$, and $1 \le R_{\prec}(w_3), R_{\prec}(w_4) \le 3$. Over integer triples $(r_2, r_3, r_4) \in [1, 2] \times [1, 3]^2$ with $r_2 + r_3 + r_4 = 6$, only $(2, 2, 2)$, $(2, 1, 3)$, and $(1, 2, 3)$ occur up to permuting $(r_3, r_4)$, and $p(2) - p(3) = \frac{1}{30} < \frac{1}{12} = p(1) - p(2)$ makes $(2, 2, 2)$ the unique minimum (attained by $r = b_2 \prec b_3 \prec b_0 \prec b_1 \prec \ell$), contributing $\frac{1}{2} + p(1) + 3p(2) = \frac{11}{12}$.

Summing $\frac{11}{12} + I\cdot\frac{1}{6} + (I + 1)\frac{19}{30} = \frac{4}{5}I + \frac{31}{20} = \frac{2}{15}(6I + 10) + \frac{13}{60}$ proves (i).

For (ii), because every one of the $2I + 1$ bridges $f = \{x, y\}$ is a cut-edge of $T_I$, its endpoints always lie in distinct components of $(T_I \setminus \{\text{bridges}\})_{\mathrm{act}}$, so pointwise for every active subset $U \subseteq V(T_I)$,
$$
b_0\bigl(T_I[U]\bigr) \;=\; \sum_{\text{internal } u} \mathbf{1}_{u \in U} + \sum_{j = 1}^{I + 2} b_0\bigl(Q_j[U \cap V(Q_j)]\bigr) - \sum_{\text{bridges } \{x, y\}} \mathbf{1}_{x \in U,\, y \in U}.
$$
Under uniform $\pi$, $\mathbb{P}[u \text{ active}] = \frac{1}{2}$ and $\mathbb{P}[x, y \text{ both active}] = \frac{1}{3}$. On a single $5$-vertex cap $Q$, a subset of size $k \in \{0, \dots, 5\}$ has uniform weight $\frac{1}{6\binom{5}{k}}$:
- $k = 0$: $0$;
- $k = 1$: $5$ singletons with $b_0 = 1$, contributing $\frac{5}{30}\cdot 1 = \frac{1}{6}$;
- $k = 2$: $7$ edges ($b_0 = 1$) and $3$ non-edges $\{\ell, b_2\}, \{\ell, b_3\}, \{b_0, b_1\}$ ($b_0 = 2$), contributing $\frac{7 \cdot 1 + 3 \cdot 2}{60} = \frac{13}{60}$;
- $k = 3$: among the $\binom{5}{3} = 10$ triples, $\{\ell, b_2, b_3\}$ has $b_0 = 2$ (since $\{b_2, b_3\}$ is an edge and $\ell$ is non-adjacent to both), while each of the remaining $9$ triples contains at least one of $b_0, b_1$ (which is adjacent in $Q$ to every vertex of $\{\ell, b_2, b_3\}$ and, if both $b_0, b_1$ are present, either $\ell$, $b_2$, or $b_3$ is the third vertex and joins both $b_0$ and $b_1$), so all $9$ remaining triples are connected ($b_0 = 1$), contributing $\frac{9 \cdot 1 + 1 \cdot 2}{60} = \frac{11}{60}$;
- $k = 4$: all $5$ subsets of size $4$ are connected ($Q$ is $2$-edge-connected and every vertex cut of $Q$ has size at least $2$: deleting $\{b_0, b_1\}$ leaves $3$ vertices, not $4$), contributing $\frac{5 \cdot 1}{30} = \frac{1}{6}$;
- $k = 5$: $b_0(Q) = 1$, contributing $\frac{1}{6}$.

Summing gives $\mathbb{E}_{\pi}[b_0(Q_{\mathrm{act}})] = \frac{10 + 13 + 11 + 10 + 10}{60} = \frac{54}{60} = \frac{9}{10}$. Therefore
$$
\mathbb{E}_{\pi}\bigl[b_0\bigl((T_I)_{\mathrm{act}}(\pi)\bigr)\bigr] \;=\; \frac{I}{2} + (I + 2)\frac{9}{10} - (2I + 1)\frac{1}{3} \;=\; \frac{11}{15}\,I + \frac{22}{15} \;=\; \frac{11}{90}(6I + 10) + \frac{11}{45}. \quad \square
$$

---

**Proposition 5 (Singular-rung ladder matrices and fixed-pivot bounded-block recovery).** *For every integer $m \ge 2$, define the $2m \times 2m$ matrix $L_m$ on vertex set $V(L_m) = \{0, 1, \dots, 2m - 1\}$, partitioned into $m$ rungs $R_r := \{2r, 2r + 1\}$ ($0 \le r < m$, indices modulo $2m$), by setting for each $0 \le r < m$:*
$$
(L_m)_{2r,\, 2r} = 1, \quad (L_m)_{2r,\, 2r + 1} = 1, \quad (L_m)_{2r,\, 2r + 2} = 1, \qquad
(L_m)_{2r + 1,\, 2r} = 1, \quad (L_m)_{2r + 1,\, 2r + 1} = 1, \quad (L_m)_{2r + 1,\, 2r + 3} = -1,
$$
*and all other entries $0$. Let $D(L_m)$ be its off-diagonal dependency digraph ($i \to j$ for $i \neq j$ with $(L_m)_{ij} \neq 0$).*

*(i) Every vertex of $D(L_m)$ has out-degree $2$ and in-degree $2$ (corresponding to degree $d_i = 3$ at $k = 2$), $D(L_m)$ is strongly connected and $2$-dicolourable, and $\det(L_m) = (-1)^m \neq 0$.*

*(ii) Call a subset $S \subseteq V(L_m)$ a valid fixed-pivot recovery set of block bound $B_{\max}$ if every strongly connected component $K$ of the induced subdigraph $D(L_m)[S]$ satisfies $|K| \le B_{\max}$ and $\det\bigl((L_m)_{K, K}\bigr) \neq 0$ (equivalently, $S$ partitions into topologically ordered invertible principal blocks of size at most $B_{\max}$, since any block spanning multiple induced SCCs is block-triangular across them and invertible if and only if each constituent SCC has invertible principal submatrix). Then for every integer $1 \le B_{\max} \le m$, every valid fixed-pivot recovery set $S \subseteq V(L_m)$ of block bound $B_{\max}$ satisfies*
$$
|S| \;\le\; m \;=\; \frac{1}{2}\,|V(L_m)|,
$$
*whereas at $B_{\max} = m + 1$ the subset $S = \{0, 1, 2, 4, \dots, 2m - 2\}$ is valid of size $m + 1$.*

*Proof.* For (i), each row and each column of $L_m$ has three nonzero entries including the diagonal, so every vertex of $D(L_m)$ has out-degree $2$ and in-degree $2$. Strong connectivity follows from the even cycle $0 \to 2 \to \dots \to 2m - 2 \to 0$, the odd cycle $1 \to 3 \to \dots \to 2m - 1 \to 1$, and the bidirected rung arcs $2r \leftrightarrow 2r + 1$. Partitioning $V(L_m) = C_0 \sqcup C_1$ into $C_0 := \{0, 2, \dots, 2m - 4, 2m - 1\}$ and $C_1 := \{1, 3, \dots, 2m - 3, 2m - 2\}$ places one vertex of each rung in each colour class (eliminating all internal rung arcs); the remaining arcs inside $C_0$ form a directed path $0 \to 2 \to \dots \to 2m - 4$ with $2m - 1$ isolated, and inside $C_1$ form a directed path $1 \to 3 \to \dots \to 2m - 3$ with $2m - 2$ isolated, so $D(L_m)$ is $2$-dicolourable.

To evaluate $\det(L_m)$, subtract row $2r$ from row $2r + 1$ for every $0 \le r < m$, replacing row $2r + 1$ by $-e_{2r + 2} - e_{2r + 3}$ (where $e_j$ are the standard basis row vectors, indices modulo $2m$). Adding row $2r - 1$ (which is now $-e_{2r} - e_{2r + 1}$) to row $2r$ (which was $e_{2r} + e_{2r + 1} + e_{2r + 2}$) reduces row $2r$ to $e_{2r + 2}$ for every $0 \le r < m$. Adding row $2r$ ($= e_{2r + 2}$) to row $2r + 1$ ($= -e_{2r + 2} - e_{2r + 3}$) then reduces row $2r + 1$ to $-e_{2r + 3}$ for every $0 \le r < m$. Applying the same row and column permutation to group all $m$ even indices before all $m$ odd indices (conjugation has determinant $+1$) yields $\operatorname{diag}(P_m, -P_m)$, where $P_m$ is the $m \times m$ cyclic shift permutation matrix of determinant $(-1)^{m - 1}$; hence $\det(L_m) = (-1)^{m - 1}\cdot (-1)^m (-1)^{m - 1} = (-1)^m$.

For (ii), let $1 \le B_{\max} \le m$ and suppose for contradiction that $S \subseteq V(L_m)$ is a valid fixed-pivot recovery set of block bound $B_{\max}$ with $|S| \ge m + 1$. By the pigeonhole principle across the $m$ rungs $R_0, \dots, R_{m - 1}$, at least one rung $R_{r_0} = \{2r_0, 2r_0 + 1\}$ is contained in $S$. Because $2r_0 \leftrightarrow 2r_0 + 1$ is a bidirected $2$-cycle in $D(L_m)[S]$, both vertices of $R_{r_0}$ lie in the same strongly connected component $K$ of $D(L_m)[S]$. Observe that every arc of $D(L_m)$ either stays inside a single rung $R_r$ or advances from $R_r$ to $R_{r + 1 \bmod m}$; thus any directed cycle in $D(L_m)$ that leaves $R_{r_0}$ must visit **every** rung $R_0, \dots, R_{m - 1}$. Two cases remain:
- If $K$ visits another rung besides $R_{r_0}$, then $K$ intersects every one of the $m$ rungs and contains both vertices of $R_{r_0}$, forcing $|K| \ge m + 1 > B_{\max}$, a contradiction.
- Otherwise $K \subseteq R_{r_0}$, which forces $K = R_{r_0} = \{2r_0, 2r_0 + 1\}$; its principal $2 \times 2$ submatrix in $L_m$ is $\begin{pmatrix}1 & 1\\ 1 & 1\end{pmatrix}$ of determinant $0$, contradicting validity of $S$.

Hence $|S| \le m$ whenever $1 \le B_{\max} \le m$. Finally, at $B_{\max} = m + 1$, take $S := \{0, 1, 2, 4, \dots, 2m - 2\}$ of size $m + 1$: $D(L_m)[S]$ is a single strongly connected component of size $m + 1$ ($0 \leftrightarrow 1$ coupled to the even $m$-cycle $0 \to 2 \to 4 \to \dots \to 2m - 2 \to 0$). In $(L_m)_{S, S}$ (since $3 \notin S$), row $1$ is $e_0 + e_1$ while row $0$ is $e_0 + e_1 + e_2$; subtracting row $1$ from row $0$ isolates $e_2$, and rows $2, 4, \dots, 2m - 2$ are $e_2 + e_4,\; e_4 + e_6,\; \dots,\; e_{2m - 2} + e_0$, so successive elimination isolates $e_4, e_6, \dots, e_{2m - 2}, e_0$ and finally $e_1$, proving $\det\bigl((L_m)_{S, S}\bigr) = \pm 1 \neq 0$ for every $m \ge 2$. This witness is maximal at block cap $m+1$. Indeed, if an admissible selection contains more than $m$ vertices, the component of a full rung must visit every rung by the preceding argument. Every other selected vertex then belongs to that component by the bidirected edge within its rung. Thus the entire selection has size at most its block cap. $\square$
