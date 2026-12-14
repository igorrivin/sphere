# Four-vertex $A_1$-indexed percolation mergers and a sub-$0.285$ sphere triangulation bound

Let $H_N$ denote the number of unlabelled generalized triangulations of closed rational homology three-spheres with $N$ tetrahedra, and let $S_N \le H_N$ denote the corresponding count for the three-sphere $S^3$.

**Theorem 1.** *At the native tetrahedron count $N$,*
$$
\log S_N \;\le\; \log H_N \;\le\; \gamma_{**}\,N\log N + O(N\log\log N),
$$
*where*
$$
\gamma_{**} \;=\; \frac{6\beta E_{**}}{E_{**} + D} \;=\; \frac{231220\,(3 + 64\log 2)}{58069312\log 2 - 1816917} \;=\; 0.284930100497678656\ldots \;<\; \frac{57}{200} \;=\; 0.285,
$$
*with*
$$
E_{**} \;=\; \frac{115610}{388857} \;=\; 0.297307236336236714\ldots \;<\; \frac{3}{10}, \qquad \beta \;=\; \frac{3 + 64\log 2}{972}, \qquad D \;=\; 7\beta - \frac{1}{3}.
$$

This lowers the residual external-bundle fraction across the $\frac{3}{10}$ threshold from $E_* = \frac{95940}{319529} = 0.300254436999458\ldots$ to $E_{**} = \frac{115610}{388857} = 0.297307236336236\ldots$ and pushes the native tetrahedron-scale coefficient strictly below $0.285$ from $\gamma_* = 0.285001142484652\ldots$ to $\gamma_{**} = 0.284930100497678\ldots$. Three mechanisms on the residual quotient links $C \in V(G^{\bullet})$ produce this drop:

1. **Four-vertex $A_1$-indexed path mergers (Section 1).** In [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md), triangle-leg vertices $y \in A_{bc}$ were assigned $3$-vertex cherries indexed at $w(y) \in X_C \setminus A_1$ of probability $q(R_C(w(y))) \ge q(d_{w(y)} - 1) = \Theta(d_{w(y)}^{-4})$, imposing a high-degree shortfall penalty $-2\max\bigl(0, w_* - q(d - 1)\bigr)$ on all degrees $d \ge 5$. Indexing instead at $b := x_2(y) \in A_1$—whose unique earlier neighbour $u_0(b)$ has $|I_b| = 1$—replaces that decaying cherry whenever $w(y)$ reaches any vertex $z \prec_C b$ by a one-sided $4$-vertex path merger of degree-independent probability $\frac{4!\,1!}{6!} = \frac{1}{30}$, and routes the complementary case into $P_0$. This removes the high-degree merger penalty at every degree $d \ge 3$.
2. **Constructive $A_1$-blame and parent-capacity amortization (Section 2, Lemma 2).** Assigning high-degree $A_1$ blame to $\operatorname{blame}(y) \in A_1 \cap V_{\ge 4}(C)$ and extracting private $3$- and $4$-vertex mergers at boundary buckets $|B(u)| = d_u - 2$ (with a one-step parent capacity bound $|B(u_0)| + m \le (d_{u_0} - 3) - (3m - 2)$ for the remaining Case-2b leaves) sharpens $3\,S_{\ge 4}^{(1)}$ to $1 \cdot S_{\ge 4}^{(1)}$ and yields the collision-free $A_1$-merger count $|S_{\mathrm{idx}}(C)| \ge |A_{\ge 3}| - \Sigma_1 - S_{\ge 4}^{(1)}$.
3. **Pointwise five-term finite greedy-merger optimization and LP duality (Sections 2–3).** Substituting $|A_{\ge 3}| = \sum_{u \in X_C}\mathbf{1}_{r_u \ge 3}$ directly into a five-term finite greedy potential ($\mu_1 = \frac{3}{88}, \mu_2 = \frac{5}{264}, \mu_3 = \frac{1}{120}, \mu_4 = \frac{1}{210}, \mu_5 = \frac{1}{336}$, $\mu_t = 0$ for $t \ge 6$, $w_{**} = \frac{1}{66}$) produces a constant floor $c_d^{**} = \frac{1123}{9240} > \theta_{**} = \frac{14009}{115610}$ for all $d \ge 6$. Consequently, block cap $M_{\mathrm{blk}} = 5$ (walk budget $18g$) already attains the $M_{\mathrm{blk}} = \infty$ global linear-programming optimum, certified by an explicit nonnegative rational dual vector. Section 4 constructs two minimum-degree-$3$ graph families proving that both coefficients $1$ on $\Sigma_1$ and $1$ on $S_{\ge 4}^{(1)}$ in Lemma 2 are individually asymptotically sharp for bounded-size ($\le 4$-vertex) $A_1$-mergers. [One-sided percolation mergers](percolation-mergers-and-cutoff-free-polygon-bounds.md) · [Surviving directed candidates](surviving-candidates-in-the-directed-polygon-bound.md) · [Homological degree-one peeling](homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md) · [Original-size patch inverse](patch-potentials-and-external-bundles.md) · [Standalone verifier](verify_four_vertex_mergers_and_sub_0285_sphere_bounds.py)

---

## 1. Residual link setup and one-sided $3$- and $4$-vertex $A_1$-indexed mergers

Start from a complete meridian diagram of genus $g$ with nonsingular rational red–blue intersection matrix, red degree at most $D_{\mathrm{red}}$, blue circuit length at most three, patch size limit $B$, and at most $b$ bad blue circuits. Keep at most one good oriented three-patch triangle per occupied unordered triple of original patches, peel degree-$1$ bundle rows iteratively in reverse closure order, seed the $e_0$ resulting zero-row bundles, and form the residual split graph $G^{\bullet}$ on $K$ vertices and $e = \sum_{d \ge 2} e_d$ residual bundles as in Section 1 of [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md). Writing $b' := b - e_0 \ge 0$, every vertex $C \in V(G^{\bullet})$ corresponds to a connected **simple** residual local link component in which each local bundle endpoint $u \in V(C)$ has $\deg_C(u) = d_u \ge 2$, $G^{\bullet}$ is itself a **simple** graph on $K \le \frac{4}{3}b'$ vertices, and under a uniform random permutation $\pi$ of $V(G^{\bullet})$ any upper bound on $e_0 + \sum_{C \in V(G^{\bullet})} \mathbb{E}_{\pi}\bigl[b_0(C_{\mathrm{act}}(\pi))\bigr]$ bounds the minimum seed count $s$ of the walk-and-seed decoder under any nonnegative walk budget (with zero walk steps).

Fix $C \in V(G^{\bullet})$ and any total order $\prec_C$ on $V(C)$ with minimum element $r_C$. For each $x \in V(C)$, put $N_{\prec_C}^-(x) := \{u \in N_C(x) : u \prec_C x\}$, $r_x := R_C(x) := |N_{\prec_C}^-(x)|$, $d_x := \deg_C(x)$, and $X_C := V(C) \setminus \{r_C\}$. Partition $X_C$ when $r_u \ge 1$ for all $u \in X_C$ into $A_r := \{u \in X_C : r_u = r\}$ ($r \ge 1$), and write $A_{\ge 3} := \bigsqcup_{r \ge 3} A_r$. Every vertex $b \in A_1$ has a unique earlier neighbour $u_0(b) \in V(C)$ ($N_{\prec_C}^-(b) = \{u_0(b)\}$, $u_0(b) \prec_C b$) and $d_b - 1$ later neighbours $L(b) := \{v \in N_C(b) : b \prec_C v\} = N_C(b) \setminus \{u_0(b)\}$.

**Lemma 1 (One-sided $3$- and $4$-vertex mergers indexed in $A_1$).** *Let $\prec_C$ be a connected total order on $C \in V(G^{\bullet})$ ($r_u \ge 1$ for all $u \in X_C$). Suppose $S_{\mathrm{idx}}(C) \subseteq A_1$ and for each $b \in S_{\mathrm{idx}}(C)$ we define $\mathcal{E}_b(\pi) := \{A_b \text{ all active},\; u_0(b) \text{ inactive}\}$ using one of the following two local templates:*

*(a) (**$3$-vertex cherry $\mathcal{M}_3(v;\; a, b)$**): choose $v \in L(b)$ and $a \in N_C(v) \setminus \{u_0(b), b\}$ with $a \prec_C b$, and put $A_b := \{a, b, v\}$;*

*(b) (**$4$-vertex path merger $\mathcal{M}_4(y, w;\; z, b)$**): choose $y \in L(b)$, $w \in N_C(y) \setminus \{u_0(b), b\}$, and $z \in N_C(w) \setminus \{u_0(b), b, y\}$ with $z \prec_C b$, and put $A_b := \{z, b, w, y\}$.*

*Then pointwise for every permutation $\pi$ of $V(G^{\bullet})$,*
$$
b_0\bigl(C_{\mathrm{act}}(\pi)\bigr) \;\le\; \sum_{x \in V(C)} \mathbf{1}_{E_x(\pi)} \;-\; \sum_{b \in S_{\mathrm{idx}}(C)} \mathbf{1}_{\mathcal{E}_b(\pi)},
$$
*where $E_x(\pi)$ is the event that $x$ is active and $N_{\prec_C}^-(x)$ is inactive, and under a uniform random permutation $\pi$ of $V(G^{\bullet})$,*
$$
\mathbb{P}_{\pi}\bigl[E_x(\pi)\bigr] \;=\; p(r_x) \;:=\; \frac{1}{(r_x + 1)(r_x + 2)}, \qquad \mathbb{P}_{\pi}\bigl[\mathcal{M}_3(v;\; a, b)\bigr] \;=\; \frac{1}{20}, \qquad \mathbb{P}_{\pi}\bigl[\mathcal{M}_4(y, w;\; z, b)\bigr] \;=\; \frac{1}{30}.
$$

*Proof.* Set $I_b := N_{\prec_C}^-(b) = \{u_0(b)\}$ ($|I_b| = 1$). We check the hypotheses of Lemma 1(ii) of [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md) for each template:
- In (a), $a \prec_C b \prec_C v$ forces $|A_b| = 3$; $b \neq u_0(b)$ by irreflexivity, $v \neq u_0(b)$ since $u_0(b) \prec_C b \prec_C v$, and $a \neq u_0(b)$ by hypothesis, so $A_b \cap I_b = \emptyset$; and $b - v - a$ is a path in $C[A_b]$ from $b$ to $a \prec_C b$. Thus $\mathbb{P}_{\pi}[\mathcal{M}_3(v;\; a, b)] = \frac{3!\,1!}{(3 + 1 + 1)!} = \frac{6}{120} = \frac{1}{20}$.
- In (b), $z \prec_C b \prec_C y$ makes $z, b, y$ pairwise distinct, $w \notin \{b, y\}$ since $w \in N_C(y) \setminus \{u_0(b), b\}$ and $C$ is loopless, and $z \neq w$ since $z \in N_C(w)$, so $|A_b| = 4$; none of $z, b, w, y$ equals $u_0(b)$ by choice of $y, w, z$ and $u_0(b) \prec_C b \prec_C y$, so $A_b \cap I_b = \emptyset$; and $b - y - w - z$ is a path in $C[A_b]$ from $b$ to $z \prec_C b$. Thus $\mathbb{P}_{\pi}[\mathcal{M}_4(y, w;\; z, b)] = \frac{4!\,1!}{(4 + 1 + 1)!} = \frac{24}{720} = \frac{1}{30}$.

Applying Lemma 1(ii) of [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md) gives the pointwise inequality and probabilities. $\square$

---

## 2. Constructive $A_1$-blame amortization and the five-term finite greedy-merger bound

On each component $C \in V(G^{\bullet})$, choose $r_C \in V_{\ge 3}(C) := \{v \in V(C) : \deg_C(v) \ge 3\}$ if $V_{\ge 3}(C) \neq \emptyset$ (and $r_C \in V(C)$ arbitrarily otherwise), and form $\prec_C$ by greedy maximum-adjacency growth from $r_C$. Recall that for every integer $t \ge 1$,
$$
\Sigma_t \;:=\; -\sum_{u \in X_C} G_t(d_u, r_u) \;\ge\; 0, \qquad G_t(d, r) \;:=\; (d + t + 1 - 2r)\,\mathbf{1}_{r \le t} - (t + 1).
$$
Write $S_{\ge 4}^{(1)} := \sum_{u \in A_1,\, d_u \ge 4}(d_u - 3)$, $a_1(v) := |N_{\prec_C}^-(v) \cap A_1|$ for each $v \in A_2 \sqcup A_{\ge 3}$, and $P_j := \{v \in A_2 \sqcup A_{\ge 3} : a_1(v) = j\}$. By Lemma 3(i)–(ii) of [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md), $A_2 \sqcup A_{\ge 3} = P_0 \sqcup P_1 \sqcup P_2$,
$$
\Sigma_1 \;=\; \bigl(|A_1| - e_{\prec}(A_1, A_1)\bigr) + 2\,|P_0| + |P_1| \;\ge\; 2\,|P_0| + |P_1|,
$$
and for every $y \in A_{\ge 3} \cap P_2$ with $N_{\prec_C}^-(y) \cap A_1 = \{x_1(y) \prec_C x_2(y)\}$, the set $N_{\prec_C}^-(y) \setminus A_1$ is non-empty and its $\prec_C$-minimum $w(y) := \min_{\prec_C}(N_{\prec_C}^-(y) \setminus A_1)$ satisfies
$$
x_1(y) \;\prec_C\; x_2(y) \;\prec_C\; w(y) \;\prec_C\; y, \qquad w(y) \in A_2 \sqcup A_{\ge 3}.
$$

**Lemma 2 (Sharp $A_1$-indexed merger bound on $A_{\ge 3}$).** *Under any greedy maximum-adjacency order $\prec_C$ on $C$, there exist an index subset $S_{\mathrm{idx}}(C) \subseteq A_1$ and a collision-free assignment $\{\mathcal{E}_b\}_{b \in S_{\mathrm{idx}}(C)}$ of events of type $\mathcal{M}_3$ or $\mathcal{M}_4$ from Lemma 1(a)–(b) such that*
$$
|A_{\ge 3}| \;\le\; \Sigma_1 \;+\; S_{\ge 4}^{(1)} \;+\; |S_{\mathrm{idx}}(C)|, \qquad S_{\mathrm{merger}}(C) \;:=\; \sum_{b \in S_{\mathrm{idx}}(C)} \mathbb{P}_{\pi}\bigl[\mathcal{E}_b(\pi)\bigr] \;\ge\; \frac{1}{30}\,|S_{\mathrm{idx}}(C)|.
$$

*Proof.* We first record two local greedy properties at vertices $b \in A_1$ with $d_b \le 3$:
- **(H1)** *No $y \in A_{\ge 3} \cap P_2$ can have $x_2(y) = b$, $d_b = 2$, and $x_1(y) \sim_C b$.* Otherwise $N_C(b) = \{x_1(y), y\}$; immediately before $b$ is selected with $r_b = 1$, every unchosen vertex has at most $1$ neighbour in the prefix while $y$ already has $x_1(y) \prec_C b$ in the prefix, so appending $b$ raises $y$ alone to $2$ while leaving every other unchosen vertex at $\le 1$, forcing the very next greedy step to select $y$ with $r_y = 2$, contradicting $y \in A_{\ge 3}$.
- **(H2)** *At most one $y \in A_{\ge 3} \cap P_2$ satisfies $x_2(y) = b$.* If $d_b = 2$, $|L(b)| = 1$, so $y \in L(b)$ is unique. If $d_b = 3$ and distinct $y_1, y_2 \in A_{\ge 3} \cap P_2$ satisfied $x_2(y_1) = x_2(y_2) = b$, then $N_C(b) = \{u_0(b), y_1, y_2\}$; before $b$ is selected with $r_b = 1$, every unchosen vertex has at most $1$ prefix neighbour while $y_1, y_2$ already have $x_1(y_1), x_1(y_2) \prec_C b$ in the prefix, so appending $b$ raises only $\{y_1, y_2\}$ to $2$ and forces the next greedy step to select $y_1$ or $y_2$ with $r = 2$, contradicting $y_1, y_2 \in A_{\ge 3}$.

We now partition $A_{\ge 3} \cap P_2 = \widetilde{A}_a \sqcup A_{bc} \sqcup A_{\ge 3}^{(\mathrm{hi1})*}$ into three disjoint subsets:
1. $\widetilde{A}_a := \{y \in A_{\ge 3} \cap P_2 : d_{x_2(y)} \le 3 \text{ and } x_1(y) \not\sim_C x_2(y)\}$;
2. $A_{bc} := \{y \in A_{\ge 3} \cap P_2 : d_{x_2(y)} \le 3,\; x_1(y) \sim_C x_2(y),\; d_{x_1(y)} \le 3\}$;
3. $A_{\ge 3}^{(\mathrm{hi1})*} := \{y \in A_{\ge 3} \cap P_2 : d_{x_2(y)} \ge 4 \text{ or } (d_{x_2(y)} \le 3,\; x_1(y) \sim_C x_2(y),\; d_{x_1(y)} \ge 4)\}$ (where $d_{x_2(y)} = 3$ automatically in the second disjunct by **(H1)**).

**Step 1 (Events and $P_0$-witnesses on $\widetilde{A}_a \sqcup A_{bc}$).**
- For each $y \in \widetilde{A}_a$, put $b := x_2(y) \in A_1 \cap V_{\le 3}(C)$. Since $x_1(y) \prec_C b$ and $x_1(y) \not\sim_C b$, we have $x_1(y) \neq u_0(b)$, so $\mathcal{M}_3(y;\; x_1(y), b)$ is a valid Lemma 1(a) event indexed at $b = x_2(y)$.
- For each $y \in A_{bc}$, **(H1)** gives $d_{x_2(y)} = 3$, and $x_1(y) \in A_1$ has earlier neighbour $u_0(x_1(y)) \prec_C x_1(y)$ and two distinct later neighbours $x_2(y) \prec_C y$, forcing $d_{x_1(y)} = 3$ and $N_C(x_1(y)) = \{u_0(x_1(y)), x_2(y), y\}$. Put $b := x_2(y) \in A_1 \cap V_{=3}(C)$; then $u_0(b) = x_1(y)$, and since $x_1(y) \prec_C b \prec_C w(y) \prec_C y$, $w(y) \notin N_C(x_1(y))$, i.e., $w(y) \neq u_0(b)$ and $x_1(y) \not\sim_C w(y)$. Split $A_{bc} = A_{bc}^{(1)} \sqcup A_{bc}^{(2)}$:
  - If $N_{\prec_C}^-(w(y))$ contains at least one vertex $z \prec_C b$ ($y \in A_{bc}^{(1)}$), pick one such $z$. Since $w(y) \not\sim_C x_1(y) = u_0(b)$ and $z \prec_C b \prec_C y$, we have $z \notin \{u_0(b), b, y\}$, so $\mathcal{M}_4(y, w(y);\; z, b)$ is a valid Lemma 1(b) event indexed at $b = x_2(y)$.
  - Otherwise ($y \in A_{bc}^{(2)}$), every earlier neighbour of $w(y)$ satisfies $b \preceq_C z \prec_C w(y)$. Notice that no vertex $v$ with $b \prec_C v \prec_C y$ lies in $A_1$: at the step when $v$ is selected, both $x_1(y)$ and $b = x_2(y)$ already lie in the prefix while unchosen $y \succ_C v$ is adjacent to both, so greedy maximality forces $r_v \ge 2$. Hence $N_{\prec_C}^-(w(y)) \cap A_1 \subseteq \{b\}$. Moreover, $b \not\sim_C w(y)$: if $b \sim_C w(y)$, then $d_b = 3$ gives $N_C(b) = \{x_1(y), w(y), y\}$; immediately before $b$ is selected with $r_b = 1$, every unchosen vertex has $\le 1$ prefix neighbour, $y$ has $1$ ($x_1(y)$), and $w(y)$ has $0$ (having no neighbours $\prec_C b$), so appending $b$ raises $y$ to $2$, raises $w(y)$ to $1$, and leaves all other unchosen vertices at $\le 1$, forcing greedy to select $y$ next with $r_y = 2$, contradiction. Thus $N_{\prec_C}^-(w(y)) \cap A_1 = \emptyset$, i.e., $w(y) \in P_0$.

By **(H2)**, the index map $y \mapsto x_2(y) \in A_1 \cap V_{\le 3}(C)$ is injective on $\widetilde{A}_a \sqcup A_{bc}^{(1)}$.

**Step 2 (Blame buckets and boundary analysis on $A_{\ge 3}^{(\mathrm{hi1})*}$).** For each $y \in A_{\ge 3}^{(\mathrm{hi1})*}$, set $\operatorname{blame}(y) := x_2(y)$ if $d_{x_2(y)} \ge 4$, and $\operatorname{blame}(y) := x_1(y)$ otherwise (when $d_{x_2(y)} = 3$, $x_1(y) \sim_C x_2(y)$, and $d_{x_1(y)} \ge 4$). For every $u \in A_1 \cap V_{\ge 4}(C)$, put $B(u) := \{y \in A_{\ge 3}^{(\mathrm{hi1})*} : \operatorname{blame}(y) = u\}$.

Every $y \in B(u)$ satisfies $u \in \{x_1(y), x_2(y)\}$, so $B(u) \subseteq L(u) \cap A_{\ge 3}$ where $|L(u)| = d_u - 1$. We claim $|B(u)| \le d_u - 2$ for every $u \in A_1 \cap V_{\ge 4}(C)$. Suppose for contradiction that $|B(u)| = d_u - 1$, so $L(u) = B(u) \subseteq A_{\ge 3}$. No $y \in B(u)$ can have $\operatorname{blame}(y) = x_1(y) = u$ with $d_{x_2(y)} = 3$ and $u \sim_C x_2(y)$, because then $x_2(y) \in L(u) \cap A_1$, contradicting $L(u) \subseteq A_{\ge 3}$. Hence every $y \in L(u) = B(u)$ has $x_2(y) = u$ and already has $x_1(y) \prec_C u$ in the prefix before $u$ is selected; since $u$ is selected with $r_u = 1$, appending $u$ raises only $L(u) = B(u)$ to $2$ while all other unchosen vertices remain at $\le 1$, forcing the next greedy step to select an element of $B(u)$ with $r = 2$, contradicting $B(u) \subseteq A_{\ge 3}$.

Thus $|B(u)| \le d_u - 2$ for all $u \in A_1 \cap V_{\ge 4}(C)$. If $|B(u)| \le d_u - 3$, no event is needed at $u$. Assume now that $|B(u)| = d_u - 2$ ($\ge 2$, as $d_u \ge 4$), and let $v_*$ be the unique vertex in $L(u) \setminus B(u)$ ($L(u) = B(u) \sqcup \{v_*\}$).

We first show that $v_* \notin A_1$ and therefore **every** $y \in B(u)$ satisfies $x_2(y) = u$. Indeed, any $y \in B(u)$ with $\operatorname{blame}(y) = x_1(y) = u$ has $d_{x_2(y)} = 3$ and $u \sim_C x_2(y)$, placing $x_2(y) \in (L(u) \setminus B(u)) \cap A_1$, which is possible only if $v_* \in A_1$ and $x_2(y) = v_*$. Suppose $v_* \in A_1$: then $u \prec_C v_*$ is the unique earlier neighbour of $v_*$, so $v_*$ has $0$ neighbours in the prefix before $u$ is selected. By **(H2)** at $v_*$, at most one $y_0 \in B(u)$ can satisfy $x_2(y_0) = v_*$ (and any such $y_0$ has $x_1(y_0) = u \prec_C v_* \prec_C w(y_0)$, hence also $0$ prefix neighbours before $u$ is selected), leaving at least $(d_u - 2) - 1 \ge 1$ vertices $y_1 \in B(u)$ with $x_2(y_1) = u$. Before $u$ is selected with $r_u = 1$, every unchosen vertex has $\le 1$ prefix neighbour while each such $y_1$ already has $x_1(y_1) \prec_C u$ in the prefix; appending $u$ raises only $\{y_1 \in B(u) : x_2(y_1) = u\} \neq \emptyset$ to $2$ while $v_*$, any $y_0$, and all other unchosen vertices are at $\le 1$, forcing the next greedy step to select some $y_1 \in B(u)$ with $r_{y_1} = 2$, contradiction. Hence $v_* \notin A_1$ and every $y \in B(u)$ has $x_2(y) = u$. Two exhaustive cases remain:
- **Case 1:** *Some $y \in B(u)$ satisfies $x_1(y) \neq u_0(u)$.* Assign the valid Lemma 1(a) event $\mathcal{M}_3(y;\; x_1(y), u)$ at $u \in A_1 \cap V_{\ge 4}(C)$.
- **Case 2:** *Case 1 fails, so every $y \in B(u)$ satisfies $x_2(y) = u$ and $x_1(y) = u_0(u)$.* Because $x_1(y) \in A_1$ while $r_C \notin A_1$, this forces $u_0(u) \in A_1$.
  - **Case 2a:** If $N_{\prec_C}^-(v_*)$ contains some $t_* \prec_C u$ with $t_* \neq u_0(u)$, assign the Lemma 1(a) event $\mathcal{M}_3(v_*;\; t_*, u)$ at $u$. Otherwise, if for some $y \in B(u)$ the set $N_{\prec_C}^-(w(y))$ contains some $z \prec_C u$ with $z \neq u_0(u)$, assign the Lemma 1(b) event $\mathcal{M}_4(y, w(y);\; z, u)$ at $u$ (noting $w(y) \notin \{u_0(u), u\}$ and $z \notin \{u_0(u), u, y\}$ since $z \prec_C u \prec_C w(y) \prec_C y$ and $u_0(u) \prec_C u$).
  - **Case 2b:** Neither condition in Case 2a holds. Before $u$ is selected with $r_u = 1$, every unchosen vertex has $\le 1$ prefix neighbour while every $y \in B(u)$ ($|B(u)| = d_u - 2 \ge 2$) already has $u_0(u)$ in the prefix. Appending $u$ affects only $L(u) = B(u) \sqcup \{v_*\}$; hence $v_*$ must already have $1$ prefix neighbour $t_* \prec_C u$ before $u$ is chosen and must be selected immediately after $u$ with $r_{v_*} = 2$ (otherwise greedy selects an element of $B(u)$ next with $r = 2$). Failure of the first clause of Case 2a forces $t_* = u_0(u)$, so $v_* \in A_2$ and $N_{\prec_C}^-(v_*) = \{u_0(u), u\}$. Consequently, $T(u) := \{u, v_*\} \sqcup B(u)$ is a subset of $L(u_0(u))$ of size $|T(u)| = d_u \ge 4$. Observe that $T(u) \cap B(u_0(u)) = \emptyset$ (as $u \in A_1$, $v_* \in A_2$, and $\operatorname{blame}(B(u)) = \{u\} \neq \{u_0(u)\}$), and for any distinct Case-2b children $u_1, \dots, u_m$ sharing the same parent $u_0 := u_0(u_j) \in A_1$, the sets $T(u_1), \dots, T(u_m)$ are pairwise disjoint ($u_j$ are distinct, $B(u_j)$ have distinct blame values, and $v_{*,j} \in A_2$ uniquely determines $u_j$ as the second element of $N_{\prec_C}^-(v_{*,j}) = \{u_0, u_j\}$). Therefore, whenever $u_0 \in A_1$ has $m \ge 1$ Case-2b children,
    $$
    |B(u_0)| + 4m \;\le\; |B(u_0)| + \sum_{j = 1}^{m} |T(u_j)| \;\le\; |L(u_0)| \;=\; d_{u_0} - 1,
    $$
    which forces $d_{u_0} \ge 5$ (so $u_0 \in A_1 \cap V_{\ge 4}(C)$) and
    $$
    |B(u_0)| + m \;\le\; d_{u_0} - 1 - 3m \;=\; (d_{u_0} - 3) - (3m - 2) \;\le\; (d_{u_0} - 3) - 1.
    $$
    In particular, $|B(u_0)| \le d_{u_0} - 4 < d_{u_0} - 2$ (so $u_0$ itself requires no Case-1/2 step and Case-2b never chains), and $u_0$'s budget $d_{u_0} - 3$ covers both $|B(u_0)|$ and the $+1$ excess of each of its $m$ Case-2b children.

**Step 3 (Collision-freeness of $S_{\mathrm{idx}}(C)$, injectivity of $P_0$-witnesses, and summation).** All events in Step 1 are indexed at distinct vertices of $A_1 \cap V_{\le 3}(C)$, while all events in Cases 1 and 2a of Step 2 are indexed at distinct vertices $u \in A_1 \cap V_{\ge 4}(C)$, so the resulting index set $S_{\mathrm{idx}}(C) \subseteq A_1$ is completely collision-free and each event has probability $\frac{1}{20}$ or $\frac{1}{30}$ ($\ge \frac{1}{30}$).

Next, for $A_{bc}^{(2)}$, distinct $y_1 \neq y_2$ in $A_{bc}^{(2)}$ have $d_{x_2(y_i)} = 3$ and hence $x_2(y_1) \neq x_2(y_2)$ by **(H2)**. If $w := w(y_1) = w(y_2)$ with $x_2(y_1) \prec_C x_2(y_2)$, then $x_1(y_1) \prec_C x_2(y_1) \prec_C x_2(y_2) \prec_C w \prec_C y_1$, and at the step when $x_2(y_2) \in A_1$ is selected with $r_{x_2(y_2)} = 1$, unchosen $y_1$ already has two prefix neighbours $\{x_1(y_1), x_2(y_1)\}$, contradicting greedy maximality. Thus $y \mapsto w(y) \in P_0$ is injective on $A_{bc}^{(2)}$. Because every vertex $v \in P_0$ contributes $2$ to $2|P_0| + |P_1| \le \Sigma_1$ while appearing at most once in $A_{\ge 3} \cap P_0$ and at most once in $w(A_{bc}^{(2)})$, we have
$$
\bigl|A_{\ge 3} \cap (P_0 \sqcup P_1)\bigr| + |A_{bc}^{(2)}| \;=\; |A_{\ge 3} \cap P_0| + |w(A_{bc}^{(2)})| + |A_{\ge 3} \cap P_1| \;\le\; 2\,|P_0| + |P_1| \;\le\; \Sigma_1.
$$
Finally, writing $M_{\mathrm{hi}}$ for the number of $u \in A_1 \cap V_{\ge 4}(C)$ assigned an event at $u$ in Case 1 or Case 2a, and grouping each Case-2b child with its parent $u_0 \in A_1 \cap V_{\ge 4}(C)$, gives
$$
\sum_{u \in A_1,\, d_u \ge 4} |B(u)| \;\le\; S_{\ge 4}^{(1)} + M_{\mathrm{hi}}.
$$
Adding $|\widetilde{A}_a| + |A_{bc}| = (|\widetilde{A}_a| + |A_{bc}^{(1)}|) + |A_{bc}^{(2)}|$ and $|A_{\ge 3} \cap (P_0 \sqcup P_1)|$, and noting $|S_{\mathrm{idx}}(C)| = |\widetilde{A}_a| + |A_{bc}^{(1)}| + M_{\mathrm{hi}}$, yields $|A_{\ge 3}| \le \Sigma_1 + S_{\ge 4}^{(1)} + |S_{\mathrm{idx}}(C)|$. $\square$

---

We now combine Lemma 2 directly with a five-term finite greedy series, avoiding infinite greedy tails altogether.

**Theorem 2 (Five-term finite greedy-merger quotient seed bound).** *Put*
$$
c_2^{**} \;:=\; 0, \qquad c_3^{**} \;:=\; \frac{3}{44}, \qquad c_4^{**} \;:=\; \frac{7}{66}, \qquad c_5^{**} \;:=\; \frac{89}{770}, \qquad c_d^{**} \;:=\; \frac{1123}{9240} \quad (d \ge 6).
$$
*Under any nonnegative walk budget (in particular with zero walk instructions), the minimum seed count $s$ satisfies*
$$
s \;\le\; \frac{1}{3}\,e \;-\; \sum_{d \ge 3} c_d^{**}\,e_d \;+\; b.
$$

*Proof.* Define the decreasing five-term greedy weight sequence
$$
\mu_1 \;:=\; \frac{3}{88}, \qquad \mu_2 \;:=\; \frac{5}{264}, \qquad \mu_3 \;:=\; \frac{1}{120}, \qquad \mu_4 \;:=\; \frac{1}{210}, \qquad \mu_5 \;:=\; \frac{1}{336}, \qquad \mu_t \;:=\; 0 \quad (t \ge 6),
$$
with nonnegative differences $\lambda_t := \mu_t - \mu_{t + 1} \ge 0$ ($\lambda_1 = \frac{1}{66}$, $\lambda_2 = \frac{7}{660}$, $\lambda_3 = \frac{1}{280}$, $\lambda_4 = \frac{1}{560}$, $\lambda_5 = \frac{1}{336}$, and $\lambda_t = 0$ for $t \ge 6$), and choose target merger credit $w_{**} := \frac{1}{66} = \lambda_1 < \frac{1}{30}$.

For every integer $d \ge 2$ and $1 \le r \le d$, set
$$
\Phi(d, r) \;:=\; \frac{1}{6} - p(r) + \sum_{t = 1}^{5} \lambda_t\,G_t(d, r) + w_{**}\bigl(\mathbf{1}_{r \ge 3} - (d - 3)\mathbf{1}_{r = 1,\, d \ge 4}\bigr).
$$
Evaluating $2\,\Phi(d, r)$ explicitly:
- *At $r = 1$:* $G_t(d, 1) = d - 2$ for $1 \le t \le 5$ and $\sum_{t = 1}^{5}\lambda_t = \mu_1 = \frac{3}{88}$, so $2\,\Phi(2, 1) = 0 = c_2^{**}$, $2\,\Phi(3, 1) = 2\mu_1 = \frac{3}{44} = c_3^{**}$, and for $d \ge 4$,
  $$
  2\,\Phi(d, 1) \;=\; 2(d - 2)\cdot\frac{3}{88} - 2(d - 3)\cdot\frac{1}{66} \;=\; \frac{5d - 6}{132},
  $$
  giving $\frac{7}{66}$ at $d = 4$, $\frac{19}{132} > \frac{89}{770}$ at $d = 5$, and $\frac{5d - 6}{132} \ge \frac{24}{132} = \frac{2}{11} > \frac{1123}{9240}$ for all $d \ge 6$.
- *At $r = 2$:* $G_1(d, 2) = -2$ and $G_t(d, 2) = d - 4$ for $2 \le t \le 5$, so $\sum_{t = 1}^{5}\lambda_t G_t(d, 2) = -2(\mu_1 - \mu_2) + (d - 4)\mu_2 = -2\mu_1 + (d - 2)\mu_2$ and
  $$
  2\,\Phi(d, 2) \;=\; 2\Bigl(\frac{1}{12} - \frac{3}{44} + (d - 2)\cdot\frac{5}{264}\Bigr) \;=\; \frac{5d - 6}{132} \quad (d \ge 2),
  $$
  giving $\frac{1}{33} > 0$ at $d = 2$, $\frac{3}{44}$ at $d = 3$, $\frac{7}{66}$ at $d = 4$, $\frac{19}{132} > \frac{89}{770}$ at $d = 5$, and $\ge \frac{2}{11} > \frac{1123}{9240}$ for $d \ge 6$.
- *For $r \ge 3$:* $G_t(d, r) = -(t + 1)$ for $1 \le t \le \min(r - 1, 5)$ and $G_t(d, r) = d - 2r$ for $r \le t \le 5$. Summation by parts gives $-\sum_{t = 1}^{r - 1}(t + 1)(\mu_t - \mu_{t + 1}) + (d - 2r)\mu_r = -2\mu_1 - \sum_{t = 2}^{r - 1}\mu_t + (d - r)\mu_r$ (valid for all $r \ge 3$ since $\mu_t = 0$ for $t \ge 6$), whence
  $$
  2\,\Phi(d, r) \;=\; \frac{1}{3} - 2\,p(r) - 4\mu_1 - 2\sum_{t = 2}^{\min(r - 1, 5)} \mu_t + 2(d - r)\mu_r + 2\,w_{**}.
  $$
  Checking $r \in \{3, 4, 5\}$ and $r \ge 6$:
  - $r = 3$: $\frac{1}{3} - \frac{1}{10} - \frac{3}{22} - \frac{5}{132} + \frac{1}{33} + \frac{d - 3}{60} = \frac{59}{660} + \frac{d - 3}{60}$, giving $\frac{59}{660} > \frac{3}{44}$ at $d = 3$, $\frac{70}{660} = \frac{7}{66}$ at $d = 4$, $\frac{81}{660} = \frac{27}{220} > \frac{89}{770}$ at $d = 5$, and $\ge \frac{23}{165} > \frac{1123}{9240}$ for $d \ge 6$;
  - $r = 4$: $\frac{1}{3} - \frac{1}{15} - \frac{3}{22} - \frac{5}{132} - \frac{1}{60} + \frac{1}{33} + \frac{d - 4}{105} = \frac{7}{66} + \frac{d - 4}{105}$, giving $\frac{7}{66}$ at $d = 4$, $\frac{89}{770}$ at $d = 5$, and $\ge \frac{289}{2310} > \frac{1123}{9240}$ for $d \ge 6$;
  - $r = 5$: $\frac{1}{3} - \frac{1}{21} - \frac{3}{22} - \frac{5}{132} - \frac{1}{60} - \frac{2}{210} + \frac{1}{33} + \frac{d - 5}{168} = \frac{89}{770} + \frac{d - 5}{168}$, giving $\frac{89}{770}$ at $d = 5$ and $\ge \frac{89}{770} + \frac{1}{168} = \frac{1123}{9240}$ for $d \ge 6$;
  - $r \ge 6$: since $\mu_r = 0$ and $\sum_{t = 2}^{5}\mu_t = \frac{5}{264} + \frac{1}{120} + \frac{1}{210} + \frac{1}{336} = \frac{647}{18480}$, we have $2\,\Phi(d, r) = \frac{1453}{9240} - 2\,p(r) \ge \frac{1453}{9240} - 2\,p(6) = \frac{1453 - 330}{9240} = \frac{1123}{9240}$ for all $d \ge r \ge 6$.

Hence $\Phi(d, r) \ge \frac{1}{2}\,c_d^{**}$ for every integer $d \ge 2$ and every $1 \le r \le d$. Summing $\frac{1}{6} - p(r_u)$ over $u \in X_C$ and applying Lemma 2 with $w_{**} = \frac{1}{66} = \lambda_1 < \frac{1}{30}$ gives
$$
\begin{aligned}
\sum_{u \in X_C}\Bigl(\frac{1}{6} - p(r_u)\Bigr) + S_{\mathrm{merger}}(C)
&\;\ge\; \sum_{u \in X_C}\Bigl(\frac{1}{6} - p(r_u) + \sum_{t = 1}^{5}\lambda_t\,G_t(d_u, r_u)\Bigr) + \sum_{t = 1}^{5}\lambda_t\,\Sigma_t + w_{**}\bigl(|A_{\ge 3}| - \Sigma_1 - S_{\ge 4}^{(1)}\bigr) \\
&\;=\; \sum_{u \in X_C} \Phi(d_u, r_u) + (\lambda_1 - w_{**})\,\Sigma_1 + \sum_{t = 2}^{5}\lambda_t\,\Sigma_t \;\ge\; \sum_{u \in X_C}\frac{1}{2}\,c_{d_u}^{**}.
\end{aligned}
$$
By Lemma 1, $\mathbb{E}_{\pi}[b_0(C_{\mathrm{act}}(\pi))] \le \frac{1}{2} + \sum_{u \in X_C} p(r_u) - S_{\mathrm{merger}}(C) \le \frac{1}{2} + \sum_{u \in X_C}\bigl(\frac{1}{6} - \frac{1}{2}c_{d_u}^{**}\bigr)$. Since $c_d^{**} \le \frac{1123}{9240} < \frac{1}{6}$ for all $d \ge 2$, absorbing the root $r_C$ into the sum over $V(C)$ adds $\frac{1}{3} + \frac{1}{2}c_{d_{r_C}}^{**} < \frac{5}{12}$; summing over all $K \le \frac{4}{3}(b - e_0)$ components $C \in V(G^{\bullet})$ and adding $e_0$ gives $s \le \frac{1}{3}e - \sum_{d \ge 3} c_d^{**}\,e_d + e_0 + \frac{5}{9}(b - e_0) \le \frac{1}{3}e - \sum_{d \ge 3} c_d^{**}\,e_d + b$. $\square$

---

## 3. Block-five LP optimality, dual certificate, and proof of Theorem 1

*Proof of Theorem 1.* Fix the two-phase decoder walk budget at $18g$ steps, under which Theorem 2 ($0$ steps), Proposition 3(ii) of [percolation-mergers-and-cutoff-free-polygon-bounds.md](percolation-mergers-and-cutoff-free-polygon-bounds.md) at block cap $M_{\mathrm{blk}} = 5$ ($18g$ steps, matching [surviving-candidates-in-the-directed-polygon-bound.md](surviving-candidates-in-the-directed-polygon-bound.md)), Proposition 3(i) at $k = 2$ ($12g$ steps), Proposition 3(i) at $k = 3$ ($15g$ steps), and the lifted planar-core estimate ($0$ steps) all bound the same minimum seed count $s$.

Take the convex combination of surviving-candidate recovery at $M_{\mathrm{blk}} = 5$ with weight $\frac{3120}{14009}$, directed Brooks at $k = 2$ with weight $\frac{8117}{14009}$, and directed Brooks at $k = 3$ with weight $\frac{2772}{14009}$ ($\frac{3120 + 8117 + 2772}{14009} = 1$). Since $1 - f_3^{(5)} = \frac{19}{30}$, $1 - f_4^{(5)} = \frac{53}{72}$, $1 - f_5^{(5)} = \frac{111}{140}$, and $1 - f_d^{(5)} = 1 - \frac{1}{d}$ for $d \ge 6$, this yields
$$
s \;\le\; \sum_{d \ge 3} a_d^{**}\,e_d \;+\; O(b),
$$
where
$$
a_3^{**} \;=\; \frac{15765}{28018}, \qquad
a_4^{**} \;=\; \frac{36785}{42027}, \qquad
a_5^{**} \;=\; \frac{93539}{98063}, \qquad
a_d^{**} \;=\; 1 - \frac{3120}{14009\,d} \quad (d \ge 6).
$$

Put $\theta_{**} := \frac{14009}{115610}$. Checking $c_d^{**} \ge \theta_{**}\,a_d^{**}$ across all $d \ge 3$:
- At $d = 3$: $\theta_{**}\,a_3^{**} = \frac{14009}{115610}\cdot\frac{15765}{28018} = \frac{15765}{231220} = \frac{3 \cdot 5255}{44 \cdot 5255} = \frac{3}{44} = c_3^{**}$.
- At $d = 4$: $\theta_{**}\,a_4^{**} = \frac{14009}{115610}\cdot\frac{36785}{42027} = \frac{36785}{346830} = \frac{7 \cdot 5255}{66 \cdot 5255} = \frac{7}{66} = c_4^{**}$.
- At $d = 5$: $\theta_{**}\,a_5^{**} = \frac{14009}{115610}\cdot\frac{93539}{98063} = \frac{93539}{809270} = \frac{89 \cdot 1051}{770 \cdot 1051} = \frac{89}{770} = c_5^{**}$.
- For every $d \ge 6$: $a_d^{**} < 1$ and
  $$
  c_d^{**} \;=\; \frac{1123}{9240} \;>\; \frac{14009}{115610} \;=\; \theta_{**} \;>\; \theta_{**}\,a_d^{**},
  $$
  since $1123 \cdot 115610 = 129{,}830{,}030 > 129{,}443{,}160 = 14009 \cdot 9240$.

*(Global LP duality certificate.)* The three-point dual vector $(y_3, y_4, y_5) = \bigl(\frac{1044}{1051}, \frac{522}{1051}, \frac{7}{1051}\bigr)$ gives weight $1$ to Proposition 3(ii) for **every** block cap $M_{\mathrm{blk}} \ge 5$ ($\frac{19}{30}y_3 + \frac{53}{72}y_4 + \frac{111}{140}y_5 = \frac{13224 + 7685 + 111}{21020} = 1$), weight $1$ to Proposition 3(i) at $k = 2$ ($\frac{1}{2}y_3 + y_4 + y_5 = \frac{522 + 522 + 7}{1051} = 1$) and $k = 3$ ($\frac{2}{3}y_3 + \frac{2}{3}y_4 + y_5 = \frac{696 + 348 + 7}{1051} = 1$), and weight $(1 - \frac{1}{k})(y_3 + y_4 + y_5) = (1 - \frac{1}{k})\frac{1573}{1051} \ge \frac{4719}{4204} > 1$ to Proposition 3(i) for every $k \ge 4$. Furthermore, for **any** infinite decreasing sequence $\mu_1 \ge \mu_2 \ge \mu_3 \ge \dots \ge 0$ with $\lim_{t \to \infty}\mu_t = 0$ and any credit $w \ge 0$ satisfying $w \le \mu_1 - \mu_2$, the general potential $\Phi_{\mu, w}(d, r) := \frac{1}{6} - p(r) + \sum_{t = 1}^{\infty}(\mu_t - \mu_{t + 1})G_t(d, r) + w\bigl(\mathbf{1}_{r \ge 3} - (d - 3)\mathbf{1}_{r = 1,\, d \ge 4}\bigr)$ depends at $(d, r) \in \{(3, 1), (3, 2), (4, 1), (4, 3), (4, 4), (5, 4), (5, 5)\}$ solely on $(\mu_1, \mu_2, \mu_3, \mu_4, w)$ (because $\sum_{t = r}^{\infty}(\mu_t - \mu_{t + 1})(d - 2r) = (d - 2r)\mu_r$ and $(5 - 5)\mu_5 = 0$). Splitting $y_3 = \alpha_{3, 1} + \alpha_{3, 2}$, $y_4 = \alpha_{4, 1} + \alpha_{4, 3} + \alpha_{4, 4}$, and $y_5 = \alpha_{5, 4} + \alpha_{5, 5}$ via the nonnegative weights
$$
(\alpha_{3, 1},\, \alpha_{3, 2},\, \alpha_{4, 1},\, \alpha_{4, 3},\, \alpha_{4, 4},\, \alpha_{5, 4},\, \alpha_{5, 5}) \;=\; \Bigl(\frac{7823}{11561},\; \frac{3661}{11561},\; \frac{2659}{11561},\; \frac{1580}{11561},\; \frac{1503}{11561},\; \frac{7}{2102},\; \frac{7}{2102}\Bigr)
$$
and multiplier $\gamma := \frac{1002}{11561} > 0$, all coefficients of $\mu_1, \mu_2, \mu_3, \mu_4, w$ cancel identically:
$$
\sum_{(d, r)} \alpha_{d, r}\cdot 2\Phi_{\mu, w}(d, r) + \gamma\,(\mu_1 - \mu_2 - w) \;=\; \frac{14009}{115610} \;=\; \theta_{**},
$$
certifying that no infinite decreasing greedy weight sequence $(\mu_t)_{t \ge 1}$, no credit $w \le \mu_1 - \mu_2$, no block cap $M_{\mathrm{blk}} \ge 5$, and no Brooks cutoff $k \ge 2$ can exceed $\theta_{**}$.

Combining $\frac{1}{1 + \theta_{**}} = \frac{115610}{129619}$ times Theorem 2 with $\frac{\theta_{**}}{1 + \theta_{**}} = \frac{14009}{129619}$ times $s \le \sum_{d \ge 3} a_d^{**}\,e_d + O(b)$ eliminates all degree-dependent terms as an upper bound and gives
$$
s \;\le\; E_{**}\,e \;+\; O(b), \qquad E_{**} \;=\; \frac{1}{3(1 + \theta_{**})} \;=\; \frac{115610}{388857} \;<\; \frac{3}{10}.
$$
Mixing $s \le E_{**}\,e + O(b)$ (weight $\frac{D}{E_{**} + D}$) with the lifted planar-core estimate $s \le 6\beta g - D e + O(b)$ of [homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md](homological-degree-one-peeling-and-sub-two-sevenths-seed-bound.md) (weight $\frac{E_{**}}{E_{**} + D}$, where $\beta = \frac{3 + 64\log 2}{972}$ and $D = 7\beta - \frac{1}{3} = \frac{448\log 2 - 303}{972} > 0$) cancels $e$ and gives $s \le \gamma_{**}\,g + O(b)$ with
$$
\gamma_{**} \;=\; \frac{6\beta E_{**}}{E_{**} + D} \;=\; \frac{6 \cdot 115610\,(3 + 64\log 2)}{972 \cdot 115610 + 388857\,(448\log 2 - 303)} \;=\; \frac{231220\,(3 + 64\log 2)}{58069312\log 2 - 1816917},
$$
after dividing numerator and denominator by $3$ ($6 \cdot 115610 = 693660 = 3 \cdot 231220$, $388857 \cdot 448 = 174207936 = 3 \cdot 58069312$, and $388857 \cdot 303 - 972 \cdot 115610 = 117823671 - 112372920 = 5450751 = 3 \cdot 1816917$). Cross-multiplying $\frac{57}{200} - \gamma_{**}$ over $\mathbb{Q}$ gives
$$
\frac{57}{200} - \gamma_{**} \;=\; \frac{350334784\log 2 - 242296269}{200\,(58069312\log 2 - 1816917)} \;>\; 0,
$$
since the first three positive terms of $\log 2 = 2\sum_{k = 0}^{\infty}\frac{1}{(2k + 1)\,3^{2k + 1}}$ give $\log 2 > 2\bigl(\frac{1}{3} + \frac{1}{81} + \frac{1}{1215}\bigr) = \frac{842}{1215} > \frac{242296269}{350334784}$ ($842 \cdot 350334784 = 294{,}981{,}888{,}128 > 294{,}389{,}966{,}835 = 242{,}296{,}269 \cdot 1215$). Applying the native-size reconstruction of [patch-potentials-and-external-bundles.md](patch-potentials-and-external-bundles.md#consequence-on-the-original-tetrahedron-scale) with $D_{\mathrm{red}} \asymp \log(2 + N)$ and $B \asymp (\log(2 + N))^6$ yields $g = N + O(1 + N/\log N)$, $b = O\bigl(N/(\log N)^2\bigr)$, local chart and $18g$-step walk-instruction cost $O(N\log\log N)$ bits, and seed-pairing cost $\log(2^s s!) \le \gamma_{**}\,N\log N + O(N\log\log N)$, proving Theorem 1.

**Scope disclosure (Problem 6).** Because $\gamma_{**} = 0.284930100497678\ldots > 0$, Theorem 1 still gives a superexponential upper bound $\exp\bigl(\gamma_{**}\,N\log N + O(N\log\log N)\bigr)$ on $S_N \le H_N$ and does not resolve Problem 6 (whether $S_N \le C^N$ for an absolute constant $C$). $\square$

---

## 4. Individual asymptotic sharpness of both coefficients in Lemma 2

For any connected simple graph $C$ and connected order $\prec_C$ from $r_C$, let $M_{\le 4}^{(A_1)}(C, \prec_C)$ denote the total number of vertices $b \in A_1$ admitting *any* valid Lemma 1(ii) event $\mathcal{E}_b = (A_b, \{u_0(b)\})$ of active size $|A_b| \le 4$ (equivalently, the number of $b \in A_1$ whose connected component within radius $3$ in $C \setminus \{u_0(b)\}$ contains at least one vertex $a \prec_C b$). Thus Lemma 2 implies $|A_{\ge 3}| \le 1\cdot\Sigma_1 + 1\cdot S_{\ge 4}^{(1)} + M_{\le 4}^{(A_1)}(C, \prec_C)$. Both leading coefficients $(1, 1)$ are sharp even on minimum-degree-$3$ graphs.

**Proposition 3 (Asymptotic sharpness of $\Sigma_1$ and $S_{\ge 4}^{(1)}$ in Lemma 2).**

*(i) For every integer $m \ge 4$, there exist a connected simple graph $G_m^{(\Sigma)}$ of minimum degree $3$ on $2m + 10$ vertices, a root $r_0 \in V_{\ge 3}(G_m^{(\Sigma)})$, and a greedy maximum-adjacency order $\prec$ from $r_0$ such that $S_{\ge 4}^{(1)} = 0$, $|A_{\ge 3}| = m + 1$, $M_{\le 4}^{(A_1)}(G_m^{(\Sigma)}, \prec) = 1$, and $\Sigma_1 = m + 12$, so*
$$
\frac{|A_{\ge 3}| - M_{\le 4}^{(A_1)}(G_m^{(\Sigma)}, \prec)}{\Sigma_1} \;=\; \frac{m}{m + 12} \;\longrightarrow\; 1 \quad (m \to \infty).
$$

*(ii) For every integer $m \ge 4$, there exist a connected simple graph $G_m^{(S)}$ of minimum degree $3$ on $2m + 5$ vertices, a root $r_0 \in V_{\ge 3}(G_m^{(S)})$, and a greedy maximum-adjacency order $\prec$ from $r_0$ such that $S_{\ge 4}^{(1)} = m - 2$, $|A_{\ge 3}| = m$, $\Sigma_1 = 4$, and $M_{\le 4}^{(A_1)}(G_m^{(S)}, \prec) = 2$, so*
$$
\frac{|A_{\ge 3}| - \Sigma_1 - M_{\le 4}^{(A_1)}(G_m^{(S)}, \prec)}{S_{\ge 4}^{(1)}} \;=\; \frac{m - 6}{m - 2} \;\longrightarrow\; 1 \quad (m \to \infty).
$$

*Proof.* For (i), define $G_m^{(\Sigma)}$ on $\{r_0, b_1, \dots, b_m, u_1, u_2, z_0, z_1, w_0, w_1, w_2, w_3, y_1, \dots, y_{m + 1}\}$ ($2m + 10$ vertices) with edges:
- $\{r_0, b_1\}, \{r_0, u_1\}, \{r_0, u_2\}$ and path edges $\{b_j, b_{j + 1}\}$ for $1 \le j \le m - 1$;
- $\{u_1, z_0\}, \{u_1, z_1\}, \{u_2, z_0\}, \{u_2, z_1\}$ and bridge edges $\{z_0, w_0\}, \{z_1, w_0\}, \{z_1, w_1\}, \{w_0, w_1\}, \{w_0, w_2\}, \{w_1, w_2\}, \{w_1, w_3\}, \{w_2, w_3\}$;
- $\{b_j, y_j\}$ ($1 \le j \le m$), $\{b_m, y_{m + 1}\}$, and $\{w_2, y_j\}, \{w_3, y_j\}$ ($1 \le j \le m + 1$).

Every vertex has degree at least $3$ ($\deg = 3$ on $r_0, b_1, \dots, b_m, u_1, u_2, z_0, y_1, \dots, y_{m + 1}$; $\deg \ge 4$ on $z_1, w_0, w_1, w_2, w_3$). Along the order $\prec \;=\; (r_0, b_1, \dots, b_m, u_1, u_2, z_0, z_1, w_0, w_1, w_2, w_3, y_1, \dots, y_{m + 1})$:
- While $b_1, \dots, b_m, u_1, u_2$ are appended, no unchosen vertex has $2$ neighbours in the prefix ($z_0, z_1$ reach $2$ only after $u_2$ is appended, and each $y_j$ has only one neighbour in $\{r_0, b_1, \dots, b_m, u_1, u_2\}$), so all $m + 2$ vertices enter $A_1$ greedily with degree $3$ ($S_{\ge 4}^{(1)} = 0$).
- Next $z_0, z_1, w_0, w_1, w_2, w_3$ each enter $A_2$ greedily with $2$ prefix neighbours ($w_1$ has $\{z_1, w_0\}$; $w_2$ has $\{w_0, w_1\}$; $w_3$ has $\{w_1, w_2\}$), after which every $y_j$ ($1 \le j \le m + 1$) has $3$ prefix neighbours $\{b_{\min(j, m)}, w_2, w_3\}$ and enters $A_3$ ($|A_{\ge 3}| = m + 1$). Here $\Sigma_1 = 2(6 + m + 1) - (m + 2)(3 - 2) = m + 12$.
- For $A_1 = \{b_1, \dots, b_m, u_1, u_2\}$: $b_1$ has $\{a : a \prec b_1\} = \{r_0\} = \{u_0(b_1)\}$, so no vertex $a \prec b_1$ exists in $G_m^{(\Sigma)} \setminus \{u_0(b_1)\}$; for $2 \le j \le m$, removing $u_0(b_j) = b_{j - 1}$ cuts the $b$-path, so any path from $b_j$ to $\{r_0, b_1, \dots, b_{j - 2}\}$ must exit $\{b_j, \dots, b_m\}$ via $\{y_j, \dots, y_{m + 1}\} \to \{w_2, w_3\}$ ($2$ edges) and then either return via $\{y_1, \dots, y_{j - 2}\} \to \{b_1, \dots, b_{j - 2}\}$ ($2$ more edges, when $j \ge 3$) or traverse $\{w_0, w_1\} \to \{z_0, z_1\} \to \{u_1, u_2\} \to r_0$ ($4$ more edges), using at least $4 > 3$ edges (distance $6$ at $j = 2$ and $4$ for $3 \le j \le m$); for $u_1$, removing $u_0(u_1) = r_0$ forces any path from $u_1$ to $\{b_1, \dots, b_m\}$ to traverse $\{z_0, z_1\} \to \{w_0, w_1\} \to \{w_2, w_3\} \to \{y_1, \dots, y_{m + 1}\} \to \{b_1, \dots, b_m\}$, which uses at least $5 > 3$ edges; and $u_2$ reaches $u_1 \prec u_2$ in $2$ edges via $u_2 - z_0 - u_1$. Thus $M_{\le 4}^{(A_1)}(G_m^{(\Sigma)}, \prec) = 1$.

For (ii), define $G_m^{(S)}$ on $\{r_0, c_1, c_2, c_3, x_1, \dots, x_m, b_*, y_1, \dots, y_m\}$ ($2m + 5$ vertices) by taking a $K_4$ on $\{r_0, c_1, c_2, c_3\}$, a path $r_0 - x_1 - x_2 - \dots - x_m - b_*$, a path $y_1 - y_2 - \dots - y_m$, and edges $\{x_j, y_j\}$ and $\{b_*, y_j\}$ for all $1 \le j \le m$. Every vertex has degree at least $3$ ($\deg(r_0) = 4$, $\deg(c_i) = \deg(x_j) = \deg(y_1) = \deg(y_m) = 3$, $\deg(y_j) = 4$ for $2 \le j \le m - 1$, $\deg(b_*) = m + 1$). Along the order $\prec \;=\; (r_0, c_1, c_2, c_3, x_1, \dots, x_m, b_*, y_1, \dots, y_m)$ (and likewise for any greedy tie-break among $\{y_1, \dots, y_m\}$ once $b_*$ is chosen):
- First $c_1, c_2, c_3$ enter $A_1, A_2, A_3$ greedily with $\{r_0\}$, $\{r_0, c_1\}$, and $\{r_0, c_1, c_2\}$.
- While $x_1, x_2, \dots, x_m, b_*$ are appended, no unchosen vertex has $2$ prefix neighbours (each $y_j$ is adjacent among $\{r_0, c_1, c_2, c_3, x_1, \dots, x_m\}$ only to $x_j$), so all $m + 1$ vertices enter $A_1$ greedily ($S_{\ge 4}^{(1)} = \deg(b_*) - 3 = m - 2$). Immediately after $b_*$ is appended, every $y_j$ has $2$ prefix neighbours $\{x_j, b_*\}$: $y_1$ enters $A_2$, and for $2 \le j \le m$ each $y_j$ has $3$ prefix neighbours $\{x_j, b_*, y_{j - 1}\}$ and enters $A_3$ (more generally, whichever $y_{j_0}$ is chosen first after $b_*$ enters $A_2$ and the remaining $m - 1$ vertices along $y_1 - \dots - y_m$ enter $A_{\ge 3}$). Thus $|A_2| = 2$, $|A_{\ge 3}| = m$, and $\Sigma_1 = 2(2 + m) - \bigl((m + 1)(3 - 2) + (m + 1 - 2)\bigr) = 4$.
- For $A_1 = \{c_1, x_1, \dots, x_m, b_*\}$: $u_0(c_1) = u_0(x_1) = r_0$ is a cut-vertex separating $\{c_1, c_2, c_3\}$ from $\{x_1, \dots, y_m\}$, so neither $c_1$ nor $x_1$ can reach any earlier vertex in $G_m^{(S)} \setminus \{r_0\}$. For every $2 \le j \le m - 1$, $u_0(x_j) = x_{j - 1}$, and the vertices within distance $3$ of $x_j$ in $G_m^{(S)} \setminus \{x_{j - 1}\}$ lie inside
  $$
  \{x_j, x_{j + 1}, y_j\} \;\cup\; \{x_{j + 2}\text{ (or }b_*\text{)}, y_{j + 1}, b_*, y_{j - 1}\} \;\cup\; \{x_{j + 3}\text{ (or }b_*\text{)}, x_m, y_1, \dots, y_m\},
  $$
  every element of which satisfies $\succeq x_j$ in $\prec$. Meanwhile $x_m$ reaches $x_1 \prec x_m$ via $x_m - b_* - y_1 - x_1$ (distance $3$) and $b_*$ reaches $x_1 \prec b_*$ via $b_* - y_1 - x_1$ (distance $2$). Hence $M_{\le 4}^{(A_1)}(G_m^{(S)}, \prec) = 2$. $\square$
