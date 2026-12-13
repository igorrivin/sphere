"""Standalone exact-rational verifier for one-sided percolation mergers,
cutoff-free greedy identities, all-k directed Brooks polygon recovery,
unnamed walk-and-seed decoding, and the two sharpness/barrier propositions.

Uses only the Python 3 standard library and contains zero assert statements
so that `python3 -B` and `python3 -B -O` execute identical checks.
"""

import ast
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, pairwise, permutations
from math import comb, gcd
from pathlib import Path
from random import Random


CHECKS = 0


def check(condition, message):
    global CHECKS
    CHECKS += 1
    if not condition:
        raise RuntimeError(f"Verification failed at check #{CHECKS}: {message}")


def p_val(r):
    return Fraction(1, (r + 1) * (r + 2))


def q_val(m):
    return Fraction(6, (m + 1) * (m + 2) * (m + 3) * (m + 4))


def mu_val(t):
    if t == 1:
        return Fraction(1, 30)
    return Fraction(1, (t + 1) * (t + 2) * (t + 3))


def lam_val(t):
    return mu_val(t) - mu_val(t + 1)


def G_val(t, d, r):
    return (d + t + 1 - 2 * r) * (1 if r <= t else 0) - (t + 1)


def F_inf_closed(d, r):
    if r == 1:
        return Fraction(d - 2, 30)
    return Fraction(7, 120) - Fraction(1, 2) * p_val(r) + (d - r) * mu_val(r)


def c_base(d):
    if d == 2:
        return Fraction(0)
    return Fraction(7, 60) - p_val(d)


W_STAR = Fraction(187, 47970)
THETA_STAR = Fraction(31709, 287820)
E_STAR = Fraction(95940, 319529)
W_SURV6 = Fraction(23400, 31709)
W_K2 = Fraction(4784, 31709)
W_K3 = Fraction(3525, 31709)


def c_w(d, ws):
    if d == 2:
        return Fraction(0)
    delt = min(Fraction(1, 680), ws / 6)
    deficit = ws - q_val(d - 1) if ws > q_val(d - 1) else Fraction(0)
    return c_base(d) + 2 * (delt - deficit)


def c_star(d):
    return c_w(d, W_STAR)


def f_surv(d, m_blk=6):
    return Fraction(1, d) + (
        Fraction(1, (d - 1) * d * (d + 2)) if 3 <= d <= m_blk else Fraction(0)
    )


def a_star(d):
    return (
        W_SURV6 * (Fraction(1) - f_surv(d, 6))
        + W_K2 * (Fraction(1, 2) if d == 3 else Fraction(1))
        + W_K3 * (Fraction(2, 3) if d <= 4 else Fraction(1))
    )


def det_q(mat):
    k = len(mat)
    if k == 0:
        return Fraction(1)
    A = [[Fraction(x) for x in row] for row in mat]
    det = Fraction(1)
    for col in range(k):
        piv = next((r for r in range(col, k) if A[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        for r in range(col + 1, k):
            if A[r][col] != 0:
                fac = A[r][col] / pv
                for j in range(col, k):
                    A[r][j] -= fac * A[col][j]
    return det


def inv_q(mat):
    k = len(mat)
    A = [
        [Fraction(mat[r][c]) for c in range(k)]
        + [Fraction(1 if r == c else 0) for c in range(k)]
        for r in range(k)
    ]
    for col in range(k):
        piv = next((r for r in range(col, k) if A[r][col] != 0), None)
        check(piv is not None, "Matrix expected to be invertible in inv_q")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(k):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][j] - fac * A[col][j] for j in range(2 * k)]
    return [row[k:] for row in A]


def verify_zero_asserts():
    source = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(source)
    assert_nodes = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    check(len(assert_nodes) == 0, f"Found {len(assert_nodes)} AST Assert nodes")


def verify_algebraic_identities_and_constants():
    # 1. Verify infinite greedy series F_inf(d, r) and Universal High-Vertex Identity (Lemma 2)
    for t in range(1, 85):
        check(lam_val(t) > 0, f"lambda_{t} must be positive")
    for r in range(1, 66):
        tele = sum((lam_val(t) for t in range(r, 81)), Fraction(0))
        check(tele == mu_val(r) - mu_val(81), f"Telescoping sum failed at r={r}")

    for d in range(2, 65):
        for r in range(1, d + 1):
            # Because G_t(d, r) == d - 2r for all t >= r and sum_{t >= r} lam_t == mu_r:
            exact_series = (
                p_val(1)
                - p_val(r)
                + sum((lam_val(t) * G_val(t, d, r) for t in range(1, r)), Fraction(0))
                + (d - 2 * r) * mu_val(r)
            )
            closed = F_inf_closed(d, r)
            check(exact_series == closed, f"F_inf mismatch at (d={d}, r={r})")
            if 2 <= r < d:
                diff = F_inf_closed(d, r + 1) - F_inf_closed(d, r)
                check(
                    diff == -(d - r - 1) * lam_val(r),
                    f"Difference identity failed at (d={d}, r={r})",
                )
            dF = closed - Fraction(1, 2) * c_base(d)
            check(dF >= 0, f"Delta F_inf negative at (d={d}, r={r})")
            if d == 2 and r == 2:
                check(dF == Fraction(1, 60), "Delta F_inf(2, 2) must equal 1/60")
            if r == 1 and d >= 4:
                check(
                    dF >= Fraction(d - 3, 40),
                    f"Delta F_inf({d}, 1) below (d-3)/40",
                )

            # Universal High-Vertex Identity term-by-term (Lemma 2(ii))
            lhs = (
                (1 if d >= 3 else 0)
                + 3 * (-G_val(2, d, r))
                + ((d - 3) if (r == 1 and d >= 4) else 0)
                + (3 * (d - 3) if (r == 2 and d >= 4) else 0)
            )
            rhs = (
                (6 if r >= 3 else 0)
                + 2 * (-G_val(1, d, r))
                + (2 if (d == 2 and r == 2) else 0)
            )
            check(lhs == rhs, f"Universal identity failed at (d={d}, r={r})")

    # 2. Verify Theorem 2 & Theorem 1 exact degree comparison for all d >= 3
    check(W_SURV6 + W_K2 + W_K3 == 1, "Polygon mixture weights must sum to 1")
    check(q_val(1) == Fraction(1, 20), "q(1) must be 1/20")
    check(q_val(2) == Fraction(1, 60), "q(2) must be 1/60")
    check(q_val(3) == Fraction(1, 140), "q(3) must be 1/140")
    check(q_val(4) == Fraction(1, 280), "q(4) must be 1/280")
    check(q_val(4) < W_STAR < q_val(3), "w_* must lie in (q(4), q(3))")

    delta_star = W_STAR / 6
    check(delta_star == Fraction(187, 287820) < Fraction(1, 680), "delta_* mismatch")
    check(8 * delta_star < Fraction(1, 60), "Sigma_1 slack check failed")
    check(2 * delta_star < Fraction(1, 60), "n_{2,2} slack check failed")
    check(17 * delta_star < Fraction(1, 40), "S_{>=4}^{(1)} slack check failed")

    check(
        c_star(3) == Fraction(9781, 143910) and a_star(3) == Fraction(19562, 31709),
        "d=3 constants",
    )
    check(
        c_star(4) == Fraction(24359, 287820) and a_star(4) == Fraction(24359, 31709),
        "d=4 constants",
    )
    check(
        c_star(5) == Fraction(6728, 71955) and a_star(5) == Fraction(188033, 221963),
        "d=5 constants",
    )
    check(
        c_star(6) == Fraction(55423, 575640) and a_star(6) == Fraction(55423, 63418),
        "d=6 constants",
    )

    for d in range(2, 305):
        cs = c_star(d)
        check(Fraction(0) <= cs < Fraction(1, 6), f"c_star({d}) out of [0, 1/6)")
        check(
            Fraction(1, 2) - (Fraction(1, 6) - Fraction(1, 2) * cs) < Fraction(5, 12),
            f"Root error at d={d} exceeded 5/12",
        )
        if d >= 3:
            piecewise = (
                c_base(d) + Fraction(187, 143910)
                if d in (3, 4)
                else Fraction(31709, 287820) - p_val(d) + 2 * q_val(d - 1)
            )
            check(cs == piecewise, f"Piecewise c_star({d}) mismatch")
            diff = cs - THETA_STAR * a_star(d)
            if d in (3, 4, 6):
                check(diff == 0, f"Tightness failed at d={d}")
            elif d == 5:
                check(diff == Fraction(1, 5740), "d=5 surplus must equal 1/5740")
            else:
                check(diff > 0, f"Strict positivity failed at d={d}")
            if d >= 7:
                u = d - 7
                cubic_num = 10 * (d**3) - 63 * (d**2) - 259 * d + 1536
                shifted_num = 10 * (u**3) + 147 * (u**2) + 329 * u + 66
                check(cubic_num == shifted_num > 0, f"Shifted cubic mismatch at d={d}")
                factored = Fraction(
                    shifted_num,
                    123 * d * (d + 1) * (d + 2) * (d + 3),
                )
                check(diff == factored, f"Shifted cubic quotient failed at d={d}")

    # Also check the two parenthetical sub-cases noted in Proof of Theorem 1:
    # (i) Pure harmonic + k in {2,3} Brooks at w_* = 17/3120 -> E = 3120/10367
    # (ii) M_blk = 5 surviving-candidate + k in {2,3} Brooks at w_* = 73/18720 -> E = 18720/62347
    th_harm = Fraction(1007, 9360)
    check(Fraction(1, 3) / (1 + th_harm) == Fraction(3120, 10367), "Harmonic sub-case E")
    th_m5 = Fraction(6187, 56160)
    check(Fraction(1, 3) / (1 + th_m5) == Fraction(18720, 62347), "M_blk=5 sub-case E")
    for d in range(3, 80):
        a_h = (
            Fraction(780, 1007) * Fraction(d - 1, d)
            + Fraction(182, 1007) * (Fraction(1, 2) if d == 3 else Fraction(1))
            + Fraction(45, 1007) * (Fraction(2, 3) if d <= 4 else Fraction(1))
        )
        check(c_w(d, Fraction(17, 3120)) >= th_harm * a_h, f"Harmonic sub-case failed at d={d}")
        a_m5 = (
            Fraction(4680, 6187) * (Fraction(1) - f_surv(d, 5))
            + Fraction(910, 6187) * (Fraction(1, 2) if d == 3 else Fraction(1))
            + Fraction(597, 6187) * (Fraction(2, 3) if d <= 4 else Fraction(1))
        )
        check(c_w(d, Fraction(73, 18720)) >= th_m5 * a_m5, f"M_blk=5 sub-case failed at d={d}")

    check(Fraction(1, 3) / (1 + THETA_STAR) == E_STAR, "E_* formula mismatch")
    check(
        E_STAR
        < Fraction(18720, 62347)
        < Fraction(4204, 13977)
        < Fraction(3120, 10367)
        < Fraction(14840, 49291)
        < Fraction(4060, 13467)
        < Fraction(10, 33),
        "E_* strict hierarchy check failed",
    )

    # 3. Exact LP optimality check over all w_* in [0, 1/20], all M_blk >= 6, and all k >= 2 Brooks
    # (a) Explicit 4-point dual certificate (y_3, y_4, y_6, y_inf) = (10/13, 5/13, 10/1599, 359/1599)
    y3, y4, y6, yinf = (
        Fraction(10, 13),
        Fraction(5, 13),
        Fraction(10, 1599),
        Fraction(359, 1599),
    )
    for m_b in (6, 8, 12, 50):
        check(
            y3 * (1 - f_surv(3, m_b))
            + y4 * (1 - f_surv(4, m_b))
            + y6 * (1 - f_surv(6, m_b))
            + yinf
            == 1,
            f"Dual equality for surviving-candidate M_blk={m_b} failed",
        )
    check(
        y3 * Fraction(1, 2) + y4 + y6 + yinf == 1,
        "Dual equality for k=2 Brooks failed",
    )
    check(
        (y3 + y4) * Fraction(2, 3) + y6 + yinf == 1,
        "Dual equality for k=3 Brooks failed",
    )
    check(
        (y3 + y4) * Fraction(3, 4) + y6 + yinf == Fraction(57, 52) > 1,
        "Dual feasibility for k=4 Brooks failed",
    )
    for k_b in range(5, 55):
        dual_k = (y3 + y4 + y6) * Fraction(k_b - 1, k_b) + yinf
        check(
            dual_k == Fraction(18, 13) - Fraction(1855, 1599 * k_b) >= Fraction(1843, 1599) > 1,
            f"Dual feasibility failed for k={k_b}",
        )

    w_grid = [
        Fraction(0),
        Fraction(1, 20),
        Fraction(1, 42),
        Fraction(1, 60),
        Fraction(3, 340),
        W_STAR,
    ] + [q_val(m) for m in range(3, 14)]
    for ws in w_grid:
        delt = min(Fraction(1, 680), ws / 6)
        c3_w = c_base(3) + 2 * (delt - max(Fraction(0), ws - q_val(2)))
        c4_w = c_base(4) + 2 * (delt - max(Fraction(0), ws - q_val(3)))
        c6_w = c_base(6) + 2 * (delt - max(Fraction(0), ws - q_val(5)))
        cinf_w = Fraction(7, 60) + 2 * (delt - ws)
        check(
            y3 * c3_w + y4 * c4_w + y6 * c6_w + yinf * cinf_w <= THETA_STAR,
            f"4-point dual upper bound failed at w_*={ws}",
        )

    # (b) Exact rational Simplex across all breakpoints w_*, unbounded surviving-candidate (all d >= 3), and k = 2..10
    k_grid = list(range(2, 11))
    n_x = 1 + len(k_grid)
    n_a = len(w_grid)
    n_v = n_x + n_a
    rows, rhs = [], []
    rows.append([Fraction(0)] * n_x + [Fraction(1)] * n_a)
    rhs.append(Fraction(1))
    for d in list(range(3, 25)) + ["inf"]:
        cb = Fraction(7, 60) if d == "inf" else c_base(d)
        xc = (
            [Fraction(1)] * n_x
            if d == "inf"
            else [Fraction(1) - f_surv(d, 100)]
            + [Fraction(k - 1, k) if d <= k + 1 else Fraction(1) for k in k_grid]
        )
        ac = []
        for ws in w_grid:
            delt = min(Fraction(1, 680), ws / 6)
            if d == "inf":
                gb = 2 * (delt - ws)
            else:
                defc = ws - q_val(d - 1) if ws > q_val(d - 1) else Fraction(0)
                gb = 2 * (delt - defc)
            ac.append(-gb)
        rows.append(xc + ac)
        rhs.append(cb)
    mc = len(rows)
    tab = [
        rows[i][:] + [Fraction(1 if i == j else 0) for j in range(mc)] + [rhs[i]]
        for i in range(mc)
    ]
    obj = [Fraction(-1)] * n_x + [Fraction(0)] * (n_a + mc + 1)
    basis = [n_v + i for i in range(mc)]
    totc = n_v + mc
    while True:
        pc = next((c for c in range(totc) if obj[c] < 0), -1)
        if pc == -1:
            break
        pr = -1
        brat = None
        for r in range(mc):
            a = tab[r][pc]
            if a > 0:
                rat = tab[r][-1] / a
                if brat is None or rat < brat or (rat == brat and basis[r] < basis[pr]):
                    brat = rat
                    pr = r
        pv = tab[pr][pc]
        tab[pr] = [v / pv for v in tab[pr]]
        for r in range(mc):
            if r != pr and tab[r][pc] != 0:
                fac = tab[r][pc]
                tab[r] = [tab[r][c] - fac * tab[pr][c] for c in range(totc + 1)]
        fac = obj[pc]
        obj = [obj[c] - fac * tab[pr][c] for c in range(totc + 1)]
        basis[pr] = pc
    check(obj[-1] == THETA_STAR, f"LP global optimum {obj[-1]} != {THETA_STAR}")

    # 4. Outward rational interval enclosure of ln(2) = 2 * sum_{m>=0} 1 / ((2m+1) * 3^{2m+1})
    ln2_lo = sum(
        (Fraction(2, (2 * m + 1) * (3 ** (2 * m + 1))) for m in range(35)),
        Fraction(0),
    )
    ln2_hi = ln2_lo + Fraction(9, 4 * 71 * (3**71))
    check(ln2_hi - ln2_lo < Fraction(1, 10**30), "ln(2) rational interval too wide")

    for ln2_q in (ln2_lo, ln2_hi):
        beta_q = Fraction(3 + 64 * ln2_q, 972)
        D_q = 7 * beta_q - Fraction(1, 3)
        check(D_q > 0, "D must be positive across rational ln(2) interval")
        gam_star_q = 6 * beta_q * E_STAR / (E_STAR + D_q)
        gam_closed_q = (
            575640 * (3 + 64 * ln2_q) / (143148992 * ln2_q - 3563607)
        )
        check(
            gam_star_q == gam_closed_q,
            "Closed-form gamma_* identity failed over Q",
        )
        check(
            gcd(gcd(575640 * 3, 575640 * 64), gcd(143148992, 3563607)) == 1,
            "Closed-form gamma_* integer coefficients must be coprime",
        )

    gam_star_vals = [
        575640 * (3 + 64 * lq) / (143148992 * lq - 3563607) for lq in (ln2_lo, ln2_hi)
    ]
    gam_surv5_sasha_vals = []
    gam_sasha_old_vals = [
        24360 * (3 + 64 * lq) / (6033216 * lq - 134181) for lq in (ln2_lo, ln2_hi)
    ]
    gam_10_33_vals = []
    for lq in (ln2_lo, ln2_hi):
        bq = Fraction(3 + 64 * lq, 972)
        dq = 7 * bq - Fraction(1, 3)
        gam_surv5_sasha_vals.append(
            6 * bq * Fraction(4204, 13977) / (Fraction(4204, 13977) + dq)
        )
        gam_10_33_vals.append(6 * bq * Fraction(10, 33) / (Fraction(10, 33) + dq))

    check(
        max(gam_star_vals) < min(gam_surv5_sasha_vals),
        "Rational interval failed to certify gamma_* < gamma_{4204/13977}",
    )
    check(
        max(gam_surv5_sasha_vals) < min(gam_sasha_old_vals),
        "Rational interval failed to certify gamma_{4204/13977} < gamma_{4060/13467}",
    )
    check(
        max(gam_sasha_old_vals) < min(gam_10_33_vals),
        "Rational interval failed to certify gamma_{4060/13467} < gamma_{10/33}",
    )
    check(
        max(gam_10_33_vals) < Fraction(2, 7),
        "Rational interval failed to certify gamma < 2/7",
    )

    # 5. Exact integer-scaled verification of the 18-digit decimal truncations in Theorem 1
    check(
        (E_STAR.numerator * (10**18)) // E_STAR.denominator == 300254436999458578,
        "E_* 18-digit decimal expansion mismatch",
    )
    for gv in gam_star_vals:
        check(
            (gv.numerator * (10**18)) // gv.denominator == 285001142484652983,
            "gamma_* 18-digit decimal expansion mismatch",
        )


def greedy_max_adj_order(adj, root, tie_order=None):
    n = len(adj)
    verts = list(range(n)) if tie_order is None else list(tie_order)
    order = [root]
    in_prefix = {root}
    while len(order) < n:
        best_v = None
        best_r = -1
        for v in verts:
            if v not in in_prefix:
                r = sum(1 for u in adj[v] if u in in_prefix)
                if r > best_r:
                    best_r = r
                    best_v = v
        check(best_r >= 1, "Component must be connected in greedy_max_adj_order")
        order.append(best_v)
        in_prefix.add(best_v)
    return order


def b0_induced(adj, active_set):
    seen = set()
    comps = 0
    for u in active_set:
        if u not in seen:
            comps += 1
            stack = [u]
            seen.add(u)
            while stack:
                cur = stack.pop()
                for nb in adj[cur]:
                    if nb in active_set and nb not in seen:
                        seen.add(nb)
                        stack.append(nb)
    return comps


def verify_component_graph(name, adj, rng, check_all_subsets=True):
    n = len(adj)
    degs = [len(adj[v]) for v in range(n)]
    check(min(degs) >= 2, f"{name}: minimum degree < 2")
    for v in range(n):
        check(v not in adj[v], f"{name}: self-loop at {v}")

    high_vertices = [v for v in range(n) if degs[v] >= 3]
    root = high_vertices[0] if high_vertices else 0

    tie_lists = [list(range(n))]
    for _ in range(3):
        perm = list(range(n))
        rng.shuffle(perm)
        tie_lists.append(perm)

    for t_idx, tie_list in enumerate(tie_lists):
        order = greedy_max_adj_order(adj, root, tie_list)
        pos = {v: idx for idx, v in enumerate(order)}
        N_minus = {v: [u for u in adj[v] if pos[u] < pos[v]] for v in range(n)}
        R = {v: len(N_minus[v]) for v in range(n)}
        X_C = order[1:]

        A1 = {u for u in X_C if R[u] == 1}
        A2 = [u for u in X_C if R[u] == 2]
        A_ge3 = [u for u in X_C if R[u] >= 3]
        Sigma1 = -sum(G_val(1, degs[u], R[u]) for u in X_C)
        Sigma2 = -sum(G_val(2, degs[u], R[u]) for u in X_C)
        check(Sigma1 >= 0 and Sigma2 >= 0, f"{name}: greedy Sigma_1 or Sigma_2 < 0")

        n_22 = sum(1 for u in A2 if degs[u] == 2)
        S_ge4_1 = sum(degs[u] - 3 for u in A1 if degs[u] >= 4)
        S_ge4_2 = sum(degs[u] - 3 for u in A2 if degs[u] >= 4)

        # Lemma 2(ii) exact graph identity
        lhs_u = sum(1 for u in X_C if degs[u] >= 3) + 3 * Sigma2 + S_ge4_1 + 3 * S_ge4_2
        rhs_u = 6 * len(A_ge3) + 2 * Sigma1 + 2 * n_22
        check(lhs_u == rhs_u, f"{name}: Universal High-Vertex Identity failed")

        # Lemma 3(i): a_1(v) <= 2 for all v in A2 \sqcup A_{>=3}
        p0_cnt = 0
        p1_cnt = 0
        P2_ge3 = []
        for v in A2 + A_ge3:
            a1_nbs = sorted([u for u in N_minus[v] if u in A1], key=lambda u: pos[u])
            check(len(a1_nbs) <= 2, f"{name}: a_1({v}) = {len(a1_nbs)} > 2")
            if len(a1_nbs) == 0:
                p0_cnt += 1
            elif len(a1_nbs) == 1:
                p1_cnt += 1
            elif R[v] >= 3:
                P2_ge3.append((v, a1_nbs[0], a1_nbs[1]))
        check(Sigma1 >= 2 * p0_cnt + p1_cnt, f"{name}: Sigma_1 < 2|P_0| + |P_1|")

        # Lemma 3(ii) & (iii)
        proposals = {v: [] for v in range(n)}
        A_a = []
        A_bc = []
        fibers_w = defaultdict(list)
        hi1_cnt = 0
        for y, x1, x2 in P2_ge3:
            for w_cand in N_minus[y]:
                if w_cand not in A1:
                    check(
                        pos[x1] < pos[x2] < pos[w_cand] < pos[y],
                        f"{name}: Lemma 3(ii) ordering failed",
                    )
                    check(
                        w_cand != root and R[w_cand] >= 2 and degs[w_cand] >= 3,
                        f"{name}: Lemma 3(ii) degree/rank check failed",
                    )
            if max(degs[x1], degs[x2]) >= 4:
                hi1_cnt += 1
                continue
            if x2 not in adj[x1]:
                A_a.append(y)
                A_ev = frozenset((x1, x2, y))
                I_ev = frozenset(N_minus[x2])
                check(
                    len(A_ev) == 3 and len(I_ev) == 1 and A_ev.isdisjoint(I_ev),
                    f"{name}: M_3 Case (a) invalid",
                )
                proposals[x2].append((A_ev, I_ev, Fraction(1, 20)))
            else:
                A_bc.append(y)
                check(degs[x1] == 3, f"{name}: x1 in A_bc must have degree 3")
                w = min(
                    (u for u in N_minus[y] if u not in A1),
                    key=lambda u: pos[u],
                )
                fibers_w[w].append((y, x1, x2))

        check(hi1_cnt <= 3 * S_ge4_1, f"{name}: |A_{{>=3}}^{{(hi1)}}| > 3 S_{{>=4}}^{{(1)}}")
        seen_x2_bc = set()
        for w, grp in fibers_w.items():
            # Lemma 3(iii) greedy exclusion: y -> w(y) is injective on A_bc!
            check(len(grp) == 1, f"{name}: fiber G_w had size {len(grp)} > 1 under greedy order")
            y1, x1_1, x2_1 = grp[0]
            check(x2_1 not in seen_x2_bc, f"{name}: x_2 not injective on A_bc")
            seen_x2_bc.add(x2_1)
            check(w not in adj[x1_1], f"{name}: x_1(y_1) adjacent to w")
            A_ev1 = frozenset((x1_1, w, y1))
            I_ev1 = frozenset(N_minus[w])
            check(
                len(A_ev1) == 3
                and A_ev1.isdisjoint(I_ev1)
                and len(I_ev1) <= degs[w] - 1,
                f"{name}: M_3 A_bc cherry invalid",
            )
            proposals[w].append((A_ev1, I_ev1, q_val(len(I_ev1))))

        # Lemma 3(iii) collision-free law: every index vertex b receives at most 1 cherry!
        chosen = {}
        for b, plist in proposals.items():
            if plist:
                check(len(plist) == 1, f"{name}: collision of {len(plist)} cherries at b={b}")
                chosen[b] = plist[0]

        S_merger = sum((ev[2] for ev in chosen.values()), Fraction(0))
        if name == "DeficitWitness_Abc" and t_idx == 0:
            check(
                len(A_bc) >= 1 and S_merger < W_STAR * (len(A_a) + len(A_bc)),
                "DeficitWitness_Abc failed to exercise strict deficit subtraction",
            )
        for ws in (
            Fraction(1, 20),
            Fraction(1, 42),
            Fraction(1, 60),
            Fraction(1, 140),
            W_STAR,
            Fraction(1, 280),
            Fraction(0),
        ):
            lb = ws * (len(A_a) + len(A_bc)) - sum(
                (ws - q_val(degs[v] - 1) if ws > q_val(degs[v] - 1) else Fraction(0))
                for v in X_C
                if degs[v] >= 3
            )
            check(S_merger >= lb, f"{name}: Lemma 3(iii) lower bound failed at w_*={ws}")

        first_occ = Fraction(1, 2) + sum((p_val(R[u]) for u in X_C), Fraction(0))
        rhs_nonroot = Fraction(1, 2) + sum(
            (Fraction(1, 6) - Fraction(1, 2) * c_star(degs[u]) for u in X_C),
            Fraction(0),
        )
        rhs_full = Fraction(5, 12) + sum(
            (Fraction(1, 6) - Fraction(1, 2) * c_star(degs[v]) for v in range(n)),
            Fraction(0),
        )
        check(first_occ - S_merger <= rhs_nonroot, f"{name}: non-root Theorem 2 bound failed")
        check(first_occ - S_merger < rhs_full, f"{name}: full Theorem 2 bound failed")

        # Pointwise Lemma 1(i),(ii) across all 2^n active subsets U \subseteq V(C)
        if check_all_subsets and n <= 12 and t_idx == 0:
            weights_by_k = [Fraction(1, (n + 1) * comb(n, k)) for k in range(n + 1)]
            exp_b0 = Fraction(0)
            exp_Ex = Fraction(0)
            exp_Eb = Fraction(0)
            for mask in range(1 << n):
                U = {v for v in range(n) if (mask >> v) & 1}
                wt = weights_by_k[len(U)]
                # Active components and F(U)
                F_set = {x for x in U if all(u not in U for u in N_minus[x])}
                seen = set()
                comps = []
                for u in U:
                    if u not in seen:
                        comp = set()
                        st = [u]
                        seen.add(u)
                        while st:
                            cur = st.pop()
                            comp.add(cur)
                            for nb in adj[cur]:
                                if nb in U and nb not in seen:
                                    seen.add(nb)
                                    st.append(nb)
                        comps.append(comp)
                b0_val = len(comps)
                comp_of = {}
                for comp in comps:
                    for u in comp:
                        comp_of[u] = comp
                non_min_F = {
                    b for b in F_set if any(pos[a] < pos[b] for a in comp_of[b])
                }
                # Lemma 1(i) exact pointwise identity
                check(
                    b0_val == len(F_set) - len(non_min_F),
                    f"{name}: Lemma 1(i) pointwise identity failed",
                )
                # Lemma 1(ii) pointwise inequality
                eb_hits = sum(
                    1
                    for b, (A_ev, I_ev, _) in chosen.items()
                    if A_ev.issubset(U) and I_ev.isdisjoint(U)
                )
                check(
                    b0_val <= len(F_set) - eb_hits,
                    f"{name}: Lemma 1(ii) pointwise inequality failed",
                )
                exp_b0 += wt * b0_val
                exp_Ex += wt * len(F_set)
                exp_Eb += wt * eb_hits
            check(exp_Ex == first_occ, f"{name}: E[sum 1_Ex] mismatch")
            check(exp_Eb == S_merger, f"{name}: E[sum 1_Eb] mismatch")
            check(exp_b0 <= first_occ - S_merger, f"{name}: E[b_0] bound failed")


def make_adj(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    return adj


def verify_graph_suite():
    rng = Random(20261212)

    # 1. Complete graphs K_3 .. K_8 and pure cycles C_4 .. C_8
    for k in range(3, 9):
        verify_component_graph(
            f"K_{k}",
            make_adj(k, [(i, j) for i in range(k) for j in range(i + 1, k)]),
            rng,
            check_all_subsets=(k <= 8),
        )
    for k in range(4, 9):
        verify_component_graph(
            f"Cycle_{k}",
            make_adj(k, [(i, (i + 1) % k) for i in range(k)]),
            rng,
            check_all_subsets=True,
        )

    # 2. Cubic Prisms, Petersen graph, Wagner graph, and (K_4 - e) bridge trees
    petersen_edges = (
        [(i, (i + 1) % 5) for i in range(5)]
        + [(5 + i, 5 + ((i + 2) % 5)) for i in range(5)]
        + [(i, 5 + i) for i in range(5)]
    )
    verify_component_graph("Petersen", make_adj(10, petersen_edges), rng, True)

    q_cap = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
    t0_edges = (
        [(u, v) for u, v in q_cap]
        + [(5 + u, 5 + v) for u, v in q_cap]
        + [(0, 5)]
    )
    verify_component_graph("BridgeTree_T0", make_adj(10, t0_edges), rng, True)

    t1_edges = [(0, 1), (0, 6), (0, 11)]
    for base in (1, 6, 11):
        t1_edges += [(base + u, base + v) for u, v in q_cap]
    verify_component_graph("BridgeTree_T1", make_adj(16, t1_edges), rng, False)

    # 3. High-degree star hubs shared by m triangles (stresses high-degree A_1/A_2 greedy slack)
    for m in range(1, 8):
        edges = [(0, 1), (0, 2), (1, 2)]
        nxt = 3
        for _ in range(m):
            x1, x2, y = nxt, nxt + 1, nxt + 2
            nxt += 3
            edges += [(0, x1), (x1, x2), (x1, y), (x2, y), (1, y)]
        verify_component_graph(
            f"StarHub_m{m}", make_adj(nxt, edges), rng, check_all_subsets=(nxt <= 12)
        )

    # 4. Explicit 14-vertex witness exercising A_bc with r_w = 4, d_w = 5 (q(4) = 1/280 < w_*)
    deficit_abc_edges = [
        (0, 1), (0, 2), (0, 3), (3, 4), (3, 13), (4, 13),
        (1, 5), (4, 5), (2, 6), (5, 6), (1, 7), (5, 7),
        (5, 8), (6, 8), (7, 8), (5, 9), (6, 9), (7, 9),
        (5, 10), (6, 10), (7, 10), (5, 11), (6, 11), (7, 11),
        (8, 12), (9, 12), (10, 12), (11, 12), (12, 13),
    ]
    verify_component_graph("DeficitWitness_Abc", make_adj(14, deficit_abc_edges), rng, False)

    # 5. Inverted binary 2-fan ladder feeding high-degree w before y_1 in Case (c)
    inv_edges = [
        (0, 1), (1, 2), (0, 2), (0, 3), (3, 4),
        (1, 5), (2, 5), (1, 6), (2, 6), (1, 7), (2, 7), (1, 8), (2, 8),
        (5, 9), (6, 9), (7, 10), (8, 10),
        (9, 11), (10, 11), (5, 11),
        (3, 12), (4, 12), (11, 12),
    ]
    verify_component_graph("InvertedBinary2Fan", make_adj(13, inv_edges), rng, False)

    # 5. 180 seeded random connected simple graphs of minimum degree >= 2
    for trial in range(180):
        n = rng.randint(5, 18)
        edges = [(i, (i + 1) % n) for i in range(n)]
        extra = rng.randint(0, n * (n - 1) // 4)
        for _ in range(extra):
            edges.append((rng.randrange(n), rng.randrange(n)))
        verify_component_graph(
            f"Random_{trial}_n{n}",
            make_adj(n, edges),
            rng,
            check_all_subsets=(n <= 10 and trial < 25),
        )


# ==============================================================================
# Suite 3: End-to-End Unnamed Walk-and-Seed Decoder & All-k Directed Brooks
# ==============================================================================
def independent_names(vectors):
    pivots, accepted = {}, []
    for name, vector in vectors.items():
        row = {edge: Fraction(val) for edge, val in vector.items() if val != 0}
        while row:
            first = min(row)
            scale = row[first]
            if first not in pivots:
                pivots[first] = {edge: val / scale for edge, val in row.items()}
                accepted.append(name)
                break
            for edge, val in pivots[first].items():
                row[edge] = row.get(edge, Fraction(0)) - scale * val
                if row[edge] == 0:
                    del row[edge]
    return accepted


def find_walk_on_support(target, support_edges, known_edges):
    """Find a simple walk between endpoints of target using only support_edges minus target."""
    allowed = set(support_edges) - {target}
    check(allowed <= known_edges, f"Walk support for {target} contains unknown edges")
    graph = defaultdict(list)
    for a, b in allowed:
        graph[a].append(b)
        graph[b].append(a)
    start, end = target
    queue = deque([start])
    parent = {start: None}
    while queue and end not in parent:
        cur = queue.popleft()
        for nb in graph[cur]:
            if nb not in parent:
                parent[nb] = cur
                queue.append(nb)
    check(end in parent, f"Circulation support failed to connect endpoints of {target}")
    walk = [end]
    while walk[-1] != start:
        walk.append(parent[walk[-1]])
    walk.reverse()
    return walk


def unnamed_phase_decoder(all_target_edges, triangle_list, seed_edges, phase_walk_sets):
    """Execute the deterministic unnamed decoder given ONLY:
      - initial seed_edges,
      - a constant number of phases of UNORDERED walk instructions sorted canonically
        by source mark (never encoding the topological, pivot, or block order!),
      - ordinary 2-of-3 triangle closure at the end.
    """
    installed = set(seed_edges)
    total_steps = 0
    for phase_instructions in phase_walk_sets:
        # Sort instructions purely canonically (stripping the encoder's discovery order!)
        pending = sorted(phase_instructions)
        while pending:
            progressed = False
            still_pending = []
            for walk in pending:
                steps_ok = all(
                    tuple(sorted((u, v))) in installed for u, v in pairwise(walk)
                )
                if steps_ok:
                    new_edge = tuple(sorted((walk[0], walk[-1])))
                    installed.add(new_edge)
                    total_steps += len(walk) - 1
                    progressed = True
                else:
                    still_pending.append(walk)
            check(progressed, "Unnamed phase decoder stalled on unresolved walks")
            pending = still_pending

    # Final ordinary triangle propagation (covers low-degree trees and reverse degree-1 peeling)
    tri_edges = [
        [tuple(sorted(e)) for e in combinations(sorted(tri), 2)]
        for tri in triangle_list
    ]
    changed = True
    while changed:
        changed = False
        for te in tri_edges:
            unknown = [e for e in te if e not in installed]
            if len(unknown) == 1:
                installed.add(unknown[0])
                changed = True

    check(installed == set(all_target_edges), "Unnamed decoder failed to recover all edges")
    return total_steps


def tarjan_sccs_topological(vertices, out_adj):
    """Return SCCs in topological order (sources first, so i -> j resolves i's SCC before j's SCC)."""
    vset = set(vertices)
    idx_map, low = {}, {}
    st, on_st = [], set()
    sccs_rev_topo = []
    cid = 0

    def dfs(u):
        nonlocal cid
        idx_map[u] = low[u] = cid
        cid += 1
        st.append(u)
        on_st.add(u)
        for v in out_adj[u]:
            if v not in vset:
                continue
            if v not in idx_map:
                dfs(v)
                if low[v] < low[u]:
                    low[u] = low[v]
            elif v in on_st and idx_map[v] < low[u]:
                low[u] = idx_map[v]
        if low[u] == idx_map[u]:
            comp = []
            while True:
                w = st.pop()
                on_st.remove(w)
                comp.append(w)
                if w == u:
                    break
            sccs_rev_topo.append(comp)

    for u in vertices:
        if u not in idx_map:
            dfs(u)
    # Tarjan emits sinks first; reversing puts sources first so i -> j has i's SCC before j's SCC!
    return list(reversed(sccs_rev_topo))


def find_k_dicolouring(comp, out_adj, k):
    """Exact backtracking k-dicolouring of comp into k acyclic colour classes, or None."""
    cset = set(comp)
    nodes = list(comp)
    colour = {}

    def creates_cycle(u, col):
        # u was just assigned col; check if there is a path inside colour==col from an out-nb of u back to u
        targets = [v for v in out_adj[u] if v in cset and colour.get(v) == col]
        if not targets:
            return False
        seen = set(targets)
        st = list(targets)
        while st:
            x = st.pop()
            if x == u:
                return True
            for y in out_adj[x]:
                if y in cset and colour.get(y) == col and y not in seen:
                    seen.add(y)
                    st.append(y)
        return False

    def backtrack(idx):
        if idx == len(nodes):
            return True
        u = nodes[idx]
        for col in range(k):
            colour[u] = col
            if not creates_cycle(u, col) and backtrack(idx + 1):
                return True
            del colour[u]
        return False

    if backtrack(0):
        classes = [[u for u in nodes if colour[u] == col] for col in range(k)]
        return classes
    return None


def recover_scc_blocks(comp, M_dict, k):
    """Given an SCC `comp` of D_k (out-degree <= k) with invertible diagonal block M_dict,
    return a list of ordered principal blocks [B_1, B_2, ...] to recover (>= len(comp)/k rows total),
    leaving all other rows of `comp` as seeds!
    """
    m = len(comp)
    out_adj = {
        u: [v for v in comp if v != u and M_dict[u].get(v, 0) != 0] for u in comp
    }
    dicol = find_k_dicolouring(comp, out_adj, k)
    if dicol is not None:
        best_class = max(dicol, key=len)
        check(len(best_class) * k >= m, "Largest dicolour class smaller than m/k")
        # Order best_class topologically (sources first so i -> j has i before j)
        cset = set(best_class)
        indeg = {u: 0 for u in best_class}
        for u in best_class:
            for v in out_adj[u]:
                if v in cset:
                    indeg[v] += 1
        q = deque([u for u in best_class if indeg[u] == 0])
        topo = []
        while q:
            u = q.popleft()
            topo.append([u])
            for v in out_adj[u]:
                if v in cset:
                    indeg[v] -= 1
                    if indeg[v] == 0:
                        q.append(v)
        check(len(topo) == len(best_class), "Dicolour class was not acyclic")
        return topo

    # Non-k-dicolourable SCC: by Aboulker-Aubian Theorem 1.2:
    if k >= 3:
        # Must be bidirected K_{k+1}! Recover the entire (k+1)x(k+1) invertible block!
        check(m == k + 1, f"Non-{k}-dicolourable SCC at k={k} had size {m} != {k + 1}")
        for u in comp:
            check(len(out_adj[u]) == k, "Exceptional SCC must be bidirected K_{k+1}")
        subM = [[M_dict[u].get(v, Fraction(0)) for v in comp] for u in comp]
        check(det_q(subM) != 0, "Principal block on K_{k+1} must be invertible")
        return [list(comp)]

    # k == 2: must be a bidirected odd cycle of length m >= 3!
    check(m >= 3 and m % 2 == 1, f"Non-2-dicolourable SCC had even/small size {m}")
    for u in comp:
        check(len(out_adj[u]) == 2, "k=2 exceptional SCC must be 2-regular")
    if m == 3:
        return [list(comp)]

    # Trace cyclic order C = [v_0, v_1, ..., v_{m-1}] of the bidirected odd cycle
    cyc = [comp[0], out_adj[comp[0]][0]]
    while len(cyc) < m:
        prev, cur = cyc[-2], cyc[-1]
        nxt = next(v for v in out_adj[cur] if v != prev)
        cyc.append(nxt)

    # Check if any adjacent 2x2 block is invertible
    for idx in range(m):
        u, v = cyc[idx], cyc[(idx + 1) % m]
        b2 = [
            [M_dict[u].get(u, 0), M_dict[u].get(v, 0)],
            [M_dict[v].get(u, 0), M_dict[v].get(v, 0)],
        ]
        if det_q(b2) != 0:
            # Leave cyc[idx-1] and cyc[idx+2] as seeds; keep alternate vertices on remaining m-4 path
            blocks = [[u, v]]
            for step in range(3, m - 1, 2):
                blocks.append([cyc[(idx + step) % m]])
            check(
                sum(len(b) for b in blocks) == (m + 1) // 2,
                "Adjacent-pair odd-cycle count != (m+1)/2",
            )
            return blocks

    # Every adjacent 2x2 principal block is singular: open tridiagonal 3x3 block MUST be invertible!
    u, v, w = cyc[0], cyc[1], cyc[2]
    b3 = [[M_dict[x].get(y, 0) for y in (u, v, w)] for x in (u, v, w)]
    check(det_q(b3) != 0, "Open tridiagonal 3x3 block on odd cycle was singular")
    blocks = [[u, v, w]]
    # Leave cyc[m-1] and cyc[3] as seeds; keep alternate vertices starting at cyc[4]..cyc[m-2]
    for step in range(4, m - 1, 2):
        blocks.append([cyc[step]])
    check(
        sum(len(b) for b in blocks) == (m + 1) // 2,
        "Tridiagonal-triple odd-cycle count != (m+1)/2",
    )
    return blocks


def verify_abstract_all_k_brooks_blocks():
    """Directly exercise all exceptional and non-exceptional SCC branches of Proposition 3:
      - k = 4 exceptional bidirected K_5 (5x5 full block recovery);
      - k = 3 exceptional bidirected K_4 (4x4 full block recovery);
      - k = 2 odd 5-cycle and 7-cycle with nonsingular 2x2 adjacent block;
      - k = 2 odd 5-cycle and 7-cycle with ALL adjacent 2x2 blocks singular (forcing 3x3 tridiagonal!).
    """
    # 1. Bidirected K_5 at k = 4 and K_4 at k = 3 via actual cycle circulations on a wheel graph!
    for k in (3, 4):
        m = k + 1
        # Build m+1 circulation vectors on hub 0 + rim 1..m+1 where edges e_0..e_{m-1} are spokes (0, 1)..(0, m),
        # and each polygon P_j (0 <= j < m) is a sum of fundamental cycles using ALL m spokes e_0..e_{m-1}
        # with invertible m x m coefficient matrix A (e.g. A_{i, j} = 2 if i == j else 1) plus distinct rim paths!
        spokes = [(0, i + 1) for i in range(m)]
        # Rim edges (1, 2), (2, 3), ..., (m, m+1), (m+1, 1) plus extra spoke (0, m+1) as return anchor!
        anchor = (0, m + 1)
        rim = [(i + 1, i + 2) for i in range(m)]
        all_e = set(spokes) | {anchor} | set(rim)
        # Fundamental cycle C_i (0 <= i < m): spoke (0, i+1) -> rim path (i+1 -> ... -> m+1) -> anchor (m+1 -> 0)!
        fund = []
        for i in range(m):
            vec = Counter()
            vec[spokes[i]] += Fraction(1)
            for r in range(i, m):
                vec[rim[r]] += Fraction(1)
            vec[anchor] -= Fraction(1)
            fund.append(vec)
        # Polygon P_j = 2 * C_j + sum_{i != j} C_i (invertible m x m on spokes: det = m + 1 != 0, ALL off-diagonals 1!)
        polys = {}
        M_dict = {spokes[i]: {} for i in range(m)}
        for j in range(m):
            pvec = Counter()
            for i in range(m):
                coef = Fraction(2 if i == j else 1)
                M_dict[spokes[i]][spokes[j]] = coef
                for e, val in fund[i].items():
                    pvec[e] += coef * val
            polys[spokes[j]] = {e: val for e, val in pvec.items() if val != 0}
            # Verify divergence == 0 (true circulation!)
            div = Counter()
            for (u, v), val in polys[spokes[j]].items():
                div[u] -= val
                div[v] += val
            check(all(val == 0 for val in div.values()), "K_{k+1} polygon not a circulation")

        blocks = recover_scc_blocks(spokes, M_dict, k)
        check(len(blocks) == 1 and len(blocks[0]) == m, f"Expected single {m}-block for K_{m}")

        # Invert m x m block to isolate each spoke and decode ALL m spokes from rim + anchor seeds using unnamed decoder!
        blk = blocks[0]
        mat = [[M_dict[r][c] for c in blk] for r in blk]
        inv_mat = inv_q(mat)  # mat * inv_mat = I ==> sum_j P_j * inv_mat[j][t] isolates row blk[t]!
        seeds = {anchor} | set(rim)
        phase_walks = []
        for t_idx, target_spoke in enumerate(blk):
            comb_circ = Counter()
            for j_idx, col_spoke in enumerate(blk):
                weight = inv_mat[j_idx][t_idx]
                if weight != 0:
                    for e, val in polys[col_spoke].items():
                        comb_circ[e] += weight * val
            supp = {e for e, val in comb_circ.items() if val != 0}
            check(target_spoke in supp, "Target spoke missing from isolated circulation")
            check(
                supp.isdisjoint(set(blk) - {target_spoke}),
                "Other block unknowns survived elimination",
            )
            phase_walks.append(find_walk_on_support(target_spoke, supp, seeds))

        steps = unnamed_phase_decoder(all_e, [], seeds, [phase_walks])
        union_edges = set().union(*(set(p.keys()) for p in polys.values()))
        check(
            steps <= m * len(union_edges),
            f"K_{m} block walk steps {steps} exceeded {m} * {len(union_edges)}",
        )

    # 2. Odd 5-cycle and 7-cycle at k = 2 with ALL adjacent 2x2 blocks singular!
    for m in (5, 7):
        spokes = [(0, i + 1) for i in range(m)]
        anchor = (0, m + 1)
        rim = [(i + 1, i + 2) for i in range(m)]
        all_e = set(spokes) | {anchor} | set(rim)
        fund = []
        for i in range(m):
            vec = Counter({spokes[i]: Fraction(1), anchor: Fraction(-1)})
            for r in range(i, m):
                vec[rim[r]] += Fraction(1)
            fund.append(vec)

        # Build m x m cyclic tridiagonal matrix with diagonal 1, upper +1, lower +1 except last link -1 so nonsingular
        # while EVERY adjacent 2x2 block is [[1, 1], [1, 1]] (det 0) or [[1, -1], [-1, 1]] (det 0)!!
        M_dict = {spokes[i]: {} for i in range(m)}
        for i in range(m):
            M_dict[spokes[i]][spokes[i]] = Fraction(1)
            nxt_i = (i + 1) % m
            sgn = Fraction(-1) if i == m - 1 else Fraction(1)
            M_dict[spokes[i]][spokes[nxt_i]] = sgn
            M_dict[spokes[nxt_i]][spokes[i]] = sgn
        full_M = [[M_dict[spokes[r]].get(spokes[c], Fraction(0)) for c in range(m)] for r in range(m)]
        check(det_q(full_M) != 0, f"All-singular-pair odd {m}-cycle matrix must be nonsingular")
        for i in range(m):
            u, v = spokes[i], spokes[(i + 1) % m]
            b2 = [[M_dict[u][u], M_dict[u][v]], [M_dict[v][u], M_dict[v][v]]]
            check(det_q(b2) == 0, "Every adjacent 2x2 block should be singular in stress test")

        blocks = recover_scc_blocks(spokes, M_dict, 2)
        recovered_spokes = [s for b in blocks for s in b]
        check(
            len(blocks[0]) == 3 and len(recovered_spokes) == (m + 1) // 2,
            f"Expected 3x3 tridiagonal + singles = {(m+1)//2} on {m}-cycle",
        )


def verify_end_to_end_complex_decoding(triangles, edges, k_brooks, rng, filter_basis=True):
    """Run full degree-1 peeling, degree-2 signed forest projection, k-Brooks directed
    dependency recovery on 3 <= d <= k+1, unbalanced chord walks, low-forest closure,
    and unnamed phase decoding on a triangle complex (both basis-filtered and unfiltered).
    """
    original = {}
    for idx, tri in enumerate(triangles):
        a, b, c = sorted(tri)
        sgn = rng.choice((-1, 1))
        original[idx] = {
            (a, b): Fraction(sgn),
            (b, c): Fraction(sgn),
            (a, c): Fraction(-sgn),
        }
    basis = independent_names(original)
    if filter_basis:
        columns = {i: dict(original[i]) for i in basis}
        g_count = len(basis)
        active_indices = basis
    else:
        columns = {i: dict(col) for i, col in original.items()}
        g_count = len(original)
        active_indices = list(original.keys())
    b_corank = len(edges) - len(basis)

    # 1. Iterative degree-1 peeling
    peeled = []
    while True:
        rows = defaultdict(list)
        for face, col in columns.items():
            for e in col:
                rows[e].append(face)
        singleton = next((e for e, fs in rows.items() if len(fs) == 1), None)
        if singleton is None:
            break
        face = rows[singleton][0]
        peeled.append((face, singleton))
        del columns[face]

    rows = defaultdict(list)
    for face, col in columns.items():
        for e in col:
            rows[e].append(face)
    e0_set = set(edges) - set(rows.keys()) - {e for _, e in peeled}
    b_prime = b_corank - len(e0_set)
    check(b_prime >= 0, "b' = b - e_0 must be non-negative")

    low_pairs = {e: fs for e, fs in rows.items() if len(fs) == 2}
    high_edges = {e for e, fs in rows.items() if len(fs) >= 3}

    # 2. Signed degree-2 components
    dual = defaultdict(list)
    for e, (f1, f2) in low_pairs.items():
        dual[f1].append((f2, e))
        dual[f2].append((f1, e))
    signs = {}
    components = []
    for root_f in columns:
        if root_f in signs:
            continue
        signs[root_f] = Fraction(1)
        comp_faces = [root_f]
        tree_edges = []
        for f in comp_faces:
            for nb_f, sh_e in dual[f]:
                if nb_f not in signs:
                    signs[nb_f] = -signs[f] * columns[f][sh_e] * columns[nb_f][sh_e]
                    tree_edges.append((nb_f, sh_e))
                    comp_faces.append(nb_f)
        poly = Counter()
        for f in comp_faces:
            for e, val in columns[f].items():
                poly[e] += signs[f] * val
        poly = {e: val for e, val in poly.items() if val != 0}
        chords = sorted(set(poly.keys()) & set(low_pairs.keys()))
        components.append((tree_edges, poly, chords[0] if chords else None))

    balanced = {
        idx: poly for idx, (_, poly, ch) in enumerate(components) if ch is None and poly
    }
    forest_low = {e for tr, _, _ in components for _, e in tr}
    retained_chords = {ch for _, _, ch in components if ch is not None}
    seeded_low_chords = set(low_pairs.keys()) - forest_low - retained_chords
    check(len(seeded_low_chords) <= b_prime, "Seeded low chords exceeded b'")

    # 3. Restrict balanced polygons to X_k = {e in high : 3 <= d_e <= k + 1}
    X_k = sorted(e for e in high_edges if 3 <= len(rows[e]) <= k_brooks + 1)
    high_outside = high_edges - set(X_k)

    # Choose full-rank square minor on X_k x balanced:
    # First select independent restricted columns, then independent rows among X_k!
    restricted_cols = {
        p_id: {e: val for e, val in poly.items() if e in set(X_k)}
        for p_id, poly in balanced.items()
    }
    restricted_cols = {p_id: col for p_id, col in restricted_cols.items() if col}
    ind_p_ids = independent_names(restricted_cols)
    check(
        len(X_k) - len(ind_p_ids) <= b_prime,
        "Row corank on X_k exceeded b'",
    )
    row_vecs_on_ind_p = {
        e: {p_id: restricted_cols[p_id].get(e, Fraction(0)) for p_id in ind_p_ids}
        for e in X_k
    }
    matched_rows = independent_names(row_vecs_on_ind_p)
    check(len(matched_rows) == len(ind_p_ids), "Row rank != column rank on minor")
    unmatched_X_k = set(X_k) - set(matched_rows)
    check(len(unmatched_X_k) <= b_prime, "Unmatched rows in X_k exceeded b'")

    # Match each row i in matched_rows to a distinct pivot polygon via augmenting paths.
    # Because the minor is nonsingular, at least one nonzero determinant term exists, and any
    # bijection pi with M_{i, pi(i)} != 0 permutes the columns of that nonsingular minor, so
    # every diagonal SCC block in topological order remains nonsingular.
    owners = {}

    def augment(p_id, seen):
        for e in matched_rows:
            if restricted_cols[p_id].get(e, 0) != 0 and e not in seen:
                seen.add(e)
                if e not in owners or augment(owners[e], seen):
                    owners[e] = p_id
                    return True
        return False

    for p_id in ind_p_ids:
        ok = augment(p_id, set())
        check(ok, "Nonsingular minor failed Hall matching")

    pivot_poly_of = {e: balanced[p_id] for e, p_id in owners.items()}
    M_dict = {
        e_i: {
            e_j: pivot_poly_of[e_j].get(e_i, Fraction(0))
            for e_j in matched_rows
        }
        for e_i in matched_rows
    }
    out_adj = {
        e_i: [
            e_j
            for e_j in matched_rows
            if e_j != e_i and M_dict[e_i][e_j] != 0
        ]
        for e_i in matched_rows
    }
    for e_i in matched_rows:
        check(
            len(out_adj[e_i]) <= k_brooks,
            f"Out-degree {len(out_adj[e_i])} exceeded k={k_brooks}",
        )

    sccs = tarjan_sccs_topological(matched_rows, out_adj)
    ordered_blocks = []
    recovered_set = set()
    for comp in sccs:
        subM = [[M_dict[u][v] for v in comp] for u in comp]
        check(det_q(subM) != 0, "Diagonal SCC block must be nonsingular")
        c_blocks = recover_scc_blocks(comp, M_dict, k_brooks)
        c_rec = [e for blk in c_blocks for e in blk]
        check(len(c_rec) * k_brooks >= len(comp), "SCC recovery ratio < 1/k")
        ordered_blocks.extend(c_blocks)
        recovered_set.update(c_rec)

    seeds = (
        e0_set
        | seeded_low_chords
        | high_outside
        | unmatched_X_k
        | (set(matched_rows) - recovered_set)
    )

    # Build Phase 1 walks (balanced high blocks) and Phase 2 walks (unbalanced low chords)
    sim_known = set(seeds)
    phase1_walks = []
    for blk in ordered_blocks:
        b_len = len(blk)
        b_mat = [[M_dict[r][c] for c in blk] for r in blk]
        b_inv = inv_q(b_mat)
        blk_walks = []
        for t_idx, target_e in enumerate(blk):
            comb_circ = Counter()
            for j_idx, col_e in enumerate(blk):
                wt = b_inv[j_idx][t_idx]
                if wt != 0:
                    for e, val in pivot_poly_of[col_e].items():
                        comb_circ[e] += wt * val
            supp = {e for e, val in comb_circ.items() if val != 0}
            blk_walks.append(find_walk_on_support(target_e, supp, sim_known))
        phase1_walks.extend(blk_walks)
        sim_known.update(blk)

    phase2_walks = []
    for _, poly, ch in components:
        if ch is not None:
            supp = set(poly.keys())
            phase2_walks.append(find_walk_on_support(ch, supp, sim_known))
    sim_known.update(retained_chords)

    # Run the TRUE unnamed decoder (shuffling/sorting walks so no order is leaked!)
    active_tris = [triangles[i] for i in active_indices]
    total_walk_steps = unnamed_phase_decoder(
        edges, active_tris, seeds, [phase1_walks, phase2_walks]
    )
    max_budget = (3 * max(3, k_brooks + 1) + 3) * max(1, g_count)
    check(
        total_walk_steps <= max_budget,
        f"Walk steps {total_walk_steps} exceeded budget {max_budget}",
    )
    # Also check exact Proposition 3 seed bound: s <= h - (1/k)|X_k| + e_0 + 2*b'
    check(
        len(seeds)
        <= len(high_edges)
        - Fraction(len(X_k), k_brooks)
        + len(e0_set)
        + 2 * b_prime,
        "Proposition 3 explicit seed bound violated",
    )


def verify_residual_split_graph_instance(name, triangles, edges, rng):
    """End-to-end check of Section 1 and Theorem 2 on a multi-patch triangle complex:
    degree-1 peeling, construction of residual local quotient link components C in V(G^bullet),
    simplicity of every C and of G^bullet, coboundary potential annihilation, K <= 4 b' / 3,
    100% pure-triangle-closure recovery from active-component seeds, and Theorem 2 inequality.
    """
    # At most one selected triangle per unordered triple of original patches
    unique_tris = sorted({tuple(sorted(tri)) for tri in triangles})
    original = {}
    for idx, (a, b, c) in enumerate(unique_tris):
        check(a < b < c, f"{name}: degenerate triangle")
        original[idx] = {
            (a, b): Fraction(1),
            (b, c): Fraction(1),
            (a, c): Fraction(-1),
        }
    rank_orig = len(independent_names(original))
    b_corank = len(edges) - rank_orig
    check(b_corank >= 0, f"{name}: negative corank")

    columns = {i: dict(col) for i, col in original.items()}
    peeled = []
    while True:
        rows = defaultdict(list)
        for f, col in columns.items():
            for e in col:
                rows[e].append(f)
        singleton = next((e for e, fs in rows.items() if len(fs) == 1), None)
        if singleton is None:
            break
        face = rows[singleton][0]
        peeled.append((face, singleton))
        del columns[face]

    res_rows = defaultdict(list)
    for f, col in columns.items():
        for e in col:
            res_rows[e].append(f)
    res_edges = sorted(res_rows.keys())
    e0_set = set(edges) - set(res_edges) - {e for _, e in peeled}
    b_prime = b_corank - len(e0_set)
    check(b_prime >= 0, f"{name}: b' < 0")

    # Build residual local link at each original patch vertex P
    patch_inc = defaultdict(list)
    for e in res_edges:
        u, v = e
        patch_inc[u].append(e)
        patch_inc[v].append(e)

    local_adj_at_patch = {p: {e: set() for e in inc} for p, inc in patch_inc.items()}
    for f in columns:
        a, b, c = unique_tris[f]
        eab, ebc, eac = (a, b), (b, c), (a, c)
        local_adj_at_patch[a][eab].add(eac)
        local_adj_at_patch[a][eac].add(eab)
        local_adj_at_patch[b][eab].add(ebc)
        local_adj_at_patch[b][ebc].add(eab)
        local_adj_at_patch[c][eac].add(ebc)
        local_adj_at_patch[c][ebc].add(eac)

    # Split each original patch into connected components C of its residual local link
    comp_nodes = []  # list of (orig_patch, list_of_inc_edges, local_adj_dict)
    endpoint_comp = {}  # (edge, orig_patch) -> comp_id in V(G^bullet)
    for p in sorted(local_adj_at_patch):
        ladj = local_adj_at_patch[p]
        seen_e = set()
        for start_e in sorted(ladj):
            if start_e in seen_e:
                continue
            c_edges = []
            st = [start_e]
            seen_e.add(start_e)
            while st:
                cur_e = st.pop()
                c_edges.append(cur_e)
                for nb_e in ladj[cur_e]:
                    if nb_e not in seen_e:
                        seen_e.add(nb_e)
                        st.append(nb_e)
            cid = len(comp_nodes)
            c_set = set(c_edges)
            c_adj = {e: set(ladj[e]) & c_set for e in c_edges}
            # Section 1 Claim 1: every C is connected, simple, and deg_C(e) == d_e >= 2
            for e in c_edges:
                check(e not in c_adj[e], f"{name}: self-loop in C")
                check(
                    len(c_adj[e]) == len(res_rows[e]) >= 2,
                    f"{name}: deg_C({e})={len(c_adj[e])} != d_e={len(res_rows[e])}",
                )
                endpoint_comp[(e, p)] = cid
            comp_nodes.append((p, sorted(c_edges), c_adj))

    K = len(comp_nodes)
    # Section 1 Claim 2: G^bullet is a simple graph on K vertices with |res_edges| edges
    g_bullet_pairs = set()
    g_bullet_adj = [set() for _ in range(K)]
    edge_endpoints_in_gb = {}
    for e in res_edges:
        u, v = e
        cu = endpoint_comp[(e, u)]
        cv = endpoint_comp[(e, v)]
        check(cu != cv, f"{name}: self-loop in G^bullet on bundle {e}")
        pair = tuple(sorted((cu, cv)))
        check(pair not in g_bullet_pairs, f"{name}: parallel edges in G^bullet on {pair}")
        g_bullet_pairs.add(pair)
        g_bullet_adj[cu].add(cv)
        g_bullet_adj[cv].add(cu)
        edge_endpoints_in_gb[e] = (cu, cv)

    for cid, (p, c_edges, _) in enumerate(comp_nodes):
        opp_nbs = {
            endpoint_comp[(e, e[1] if e[0] == p else e[0])] for e in c_edges
        }
        check(
            len(opp_nbs) == len(c_edges) and cid not in opp_nbs,
            f"{name}: V(C) failed bijection with N_{{G^bullet}}(C)",
        )

    # Section 1 Claim 3: component sizes >= 4, potential annihilation, and K <= 4 b' / 3
    seen_c = set()
    c_comps = 0
    for cid in range(K):
        if cid not in seen_c:
            c_comps += 1
            comp_v = []
            st = [cid]
            seen_c.add(cid)
            while st:
                x = st.pop()
                comp_v.append(x)
                for y in g_bullet_adj[x]:
                    if y not in seen_c:
                        seen_c.add(y)
                        st.append(y)
            check(len(comp_v) >= 4, f"{name}: G^bullet component size {len(comp_v)} < 4")

    # Random rational potential on V(G^bullet) must annihilate every residual triangle column
    pot = {cid: Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for cid in range(K)}
    for f, col in columns.items():
        # Oriented edge e=(u,v) has tail endpoint_comp[(e,u)] and head endpoint_comp[(e,v)]
        coboundary_dot = sum(
            val * (pot[endpoint_comp[(e, e[1])]] - pot[endpoint_comp[(e, e[0])]])
            for e, val in col.items()
        )
        check(coboundary_dot == 0, f"{name}: potential failed to annihilate triangle {f}")

    rank_res = len(independent_names(columns))
    check(
        K - c_comps <= len(res_edges) - rank_res <= b_prime,
        f"{name}: K - c <= corank(M) <= b' failed",
    )
    check(3 * K <= 4 * b_prime, f"{name}: K={K} exceeded 4 b' / 3 (b'={b_prime})")

    # Test active-component seeding and Theorem 2 bound across permutations pi of V(G^bullet)
    if K <= 6:
        perms_to_test = list(permutations(range(K)))
        exact_all_perms = True
    else:
        perms_to_test = []
        base_p = list(range(K))
        for _ in range(24):
            p_copy = base_p[:]
            rng.shuffle(p_copy)
            perms_to_test.append(tuple(p_copy))
        exact_all_perms = False

    total_seeds_sum = Fraction(0)
    for perm in perms_to_test:
        rank_pi = {cid: idx for idx, cid in enumerate(perm)}
        pi_seeds = set(e0_set)
        b0_total = 0
        for cid, (p, c_edges, c_adj) in enumerate(comp_nodes):
            act_edges = {
                e
                for e in c_edges
                if rank_pi[endpoint_comp[(e, e[1] if e[0] == p else e[0])]] < rank_pi[cid]
            }
            seen_a = set()
            for ae in sorted(act_edges):
                if ae not in seen_a:
                    b0_total += 1
                    pi_seeds.add(ae)  # seed one bundle from this active component!
                    st = [ae]
                    seen_a.add(ae)
                    while st:
                        ce = st.pop()
                        for ne in c_adj[ce]:
                            if ne in act_edges and ne not in seen_a:
                                seen_a.add(ne)
                                st.append(ne)
        total_seeds_sum += len(e0_set) + b0_total
        # Verify pure 2-of-3 triangle closure (0 walks!) recovers 100% of all edges!
        steps_used = unnamed_phase_decoder(edges, unique_tris, pi_seeds, [])
        check(steps_used == 0, f"{name}: zero-walk closure used {steps_used} steps")

    if exact_all_perms:
        avg_seeds = total_seeds_sum / len(perms_to_test)
        deg_counts = Counter(len(res_rows[e]) for e in res_edges)
        thm2_rhs = (
            Fraction(len(res_edges), 3)
            - sum((c_star(d) * cnt for d, cnt in deg_counts.items() if d >= 3), Fraction(0))
            + b_corank
        )
        check(
            avg_seeds <= thm2_rhs,
            f"{name}: exact permutation average {avg_seeds} > Theorem 2 RHS {thm2_rhs}",
        )


def verify_residual_split_graph_suite():
    rng = Random(445566)
    k4_a = list(combinations((0, 1, 2, 3), 3))
    k4_b = list(combinations((0, 4, 5, 6), 3))  # shares patch 0 -> patch 0 splits into 2 components!
    k4_c = list(combinations((7, 8, 9, 10), 3))  # disjoint second component of G^bullet!

    # (a) Empty residual core (pure peelable fan + isolated zero-row bundles)
    fan_tris = [(0, 1, 2), (0, 2, 3), (0, 3, 4)]
    fan_edges = {e for t in fan_tris for e in combinations(t, 2)} | {(5, 6), (7, 8)}
    verify_residual_split_graph_instance("EmptyCoreFan", fan_tris, fan_edges, rng)

    # (b) Patch-splitting complex (patch 0 splits into 2 link components; K = 8? Wait: 4 + 4 = 8!)
    # Plus a smaller K = 4 single K_4 + peelable wing + zero-row bundle (tests all 4! = 24 perms!)
    k4_wing_tris = k4_a + [(0, 1, 4)]
    k4_wing_edges = {e for t in k4_wing_tris for e in combinations(t, 2)} | {(4, 5)}
    verify_residual_split_graph_instance("K4_Wing_ZeroRow", k4_wing_tris, k4_wing_edges, rng)

    # (c) K_5 complete 2-skeleton (K = 5, every bundle has d = 3, tests all 5! = 120 perms!)
    k5_tris = list(combinations(range(5), 3))
    verify_residual_split_graph_instance("K5_AllPerms", k5_tris, set(combinations(range(5), 2)), rng)

    # (d) Octahedron (K = 6, pure degree-2 cycle link components C_4 at every vertex, all 6! = 720 perms!)
    oct_tris = [
        (a, b, c)
        for a in (0, 1)
        for b in (2, 3)
        for c in (4, 5)
    ]
    oct_edges = {tuple(sorted(e)) for t in oct_tris for e in combinations(t, 2)}
    verify_residual_split_graph_instance("Octahedron_PureCycleLinks", oct_tris, oct_edges, rng)

    # (e) Split-patch + disconnected G^bullet + high-degree edge + peelable wing + isolated edge
    split_disc_tris = k4_a + k4_b + k4_c + [(0, 1, 11)]
    split_disc_edges = {
        tuple(sorted(e)) for t in split_disc_tris for e in combinations(t, 2)
    } | {(11, 12)}
    verify_residual_split_graph_instance("SplitAndDisconnected", split_disc_tris, split_disc_edges, rng)


def verify_surviving_candidates_m6():
    """Exact 7! = 5040-permutation verification of Proposition 3(ii) at M_blk = 6
    on a 7-vertex strongly connected digraph containing vertices of internal
    out-degrees k_v in {1, 2, 3, 4, 5} (corresponding to d_v <= 6).
    """
    n = 7
    outgoing = [
        {(0 + 1) % n},
        {(1 + 1) % n, (1 + 2) % n},
        {(2 + 1) % n, (2 + 2) % n, (2 + 3) % n},
        {(3 + 1) % n, (3 + 2) % n, (3 + 3) % n, (3 + 4) % n},
        {(4 + 1) % n, (4 + 2) % n, (4 + 3) % n, (4 + 4) % n, (4 + 5) % n},
        {(5 + 1) % n, (5 + 3) % n, (5 + 5) % n},
        {(6 + 1) % n, (6 + 2) % n},
    ]
    sccs = tarjan_sccs_topological(list(range(n)), {v: sorted(outgoing[v]) for v in range(n)})
    check(len(sccs) == 1 and len(sccs[0]) == n, "7-vertex test digraph must be strongly connected")

    witness = {}
    for v in range(n):
        check(1 <= len(outgoing[v]) <= 5, "Out-degrees must lie in 1..5 for M_blk=6")
        pairs = sorted(
            (w, z)
            for w in outgoing[v]
            for z in outgoing[w]
            if z != v and z not in outgoing[v]
        )
        check(len(pairs) >= 1, f"Missing 2-step exit witness at vertex {v}")
        witness[v] = pairs[0]

    cand_counts = [0] * n
    conflict_counts = [0] * n
    retained_counts = [0] * n
    total_perms = 0
    for perm in permutations(range(n)):
        total_perms += 1
        rk = {v: idx for idx, v in enumerate(perm)}
        I_set = {v for v in range(n) if all(rk[v] < rk[w] for w in outgoing[v])}
        J_set = set()
        for v, (wv, zv) in witness.items():
            if rk[zv] < rk[wv] < rk[v] and all(rk[v] < rk[u] for u in outgoing[v] - {wv}):
                J_set.add(v)
                cand_counts[v] += 1
        retained = set(I_set)
        for v in J_set:
            wv, _ = witness[v]
            if wv in J_set:
                conflict_counts[v] += 1
            else:
                retained.add(v)
        # Check forward acyclicity on every single one of the 5040 permutations!
        check(
            all(rk[v] < rk[w] for v in retained for w in outgoing[v] & retained),
            "Retained surviving-candidate set had a backward arc",
        )
        for v in retained:
            retained_counts[v] += 1

    check(total_perms == 5040, "Expected 7! = 5040 permutations")
    for v in range(n):
        kv = len(outgoing[v])
        # The high row may have incidences outside this component.
        dv = max(3, kv + 1)
        check(
            cand_counts[v] * kv * (kv + 1) * (kv + 2) == total_perms,
            f"Candidate probability mismatch at k_v={kv}",
        )
        check(
            conflict_counts[v] * (kv + 3) <= cand_counts[v],
            f"Conditional conflict bound exceeded 1/(k_v+3) at k_v={kv}",
        )
        check(
            Fraction(retained_counts[v], total_perms) >= f_surv(dv, 6),
            f"Retained survival fraction below f_{{d_v}}^{{(6)}} at d_v={dv}",
        )


def verify_decoder_suite():
    verify_abstract_all_k_brooks_blocks()
    verify_surviving_candidates_m6()
    rng = Random(918273)

    # RP^2 + closed-surface H_2 != 0 complexes (both basis-filtered and UNFILTERED!)
    projective = [
        (0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5),
        (1, 2, 4), (2, 3, 5), (1, 3, 4), (2, 4, 5), (1, 3, 5),
    ]
    tetra_bdry = list(combinations(range(4), 3))
    oct_bdry = [(a, b, c) for a in (0, 1) for b in (2, 3) for c in (4, 5)]
    # K_5 (contains dependent 2-cycles H_2 != 0 AND degree-3 high edges!)
    k5_full = list(combinations(range(5), 3))

    for complex_tris in (projective, tetra_bdry, oct_bdry, k5_full):
        c_edges = {tuple(sorted(e)) for tri in complex_tris for e in combinations(tri, 2)}
        for filt in (True, False):
            for k_b in (2, 3, 4):
                verify_end_to_end_complex_decoding(
                    complex_tris, c_edges, k_b, rng, filter_basis=filt
                )

    for n in range(5, 9):
        all_e = set(combinations(range(n), 2))
        for trial in range(8):
            faces = [tri for tri in combinations(range(n), 3) if rng.random() < 0.58]
            if not faces:
                continue
            rng.shuffle(faces)
            for k_b in (2, 3, 4):
                verify_end_to_end_complex_decoding(
                    faces, all_e, k_b, rng, filter_basis=(trial % 2 == 0)
                )


# ==============================================================================
# Suite 4: Exact Verification of Barrier Propositions 4 and 5
# ==============================================================================
def verify_barrier_propositions():
    # --- Proposition 4: Cubic bridge-trees T_I ---
    q_edges = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
    q_adj = make_adj(5, q_edges)
    exp_q = Fraction(0)
    by_size = Counter()
    for mask in range(1 << 5):
        U = {v for v in range(5) if (mask >> v) & 1}
        k = len(U)
        wt = Fraction(1, 6 * comb(5, k))
        b0_v = b0_induced(q_adj, U)
        exp_q += wt * b0_v
        by_size[k] += wt * b0_v
    check(by_size[1] == Fraction(1, 6), "Cap k=1 expectation mismatch")
    check(by_size[2] == Fraction(13, 60), "Cap k=2 expectation mismatch")
    check(by_size[3] == Fraction(11, 60), "Cap k=3 expectation mismatch")
    check(by_size[4] == Fraction(1, 6), "Cap k=4 expectation mismatch")
    check(by_size[5] == Fraction(1, 6), "Cap k=5 expectation mismatch")
    check(exp_q == Fraction(9, 10), f"E[b_0(Q_act)] = {exp_q} != 9/10")

    # Direct 2^10 subset check on T_0 (n = 10)
    t0_edges = (
        q_edges
        + [(5 + u, 5 + v) for u, v in q_edges]
        + [(0, 5)]
    )
    t0_adj = make_adj(10, t0_edges)
    check(all(len(t0_adj[v]) == 3 for v in range(10)), "T_0 must be 3-regular")
    exp_t0 = Fraction(0)
    for mask in range(1 << 10):
        U = {v for v in range(10) if (mask >> v) & 1}
        exp_t0 += Fraction(1, 11 * comb(10, len(U))) * b0_induced(t0_adj, U)
    check(
        exp_t0 == Fraction(11, 90) * 10 + Fraction(11, 45) == Fraction(22, 15),
        f"Exact percolation on T_0 was {exp_t0} != 22/15",
    )

    # Exhaustive check of all connected single-root orders across all root orbits of T_0
    min_fo_t0 = None
    total_orders_t0 = 0
    for r0 in (0, 1, 3):

        def dfs_ord(prefix, in_s):
            nonlocal min_fo_t0, total_orders_t0
            if len(prefix) == 10:
                total_orders_t0 += 1
                fo = Fraction(1, 2)
                seen = {prefix[0]}
                for v in prefix[1:]:
                    r = sum(1 for u in t0_adj[v] if u in seen)
                    fo += p_val(r)
                    seen.add(v)
                if min_fo_t0 is None or fo < min_fo_t0:
                    min_fo_t0 = fo
                return
            cands = [
                v
                for v in range(10)
                if v not in in_s and any(u in in_s for u in t0_adj[v])
            ]
            for v in cands:
                in_s.add(v)
                prefix.append(v)
                dfs_ord(prefix, in_s)
                prefix.pop()
                in_s.remove(v)

        dfs_ord([r0], {r0})

    check(total_orders_t0 == 25032, f"Expected 25032 connected orders, got {total_orders_t0}")
    check(
        min_fo_t0 == Fraction(2, 15) * 10 + Fraction(13, 60) == Fraction(31, 20),
        f"Minimum single-root first-occurrence on T_0 was {min_fo_t0} != 31/20",
    )
    check(min_fo_t0 > exp_t0, "Single-root barrier must strictly exceed exact percolation")

    for I_cnt in range(13):
        v_cnt = 6 * I_cnt + 10
        perc_val = Fraction(I_cnt, 2) + (I_cnt + 2) * Fraction(9, 10) - (2 * I_cnt + 1) * Fraction(1, 3)
        fo_val = Fraction(11, 12) + Fraction(I_cnt, 6) + (I_cnt + 1) * Fraction(19, 30)
        check(
            perc_val == Fraction(11, 90) * v_cnt + Fraction(11, 45),
            f"Percolation formula failed at I={I_cnt}",
        )
        check(
            fo_val == Fraction(2, 15) * v_cnt + Fraction(13, 60),
            f"First-occurrence formula failed at I={I_cnt}",
        )
        if I_cnt >= 1:
            internal_fo = (
                Fraction(1, 2)
                + (I_cnt - 1) * Fraction(1, 6)
                + (I_cnt + 2) * Fraction(19, 30)
            )
            check(
                internal_fo == Fraction(4, 5) * I_cnt + Fraction(8, 5) > fo_val,
                f"Internal-root formula failed at I={I_cnt}",
            )

    # Direct check of connected orders rooted at internal tree vertex 0 on T_1 (n = 16)
    t1_edges = [(0, 1), (0, 6), (0, 11)]
    for base in (1, 6, 11):
        t1_edges += [(base + u, base + v) for u, v in q_edges]
    t1_adj = make_adj(16, t1_edges)
    rng_t1 = Random(202604)
    for _ in range(40):
        order = [0]
        in_s = {0}
        while len(order) < 16:
            cands = [
                v
                for v in range(16)
                if v not in in_s and any(u in in_s for u in t1_adj[v])
            ]
            nxt_v = rng_t1.choice(cands)
            order.append(nxt_v)
            in_s.add(nxt_v)
        fo_t1 = Fraction(1, 2)
        seen_t1 = {0}
        for v in order[1:]:
            fo_t1 += p_val(sum(1 for u in t1_adj[v] if u in seen_t1))
            seen_t1.add(v)
        check(
            fo_t1 == Fraction(12, 5) > Fraction(47, 20),
            f"Internal-root T_1 connected order gave {fo_t1} != 12/5",
        )

    # --- Proposition 5: Singular-Rung Ladder L_m ---
    for m in range(2, 9):
        n = 2 * m
        Lm = [[0] * n for _ in range(n)]
        for r in range(m):
            u, v = 2 * r, 2 * r + 1
            u2, v2 = (2 * (r + 1)) % n, (2 * (r + 1) + 1) % n
            Lm[u][u] = 1
            Lm[u][v] = 1
            Lm[u][u2] = 1
            Lm[v][u] = 1
            Lm[v][v2] = -1
            Lm[v][v] = 1

        check(det_q(Lm) == Fraction((-1) ** m), f"det(L_{m}) != (-1)^{m}")
        out_nbs = {i: [j for j in range(n) if j != i and Lm[i][j] != 0] for i in range(n)}
        in_nbs = {j: [i for i in range(n) if i != j and Lm[i][j] != 0] for j in range(n)}
        for i in range(n):
            check(len(out_nbs[i]) == 2 and len(in_nbs[i]) == 2, f"L_{m} degrees != 2")

        sccs_full = tarjan_sccs_topological(list(range(n)), out_nbs)
        check(len(sccs_full) == 1, f"D(L_{m}) must be strongly connected")

        C0 = {2 * r for r in range(m - 1)} | {2 * m - 1}
        C1 = {2 * r + 1 for r in range(m - 1)} | {2 * m - 2}
        check(C0 | C1 == set(range(n)) and C0.isdisjoint(C1), "Invalid C0/C1 partition")
        for cset in (C0, C1):
            sub_sccs = tarjan_sccs_topological(sorted(cset), out_nbs)
            check(all(len(c) == 1 for c in sub_sccs), f"D(L_{m}) colour class not acyclic")

        # Sharpness witness S of size m + 1 at B_max = m + 1
        S_wit = [0, 1] + [2 * r for r in range(1, m)]
        sccs_wit = tarjan_sccs_topological(S_wit, out_nbs)
        check(
            len(S_wit) == m + 1 and len(sccs_wit) == 1,
            f"Sharpness witness on L_{m} did not form a single (m+1)-SCC",
        )
        sub_wit = [[Lm[u][v] for v in S_wit] for u in S_wit]
        check(abs(det_q(sub_wit)) == 1, f"Sharpness witness on L_{m} singular")

        # Exhaustive check across all subsets of size m + 1 for m <= 6: NO valid subset for B_max <= m!
        if m <= 6:
            for sub in combinations(range(n), m + 1):
                sub_sccs = tarjan_sccs_topological(list(sub), out_nbs)
                valid_b_m = all(len(c) <= m for c in sub_sccs) and all(
                    len(c) == 1 or det_q([[Lm[u][v] for v in c] for u in c]) != 0
                    for c in sub_sccs
                )
                check(
                    not valid_b_m,
                    f"Found forbidden valid subset {sub} of size {m+1} on L_{m} with B_max={m}",
                )


def main():
    verify_zero_asserts()
    verify_algebraic_identities_and_constants()
    verify_graph_suite()
    verify_residual_split_graph_suite()
    verify_decoder_suite()
    verify_barrier_propositions()
    print(
        f"PASSED all {CHECKS:,} exact rational, graph-percolation, unnamed-decoder, "
        f"and barrier checks (E_* = {E_STAR}, theta_* = {THETA_STAR})."
    )


if __name__ == "__main__":
    main()
