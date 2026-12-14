#!/usr/bin/env python3
"""Standalone verification suite for:
A universal Gauss-Lucas characterization of the imaginary unit and the complex plane (v3.0.0).

Uses only the Python 3 standard library (fractions, math, platform, random, sys) with explicit
RuntimeError guards so that offline container replay runs with zero external dependencies.

Literal scope of checks (mapped in Table 2 of the manuscript; local algebraic and numerical
checks supporting, rather than formally certifying, the analytical proofs):
  - Exact symbolic polynomial-ring / rational / quadratic-field checks over Q and Q(sqrt(2)):
      1. Anchored-triple polynomial expansion of D_sym(alpha*u + beta, 0, u, 1) in Q[alpha, beta, u]
         and evaluation of beta*(3*beta - 2) == -1/4 at (alpha, beta) in {(0, 1/2), (2/3, 1/6)}.
      2. Dual-number component expansion
         D_sym(u + v*eps; X_k + Y_k*eps) == p'(u) + eps*(p''(u)*v - sum_k Y_k q_k'(u))
         in the 8-variable ring Q[u, v, X1, X2, X3, Y1, Y2, Y3], plus the repeated-real-part
         witness X = (0, 0, 1), Y = (1, 1, 0), w = eps (distinguishing q_k'(0) from q_k(0)).
      3. Polynomial numerator identities for u_-(s) in Q[s]:
         4*(1 - s + s^2) - (2*s - 1)^2 == 3 and (1 - s/2)^2 - (1 - s + s^2) == -(3/4)*s^2.
      4. Even-sum parity check on the 8 candidate critical points {0, 2}^3 vs. sum == 3 in R^3,
         symbolic 4-component quaternion expansion of D_sym(w; 1 + i, j, k) in Q[l1, l2] with
         residual +1/2 at (0, 1/2) and (2/3, 1/6), and purely exact Q(sqrt(2)) verification
         (including rational square-comparison sign tests, zero float calls) of one interior arc
         witness and one exterior affine-circle witness for (i, j, k).
  - Deterministic floating-point spot and regression tests (seed = 202605):
      5. Finite-difference derivative spot check for u_-(s) on {k/20 : 1 <= k <= 19}, plus
         direct Normal Form I and Normal Form II tests of the proof's selected critical vertex
         w = (u_-(s), u_-(t)) and closed-form barycentric weights on a 21 x 21 grid in [0, 1]^2.
      6. 10,000 sampled triples in D (testing the analytic formula) and 10,000 sampled triples in
         R x R (searching the 4 critical rectangle vertices).
"""
from __future__ import annotations

from fractions import Fraction
import math
import platform
import random
import sys
from typing import Dict, Tuple


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


Poly = Dict[Tuple[Tuple[str, int], ...], Fraction]


def p_const(c: int | Fraction) -> Poly:
    fc = Fraction(c)
    return {(): fc} if fc != 0 else {}


def p_var(name: str) -> Poly:
    return {((name, 1),): Fraction(1)}


def p_add(a: Poly, b: Poly, sign: int = 1) -> Poly:
    out = dict(a)
    for m, coeff in b.items():
        nv = out.get(m, Fraction(0)) + sign * coeff
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            merged: dict[str, int] = dict(m1)
            for v, e in m2:
                merged[v] = merged.get(v, 0) + e
            key = tuple(sorted((v, e) for v, e in merged.items() if e != 0))
            nv = out.get(key, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def p_scale(c: int | Fraction, a: Poly) -> Poly:
    fc = Fraction(c)
    if fc == 0:
        return {}
    return {m: fc * v for m, v in a.items()}


def p_sum(items) -> Poly:
    acc: Poly = {}
    for it in items:
        acc = p_add(acc, it, 1)
    return acc


def solve_3x3(mat, rhs):
    a = [list(map(float, row)) + [float(b)] for row, b in zip(mat, rhs)]
    for c in range(3):
        piv = max(range(c, 3), key=lambda r: abs(a[r][c]))
        if abs(a[piv][c]) < 1e-11:
            return None
        a[c], a[piv] = a[piv], a[c]
        inv = 1.0 / a[c][c]
        for j in range(c, 4):
            a[c][j] *= inv
        for r in range(3):
            if r != c:
                fac = a[r][c]
                for j in range(c, 4):
                    a[r][j] -= fac * a[c][j]
    return [a[0][3], a[1][3], a[2][3]]


def verify_anchored_and_dual_identities() -> None:
    # 1. Symbolic proof of Lemma 3 anchored-triple identity in Q[alpha, beta, u]:
    al, be, u = p_var("alpha"), p_var("beta"), p_var("u")
    w = p_add(p_mul(al, u), be)
    w_u = p_add(w, u, -1)
    w_1 = p_add(w, p_const(1), -1)
    expr = p_sum([p_mul(w, w_u), p_mul(w, w_1), p_mul(w_u, w_1)])

    c_u2 = p_mul(al, p_add(p_scale(3, al), p_const(-2)))
    c_u1 = p_add(
        p_add(p_scale(6, p_mul(al, be)), p_scale(-2, al)),
        p_add(p_scale(-2, be), p_const(1)),
    )
    c_u0 = p_mul(be, p_add(p_scale(3, be), p_const(-2)))
    target = p_sum([p_mul(c_u2, p_mul(u, u)), p_mul(c_u1, u), c_u0])
    require(expr == target, "symbolic anchored-triple identity in Q[alpha, beta, u] failed")

    for alpha_q, beta_q in ((Fraction(0), Fraction(1, 2)), (Fraction(2, 3), Fraction(1, 6))):
        val = beta_q * (3 * beta_q - 2)
        require((1 - 2 * beta_q if alpha_q == 0 else 2 * beta_q - Fraction(1, 3)) == 0 and val == Fraction(-1, 4),
                "anchored boundary case value != -1/4")

    # 2. Symbolic proof in 8-variable ring Q[u, v, X1, X2, X3, Y1, Y2, Y3] of the corrected
    #    dual-number expansion D_sym(u + v*eps; X_k + Y_k*eps) = p'(u) + eps*(p''(u)*v - sum_k Y_k q_k'(u)):
    u_v, v_v = p_var("u"), p_var("v")
    X = [p_var(f"X{k}") for k in range(3)]
    Y = [p_var(f"Y{k}") for k in range(3)]

    # Dual multiplication: (r1, e1) * (r2, e2) = (r1*r2, r1*e2 + e1*r2)
    diffs = [(p_add(u_v, X[k], -1), p_add(v_v, Y[k], -1)) for k in range(3)]
    real_acc, eps_acc = p_const(0), p_const(0)
    for m in range(3):
        for n in range(3):
            if m != n:
                r1, e1 = diffs[m]
                r2, e2 = diffs[n]
                real_acc = p_add(real_acc, p_mul(r1, r2))
                eps_acc = p_add(eps_acc, p_add(p_mul(r1, e2), p_mul(e1, r2)))
    real_dsym = p_scale(Fraction(1, 2), real_acc)
    eps_dsym = p_scale(Fraction(1, 2), eps_acc)

    # p'(u) = sum_k prod_{j != k} (u - X_j)
    # q_k'(u) = sum_{j != k} (u - X_j)   [derivative of (T - X_m)(T - X_n) at T = u]
    # p''(u) = 2*(3*u - X_1 - X_2 - X_3)
    p_prime = p_sum(
        p_mul(p_add(u_v, X[(k + 1) % 3], -1), p_add(u_v, X[(k + 2) % 3], -1))
        for k in range(3)
    )
    p_dprime = p_scale(2, p_add(p_scale(3, u_v), p_sum(X), -1))
    sum_yk_qk_prime = p_sum(
        p_mul(Y[k], p_add(p_add(u_v, X[(k + 1) % 3], -1), p_add(u_v, X[(k + 2) % 3], -1)))
        for k in range(3)
    )
    require(real_dsym == p_prime, "dual-number real part != p'(u)")
    require(eps_dsym == p_add(p_mul(p_dprime, v_v), sum_yk_qk_prime, -1),
            "dual-number epsilon part != p''(u)*v - sum_k Y_k q_k'(u)")

    # Explicit repeated-root regression test: X = (0, 0, 1), Y = (1, 1, 0), w = eps (u = 0, v = 1):
    X_reg = [Fraction(0), Fraction(0), Fraction(1)]
    Y_reg = [Fraction(1), Fraction(1), Fraction(0)]
    u_reg, v_reg = Fraction(0), Fraction(1)
    # Direct D_sym in D:
    d_reg = [(u_reg - X_reg[k], v_reg - Y_reg[k]) for k in range(3)]
    dsym_reg_re = Fraction(1, 2) * sum(d_reg[m][0] * d_reg[n][0] for m in range(3) for n in range(3) if m != n)
    dsym_reg_ep = Fraction(1, 2) * sum(
        d_reg[m][0] * d_reg[n][1] + d_reg[m][1] * d_reg[n][0] for m in range(3) for n in range(3) if m != n
    )
    require(dsym_reg_re == 0 and dsym_reg_ep == 0, "w = eps must be critical for (eps, eps, 1)")
    p_dprime_reg = 2 * (3 * u_reg - sum(X_reg))  # -2
    qk_prime_reg = [(u_reg - X_reg[(k + 1) % 3]) + (u_reg - X_reg[(k + 2) % 3]) for k in range(3)]  # [-1, -1, 0]
    qk_val_reg = [(u_reg - X_reg[(k + 1) % 3]) * (u_reg - X_reg[(k + 2) % 3]) for k in range(3)]    # [0, 0, 0]
    lhs_reg = p_dprime_reg * v_reg
    rhs_correct = sum(Y_reg[k] * qk_prime_reg[k] for k in range(3))
    rhs_wrong_qk = sum(Y_reg[k] * qk_val_reg[k] for k in range(3))
    require(lhs_reg == Fraction(-2) and rhs_correct == Fraction(-2) and rhs_wrong_qk == Fraction(0),
            "repeated-root dual regression test failed")

    print("[PASS] 1. Symbolic anchored-triple identity in Q[alpha,beta,u] and 8-var dual system + (eps,eps,1) regression.")


def verify_uminus_and_2d_sampling() -> None:
    # 1. Exact Q[s] discriminant identities used in Lemma 6:
    s = p_var("s")
    r2_poly = p_add(p_add(p_const(1), s, -1), p_mul(s, s))  # 1 - s + s^2
    two_s_m1 = p_add(p_scale(2, s), p_const(-1))
    id1 = p_add(p_scale(4, r2_poly), p_mul(two_s_m1, two_s_m1), -1)
    require(id1 == p_const(3), "4*R(s)^2 - (2s-1)^2 != 3 in Q[s]")

    one_m_half_s = p_add(p_const(1), p_scale(Fraction(-1, 2), s))
    id2 = p_add(p_mul(one_m_half_s, one_m_half_s), r2_poly, -1)
    require(id2 == p_scale(Fraction(-3, 4), p_mul(s, s)), "(1 - s/2)^2 - R(s)^2 != -(3/4)*s^2 in Q[s]")

    # Finite-difference spot check on {k/20 : 1 <= k <= 19}:
    max_fd_err = 0.0
    for k in range(1, 20):
        sf = k / 20.0
        rf = math.sqrt(1.0 - sf + sf * sf)
        um = (1.0 + sf - rf) / 3.0
        require(abs(3.0 * um * um - 2.0 * (1.0 + sf) * um + sf) < 1e-15 and 0.0 < um < sf, "u_-(s) root check failed")
        h = 1e-6
        up = (1.0 + (sf + h) - math.sqrt(1.0 - (sf + h) + (sf + h) ** 2)) / 3.0
        un = (1.0 + (sf - h) - math.sqrt(1.0 - (sf - h) + (sf - h) ** 2)) / 3.0
        max_fd_err = max(max_fd_err, abs((up - un) / (2.0 * h) - (2.0 * rf + 1.0 - 2.0 * sf) / (6.0 * rf)))
    require(max_fd_err < 1e-10, f"u_-'(s) finite-difference error too large: {max_fd_err}")

    # Direct test of the proof's Normal Form I and Normal Form II selected critical vertex
    # w = (u_-(s), u_-(t)) and closed-form barycentric weights on {k/20 : 0 <= k <= 20}^2:
    def u_minus(sv: float) -> float:
        return (1.0 + sv - math.sqrt(1.0 - sv + sv * sv)) / 3.0

    nf1_checked, nf2_checked = 0, 0
    grid_vals = [k / 20.0 for k in range(21)]
    for sv in grid_vals:
        us = u_minus(sv)
        for tv in grid_vals:
            ut = u_minus(tv)
            if sv * tv < 1.0 - 1e-12:
                denom = 1.0 - sv * tv
                lam2 = (ut - tv * us) / denom
                lam3 = (us - sv * ut) / denom
                lam1 = (1.0 - sv * tv - (1.0 - tv) * us - (1.0 - sv) * ut) / denom
                require(
                    lam1 > -1e-15 and lam2 >= -1e-15 and lam3 >= -1e-15,
                    f"NF-I selected vertex failed nonnegativity at (s,t)=({sv},{tv})",
                )
                require(
                    abs((lam1 + lam2 + lam3) - 1.0) < 1e-14
                    and abs((sv * lam2 + lam3) - us) < 1e-14
                    and abs((lam2 + tv * lam3) - ut) < 1e-14,
                    "NF-I barycentric reconstruction failed",
                )
                nf1_checked += 1
            if sv + 1e-12 < tv:
                denom = tv - sv
                lam2 = (ut - us) / denom
                lam3 = (tv * us - sv * ut) / denom
                lam1 = ((1.0 - sv) * (1.0 - ut) - (1.0 - tv) * (1.0 - us)) / denom
                require(
                    lam1 > -1e-15 and lam2 > -1e-15 and lam3 >= -1e-15,
                    f"NF-II selected vertex failed nonnegativity at (s,t)=({sv},{tv})",
                )
                require(
                    abs((lam1 + lam2 + lam3) - 1.0) < 1e-14
                    and abs((sv * lam2 + lam3) - us) < 1e-14
                    and abs((tv * lam2 + lam3) - ut) < 1e-14,
                    "NF-II barycentric reconstruction failed",
                )
                nf2_checked += 1
    require(nf1_checked == 440 and nf2_checked == 210, "Unexpected NF-I/NF-II grid counts")

    # 2. Sampled floating-point witness regression across 10,000 triples in D and 10,000 in R x R (seed=202605):
    rng = random.Random(202605)
    max_dual_res = 0.0
    for trial in range(10000):
        if trial < 2000:
            xv = [float(rng.randint(-2, 2)) for _ in range(3)]
            yv = [float(rng.randint(-3, 3)) for _ in range(3)]
        else:
            xv = [rng.gauss(0.0, 1.0) for _ in range(3)]
            yv = [rng.gauss(0.0, 1.0) for _ in range(3)]
        if abs(xv[0] - xv[1]) < 1e-12 and abs(xv[1] - xv[2]) < 1e-12:
            lam = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]
        elif abs(xv[0] - xv[1]) < 1e-12:
            lam = [0.5, 0.5, 0.0]
        elif abs(xv[1] - xv[2]) < 1e-12:
            lam = [0.0, 0.5, 0.5]
        elif abs(xv[0] - xv[2]) < 1e-12:
            lam = [0.5, 0.0, 0.5]
        else:
            xs_s = sorted(xv)
            s1 = sum(xs_s)
            s2 = xs_s[0] * xs_s[1] + xs_s[1] * xs_s[2] + xs_s[2] * xs_s[0]
            u_val = (s1 - math.sqrt(max(0.0, s1 * s1 - 3.0 * s2))) / 3.0
            inv_sq = [1.0 / ((u_val - xk) ** 2) for xk in xv]
            tot = sum(inv_sq)
            lam = [v / tot for v in inv_sq]
        uw = sum(lam[k] * xv[k] for k in range(3))
        vw = sum(lam[k] * yv[k] for k in range(3))
        re_p = (uw - xv[0]) * (uw - xv[1]) + (uw - xv[1]) * (uw - xv[2]) + (uw - xv[2]) * (uw - xv[0])
        ep_p = (
            (uw - xv[0]) * (vw - yv[1]) + (vw - yv[0]) * (uw - xv[1])
            + (uw - xv[1]) * (vw - yv[2]) + (vw - yv[1]) * (uw - xv[2])
            + (uw - xv[2]) * (vw - yv[0]) + (vw - yv[2]) * (uw - xv[0])
        )
        max_dual_res = max(max_dual_res, abs(re_p), abs(ep_p))
    require(max_dual_res < 1e-10, f"dual ECGL witness max residual too large: {max_dual_res}")

    for trial in range(10000):
        if trial < 3000:
            pts = [[float(rng.randint(-3, 3)), float(rng.randint(-3, 3))] for _ in range(3)]
        else:
            pts = [[rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)] for _ in range(3)]
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        s1x, s2x = sum(xs), xs[0] * xs[1] + xs[1] * xs[2] + xs[2] * xs[0]
        s1y, s2y = sum(ys), ys[0] * ys[1] + ys[1] * ys[2] + ys[2] * ys[0]
        dx = max(0.0, s1x * s1x - 3.0 * s2x)
        dy = max(0.0, s1y * s1y - 3.0 * s2y)
        ux = [(s1x - math.sqrt(dx)) / 3.0, (s1x + math.sqrt(dx)) / 3.0]
        uy = [(s1y - math.sqrt(dy)) / 3.0, (s1y + math.sqrt(dy)) / 3.0]
        mat = [[pts[0][0], pts[1][0], pts[2][0]], [pts[0][1], pts[1][1], pts[2][1]], [1.0, 1.0, 1.0]]
        found = False
        for u_val in ux:
            for v_val in uy:
                lam = solve_3x3(mat, [u_val, v_val, 1.0])
                if lam is not None:
                    if min(lam) >= -1e-9:
                        found = True
                else:
                    d = [[pts[k][0] - pts[0][0], pts[k][1] - pts[0][1]] for k in range(3)]
                    n2 = [v[0] * v[0] + v[1] * v[1] for v in d]
                    idx = max(range(3), key=lambda k: n2[k])
                    if n2[idx] < 1e-18:
                        if math.hypot(u_val - pts[0][0], v_val - pts[0][1]) < 1e-9:
                            found = True
                    else:
                        vec, vv = d[idx], n2[idx]
                        ts_p = [(d[k][0] * vec[0] + d[k][1] * vec[1]) / vv for k in range(3)]
                        wx, wy = u_val - pts[0][0], v_val - pts[0][1]
                        tw = (wx * vec[0] + wy * vec[1]) / vv
                        perp = math.hypot(wx - tw * vec[0], wy - tw * vec[1])
                        if perp < 1e-8 and min(ts_p) - 1e-8 <= tw <= max(ts_p) + 1e-8:
                            found = True
        require(found, f"ECGL witness search failed on R x R for {pts}")

    print(
        f"[PASS] 2. Symbolic Q[s] branch identities, u_-'(s) FD (err={max_fd_err:.2e}), "
        f"NF-I/II selected vertex ({nf1_checked}+{nf2_checked} grid pts), "
        f"and 20,000 sampled triples in D and R x R (max_dual_res={max_dual_res:.2e})."
    )


def verify_higher_dim_and_quaternions() -> None:
    # 1. R^3 parity exclusion on (3 e_1, 3 e_2, 3 e_3):
    crit_r3 = [(x, y, z) for x in (0, 2) for y in (0, 2) for z in (0, 2)]
    require(all((x + y + z) != 3 for (x, y, z) in crit_r3), "R^3 parity check failed")

    # 2. Symbolic 4-component quaternion expansion of D_sym(w; 1 + i, j, k) in Q[l1, l2]:
    def qmul_poly(q1: list[Poly], q2: list[Poly]) -> list[Poly]:
        a1, b1, c1, d1 = q1
        a2, b2, c2, d2 = q2
        return [
            p_add(p_add(p_mul(a1, a2), p_mul(b1, b2), -1), p_add(p_mul(c1, c2), p_mul(d1, d2)), -1),
            p_add(p_add(p_mul(a1, b2), p_mul(b1, a2)), p_add(p_mul(c1, d2), p_mul(d1, c2), -1)),
            p_add(p_add(p_mul(a1, c2), p_mul(b1, d2), -1), p_add(p_mul(c1, a2), p_mul(d1, b2))),
            p_add(p_add(p_mul(a1, d2), p_mul(b1, c2)), p_add(p_mul(d1, a2), p_mul(c1, b2), -1)),
        ]

    l1, l2 = p_var("l1"), p_var("l2")
    l3 = p_add(p_add(p_const(1), l1, -1), l2, -1)
    a1 = [p_const(1), p_const(1), p_const(0), p_const(0)]
    a2 = [p_const(0), p_const(0), p_const(1), p_const(0)]
    a3 = [p_const(0), p_const(0), p_const(0), p_const(1)]
    w = [p_sum([p_mul(l1, a1[m]), p_mul(l2, a2[m]), p_mul(l3, a3[m])]) for m in range(4)]
    s1 = [p_sum([a1[m], a2[m], a3[m]]) for m in range(4)]
    s2 = [
        p_scale(
            Fraction(1, 2),
            p_sum([
                qmul_poly(a1, a2)[m], qmul_poly(a2, a1)[m],
                qmul_poly(a2, a3)[m], qmul_poly(a3, a2)[m],
                qmul_poly(a3, a1)[m], qmul_poly(a1, a3)[m],
            ]),
        )
        for m in range(4)
    ]
    w2 = qmul_poly(w, w)
    s1w, ws1 = qmul_poly(s1, w), qmul_poly(w, s1)
    dsym_h = [p_add(p_add(p_scale(3, w2[m]), p_add(s1w[m], ws1[m]), -1), s2[m]) for m in range(4)]

    l1_2, l2_2, l1_l2 = p_mul(l1, l1), p_mul(l2, l2), p_mul(l1, l2)
    exp_0 = p_sum([p_scale(-3, l1_2), p_scale(-6, l1_l2), p_scale(4, l1), p_scale(-6, l2_2), p_scale(6, l2), p_const(-1)])
    exp_1 = p_add(p_scale(6, l1_2), p_scale(-4, l1))
    exp_2 = p_sum([p_scale(6, l1_l2), p_scale(-2, l1), p_scale(-2, l2), p_const(1)])
    exp_3 = p_sum([p_scale(-6, l1_2), p_scale(-6, l1_l2), p_scale(6, l1), p_scale(2, l2), p_const(-1)])
    require(dsym_h == [exp_0, exp_1, exp_2, exp_3], "symbolic Q[l1, l2] quaternion system mismatch")

    for l1_q, l2_q in ((Fraction(0), Fraction(1, 2)), (Fraction(2, 3), Fraction(1, 6))):
        require(6 * l1_q * l1_q - 4 * l1_q == 0 and 6 * l1_q * l2_q - 2 * l1_q - 2 * l2_q + 1 == 0, "branch root failed")
        val_real = -3 * l1_q * l1_q - 6 * l1_q * l2_q + 4 * l1_q - 6 * l2_q * l2_q + 6 * l2_q - 1
        require(val_real == Fraction(1, 2), "real component residual at candidate root != +1/2")

    # 3. Example (i, j, k): exact Q(sqrt(2)) verification of one interior simplex point and one
    #    exterior affine-circle point, using exact rational square comparisons for signs (zero float calls):
    def q2_sq(x):
        return (x[0] * x[0] + 2 * x[1] * x[1], 2 * x[0] * x[1])

    def q2_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def q2_is_pos(x) -> bool:
        a, b = x
        if a == 0 and b == 0:
            return False
        if a >= 0 and b >= 0:
            return True
        if a <= 0 and b <= 0:
            return False
        if a > 0 and b < 0:
            return a * a > 2 * b * b
        return 2 * b * b > a * a

    # Inside conv{i,j,k}: ((1 + sqrt(2))/3, (2 - sqrt(2))/6, (2 - sqrt(2))/6) has all lam_k > 0
    inside_pt = [(Fraction(1, 3), Fraction(1, 3)), (Fraction(1, 3), Fraction(-1, 6)), (Fraction(1, 3), Fraction(-1, 6))]
    # On affine circle in aff{i,j,k} \ conv{i,j,k}: ((2 + sqrt(2))/6, (2 + sqrt(2))/6, (1 - sqrt(2))/3) has lam_3 < 0
    outside_pt = [(Fraction(1, 3), Fraction(1, 6)), (Fraction(1, 3), Fraction(1, 6)), (Fraction(1, 3), Fraction(-1, 3))]
    for pt in (inside_pt, outside_pt):
        s_lin = q2_add(q2_add(pt[0], pt[1]), pt[2])
        s_sq = q2_add(q2_add(q2_sq(pt[0]), q2_sq(pt[1])), q2_sq(pt[2]))
        require(s_lin == (Fraction(1), Fraction(0)) and s_sq == (Fraction(2, 3), Fraction(0)),
                "Q(sqrt(2)) circle point failed sum=1 or sum_sq=2/3")
    require(all(q2_is_pos(c) for c in inside_pt), "exact Q(sqrt(2)) sign check: inside point must have all lam_k > 0")
    require(
        q2_is_pos(outside_pt[0]) and q2_is_pos(outside_pt[1]) and q2_is_pos((-outside_pt[2][0], -outside_pt[2][1])),
        "exact Q(sqrt(2)) sign check: outside circle point must have lam_1, lam_2 > 0 > lam_3",
    )

    print("[PASS] 3. Candidate-set R^3 parity, symbolic Q[l1,l2] quaternion system, and exact Q(sqrt(2)) circle-witness sign checks.")


if __name__ == "__main__":
    print(f"Runtime: Python {sys.version.split()[0]} ({platform.platform()})")
    verify_anchored_and_dual_identities()
    verify_uminus_and_2d_sampling()
    verify_higher_dim_and_quaternions()
    print("ALL CHECKS PASSED.")
