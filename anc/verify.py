#!/usr/bin/env python3
"""Standalone verification suite for:
A universal Gauss-Lucas characterization of the imaginary unit and the complex plane.

Uses only the Python 3 standard library (fractions, math, random) so that offline container
replay runs with zero external dependencies.
"""
from fractions import Fraction
import math
import random


def solve_3x3(M, b):
    """Exact/float 3x3 solver with partial pivoting; returns None if singular."""
    A = [list(map(float, row)) + [float(rhs)] for row, rhs in zip(M, b)]
    for c in range(3):
        piv = max(range(c, 3), key=lambda r: abs(A[r][c]))
        if abs(A[piv][c]) < 1e-11:
            return None
        A[c], A[piv] = A[piv], A[c]
        inv = 1.0 / A[c][c]
        for j in range(c, 4):
            A[c][j] *= inv
        for r in range(3):
            if r != c:
                fac = A[r][c]
                for j in range(c, 4):
                    A[r][j] -= fac * A[c][j]
    return [A[0][3], A[1][3], A[2][3]]


def main():
    # 1. Exact rational check of anchored-triple quadraticity identity (Lemma 6) over Q[alpha, beta, u]:
    for alpha in (Fraction(0), Fraction(2, 3), Fraction(-3, 5), Fraction(7, 4)):
        for beta in (Fraction(1, 2), Fraction(1, 6), Fraction(-2, 3), Fraction(5, 7)):
            for u in (Fraction(-2), Fraction(0), Fraction(1), Fraction(3, 2)):
                w = alpha * u + beta
                expr = w * (w - u) + w * (w - 1) + (w - u) * (w - 1)
                target = (
                    alpha * (3 * alpha - 2) * u * u
                    + (6 * alpha * beta - 2 * alpha - 2 * beta + 1) * u
                    + beta * (3 * beta - 2)
                )
                assert expr == target
    # Boundary subcases (alpha=0, beta=1/2) and (alpha=2/3, beta=1/6) give -1/4 != 0:
    for alpha, beta in ((Fraction(0), Fraction(1, 2)), (Fraction(2, 3), Fraction(1, 6))):
        for u in (Fraction(-5), Fraction(0), Fraction(7)):
            w = alpha * u + beta
            assert w * (w - u) + w * (w - 1) + (w - u) * (w - 1) == Fraction(-1, 4)
    print("[PASS] 1. Exact rational anchored-triple quadraticity identity verified.")

    # 2. Check normalized critical branch u_-(s) = (1 + s - sqrt(1 - s + s^2))/3 on (0, 1):
    for k in range(1, 20):
        s = k / 20.0
        R = math.sqrt(1.0 - s + s * s)
        u_m = (1.0 + s - R) / 3.0
        assert abs(3.0 * u_m * u_m - 2.0 * (1.0 + s) * u_m + s) < 1e-14
        assert 0.0 < u_m < s
        h = 1e-6
        u_p = (1.0 + (s + h) - math.sqrt(1.0 - (s + h) + (s + h) ** 2)) / 3.0
        u_n = (1.0 + (s - h) - math.sqrt(1.0 - (s - h) + (s - h) ** 2)) / 3.0
        du_num = (u_p - u_n) / (2.0 * h)
        du_exact = (2.0 * R + 1.0 - 2.0 * s) / (6.0 * R)
        assert abs(du_num - du_exact) < 1e-9
    print("[PASS] 2. Normalized critical branch u_-(s) and monotonicity derivatives verified.")

    # 3. Test 20,000 triples in Dual numbers D and Split-Complex R[j]/(j^2-1):
    rng = random.Random(202605)
    for trial in range(10000):
        if trial < 2000:
            X = [float(rng.randint(-2, 2)) for _ in range(3)]
            Y = [float(rng.randint(-3, 3)) for _ in range(3)]
        else:
            X = [rng.gauss(0.0, 1.0) for _ in range(3)]
            Y = [rng.gauss(0.0, 1.0) for _ in range(3)]
        if abs(X[0] - X[1]) < 1e-12 and abs(X[1] - X[2]) < 1e-12:
            lam = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]
        elif abs(X[0] - X[1]) < 1e-12:
            lam = [0.5, 0.5, 0.0]
        elif abs(X[1] - X[2]) < 1e-12:
            lam = [0.0, 0.5, 0.5]
        elif abs(X[0] - X[2]) < 1e-12:
            lam = [0.5, 0.0, 0.5]
        else:
            Xs = sorted(X)
            s1 = Xs[0] + Xs[1] + Xs[2]
            s2 = Xs[0] * Xs[1] + Xs[1] * Xs[2] + Xs[2] * Xs[0]
            u_val = (s1 - math.sqrt(max(0.0, s1 * s1 - 3.0 * s2))) / 3.0
            inv_sq = [1.0 / ((u_val - xk) ** 2) for xk in X]
            tot = sum(inv_sq)
            lam = [v / tot for v in inv_sq]
        u_w = sum(lam[k] * X[k] for k in range(3))
        v_w = sum(lam[k] * Y[k] for k in range(3))
        real_part = (
            (u_w - X[0]) * (u_w - X[1])
            + (u_w - X[1]) * (u_w - X[2])
            + (u_w - X[2]) * (u_w - X[0])
        )
        eps_part = (
            (u_w - X[0]) * (v_w - Y[1])
            + (v_w - Y[0]) * (u_w - X[1])
            + (u_w - X[1]) * (v_w - Y[2])
            + (v_w - Y[1]) * (u_w - X[2])
            + (u_w - X[2]) * (v_w - Y[0])
            + (v_w - Y[2]) * (u_w - X[0])
        )
        assert abs(real_part) < 1e-9 and abs(eps_part) < 1e-9

    for trial in range(10000):
        if trial < 3000:
            pts = [[float(rng.randint(-3, 3)), float(rng.randint(-3, 3))] for _ in range(3)]
        else:
            pts = [[rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)] for _ in range(3)]
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        s1x = sum(xs)
        s2x = xs[0] * xs[1] + xs[1] * xs[2] + xs[2] * xs[0]
        dx = max(0.0, s1x * s1x - 3.0 * s2x)
        ux = [(s1x - math.sqrt(dx)) / 3.0, (s1x + math.sqrt(dx)) / 3.0]

        s1y = sum(ys)
        s2y = ys[0] * ys[1] + ys[1] * ys[2] + ys[2] * ys[0]
        dy = max(0.0, s1y * s1y - 3.0 * s2y)
        uy = [(s1y - math.sqrt(dy)) / 3.0, (s1y + math.sqrt(dy)) / 3.0]

        M = [
            [pts[0][0], pts[1][0], pts[2][0]],
            [pts[0][1], pts[1][1], pts[2][1]],
            [1.0, 1.0, 1.0],
        ]
        found = False
        for u_val in ux:
            for v_val in uy:
                lam = solve_3x3(M, [u_val, v_val, 1.0])
                if lam is not None:
                    if min(lam) >= -1e-9:
                        found = True
                else:
                    d = [[pts[k][0] - pts[0][0], pts[k][1] - pts[0][1]] for k in range(3)]
                    norms2 = [v[0] * v[0] + v[1] * v[1] for v in d]
                    idx_max = max(range(3), key=lambda k: norms2[k])
                    if norms2[idx_max] < 1e-18:
                        if math.hypot(u_val - pts[0][0], v_val - pts[0][1]) < 1e-9:
                            found = True
                    else:
                        vec = d[idx_max]
                        vv = norms2[idx_max]
                        ts_p = [(d[k][0] * vec[0] + d[k][1] * vec[1]) / vv for k in range(3)]
                        wx, wy = u_val - pts[0][0], v_val - pts[0][1]
                        t_w = (wx * vec[0] + wy * vec[1]) / vv
                        perp = math.hypot(wx - t_w * vec[0], wy - t_w * vec[1])
                        if perp < 1e-8 and min(ts_p) - 1e-8 <= t_w <= max(ts_p) + 1e-8:
                            found = True
        assert found, f"Existential Gauss-Lucas failed on R x R for {pts}"
    print("[PASS] 3. Existential cubic Gauss-Lucas verified across 20,000 triples in D and R x R.")

    # 4. Exact rational check of R^3 parity and Quaternions H counterexample (1+i, j, k):
    crit_R3 = [(x, y, z) for x in (0, 2) for y in (0, 2) for z in (0, 2)]
    assert all((x + y + z) != 3 for (x, y, z) in crit_R3)

    def qmul(q1, q2):
        a1, b1, c1, d1 = q1
        a2, b2, c2, d2 = q2
        return [
            a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
        ]

    A1 = [Fraction(1), Fraction(1), Fraction(0), Fraction(0)]
    A2 = [Fraction(0), Fraction(0), Fraction(1), Fraction(0)]
    A3 = [Fraction(0), Fraction(0), Fraction(0), Fraction(1)]
    S1 = [A1[m] + A2[m] + A3[m] for m in range(4)]
    S2 = [
        Fraction(1, 2)
        * (
            qmul(A1, A2)[m]
            + qmul(A2, A1)[m]
            + qmul(A2, A3)[m]
            + qmul(A3, A2)[m]
            + qmul(A3, A1)[m]
            + qmul(A1, A3)[m]
        )
        for m in range(4)
    ]

    # Verify polynomial match on a 4x4 grid of exact rationals (uniquely determines degree-2 polynomials):
    for l1 in (Fraction(-1), Fraction(0), Fraction(2, 3), Fraction(5, 4)):
        for l2 in (Fraction(-1, 2), Fraction(1, 6), Fraction(1), Fraction(3, 2)):
            l3 = 1 - l1 - l2
            W = [l1 * A1[m] + l2 * A2[m] + l3 * A3[m] for m in range(4)]
            W2 = qmul(W, W)
            S1W = qmul(S1, W)
            WS1 = qmul(W, S1)
            eqs_H = [3 * W2[m] - S1W[m] - WS1[m] + S2[m] for m in range(4)]
            expected = [
                -3 * l1 * l1 - 6 * l1 * l2 + 4 * l1 - 6 * l2 * l2 + 6 * l2 - 1,
                6 * l1 * l1 - 4 * l1,
                6 * l1 * l2 - 2 * l1 - 2 * l2 + 1,
                -6 * l1 * l1 - 6 * l1 * l2 + 6 * l1 + 2 * l2 - 1,
            ]
            assert eqs_H == expected

    # Check both candidate roots of 6*l1^2 - 4*l1 = 0 (l1 = 0 and l1 = 2/3):
    # Branch l1 = 0, -2*l2 + 1 = 0 => l2 = 1/2 => eq_H[3] = 2*(1/2) - 1 = 0, eq_H[0] = -6/4 + 3 - 1 = +1/2 != 0
    l1, l2 = Fraction(0), Fraction(1, 2)
    assert -3 * l1 * l1 - 6 * l1 * l2 + 4 * l1 - 6 * l2 * l2 + 6 * l2 - 1 == Fraction(1, 2)
    # Branch l1 = 2/3, 4*l2 - 4/3 - 2*l2 + 1 = 2*l2 - 1/3 = 0 => l2 = 1/6 => eq_H[0] = +1/2 != 0
    l1, l2 = Fraction(2, 3), Fraction(1, 6)
    assert -3 * l1 * l1 - 6 * l1 * l2 + 4 * l1 - 6 * l2 * l2 + 6 * l2 - 1 == Fraction(1, 2)
    print("[PASS] 4. Exact rational R^3 and Quaternions H counterexamples verified.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
