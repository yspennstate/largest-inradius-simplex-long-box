"""Certified check of Lemma 'nonregular' (a corner used twice).

For every set of four affinely independent corners of [-1,1]^3 that is not a regular
tetrahedron, and every choice of the repeated corner y_0, this script bounds from below

    m(y; y_0) = min( |a_1|+|a_2|+|a_3| - 3*gamma ,  |a_0|+|a_1|+|a_2|+|a_3| - 4*gamma ),

where a_i is the gradient of the i-th barycentric coordinate and gamma = sqrt(3)/4.
The gradients are computed exactly with Fractions; square roots are enclosed with
integer square roots at scale 10^40, rounded outward.  Only the standard library is used.
"""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import isqrt

SCALE = 10 ** 40


def sqrt_lo(q):
    """Lower bound for sqrt(q), q a nonnegative Fraction."""
    n = (q.numerator * SCALE * SCALE) // q.denominator
    return Fr(isqrt(n), SCALE)


def sqrt_hi(q):
    """Upper bound for sqrt(q)."""
    n = -((-q.numerator * SCALE * SCALE) // q.denominator)
    r = isqrt(n)
    if r * r < n:
        r += 1
    return Fr(r, SCALE)


def solve(M, rhs):
    """Solve M x = rhs exactly (Gaussian elimination over Fractions); None if singular."""
    n = len(M)
    A = [list(M[i]) + [rhs[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def gradients(P):
    """Gradients a_i of the barycentric coordinates of the points P[0..3] in R^3."""
    # lambda_i(y) = <a_i, y> + c_i with lambda_i(P[j]) = delta_ij:  [P_j, 1] (a_i, c_i) = e_i
    M = [[Fr(x) for x in p] + [Fr(1)] for p in P]
    out = []
    for i in range(4):
        sol = solve(M, [Fr(int(i == j)) for j in range(4)])
        if sol is None:
            return None
        out.append(sol[:3])
    return out


def main():
    corners = list(product((-1, 1), repeat=3))
    g_lo, g_hi = sqrt_lo(Fr(3, 16)), sqrt_hi(Fr(3, 16))
    n_indep = n_regular = 0
    worst = None
    sums = set()
    for quad in combinations(corners, 4):
        A = gradients(quad)
        if A is None:
            continue
        n_indep += 1
        sq = [sum(x * x for x in a) for a in A]
        if all(s == Fr(3, 16) for s in sq):
            n_regular += 1
            continue
        lo = [sqrt_lo(s) for s in sq]
        hi = [sqrt_hi(s) for s in sq]
        sums.add(round(float(sum(hi)), 4))
        for d in range(4):
            rest_lo = sum(lo) - lo[d]
            m_lo = min(rest_lo - 3 * g_hi, sum(lo) - 4 * g_hi)
            if worst is None or m_lo < worst[0]:
                worst = (m_lo, quad, quad[d])
    print("affinely independent quadruples:", n_indep)
    print("regular tetrahedra (excluded):", n_regular)
    print("non-regular quadruples checked:", n_indep - n_regular, "x 4 choices of y_0")
    print("sums of |a_i| over non-regular sets:", ", ".join("%.4f" % s for s in sorted(sums)))
    print("certified lower bound for the minimum: %.6f" % float(worst[0]))
    print("attained at corners", worst[1], "with y_0 =", worst[2])
    assert n_indep == 58 and n_regular == 2
    assert worst[0] > Fr(1, 5), "bound fails"
    print("PASS: every non-regular repeated-site value exceeds S(eta) by more than 1/5")


if __name__ == "__main__":
    main()
