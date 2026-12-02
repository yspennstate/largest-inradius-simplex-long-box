"""Numerical evidence for Remark 8.1 (not part of any proof).

For thirteen values of L, maximize the inradius of a simplex with vertices in D_L = [-1,1]^3 x [-L,L]
by minimizing 1/r = sum_i |grad lambda_i| over the twenty vertex coordinates with L-BFGS-B, from 400
random starting simplices, and compare the best value with
    s_P(L)      = 6 / (sqrt(3+eta) + 3 sqrt(6+eta) + sqrt(3+4 eta))      (Theorem A),
    1/S(eta)    = 1 / (3 gamma + sqrt(gamma^2 + eta))                     (Theorem C),
    sigma_L     = 1 / min(S(eta), min_{0<=k<=1/6} F(k, eta))              (Theorem D),
with eta = L^-2 and gamma = sqrt(3)/4.  Requires NumPy and SciPy.
"""
import numpy as np
from scipy.optimize import minimize, minimize_scalar

rng = np.random.default_rng(20261130)
GAMMA = np.sqrt(3) / 4
LS = (1.0, 1.3, 1.6, 1.72, 1.75, 2.0, 3.0, 4.0, 4.5, 6.0, 10.0, 12.0, 20.0)
STARTS = 400


def inv_radius(V):
    M = np.hstack([V, np.ones((5, 1))])
    G = np.linalg.inv(M)[:4, :].T          # row i is the gradient of the i-th barycentric coordinate
    return np.linalg.norm(G, axis=1).sum()


def objective(z):
    V = z.reshape(5, 4)
    M = np.hstack([V, np.ones((5, 1))])
    if abs(np.linalg.det(M)) < 1e-9:
        return 1e6
    try:
        v = inv_radius(V)
    except np.linalg.LinAlgError:
        return 1e6
    return v if np.isfinite(v) else 1e6


def search(L):
    lo = np.array([-1, -1, -1, -L] * 5, float)
    hi = -lo
    best = np.inf
    for _ in range(STARTS):
        r = minimize(objective, rng.uniform(lo, hi), method="L-BFGS-B", bounds=list(zip(lo, hi)),
                     options={"maxiter": 4000, "ftol": 1e-15, "gtol": 1e-12})
        best = min(best, r.fun)
    return 1 / best


def s_P(eta):
    return 6 / (np.sqrt(3 + eta) + 3 * np.sqrt(6 + eta) + np.sqrt(3 + 4 * eta))


def S(eta):
    return 3 * GAMMA + np.sqrt(GAMMA ** 2 + eta)


def F(k, eta):
    kb = 0.5 - k
    return (np.sqrt(3 * k * k + kb * kb * eta) + kb / 2 * np.sqrt(3 + eta)
            + 1.5 * np.sqrt(3 * k * k - k + 0.75 + kb * kb * eta))


def F_min(eta):
    r = minimize_scalar(lambda k: F(k, eta), bounds=(0, 1 / 6), method="bounded", options={"xatol": 1e-14})
    return min(r.fun, F(0.0, eta), F(1 / 6, eta))


def main():
    print("L       best found      s_P(L)          1/S(eta)        sigma_L         best-s_P   best-1/S   best-sigma")
    for L in LS:
        eta = L ** -2
        b = search(L)
        sp, sl = s_P(eta), 1 / S(eta)
        sig = 1 / min(S(eta), F_min(eta))
        print(f"{L:6.2f}  {b:.12f}  {sp:.12f}  {sl:.12f}  {sig:.12f}  {b - sp:+.2e}  {b - sl:+.2e}  {b - sig:+.2e}",
              flush=True)


if __name__ == "__main__":
    main()
