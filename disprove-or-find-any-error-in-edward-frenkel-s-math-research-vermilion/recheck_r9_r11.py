#!/usr/bin/env python3
"""Independent re-checks (own derivation, own code) of two unchecked results in the log.

R11: the constant a_i of Theorem 5.11 in arXiv:1308.3444v4 is printed as
        a_i = prod_j q_j^{-(C^-1)_{j,i} omega(alpha_i^vee)}            (printed)
     vs a_i = prod_j q_j^{-(C^-1)_{j,i} omega(alpha_j^vee)}            (R11's correction).
  Independent route (not via the paper's proof): at z = 0 every spectral-parameter dependence
  drops out (Q_i(0)=1, f_i(0)=1), so (5.20) sends Y_{i,a} to q_i^{ht_i} a_i u_i, and the
  eigenvalue of t_V(0,u) on (W)_lambda is the twisted trace over V of the Cartan part
  q^{-(wt, lambda)} u^{wt}. Matching every monomial of weight mu = sum mu_i omega_i gives
      prod_i (q_i^{ht_i} a_i)^{mu_i} = q^{-(mu, lambda)},  lambda = omega - sum_j ht_j alpha_j,
  hence (using (omega_i, alpha_j) = d_i delta_ij) a_i = q^{-(omega_i, omega)}.
  The overall sign of the exponent is fixed by rank one, where the printed and corrected
  forms agree (a = q^{-N/2}). Here (omega_i, omega) is computed from explicit vectors in
  Euclidean space (no inverse Cartan matrix), and compared with both formulas.

R9: Example 4.9(ii), sl3 Baxter relation, last factor printed [-omega_1] vs [-omega_2].
  Independent route: take ordinary characters. chi(L^-_{i,a}) does not depend on a, so every
  term carries the same factor chi_1 chi_2, which cancels, leaving
  chi(L(Y_{1,1})) = e^{omega_1} + e^{omega_2-omega_1} + e^{last}. The 3-dim module has weights
  {omega_1, omega_2-omega_1, -omega_2} (computed below from the fundamental weights of sl3),
  so last = -omega_2; -omega_1 is not a weight of it.
"""
from fractions import Fraction as Fr
import itertools

# simple roots in Euclidean coordinates
TYPES = {
    "A2": [(1, -1, 0), (0, 1, -1)],
    "A3": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1)],
    "B2": [(1, -1), (0, 1)],
    "C2": [(1, -1), (0, 2)],
    "B3": [(1, -1, 0), (0, 1, -1), (0, 0, 1)],
    "G2": [(1, -1, 0), (-2, 1, 1)],
}


def dot(a, b):
    return sum(Fr(x) * Fr(y) for x, y in zip(a, b))


def solve(M, rhs):  # exact Gaussian elimination
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(r)] for row, r in zip(M, rhs)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def check_type(name, roots):
    n = len(roots)
    # normalise so the shortest root has (alpha, alpha) = 2  => d_i = (alpha_i, alpha_i)/2, q_i = q^{d_i}
    m = min(dot(a, a) for a in roots)
    scale = Fr(2) / m
    ip = lambda a, b: dot(a, b) * scale
    d = [ip(a, a) / 2 for a in roots]
    C = [[2 * ip(roots[i], roots[j]) / ip(roots[i], roots[i]) for j in range(n)] for i in range(n)]  # C_ij = <alpha_i^vee, alpha_j>
    # fundamental weights as combinations of simple roots: (omega_i, alpha_j^vee) = delta_ij
    omegas = []
    for i in range(n):
        coeff = solve([[2 * ip(roots[k], roots[j]) / ip(roots[j], roots[j]) for k in range(n)] for j in range(n)],
                      [1 if j == i else 0 for j in range(n)])
        omegas.append([sum(c * Fr(roots[k][t]) for k, c in enumerate(coeff)) for t in range(len(roots[0]))])
    # C^-1 by solving
    Cinv_cols = [solve(C, [1 if r == c else 0 for r in range(n)]) for c in range(n)]
    Cinv = [[Cinv_cols[c][r] for c in range(n)] for r in range(n)]
    bad_printed, bad_corr, total = 0, 0, 0
    for w in itertools.product(range(0, 3), repeat=n):
        if not any(w):
            continue
        omega = [sum(Fr(w[i]) * omegas[i][t] for i in range(n)) for t in range(len(roots[0]))]
        for i in range(n):
            truth = -ip(omegas[i], omega)                                   # exponent of q in a_i
            printed = -sum(d[j] * Cinv[j][i] * w[i] for j in range(n))      # omega(alpha_i^vee) = w_i
            corr = -sum(d[j] * Cinv[j][i] * w[j] for j in range(n))
            total += 1
            bad_printed += printed != truth
            bad_corr += corr != truth
    print("  %s: %d (weight, i) pairs; printed (5.21/5.22) wrong in %d; alpha_j form wrong in %d"
          % (name, total, bad_printed, bad_corr))
    return bad_corr == 0, bad_printed


def check_r9():
    roots = TYPES["A2"]
    ip = lambda a, b: dot(a, b)
    om1 = [Fr(2, 3), Fr(-1, 3), Fr(-1, 3)]
    om2 = [Fr(1, 3), Fr(1, 3), Fr(-2, 3)]
    for o, i in ((om1, 0), (om2, 1)):
        assert all(ip(o, roots[j]) == (1 if j == i else 0) for j in range(2))
    # weights of the vector representation = e_k - (1/3)(1,1,1)
    vec = [[Fr(int(k == t)) - Fr(1, 3) for t in range(3)] for k in range(3)]
    coords = lambda x: (ip(x, roots[0]), ip(x, roots[1]))   # (omega(alpha_1^vee), omega(alpha_2^vee))
    weights = sorted(coords(x) for x in vec)
    print("  sl3 L(Y_{1,1}) weights in omega-coordinates:", [tuple(map(str, w)) for w in weights])
    expect = sorted([(1, 0), (-1, 1), (0, -1)])   # omega_1, omega_2-omega_1, -omega_2
    printed = sorted([(1, 0), (-1, 1), (-1, 0)])  # last factor printed as -omega_1
    print("  terms with [-omega_2] reproduce the character:", weights == expect,
          "; terms with printed [-omega_1]:", weights == printed)
    return weights == expect and weights != printed


if __name__ == "__main__":
    print("R11 re-check: a_i = q^{-(omega_i, omega)} from the z=0 limit, vs the two formulas")
    ok = True
    for name, roots in TYPES.items():
        good, _ = check_type(name, roots)
        ok = ok and good
    print("R9 re-check: ordinary characters of Example 4.9(ii)")
    ok = check_r9() and ok
    print("R11 correction and R9 correction both confirmed:", ok)
