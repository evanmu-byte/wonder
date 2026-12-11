#!/usr/bin/env python3
"""Attack on Conjecture 5.15 of Frenkel-Hernandez arXiv:1308.3444v4 (completeness of the Bethe
Ansatz at the level of eigenvalues), sl2 case (5.24): for generic q and generic Drinfeld polynomials,
eigenvalues of t_V(z,u) on (W)_lambda  <->  solutions of (5.24).

Bethe solutions, exactly. With Q(z) = prod_k (z - w_k), (5.24) for all k is equivalent to
    F(z) := v a(z) Q(z q^-2) + q^{-2m} d(z) Q(z q^2)  vanishing at every root of Q,
    a(z) = prod_j q^{R_j} (z - b_j q^{-R_j}),   d(z) = prod_j (z - b_j q^{R_j}),
(using prod_{s!=k}(w_k - w_s q^{-+2}) = q^{-+2(m-1)} Q(w_k q^{+-2}) / (w_k (q^{+-2} - 1))).
So for distinct non-zero roots: Q monic of degree m with  F mod Q = 0. These m polynomial equations
in the m coefficients of Q are solved exactly (sympy Groebner basis over Q, lex order) and the
solutions with distinct non-zero roots that avoid b_j q^{+-R_j} are counted (admissible solutions).

Eigenvalues: f^-1 t_V on each weight space, built as in higher_spin_attack.py (exact over Q);
distinct eigenvalue polynomials Q are found from the characteristic polynomial of a generic
combination, and each is tested to satisfy F mod Q = 0 exactly-numerically.
The conjecture predicts  #distinct eigenvalues  ==  #admissible Bethe solutions  (and each
eigenvalue is one of them).
"""
import sys, random
import sympy as sp
import mpmath as mp
import higher_spin_attack as H
from flint import fmpq

mp.mp.dps = 50


def bethe_solutions(q, v, Rs, bs, m):
    z = sp.Symbol("z")
    cs = sp.symbols("c0:%d" % m)
    Q = z**m + sum(c * z**i for i, c in enumerate(cs))
    a = sp.prod([q**R * (z - b * q**(-R)) for R, b in zip(Rs, bs)])
    d = sp.prod([(z - b * q**R) for R, b in zip(Rs, bs)])
    F = sp.expand(v * a * Q.subs(z, z / q**2) + q**(-2 * m) * d * Q.subs(z, z * q**2))
    rem = sp.Poly(sp.rem(sp.Poly(F, z), sp.Poly(Q, z)).as_expr(), z)
    eqs = [sp.expand(cf) for cf in rem.all_coeffs() if cf != 0]
    if not eqs:
        raise RuntimeError("degenerate")
    G = sp.groebner(eqs, *reversed(cs), order="lex", domain="QQ")
    # count solutions numerically from the triangular lex basis
    sols = sp.solve_poly_system(list(G.exprs), *reversed(cs)) if len(G.exprs) else []
    adm = []
    bad = [b * q**R for R, b in zip(Rs, bs)] + [b * q**(-R) for R, b in zip(Rs, bs)]
    for s in sols:
        sub = dict(zip(reversed(cs), s))
        Qs = sp.Poly(Q.subs(sub), z)
        # admissibility, decided exactly (solutions are algebraic numbers)
        disc = sp.discriminant(Qs) if m > 1 else sp.Integer(1)
        conds = [disc, Qs.eval(0)] + [Qs.eval(bb) for bb in bad]
        if all(abs(complex(sp.N(cd, 40))) > 1e-25 for cd in conds):
            adm.append([complex(sp.N(sub[c], 30)) for c in cs])   # order c0..c_{m-1}, as for eigenvalues
    return adm, len(sols), G


def eigen_Qs(qv, Rs, cs, vv):
    q, v = H.Q(qv), H.Q(vv)
    cfs = [H.Q(c) for c in cs]
    S, hts, _ = H.build(q, Rs, cfs, v)
    bs = [H.calibrate(q, R, c)[0] for R, c in zip(Rs, cfs)]
    out = {}
    for d in range(1, sum(Rs) + 1):
        idx = [i for i in range(len(hts)) if hts[i] == d]
        B = [H.extract(s, idx) for s in S]
        z0 = mp.mpf(37) / 113
        M = sum((H.to_mp(B[k]) * z0**k for k in range(d + 1)), mp.zeros(len(idx)))
        ev, V = mp.eig(M)
        Qs = []
        for col in range(len(idx)):
            vec = V[:, col]
            i0 = max(range(len(idx)), key=lambda i: abs(vec[i]))
            lam = [(H.to_mp(B[k]) * vec)[i0] / vec[i0] for k in range(d + 1)]
            monic = [x / lam[d] for x in lam[:d]]          # coefficients c0..c_{d-1}
            if not any(all(abs(a - b) < mp.mpf(10)**-25 for a, b in zip(monic, P)) for P in Qs):
                Qs.append(monic)
        out[d] = (len(idx), Qs)
    return out, bs


def run(qv, Rs, cs, vv, mmax):
    eig, bs = eigen_Qs(qv, Rs, cs, vv)
    q, v = sp.Rational(qv), sp.Rational(vv)
    bq = [sp.Rational(str(b)) for b in bs]
    ok = True
    for m in range(1, min(mmax, sum(Rs)) + 1):
        dim, Qs = eig[m]
        adm, nsol, G = bethe_solutions(q, v, Rs, bq, m)
        # each eigenvalue is an admissible Bethe solution?
        matched = 0
        for P in Qs:
            if any(all(abs(complex(a) - b) < 1e-15 * max(1, abs(b)) for a, b in zip(P, s)) for s in adm):
                matched += 1
        good = (len(adm) == len(Qs) == matched)
        ok = ok and good
        print("  q=%s R=%s c=%s v=%s m=%d: dim %d, distinct eigenvalues %d, Bethe solutions %d (admissible %d), eigenvalues found among them %d -> %s"
              % (qv, Rs, cs, vv, m, dim, len(Qs), nsol, len(adm), matched, "bijection" if good else "MISMATCH"), flush=True)
    return ok


CASES = [
    ("2", [1, 1], ["1", "5"], "1/7", 2),
    ("2", [1, 1, 1], ["1", "3", "7"], "1/5", 2),
    ("2", [2], ["1"], "1/5", 2),
    ("2", [2, 1], ["1", "5"], "1/7", 3),
    ("3", [1, 2], ["2", "1/3"], "1/5", 2),
    ("2", [2, 2], ["1", "7"], "1/9", 2),
    ("3/2", [2, 2], ["1", "3"], "2/7", 2),
    ("2", [3, 1], ["1", "5"], "1/11", 2),
    ("2", [2, 1, 1], ["1", "3", "11"], "1/7", 1),
]

if __name__ == "__main__":
    allok = True
    for c in CASES:
        allok = run(*c) and allok
    print("Conjecture 5.15 (sl2, eigenvalue level) holds in every tested case:", allok)
