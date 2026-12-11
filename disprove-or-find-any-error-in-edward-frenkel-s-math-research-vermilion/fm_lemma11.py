#!/usr/bin/env python3
"""Frenkel-Mukhin math/9911112 Lemma 1.1: entries of Ctilde(q) = C(q)^-1 (C_ii(q) = q_i + q_i^-1,
C_ij(q) = [C_ij]_q) are Ctilde'_ij(q)/d(q) with Ctilde'_ij in Z_{>=0}[q,q^-1], symmetric under q -> 1/q,
deg Ctilde'_ij < deg d, for the listed d(q). Checked symbolically, type by type."""
import sympy as sp
from fractions import Fraction as Fr
import fm_algorithm as f
from fundamental_structure import typ

q = sp.Symbol("q")
def qn(n):
    return sp.cancel((q**n - q**-n) / (q - 1 / q))
def roots(t, l):
    if t in "BCD":
        return typ(t, l)
    if t == "A":
        return [tuple(1 if j == i else (-1 if j == i + 1 else 0) for j in range(l + 1)) for i in range(l)]
    if t == "G":
        return f.TYPES["G2"]
    if t == "F":
        return [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1), (Fr(1, 2), Fr(-1, 2), Fr(-1, 2), Fr(-1, 2))]
    h = Fr(1, 2)  # E_l inside E8 lattice (Bourbaki), take the first l simple roots of E8 in the order a1, a3, a4, ...
    E8 = [(h, -h, -h, -h, -h, -h, -h, h), (1, 1, 0, 0, 0, 0, 0, 0), (-1, 1, 0, 0, 0, 0, 0, 0), (0, -1, 1, 0, 0, 0, 0, 0),
          (0, 0, -1, 1, 0, 0, 0, 0), (0, 0, 0, -1, 1, 0, 0, 0), (0, 0, 0, 0, -1, 1, 0, 0), (0, 0, 0, 0, 0, -1, 1, 0)]
    return E8[:l]
def dlist(t, l):
    s = lambda lo, hi: sum(q**k for k in range(lo, hi + 1, 2))
    return {"A": s(-l, l), "B": s(-(2 * l - 1), 2 * l - 1), "C": q**(l + 1) + q**(-l - 1),
            "D": (q + 1 / q) * (q**(l - 1) + q**(1 - l)), "E": {6: (q**2 + 1 + q**-2) * (q**6 + q**-6),
            7: (q + 1 / q) * (q**9 + q**-9), 8: (q + 1 / q) * (q**15 + q**-15)}.get(l), "F": q**9 + q**-9, "G": q**6 + q**-6}[t]

def lp(expr):  # Laurent polynomial -> dict exponent: coeff, or None
    e = sp.cancel(sp.together(expr))
    num, den = sp.fraction(e)
    pd = sp.Poly(den, q)
    if len(pd.terms()) != 1:
        return None
    (k,), c = pd.terms()[0]
    pn = sp.Poly(num, q)
    return {m[0] - k: sp.Rational(cf) / c for m, cf in pn.terms()}

def check(t, l, d):
    name = "%s%d" % (t, l)
    f.TYPES[name] = roots(t, l)
    dd, Cm = f.cartan(name)
    n = len(dd)
    Cq = sp.Matrix(n, n, lambda i, j: q**dd[i] + q**-dd[i] if i == j else (-qn(-Cm[i][j]) if Cm[i][j] else 0))
    Ct = Cq.inv()
    Dd = lp(d)
    degd = max(Dd)
    ok = True
    for i in range(n):
        for j in range(n):
            P = lp(Ct[i, j] * d)
            if P is None or any(c < 0 or c != int(c) for c in P.values()) or any(P.get(-k, 0) != v for k, v in P.items()) \
               or (P and max(P) >= degd):
                ok = False
    return ok

if __name__ == "__main__":
    allok = True
    for t, ls in [("A", [2, 3, 4, 5]), ("B", [2, 3, 4, 5]), ("C", [2, 3, 4, 5]), ("D", [4, 5, 6]), ("E", [6, 7, 8]), ("F", [4]), ("G", [2])]:
        for l in ls:
            ok = check(t, l, dlist(t, l))
            allok = allok and ok
            msg = ""
            if t == "B":
                asym = sum(q**k for k in range(-(2 * l + 1), 2 * l, 2))   # as extracted: q^{2l-1} + ... + q^{-2l-1}
                msg = " ; with the asymmetric reading q^{2l-1}+...+q^{-2l-1}: %s" % check(t, l, asym)
            print("%s%d: Lemma 1.1 holds with symmetric d(q): %s%s" % (t, l, ok, msg), flush=True)
    print("Lemma 1.1 holds for every listed d(q) (symmetric readings):", allok)


def minimal(t, l):
    """lcm of the denominators of Ctilde(q), as a symmetric Laurent polynomial (up to sign/unit)."""
    name = "%s%d" % (t, l)
    f.TYPES[name] = roots(t, l)
    dd, Cm = f.cartan(name)
    n = len(dd)
    Cq = sp.Matrix(n, n, lambda i, j: q**dd[i] + q**-dd[i] if i == j else (-qn(-Cm[i][j]) if Cm[i][j] else 0))
    Ct = Cq.inv()
    dens = [sp.Poly(sp.fraction(sp.cancel(Ct[i, j]))[1], q) for i in range(n) for j in range(n)]
    lcm = dens[0]
    for x in dens[1:]:
        lcm = sp.lcm(lcm, x)
    return lcm


if __name__ == "__main__":
    print("Minimality (listed d / lcm of denominators, up to a power of q):")
    for t, ls in [("A", [2, 3, 4]), ("B", [2, 3, 4]), ("C", [2, 3, 4]), ("D", [4, 5]), ("E", [6, 7, 8]), ("F", [4]), ("G", [2])]:
        for l in ls:
            d = dlist(t, l) if t != "B" else sum(q**k for k in range(-(2 * l + 1), 2 * l, 2))   # B as printed
            m = minimal(t, l).as_expr()
            r = sp.factor(sp.cancel(d / m))
            print("  %s%d: listed d / minimal = %s" % (t, l, r), flush=True)
    for l in (2, 3, 4, 5, 6):
        print("  B%d: corrected d = q^{2l-1}+q^{-(2l-1)} satisfies Lemma 1.1: %s ; equals minimal: %s"
              % (l, check("B", l, q**(2 * l - 1) + q**(1 - 2 * l)),
                 sp.Poly(sp.factor(sp.cancel((q**(2 * l - 1) + q**(1 - 2 * l)) / minimal("B", l).as_expr()))).is_monomial
                 if False else sp.factor(sp.cancel((q**(2 * l - 1) + q**(1 - 2 * l)) / minimal("B", l).as_expr()))))
