#!/usr/bin/env python3
"""Frenkel-Reshetikhin q-alg/9708006 (deformed W-algebras): Appendix C closed formulas for
M(q,t) = D(q,t) C(q,t)^-1 and Sect. 2.1 determinants, checked symbolically for l = 2..5.
C_ij(q,t) = (q^{r_i} t^-1 + q^{-r_i} t) delta_ij - [I_ij]_q, D = diag([r_i]_q), I = 2 Id - C (Cartan)."""
import sympy as sp
import fm_algorithm as f
from fundamental_structure import typ

q, t = sp.symbols("q t", positive=True)
qn = lambda n: sp.cancel((q**n - q**-n) / (q - 1 / q))

def mats(T, l):
    if T == "A":
        R = [tuple(1 if j == i else (-1 if j == i + 1 else 0) for j in range(l + 1)) for i in range(l)]
    else:
        R = typ(T, l)
    name = "%s%d" % (T, l); f.TYPES[name] = R
    d, C = f.cartan(name)
    n = len(d)
    Cq = sp.Matrix(n, n, lambda i, j: (q**d[i] / t + t / q**d[i]) if i == j else (-qn(-C[i][j]) if C[i][j] else 0))
    D = sp.diag(*[qn(x) for x in d])
    return Cq, sp.simplify(D * Cq.inv())

def X(a, b):  # q^a t^-b - q^-a t^b
    return q**a * t**-b - q**-a * t**b
def P(a, b):
    return q**a * t**-b + q**-a * t**b

def printed(T, l, i, j):  # 1-based, i <= j
    if T == "A":   # as typeset (p.31): no (q t^-1 - q^-1 t) in the denominator
        return X(i, i) * X(l + 1 - j, l + 1 - j) / X(l + 1, l + 1)
    if T == "C":
        return X(i, i) * P(l + 1 - j, l - j) / (X(1, 1) * P(l + 1, l))
    if T == "B":
        den = X(2, 1) * P(2 * l - 1, l)
        if j < l:
            return X(2 * i, i) * P(2 * l - 1 - 2 * j, l - j) * (q + 1 / q) / den
        if i < l:
            return X(2 * i, i) * (q + 1 / q) / den
        return X(2 * l, l) / den
    if T == "D":   # as typeset (p.31): no (q t^-1 - q^-1 t) in any denominator
        den = P(l - 1, l - 1)
        if j <= l - 2:
            return X(i, i) * P(l - 1 - j, l - 1 - j) / den
        if i <= l - 2:
            return X(i, i) / den   # columns l-1 and l
        if i == l - 1 and j == l:
            return X(l - 2, l - 2) / (den * P(1, 1))
        return X(l, l) / (den * P(1, 1))

dets = {"A": lambda l: X(l + 1, l + 1) / X(1, 1), "B": lambda l: P(2 * l - 1, l), "C": lambda l: P(l + 1, l)}
for T, ls in (("A", (2, 3, 4)), ("B", (2, 3, 4)), ("C", (2, 3, 4)), ("D", (4, 5))):
    for l in ls:
        Cq, M = mats(T, l)
        bad = [(i + 1, j + 1) for i in range(l) for j in range(i, l) if sp.simplify(M[i, j] - printed(T, l, i + 1, j + 1)) != 0]
        sym = sp.simplify(M - M.T) == sp.zeros(l)
        dmsg = ""
        if T in dets:
            dmsg = "; det C(q,t) printed: %s" % (sp.simplify(Cq.det() - dets[T](l)) == 0)
        fixed = True
        if T in "AD":
            fixed = all(sp.simplify(M[i, j] - printed(T, l, i + 1, j + 1) / X(1, 1)) == 0 for i in range(l) for j in range(i, l))
        print("%s%d: after dividing the printed A/D formulas by (q t^-1 - q^-1 t) all entries agree: %s" % (T, l, fixed))
        print("%s%d: M symmetric %s; entries (i<=j) disagreeing with Appendix C: %s%s" % (T, l, sym, bad, dmsg), flush=True)

Cq, M = mats("A", 1) if False else (None, None)
print("A1 witness: C = q/t + t/q, so M = 1/C =", sp.simplify(1 / P(1, 1)), "; printed A_l formula at l=1 gives", sp.simplify(X(1, 1)**2 / X(2, 2)))
