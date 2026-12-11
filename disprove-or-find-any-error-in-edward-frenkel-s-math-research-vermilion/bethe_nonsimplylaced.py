#!/usr/bin/env python3
"""Cross-node coupling of the generalized Bethe equations (5.23) of Frenkel-Hernandez,
arXiv:1308.3444v4, in non-simply-laced types.

Printed (5.23), node i, root w = w_k^{(i)}, roots y = w_s^{(l)} of a neighbour l:
    ... = prod_{s != k} q_i^2 (w - w_s q_i^-2)/(w - w_s q_i^2)
          * prod_{l != i} prod_s  q^{C_li} (w - y q^{-C_li}) / (w - y q^{C_li})          (plain q)
The paper says (5.23) expresses cancellation of the poles at roots of Q_i between the monomials
M and M A_{i,a q_i}^{-1} of chi_q(V) after the substitution (5.20)
    Y_{l,c} -> c_l F_l(c z q_l^-1) / F_l(c z q_l),   F_l = f_l Q_l,
with the paper's
    A_{i,a} = Y_{i,a q_i^-1} Y_{i,a q_i} * [prod_{C_ji=-1} Y_{j,a} prod_{C_ji=-2} Y_{j,aq^-1} Y_{j,aq}
                                            prod_{C_ji=-3} Y_{j,aq^-2} Y_{j,a} Y_{j,aq^2}]^-1 .
The weight of A_{i,a} must be alpha_i = sum_j <alpha_j^vee, alpha_i> omega_j, which pins
C_ji = <alpha_j^vee, alpha_i> = 2(alpha_j, alpha_i)/(alpha_j, alpha_j) (asserted below).

Part 1 (all types up to rank 4): substitute (5.20) into the j-part of A_{i,a}^{-1} and read off
  the shift s with  prod Y_j -> c_j^{-C_ji} Q_j(a z q^{-s}) / Q_j(a z q^{s})  (exact telescoping
  of a multiset of shifts). The printed equation needs s = |C_li|; we find s = |(alpha_i, alpha_l)|
  = d_l |C_li|, i.e. the base must be q_l, not q. They differ exactly when l is a long neighbour.
Part 2 (B2 and G2, sympy, exact): for the short node i next to the long node l, compute the two
  residues of the pair (M, M A^-1) at a root w of Q_i, with symbolic Q's, and show the ratio
  (residue condition)/(printed (5.23)) depends on the neighbour's root y, so no normalisation of
  v_i, a_i, P makes them equivalent; with base q_l the dependence on y disappears.
Part 3: an explicit substitution (B2, q = 2).
"""
import itertools
from fractions import Fraction as Fr
import sympy as sp

TYPES = {  # simple roots, Euclidean
    "A2": [(1, -1, 0), (0, 1, -1)],
    "A3": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1)],
    "D4": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)],
    "B2": [(1, -1), (0, 1)],
    "C2": [(1, -1), (0, 2)],
    "B3": [(1, -1, 0), (0, 1, -1), (0, 0, 1)],
    "C3": [(1, -1, 0), (0, 1, -1), (0, 0, 2)],
    "B4": [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1)],
    "F4": [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1), (Fr(1, 2), Fr(-1, 2), Fr(-1, 2), Fr(-1, 2))],
    "G2": [(1, -1, 0), (-2, 1, 1)],
}


def data(roots):
    ip = lambda a, b: sum(Fr(x) * Fr(y) for x, y in zip(a, b))
    m = min(ip(a, a) for a in roots)
    B = [[ip(a, b) * 2 / m for b in roots] for a in roots]          # (alpha_i, alpha_j), short roots length^2 = 2
    d = [B[i][i] / 2 for i in range(len(roots))]
    C = [[2 * B[i][j] / B[i][i] for j in range(len(roots))] for i in range(len(roots))]   # C_ij = 2(a_i,a_j)/(a_i,a_i)
    return B, d, C


def part1():
    print("Part 1: shift produced by (5.20) on the neighbour part of A_{i,a}, vs the printed |C_li|")
    bad_total = 0
    for name, roots in TYPES.items():
        B, d, C = data(roots)
        n = len(roots)
        mism = []
        for i in range(n):
            # weight of A_{i,a} is alpha_i: coefficient of omega_j is 2 delta_ij - (#Y_j factors) = C_ji
            for j in range(n):
                if j == i or C[j][i] == 0:
                    continue
                cji = int(C[j][i])
                shifts = {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[cji]          # Y_{j, a q^p}
                assert len(shifts) == -cji                                       # weight check: -C_ji factors of Y_j
                assert d[j] == 1 or cji == -1, "multi-factor neighbour must be short"
                # Y_{j,a q^p} -> c_j Q_j(a z q^{p - d_j}) / Q_j(a z q^{p + d_j}); collect exponents of numerator and denominator
                num = sorted(p - int(d[j]) for p in shifts)
                den = sorted(p + int(d[j]) for p in shifts)
                cancel = set(num) & set(den)
                num = [x for x in num if x not in cancel]; den = [x for x in den if x not in cancel]
                assert len(num) == 1 and len(den) == 1 and num[0] == -den[0]
                s = den[0]
                assert s == -B[i][j]                                             # = |(alpha_i, alpha_j)|
                printed = -cji
                if s != printed:
                    mism.append("i=%d (d=%s), l=%d (d=%s): needs q^{+-%d}, printed q^{+-%d}" % (i + 1, d[i], j + 1, d[j], s, printed))
        bad_total += len(mism)
        print("  %-3s mismatching (i,l) pairs: %d %s" % (name, len(mism), "; ".join(mism)))
    return bad_total


def part2(name, i, l):
    """Pair residue for node i (0-based) with neighbour l in a rank-2 type, symbolic."""
    B, d, C = data(TYPES[name])
    q, z, w, y, ci, cl, a = sp.symbols("q z w y c_i c_l a", nonzero=True)
    ys = sp.symbols("y1:3")
    qi, ql = q**int(d[i]), q**int(d[l])
    Qi = lambda t: (w - t)                        # m_i = 1 (other node-i roots only add the printed q_i^2 factor)
    Ql = lambda t: sp.prod([(yy - t) for yy in ys])   # m_l = 2 neighbour roots
    # M = Y_{i,1} (times anything not involving Q_i, Q_l); M A_{i, q_i}^{-1}
    Y = lambda node, c: (ci if node == i else cl) * (Qi(c * z / qi) / Qi(c * z * qi) if node == i else Ql(c * z / ql) / Ql(c * z * ql))
    cji = int(C[l][i]); shifts = {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[cji]
    A = Y(i, 1) * Y(i, qi**2) / sp.prod([Y(l, qi * q**p) for p in shifts])
    t1 = Y(i, 1)
    t2 = sp.cancel(Y(i, 1) / A)
    # both have a simple pole at z = w / q_i ; residue-cancellation condition: t1 + t2 has zero residue there
    pole = w / qi
    r1 = sp.cancel(sp.cancel(t1 * Qi(z * qi)).subs(z, pole))
    r2 = sp.cancel(sp.cancel(t2 * Qi(z * qi)).subs(z, pole))
    cond = sp.cancel(-r2 / r1)                    # residue cancellation  <=>  cond == 1
    printed = sp.prod([q**cji * (w - yy * q**(-cji)) / (w - yy * q**cji) for yy in ys])
    fixed = sp.prod([ql**cji * (w - yy * ql**(-cji)) / (w - yy * ql**cji) for yy in ys])
    rp = sp.factor(sp.cancel(cond / printed)); rf = sp.factor(sp.cancel(cond / fixed))
    dep_p = any(sp.diff(rp, yy) != 0 for yy in ys); dep_f = any(sp.simplify(sp.diff(rf, yy)) != 0 for yy in ys)
    print("  %s, node i=%d (d_i=%s), neighbour l=%d (d_l=%s), C_li=%d, (a_i,a_l)=%s:" % (name, i + 1, d[i], l + 1, d[l], cji, B[i][l]))
    print("     residue condition / printed cross factor  =", rp, "  depends on neighbour roots:", dep_p)
    print("     residue condition / q_l-based cross factor =", rf, "  depends on neighbour roots:", dep_f)
    return dep_p, dep_f


def part3():
    """Explicit substitution in B2 (node 2 short, node 1 long), q = 2, one root at each node.
    Residue condition at node 2 (pair Y_{2,1}, Y_{2,1}A_{2,q}^{-1} = Y_{1,q} Y_{2,q^2}^{-1}):
        c_2^2/c_1 * Q_2(w q^-2)/Q_2(w q^2) = - Q_1(w q^-2)/Q_1(w q^2),  Q_1(t) = y - t, Q_2(t) = w - t.
    Fix w = 1 and the constant K = c_2^2/c_1 so that a printed solution exists at y0, then show the
    residue left over at that y0 is non-zero, while the q_l-based equation is the residue condition."""
    q = sp.Integer(2); w = sp.Integer(1); y = sp.symbols("y")
    Q2r = (w - w * q**-2) / (w - w * q**2)
    res = lambda K, yv: K * Q2r + (yv - w * q**-2) / (yv - w * q**2)            # = 0 iff residues cancel
    printed = lambda yv: q**-1 * (w - yv * q) / (w - yv / q)                     # printed cross factor, m_2 = 1
    fixed = lambda yv: q**-2 * (w - yv * q**2) / (w - yv / q**2)
    # normalise v_2 so that at y = 3 both printed and the residue condition hold (choose K accordingly)
    y0 = sp.Integer(3)
    K = sp.solve(res(sp.Symbol("K"), y0), sp.Symbol("K"))[0]
    v2_p = printed(y0)                                                           # printed (5.23): v_2 = cross factor
    # same v_2, another neighbour root: printed equation picks y1, residue condition picks y2
    y1 = sp.solve(sp.Eq(printed(y), v2_p * sp.Rational(5, 4)), y)[0]
    v2_f = fixed(y0)
    y2 = sp.solve(sp.Eq(fixed(y), v2_f * sp.Rational(5, 4)), y)[0]
    print("  B2, q=2, w=1. Normalise so that y=3 satisfies both the residue condition (K=%s) and printed (5.23) (v_2=%s)." % (K, v2_p))
    print("  Rescale v_2 by 5/4 (equivalently c_2^2/c_1 by 5/4, i.e. change the twist u):")
    print("     printed (5.23) then gives y = %s ; residue-cancellation defect = %s  (non-zero: the pole of chi_q(L(Y_{2,1})) survives)"
          % (y1, sp.nsimplify(res(K * sp.Rational(5, 4), y1))))
    print("     q_l-based equation gives      y = %s ; residue-cancellation defect = %s" % (y2, sp.nsimplify(res(K * sp.Rational(5, 4), y2))))
    return res(K * sp.Rational(5, 4), y1) != 0 and res(K * sp.Rational(5, 4), y2) == 0


def part4():
    """The P-side of (5.23) is right in every type: the f-part of A_{i,a}, built from (5.19) with
    C_ij(q) = [C_ij]_q (i != j), C_ii(q) = [2]_{q_i}, Ctilde = C(q)^-1, and the shifts found in Part 1,
    reduces to prod_b ((1 - w q_i/b)/(1 - w q_i^-1/b))^{u_{i,b}} iff
        sum_j M_ij(x) Ctilde_jk(x) = [d_i]_x delta_ik,
    M_ii = [d_i]_x [2]_{x^{d_i}} (from the q_i^{+-2} self shift), M_ij = -[|(a_i,a_j)|]_x (from Part 1).
    (With the printed plain-q shifts |C_li| the off-diagonal entries would be -[|C_li|]_x.)"""
    x = sp.Symbol("x", positive=True)
    qn = lambda m, t: (t**m - t**-m) / (t - 1 / t)
    allok = True
    for name in ("B2", "G2", "B3", "C3", "F4", "A3"):
        B, d, C = data(TYPES[name]); n = len(d)
        Cq = sp.Matrix(n, n, lambda i, j: qn(2, x**int(d[i])) if i == j else (-qn(-int(C[i][j]), x) if C[i][j] else 0))
        Ct = Cq.inv()
        M = sp.Matrix(n, n, lambda i, j: qn(int(d[i]), x) * qn(2, x**int(d[i])) if i == j else (-qn(int(-B[i][j]), x) if B[i][j] else 0))
        ok = sp.simplify(M * Ct - sp.diag(*[qn(int(d[i]), x) for i in range(n)])) == sp.zeros(n)
        Mp = sp.Matrix(n, n, lambda i, j: M[i, j] if i == j else (-qn(-int(C[j][i]), x) if C[j][i] else 0))
        okp = sp.simplify(Mp * Ct - sp.diag(*[qn(int(d[i]), x) for i in range(n)])) == sp.zeros(n)
        print("  %s: f-part with the derived shifts is rational with P-side of (5.23): %s ; with printed shifts: %s" % (name, ok, okp))
        allok = allok and ok
    return allok


if __name__ == "__main__":
    nbad = part1()
    print("Part 2: symbolic pair residues (two neighbour roots)")
    ok2 = all(p and not f for p, f in (part2("B2", 1, 0), part2("G2", 0, 1)))
    print("  controls, where printed (5.23) should be right (neighbour short):")
    ctrl = [part2("B2", 0, 1), part2("G2", 1, 0), part2("A2", 0, 1)]
    ok2 = ok2 and all(not p and not f for p, f in ctrl)
    print("Part 3: explicit substitution")
    ok3 = part3()
    print("Part 4: the left-hand (P) side of (5.23) from f_i of (5.19)")
    ok3 = part4() and ok3
    print("Printed cross factor of (5.23) wrong for a long neighbour (fix: q -> q_l):", nbad > 0 and ok2 and ok3)
