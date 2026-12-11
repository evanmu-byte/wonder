#!/usr/bin/env python3
"""Check Frenkel-Reshetikhin math/9810055 Sec. 5.4.2 (B_l) and 5.4.3 (C_l): the printed
chi_q(V_{omega_1}(a)) = sum of Lambda's, against an own Frenkel-Mukhin computation (fm_algorithm.py),
for l = 2..6. Formulas as printed (a = 1, Y_{i,q^k} -> (i, k), nodes 1..l, Y_0 := 1):
 B_l: Lambda_i = Y_{i,q^{2i-2}} Y_{i-1,q^{2i}}^-1 (i<l); Lambda_l = Y_{l,q^{2l-3}} Y_{l,q^{2l-1}} Y_{l-1,q^{2l}}^-1;
      Lambda_0 = Y_{l,q^{2l-3}} Y_{l,q^{2l+1}}^-1; Lambda_lbar = Y_{l-1,q^{2l-2}} Y_{l,q^{2l-1}}^-1 Y_{l,q^{2l+1}}^-1;
      Lambda_ibar = Y_{i-1,q^{4l-2i-2}} Y_{i,q^{4l-2i}}^-1 (i<l).
 C_l: Lambda_i = Y_{i,q^{i-1}} Y_{i-1,q^i}^-1;  Lambda_ibar = Y_{i-1,q^{2l-i+2}} Y_{i,q^{2l-i+3}}^-1  (i=1..l).
"""
import fm_algorithm as f


def mono(*factors):
    m = {}
    for i, k, e in factors:
        if i >= 1:
            m = f.mul(m, {(i - 1, k): e})
    return f.key(m)


def printed_B(l):
    S = [mono((i, 2 * i - 2, 1), (i - 1, 2 * i, -1)) for i in range(1, l)]
    S.append(mono((l, 2 * l - 3, 1), (l, 2 * l - 1, 1), (l - 1, 2 * l, -1)))
    S.append(mono((l, 2 * l - 3, 1), (l, 2 * l + 1, -1)))
    S.append(mono((l - 1, 2 * l - 2, 1), (l, 2 * l - 1, -1), (l, 2 * l + 1, -1)))
    S += [mono((i - 1, 4 * l - 2 * i - 2, 1), (i, 4 * l - 2 * i, -1)) for i in range(1, l)]
    return S


def printed_C(l):
    S = [mono((i, i - 1, 1), (i - 1, i, -1)) for i in range(1, l + 1)]
    S += [mono((i - 1, 2 * l - i + 2, 1), (i, 2 * l - i + 3, -1)) for i in range(1, l + 1)]
    return S


def simple_roots(t, l):
    e = lambda i: tuple(1 if j == i else 0 for j in range(l))
    R = [tuple(a - b for a, b in zip(e(i), e(i + 1))) for i in range(l - 1)]
    R.append(e(l - 1) if t == "B" else tuple(2 * x for x in e(l - 1)))
    return R


ok = True
for t, pr in (("B", printed_B), ("C", printed_C)):
    for l in range(2, 7):
        name = "%s%d" % (t, l)
        f.TYPES[name] = simple_roots(t, l)
        c, m = f.fm(name, [(0, 0)])
        mine = sorted(k for k, v in c.items() for _ in range(v))
        theirs = sorted(pr(l))
        same = mine == theirs
        ok = ok and same
        print("%s: FM dim %d, printed %d terms, identical multisets: %s" % (name, len(mine), len(theirs), same))
        if not same:
            for k in sorted(set(theirs) - set(mine)):
                print("     printed but not in chi_q:", f.fmt(dict(k)))
            for k in sorted(set(mine) - set(theirs)):
                print("     in chi_q but not printed:", f.fmt(dict(k)))
print("FR 5.4.2/5.4.3 printed formulas agree with FM for l=2..6:", ok)
