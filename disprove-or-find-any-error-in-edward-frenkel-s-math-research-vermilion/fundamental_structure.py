#!/usr/bin/env python3
"""Structural statements about q-characters of fundamental modules (Frenkel-Mukhin math/9911112,
Frenkel-Reshetikhin math/9810055), tested on FM-algorithm output:
 (a) the highest monomial is the only dominant monomial (fundamental modules are special);
 (b) every other monomial is right-negative (the factor with the largest spectral exponent has negative power);
 (c) the lowest monomial is Y_{ibar, a q^{r h^vee}}^-1, ibar the node with omega_ibar = -w0(omega_i)."""
from fractions import Fraction as Fr
import fm_algorithm as f

e = lambda n, i: tuple(1 if j == i else 0 for j in range(n))
def typ(t, n):
    if t == "D":
        R = [tuple(a - b for a, b in zip(e(n, i), e(n, i + 1))) for i in range(n - 1)]
        R.append(tuple(a + b for a, b in zip(e(n, n - 2), e(n, n - 1))))
        return R
    R = [tuple(a - b for a, b in zip(e(n, i), e(n, i + 1))) for i in range(n - 1)]
    R.append(e(n, n - 1) if t == "B" else tuple(2 * x for x in e(n, n - 1)))
    return R
TYPES = {"B2": typ("B", 2), "B3": typ("B", 3), "B4": typ("B", 4), "C3": typ("C", 3), "C4": typ("C", 4),
         "D4": typ("D", 4), "D5": typ("D", 5), "G2": f.TYPES["G2"],
         "F4": [(0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 0, 1), (Fr(1, 2), Fr(-1, 2), Fr(-1, 2), Fr(-1, 2))]}
HV = {"B": lambda n: 2 * n - 1, "C": lambda n: n + 1, "D": lambda n: 2 * n - 2, "G": lambda n: 4, "F": lambda n: 9}
f.TYPES.update(TYPES)
if __name__ == "__main__":
    allok = True
    for name, R in TYPES.items():
        d, C = f.cartan(name)
        n = len(d); r = max(d); hv = HV[name[0]](n)
        for i in range(n):
            try:
                c, mono = f.fm(name, [(i, 0)])
            except Exception as ex:
                print(name, i + 1, "FM failed:", ex); allok = False; continue
            if sum(c.values()) > 3000:
                continue
            top = f.key({(i, 0): 1})
            dom = [k for k in c if all(v > 0 for _, v in k)]
            a = dom == [top]
            b = all(max(k, key=lambda t: t[0][1])[1] < 0 for k in c if k != top)
            neg = [k for k in c if all(v < 0 for _, v in k)]
            low = [dict(k) for k in neg]
            # ibar: D_n with n odd swaps the spin nodes; all other types here have -w0 = id
            ib = i
            if name[0] == "D" and n % 2 == 1 and i >= n - 2:
                ib = (2 * n - 3) - i
            cc = low == [{(ib, r * hv): -1}]
            ok = a and b and cc
            allok = allok and ok
            print("%s node %d: dim %d; unique dominant %s; others right-negative %s; lowest = Y_{%d,q^%d}^-1 %s %s"
                  % (name, i + 1, sum(c.values()), a, b, ib + 1, r * hv, cc, "" if cc else "(antidominant: %s)" % [f.fmt(x) for x in low]), flush=True)
    print("all structural statements hold:", allok)
