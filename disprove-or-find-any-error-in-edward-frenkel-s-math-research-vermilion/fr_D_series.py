#!/usr/bin/env python3
"""FR math/9810055 Sec 5.4.4 (D_l) and 5.4.1 (A_l): printed chi_q(V_{omega_1}(a)) vs FM, l = 4..7 (D), 2..6 (A).
Lambda_{(l-1)bar} is tested both with the last factor Y_{l,aq^l} as an inverse and as a positive power."""
import fm_algorithm as f
from fr_first_fundamental import mono
from fundamental_structure import typ

def D_terms(l, last_sign):
    S = [mono((i, i - 1, 1), (i - 1, i, -1)) for i in range(1, l - 1)]
    S.append(mono((l, l - 2, 1), (l - 1, l - 2, 1), (l - 2, l - 1, -1)))
    S.append(mono((l, l - 2, 1), (l - 1, l, -1)))
    S.append(mono((l - 1, l - 2, 1), (l, l, -1)))
    S.append(mono((l - 2, l - 1, 1), (l - 1, l, -1), (l, l, last_sign)))
    S += [mono((i - 1, 2 * l - i - 2, 1), (i, 2 * l - i - 1, -1)) for i in range(1, l - 1)]
    return sorted(S)

for l in range(4, 8):
    name = "D%d" % l
    f.TYPES[name] = typ("D", l)
    c, m = f.fm(name, [(0, 0)])
    mine = sorted(k for k, v in c.items() for _ in range(v))
    print("%s: FM dim %d; printed with Y_{l,aq^l}^-1: %s; with Y_{l,aq^l}^{+1}: %s" % (name, len(mine), D_terms(l, -1) == mine, D_terms(l, +1) == mine))
for l in range(2, 7):
    name = "A%d" % l
    f.TYPES[name] = [tuple(1 if j == i else (-1 if j == i + 1 else 0) for j in range(l + 1)) for i in range(l)]
    c, m = f.fm(name, [(0, 0)])
    mine = sorted(k for k, v in c.items() for _ in range(v))
    pr = sorted(mono(*[x for x in ((i, i - 1, 1), (i - 1, i, -1)) if x[0] <= l]) for i in range(1, l + 2))   # Y_{l+1} := 1
    print("%s: FM dim %d; printed A_l formula matches: %s" % (name, len(mine), pr == mine))
