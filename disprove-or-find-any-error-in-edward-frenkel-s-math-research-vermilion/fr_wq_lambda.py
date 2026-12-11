#!/usr/bin/env python3
"""FR q-alg/9708006 Sect. 5.1: the generating currents Lambda_i(z) of T_1(z) for B_l, C_l, D_l (as extracted from the
text layer) must form a chain Lambda_next = Lambda_prev * A_i(w)^-1, with A_i(z) read off C(q,t):
A_i(z) = Y_i(z q^{r_i} t^-1) Y_i(z q^{-r_i} t) prod_{j~i} prod_{k} Y_j(z q^k)^{-1}, k over the [I_ji]_q exponents.
Monomials: dict {(node, qexp, texp): power}, node 0 = absent."""
from collections import Counter
import fm_algorithm as f
from fundamental_structure import typ

def Y(*fs):
    m = Counter()
    for node, a, b, e in fs:
        if node >= 1:
            m[(node, a, b)] += e
    return +m if False else Counter({k: v for k, v in m.items() if v})

def chain(T, l):
    if T == "B":
        L = [Y((i, -2 * i + 2, i - 1, 1), (i - 1, -2 * i, i, -1)) for i in range(1, l)]
        L.append(Y((l, -2 * l + 3, l - 1, 1), (l, -2 * l + 1, l - 1, 1), (l - 1, -2 * l, l, -1)))
        L.append(Y((l, -2 * l + 3, l - 1, 1), (l, -2 * l - 1, l + 1, -1)))
        L.append(Y((l - 1, -2 * l + 2, l, 1), (l, -2 * l + 1, l + 1, -1), (l, -2 * l - 1, l + 1, -1)))
        L += [Y((i - 1, -4 * l + 2 * i + 2, 2 * l - i, 1), (i, -4 * l + 2 * i, 2 * l - i + 1, -1)) for i in range(l - 1, 0, -1)]
        return L
    if T == "C":
        L = [Y((i, -i + 1, i - 1, 1), (i - 1, -i, i, -1)) for i in range(1, l + 1)]
        L += [Y((i - 1, -2 * l + i - 2, 2 * l - i, 1), (i, -2 * l + i - 3, 2 * l - i + 1, -1)) for i in range(l, 0, -1)]
        return L
    if T == "D":
        L = [Y((i, -i + 1, i - 1, 1), (i - 1, -i, i, -1)) for i in range(1, l - 1)]
        L.append(Y((l, -l + 2, l - 2, 1), (l - 1, -l + 2, l - 2, 1), (l - 2, -l + 1, l - 1, -1)))
        L.append(Y((l, -l + 2, l - 2, 1), (l - 1, -l, l, -1)))            # Lambda_l   (branch 1)
        L.append(Y((l - 1, -l + 2, l - 2, 1), (l, -l, l, -1)))            # Lambda_lbar (branch 2)
        L.append(Y((l - 2, -l + 1, l - 1, 1), (l - 1, -l, l, -1), (l, -l, l, -1)))
        L += [Y((i - 1, -2 * l + i + 2, 2 * l - i - 2, 1), (i, -2 * l + i + 1, 2 * l - i - 1, -1)) for i in range(l - 2, 0, -1)]
        return L

def Amono(T, l, i, a, b):
    name = "%s%d" % (T, l); f.TYPES[name] = typ(T, l)
    d, C = f.cartan(name)
    m = Counter({(i, a + d[i - 1], b - 1): 1, (i, a - d[i - 1], b + 1): 1})
    for j in range(1, l + 1):
        if j != i and C[j - 1][i - 1]:
            I = -C[j - 1][i - 1]
            for k in range(-(I - 1), I, 2):
                m[(j, a + k, b)] -= 1
    return Counter({k: v for k, v in m.items() if v})

def ratio(m1, m2):
    r = Counter(m1); r.subtract(m2)
    return Counter({k: v for k, v in r.items() if v})

def step_ok(T, l, prev, nxt):
    R = ratio(prev, nxt)       # should be A_i(w)
    for (node, a, b), v in R.items():
        if v > 0:              # try w from each positive Y_i factor
            for (aa, bb) in ((a - 1, b + 1), (a + 1, b - 1), (a - 2, b + 1), (a + 2, b - 1), (a - 3, b + 1), (a + 3, b - 1)):
                if Amono(T, l, node, aa, bb) == R:
                    return (node, aa, bb)
    return None

for T, ls in (("B", (2, 3, 4)), ("C", (2, 3, 4)), ("D", (4, 5))):
    for l in ls:
        L = chain(T, l)
        pairs = list(zip(L, L[1:]))
        if T == "D":   # diamond: Lambda_{l-1} -> Lambda_l, Lambda_lbar ; both -> Lambda_{(l-1)bar}
            k = l - 2
            pairs = list(zip(L[:k], L[1:k + 1])) + [(L[k], L[k + 1]), (L[k], L[k + 2]), (L[k + 1], L[k + 3]), (L[k + 2], L[k + 3])] + list(zip(L[k + 3:], L[k + 4:]))
        res = [step_ok(T, l, a, b) for a, b in pairs]
        print("%s%d: %d steps, each a single A_i(w)^-1: %s %s" % (T, l, len(res), all(res), [i for i, r in enumerate(res) if r is None]))
