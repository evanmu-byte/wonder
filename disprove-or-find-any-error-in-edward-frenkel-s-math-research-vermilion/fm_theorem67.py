#!/usr/bin/env python3
"""Frenkel-Mukhin math/9911112: Theorem 6.7 (V_{omega_i}(a) (x) V_{omega_j}(b) reducible only if b/a = q^k with
2 <= |k| <= r^vee h^vee) and Remarks 6.2 / 6.6, tested with FM q-characters.
For each pair (i,j) and integer k, the product chi_q(V_i(1)) chi_q(V_j(q^k)) is formed; if its only dominant monomial
is the highest one, the tensor product is simple. Extra dominant monomials can only occur for k in the reducibility
window if Thm 6.7 holds (an extra dominant monomial is necessary for reducibility, not sufficient)."""
from collections import Counter
import fm_algorithm as f
from fundamental_structure import TYPES, HV
from tsystem_attack import prod

f.TYPES.update(TYPES)

def shift(ch, k):
    return Counter({f.key({(j, e + k): v for (j, e), v in m}): c for m, c in ch.items()})

allok = True
for name in ["B2", "B3", "C3", "D4", "G2", "C4", "B4"]:
    d, C = f.cartan(name); n = len(d); r = max(d); rh = r * HV[name[0]](n)
    chars = {i: Counter(f.fm(name, [(i, 0)])[0]) for i in range(n)}
    if any(sum(c.values()) > 120 for c in chars.values()):
        chars = {i: c for i, c in chars.items() if sum(c.values()) <= 120}
    outside, window = [], set()
    r62 = r66 = True
    for i, ch in chars.items():
        top = f.key({(i, 0): 1})
        for m in ch:
            if m != top and any(jj == i and e == 0 for (jj, e), v in m):
                r62 = False
            if m != top:
                (j, e), v = max(m, key=lambda t: t[0][1])
                if not (v < 0 and e >= 2 * d[i]):
                    r66 = False
    for i in chars:
        for j in chars:
            for k in range(-rh - 6, rh + 7):
                P = prod(chars[i], shift(chars[j], k))
                dom = [m for m in P if all(v > 0 for _, v in m)]
                if len(dom) > 1:
                    if 2 <= abs(k) <= rh:
                        window.add(k)
                    else:
                        outside.append((i + 1, j + 1, k))
    ok = not outside and r62 and r66
    allok = allok and ok
    print("%s (r h^v = %d): extra dominant monomials only inside 2<=|k|<=%d: %s %s; |k| values with extra dominants: %s; Remark 6.2: %s; Remark 6.6: %s"
          % (name, rh, rh, not outside, outside[:5], sorted({abs(x) for x in window}), r62, r66), flush=True)
print("FM Thm 6.7 window, Remarks 6.2, 6.6 hold in every tested case:", allok)
