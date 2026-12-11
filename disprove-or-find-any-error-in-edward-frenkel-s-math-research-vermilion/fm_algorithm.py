#!/usr/bin/env python3
"""Frenkel-Mukhin algorithm (Frenkel-Mukhin, math/9911112, Sec. 5) with multiplicities, for checking
explicit q-characters and dimensions printed in Frenkel's papers in non-simply-laced types.

Conventions (Frenkel-Hernandez, as quoted in 1308.3444 and 0902.0447):
  q_i = q^{d_i}; spectral parameters are powers of q, Y_{i,q^k} stored as (i, k);
  A_{i,a} = Y_{i,a q_i^-1} Y_{i,a q_i} * [prod_{C_ji=-1} Y_{j,a} prod_{C_ji=-2} Y_{j,aq^-1}Y_{j,aq}
            prod_{C_ji=-3} Y_{j,aq^-2}Y_{j,a}Y_{j,aq^2}]^-1,     C_ij = 2(a_i,a_j)/(a_i,a_i).
The U_{q_i}(sl2^) q-character of an i-dominant part is the product of KR q-characters over a
decomposition of its spectral parameters into q_i-strings in general position.
The algorithm stops with an error if a monomial would need negative multiplicity (module not
special); otherwise the result is the q-character of the simple module (FM Thm 5.9, special modules,
which include fundamental and KR modules).
"""
import sys
from collections import defaultdict
from fractions import Fraction as Fr

TYPES = {
    "A1": [(1, -1)],
    "A2": [(1, -1, 0), (0, 1, -1)],
    "B2": [(1, -1), (0, 1)],
    "C2": [(1, -1), (0, 2)],
    "B3": [(1, -1, 0), (0, 1, -1), (0, 0, 1)],
    "C3": [(1, -1, 0), (0, 1, -1), (0, 0, 2)],
    "G2": [(1, -1, 0), (-2, 1, 1)],
}


def cartan(name):
    roots = TYPES[name]
    ip = lambda a, b: sum(Fr(x) * Fr(y) for x, y in zip(a, b))
    m = min(ip(a, a) for a in roots)
    B = [[ip(a, b) * 2 / m for b in roots] for a in roots]
    d = [int(B[i][i] / 2) for i in range(len(roots))]
    C = [[int(2 * B[i][j] / B[i][i]) for j in range(len(roots))] for i in range(len(roots))]
    return d, C


def A(name, i, k):
    """A_{i,q^k} as dict {(node, exp): power}."""
    d, C = cartan(name)
    m = defaultdict(int)
    m[(i, k - d[i])] += 1
    m[(i, k + d[i])] += 1
    for j in range(len(d)):
        if j != i and C[j][i]:
            for p in {-1: [0], -2: [-1, 1], -3: [-2, 0, 2]}[C[j][i]]:
                m[(j, k + p)] -= 1
    return m


def mul(m1, m2, e=1):
    r = defaultdict(int, m1)
    for key, v in m2.items():
        r[key] += e * v
    return {k: v for k, v in r.items() if v}


def key(m):
    return tuple(sorted(m.items()))


def strings(exps, step):
    """Decompose a multiset of exponents into strings k, k+step, ... (greedy from the smallest,
    maximal extension), which are pairwise in general position."""
    pool = sorted(exps)
    out = []
    while pool:
        s = [pool.pop(0)]
        while s[-1] + step in pool:
            pool.remove(s[-1] + step)
            s.append(s[-1] + step)
        out.append(s)
    return out


def sl2_terms(exps, di):
    """Lowering terms of the U_{q_i}(sl2^) q-character of prod_k Y_{q^k}: list of lists of A-exponents."""
    terms = [[]]
    for s in strings(exps, 2 * di):
        top = s[-1] + di
        kr = [[top - 2 * di * t for t in range(j)] for j in range(len(s) + 1)]
        terms = [a + b for a in terms for b in kr]
    return terms


def fm(name, highest, verbose=False):
    d, C = cartan(name)
    n = len(d)
    m0 = {}
    for (i, k) in highest:
        m0 = mul(m0, {(i, k): 1})
    c = {key(m0): 1}
    mono = {key(m0): m0}
    deg = {key(m0): 0}
    s = [defaultdict(int) for _ in range(n)]
    done = set()
    while True:
        todo = [kk for kk in c if kk not in done]
        if not todo:
            break
        kk = min(todo, key=lambda t: deg[t])
        done.add(kk)
        m = mono[kk]
        for i in range(n):
            ipart = [(k, v) for (j, k), v in m.items() if j == i]
            if all(v > 0 for k, v in ipart):
                new = c[kk] - s[i][kk]
                if new < 0:
                    raise RuntimeError("FM algorithm fails (not special) at %s" % (kk,))
                if new == 0:
                    continue
                exps = [k for k, v in ipart for _ in range(v)]
                for t in sl2_terms(exps, d[i]):
                    if not t:
                        continue
                    M = m
                    for k in t:
                        M = mul(M, A(name, i, k), -1)
                    K = key(M)
                    mono[K] = M
                    deg[K] = deg[kk] + len(t)
                    s[i][K] += new
                    if s[i][K] > c.get(K, 0):
                        if K in done:
                            raise RuntimeError("multiplicity raised after processing")
                        c[K] = s[i][K]
            else:
                if c[kk] != s[i][kk]:
                    raise RuntimeError("FM algorithm fails: non-%d-dominant monomial not covered" % i)
    return c, mono


def fmt(m):
    parts = []
    for (i, k), v in sorted(m.items()):
        parts.append("Y_{%d,q^%d}%s" % (i + 1, k, "" if v == 1 else "^{%d}" % v))
    return " ".join(parts) if parts else "1"


if __name__ == "__main__":
    CASES = [
        ("A2", [(0, 0)], 3, "control"), ("A2", [(0, 0), (0, 2)], 6, "control KR"),
        ("B2", [(0, 0)], None, ""), ("B2", [(1, 0)], None, ""),
        ("C2", [(0, 0)], None, ""), ("C2", [(1, 0)], None, ""),
        ("C3", [(0, 0)], None, ""), ("C3", [(1, 0)], None, ""), ("C3", [(2, 0)], None, ""),
        ("G2", [(0, 0)], None, ""), ("G2", [(1, 0)], None, ""),
        ("G2", [(0, 0), (0, 2), (0, 4)], None, "KR, short node, Y_{s,1}Y_{s,q^2}Y_{s,q^4}"),
        ("B2", [(1, 0), (1, 2)], None, "KR short node"), ("B2", [(0, 0), (0, 4)], None, "KR long node"),
        ("C2", [(0, 0), (0, 2)], None, "KR short node"), ("C2", [(1, 0), (1, 4)], None, "KR long node"),
    ]
    for name, hw, expect, note in CASES:
        d, C = cartan(name)
        c, mono = fm(name, hw)
        dim = sum(c.values())
        print("%s d=%s  highest %s : %d monomials, dim %d %s %s" % (name, d, fmt({(i, k): 1 for i, k in hw}) if len(set(hw)) == len(hw) else hw,
              len(c), dim, ("(expected %d: %s)" % (expect, expect == dim)) if expect else "", note))
        if "-v" in sys.argv and dim <= 16:
            for K, v in c.items():
                print("     %s%s" % ("" if v == 1 else "%d * " % v, fmt(mono[K])))
