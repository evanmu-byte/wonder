#!/usr/bin/env python3
"""Attack on the T-system for Kirillov-Reshetikhin modules (Nakajima; Hernandez for non-simply-laced
types), on which the KR/prefundamental arguments used by Frenkel-Hernandez rest.

  chi_q(W_k(a)) chi_q(W_k(a q_i^2)) - chi_q(W_{k+1}(a)) chi_q(W_{k-1}(a q_i^2))  =  chi_q(S),
  W_k(a) = W^{(i)}_{k,a}: highest monomial Y_{i,a} Y_{i,aq_i^2} ... Y_{i,aq_i^{2k-2}},
  S a tensor product of KR modules at the neighbours of i.
No form of S is assumed: the difference D is computed from Frenkel-Mukhin q-characters, required to
be a non-negative multiset; its highest (dominant) monomial M is split into q_j-strings per node j,
and D is compared with the product of the KR q-characters of those strings.
"""
from collections import Counter
import fm_algorithm as f


def qchar(name, hw):
    c, mono = f.fm(name, hw)
    return Counter({k: v for k, v in c.items()})


def prod(A, B):
    out = Counter()
    for ka, va in A.items():
        ma = dict(ka)
        for kb, vb in B.items():
            out[f.key(f.mul(ma, dict(kb)))] += va * vb
    return out


def KR(name, i, k, a):
    d, C = f.cartan(name)
    if k == 0:
        return Counter({(): 1})
    return qchar(name, [(i, a + 2 * d[i] * t) for t in range(k)])


def check(name, i, k):
    d, C = f.cartan(name)
    di = d[i]
    L = prod(KR(name, i, k, 0), KR(name, i, k, 2 * di))
    R1 = prod(KR(name, i, k + 1, 0), KR(name, i, k - 1, 2 * di))
    D = L.copy(); D.subtract(R1)
    D = Counter({m: v for m, v in D.items() if v})
    nonneg = all(v > 0 for v in D.values())
    # highest monomial of D: the dominant one that is not below any other (all exponents >= 0, unique)
    dom = [m for m in D if all(v > 0 for _, v in m)]
    if len(dom) != 1 or not nonneg:
        print("  %s node %d k=%d: D non-negative %s, dominant monomials in D: %d  -> T-SYSTEM SHAPE FAILS"
              % (name, i + 1, k, nonneg, len(dom)))
        return False
    M = dict(dom[0])
    S = Counter({(): 1})
    desc = []
    for j in range(len(d)):
        exps = [kk for (jj, kk), v in M.items() if jj == j for _ in range(v)]
        for s in f.strings(exps, 2 * d[j]):
            S = prod(S, KR(name, j, len(s), s[0]))
            desc.append("W^(%d)_{%d,q^%d}" % (j + 1, len(s), s[0]))
    ok = (S == D)
    print("  %s node %d (d=%d) k=%d: dims %d*%d = %d*%d + %d ; S = %s ; difference equals chi_q(S): %s"
          % (name, i + 1, di, k, sum(KR(name, i, k, 0).values()), sum(KR(name, i, k, 2 * di).values()),
             sum(KR(name, i, k + 1, 0).values()), sum(KR(name, i, k - 1, 2 * di).values()), sum(D.values()),
             " (x) ".join(desc), ok), flush=True)
    return ok


if __name__ == "__main__":
    allok = True
    for name, i, k in [("A2", 0, 1), ("A2", 0, 2), ("B2", 0, 1), ("B2", 1, 1), ("B2", 0, 2), ("B2", 1, 2),
                       ("C2", 0, 1), ("C2", 1, 1), ("C2", 0, 2), ("C2", 1, 2), ("G2", 0, 1), ("G2", 1, 1),
                       ("G2", 0, 2), ("B3", 0, 1), ("B3", 1, 1), ("B3", 2, 1), ("C3", 0, 1), ("C3", 1, 1), ("C3", 2, 1),
                       ("B3", 2, 2), ("C3", 2, 2)]:
        allok = check(name, i, k) and allok
    print("T-system holds (difference = q-character of a neighbour KR product) in every case:", allok)
