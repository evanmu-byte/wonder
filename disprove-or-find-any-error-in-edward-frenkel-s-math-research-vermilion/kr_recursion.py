#!/usr/bin/env python3
"""Lemma 4.5 and recursion (4.15) of Frenkel-Hernandez arXiv:1308.3444v4 in NON-SIMPLY-LACED types
(previously checked only for sl2, piece P1), via the Frenkel-Mukhin algorithm (KR modules are special).

W_k := W^{(i)}_{k, a q_i^{1-2k}}, highest monomial Y_{i,aq_i^{1-2k}} ... Y_{i,aq_i^{-1}} (a = 1).
Normalised q-character chi~(W_k) = chi_q(W_k)/highest monomial, written in the A_{j,b}^{-1}.
 (4.15): chi~(W_k) - chi~(W_{k-1}) lies in (A_{i,a} A_{i,aq_i^-2} ... A_{i,aq_i^{2-2k}})^{-1} Z[A^{-1}]
         (and chi~(W_{k-1}) <= chi~(W_k) coefficientwise);
 Lemma 4.5: a monomial of chi~(W_k) whose alpha_i-multiplicity is < K occurs in chi~(W_K), 0<=K<=k.
"""
import sys
from collections import Counter
import fm_algorithm as f


def normalized(name, i, k):
    d, C = f.cartan(name)
    di = d[i]
    hw = [(i, di * (1 - 2 * k) + 2 * di * t) for t in range(k)]
    c, mono = f.fm(name, hw)
    top = {}
    for x in hw:
        top = f.mul(top, {x: 1})
    # decompose m/top into A^{-1}'s: solve greedily by peeling (unique since A's are independent):
    # use the weight grading: repeatedly find the right-most uncancelled factor
    out = Counter()
    for K, mult in c.items():
        rest = f.mul(mono[K], top, -1)          # = prod A^{-1}
        As = []
        guard = 0
        while rest:
            guard += 1
            assert guard < 500
            # the largest spectral exponent among negative-power Y's belongs to an A_{j,b}^{-1}
            # with b = exp - d_j  (A_{j,b} contains Y_{j,b q_j}, the right-most Y in A_{j,b})
            negs = [(k2, j) for (j, k2), v in rest.items() if v < 0]
            k2, j = max(negs)
            b = k2 - d[j]
            As.append((j, b))
            rest = f.mul(rest, f.A(name, j, b), 1)
        out[tuple(sorted(As))] += mult
    return out


CTRL = {"plain q spacing": [0, 0], "one factor too many": [0, 0]}


def check(name, i, kmax):
    d, C = f.cartan(name)
    di = d[i]
    N = {}
    N[0] = Counter({(): 1})
    for k in range(1, kmax + 1):
        N[k] = normalized(name, i, k)
    ok = True
    for k in range(1, kmax + 1):
        contained = all(N[k][m] >= v for m, v in N[k - 1].items())
        need = Counter([(i, -2 * di * t) for t in range(k)])
        diff = N[k] - N[k - 1]
        divisible = all(not (need - Counter(m)) for m in diff)
        # negative controls: plain-q spacing, and one step too far
        need_plain = Counter([(i, -2 * t) for t in range(k)])
        need_far = Counter([(i, -2 * di * t) for t in range(k + 1)])
        CTRL["plain q spacing"][0] += (di > 1 and k > 1) and not all(not (need_plain - Counter(m)) for m in diff)
        CTRL["plain q spacing"][1] += (di > 1 and k > 1)
        CTRL["one factor too many"][0] += not all(not (need_far - Counter(m)) for m in diff)
        CTRL["one factor too many"][1] += 1
        lem = True
        for K in range(0, k + 1):
            for m in N[k]:
                if sum(1 for (j, b) in m if j == i) < K and m not in N[K]:
                    lem = False
        ok = ok and contained and divisible and lem
        print("  %s node %d (d=%d) k=%d: dim %d; chi~(W_{k-1}) <= chi~(W_k): %s; new terms divisible by A_{i,a}..A_{i,aq_i^{2-2k}}: %s; Lemma 4.5: %s"
              % (name, i + 1, di, k, sum(N[k].values()), contained, divisible, lem), flush=True)
    return ok


if __name__ == "__main__":
    # sanity of the A-decomposition: A2 fundamental must give 1, A_{1,1}^-1, A_{1,1}^-1 A_{2,q}^-1
    print("  decomposition sanity (A2, W_1 node 1):", sorted(normalized("A2", 0, 1)))
    allok = True
    for name, i, kmax in (("A2", 0, 3), ("B2", 0, 3), ("B2", 1, 3), ("C2", 0, 3), ("C2", 1, 3), ("G2", 0, 3), ("G2", 1, 2), ("B3", 2, 2), ("C3", 2, 2)):
        allok = check(name, i, kmax) and allok
    for nm, (a, b) in CTRL.items():
        print("  negative control '%s' rejected in %d of %d applicable cases" % (nm, a, b))
        allok = allok and a == b
    print("Lemma 4.5 and (4.15) hold in every non-simply-laced case tested:", allok)
