#!/usr/bin/env python3
"""Frenkel-Szenes hep-th/9506215 (4.6): the UV solution must satisfy X(j)^2 = prod_l (1 - X(l))^{A_jl}
(A = Cartan matrix of A_n), X i-independent. Printed: X(i,j)_0 = 1 - sin^2(pi/(n+3)) / sin^2(pi(i+1)/(n+3)).
Test the printed form (depends on i, not j) and the j-form."""
import mpmath as mp
mp.mp.dps = 40
L = lambda z: mp.polylog(2, z) + mp.log(z) * mp.log(1 - z) / 2
for n in range(1, 7):
    s = lambda k: mp.sin(mp.pi * k / (n + 3))**2
    Xj = {j: 1 - s(1) / s(j + 1) for j in range(1, n + 1)}
    res = max(abs(Xj[j]**2 - (1 - Xj[j])**2 / ((1 - Xj[j - 1]) if j > 1 else 1) / ((1 - Xj[j + 1]) if j < n else 1)) for j in range(1, n + 1))
    inside = all(0 < x < 1 for x in Xj.values())
    tot = (n + 3) * sum(L(x) for x in Xj.values()) / (mp.pi**2 / 6)
    # printed: value at (i,j) independent of j; constant-in-j vector X(l) = c(i) for all l
    bad = []
    for i in range(1, n + 4):
        si = s(i + 1)
        if abs(si) < mp.mpf(10)**-30:
            bad.append((i, "undefined (sin^2(pi) = 0)")); continue
        c = 1 - s(1) / si
        r = max(abs(c**2 - (1 - c)**2 / ((1 - c) if j > 1 else 1) / ((1 - c) if j < n else 1)) for j in range(1, n + 1))
        if r > 1e-20:
            bad.append((i, "not a solution, residual %s" % mp.nstr(r, 3)))
    print("n=%d: j-form solves the system (residual %s), in (0,1): %s, sum over (n+3)n terms /(pi^2/6) = %s (Thm 2: %d) | printed i-form fails at i in 1..n+3: %d of %d"
          % (n, mp.nstr(res, 3), inside, mp.nstr(tot, 20), n * (n + 1), len(bad), n + 3))
