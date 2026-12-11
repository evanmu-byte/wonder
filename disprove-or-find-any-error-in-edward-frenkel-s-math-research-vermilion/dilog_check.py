#!/usr/bin/env python3
"""Frenkel-Szenes hep-th/9506215 (TBA and dilogarithm identities I): numerical checks at 50 digits.
L(z) = Rogers dilogarithm = Li2(z) + (1/2) log z log(1-z), 0<z<1.
 (a) sum_{j=1}^n L( sin^2(pi/(n+3)) / sin^2((j+1)pi/(n+3)) ) = (pi^2/6) 2n/(n+3);
 (b) (A_n, A_1) Y-system Y_j(t+1) Y_j(t-1) = (1+Y_{j-1}(t)) (1+Y_{j+1}(t)), Y_0 = Y_{n+1} = 0, random positive
     initial data: periodicity (period 2(n+3) in t, with j -> n+1-j after n+3) and the dilogarithm sum
     sum over t = 1..n+3 (and one parity class j+t even, plus the other class) of L(Y/(1+Y)) = (pi^2/6) n(n+1)."""
import random
import mpmath as mp
mp.mp.dps = 50
L = lambda z: mp.polylog(2, z) + mp.log(z) * mp.log(1 - z) / 2
pi2_6 = mp.pi**2 / 6
ok = True
for n in range(1, 9):
    s = sum(L(mp.sin(mp.pi / (n + 3))**2 / mp.sin((j + 1) * mp.pi / (n + 3))**2) for j in range(1, n + 1))
    a = abs(s / pi2_6 - mp.mpf(2 * n) / (n + 3))
    random.seed(n)
    T = 2 * (n + 3) + 2
    Y = {}
    for j in range(1, n + 1):
        Y[(j, 0)] = mp.mpf(random.random() * 3 + 0.1)
        Y[(j, 1)] = mp.mpf(random.random() * 3 + 0.1)
    for t in range(1, T):
        for j in range(1, n + 1):
            up = (1 + (Y[(j - 1, t)] if j > 1 else 0)) * (1 + (Y[(j + 1, t)] if j < n else 0))
            Y[(j, t + 1)] = up / Y[(j, t - 1)]
    per = max(abs(Y[(j, t + n + 3)] - Y[(n + 1 - j, t)]) for j in range(1, n + 1) for t in range(0, n + 3))
    # one 'half' of the lattice: (j,t) with j+t even, t = 1..2(n+3): equals the sum over t=1..n+3 of all j (by the half-periodicity)
    S = sum(L(Y[(j, t)] / (1 + Y[(j, t)])) for t in range(1, 2 * (n + 3) + 1) for j in range(1, n + 1) if (j + t) % 2 == 0)
    b = abs(S / pi2_6 - n * (n + 1))
    good = a < 1e-40 and per < 1e-30 and b < 1e-35
    ok = ok and good
    print("n=%d: (a) |sum/(pi^2/6) - 2n/(n+3)| = %s ; periodicity defect %s ; Y-system dilog sum / (pi^2/6) = %s (claim %d)"
          % (n, mp.nstr(a, 3), mp.nstr(per, 3), mp.nstr(S / pi2_6, 25), n * (n + 1)))
print("all hold:", ok)
