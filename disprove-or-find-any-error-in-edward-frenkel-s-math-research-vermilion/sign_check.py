#!/usr/bin/env python3
"""Overall sign of the sl2 Bethe equations (5.24) of arXiv:1308.3444v4 on true transfer-matrix
eigenvalues (construction of higher_spin_attack.py): residual of (5.24) as printed vs with an extra
overall minus sign (v -> -v), on every joint eigenvector of every weight space."""
import random
import mpmath as mp
import higher_spin_attack as H

H.CONTROLS = {"overall minus sign (v -> -v)": lambda Rs, d: True}
H.CONTROL_KILLS = {k: [0, 0] for k in H.CONTROLS}
orig = H.bethe_ratio
def ratio(w, k, roots, Rs, bm, qq, vm, variant=None):
    if variant == "overall minus sign (v -> -v)":
        return orig(w, k, roots, Rs, bm, qq, -vm)
    return orig(w, k, roots, Rs, bm, qq, vm)
H.bethe_ratio = ratio
random.seed(2)
ok = True
for c in H.CASES[:10]:
    ok = H.run(*c)[0] and ok
for nm, (a, b) in H.CONTROL_KILLS.items():
    print("printed (5.24) holds everywhere: %s ; variant '%s' rejected on %d of %d weight spaces" % (ok, nm, a, b))
