#!/usr/bin/env python3
"""Falsification attack on Frenkel-Hernandez, arXiv:1308.3444v4 (Baxter's relations and
spectra of quantum integrable models), in the regimes the shared log lists as untested:

  * HIGHER-SPIN sites: W = tensor product of evaluation modules of dimension R_j+1
    (Kirillov-Reshetikhin modules W^{(1)}_{R_j, ...}), mixed spins allowed;
  * MULTI-MAGNON sectors: weight spaces of height d >= 2, where (5.24) couples the roots.

Claims attacked
  (A) Theorem 5.9 / 5.17: on each weight space (W)_lambda of height d,
      f(z)^-1 t_V(z,u), V = R^+_{1,1}, is a polynomial in z of degree exactly d.
  (B) Theorem 5.11 + (5.24): on a joint eigenvector, the eigenvalue Q(z) of f(z)^-1 t_V(z,u)
      has d roots w_1..w_d satisfying, for every k,
        v prod_j q^{R_j} (w_k - b_j q^{-R_j})/(w_k - b_j q^{R_j})
            = prod_{s != k} q^2 (w_k - w_s q^-2)/(w_k - w_s q^2),
      W = (x)_j W^{(1)}_{R_j, b_j q^{1-R_j}}.
  (C) commutativity: the z-coefficients B_k of f^-1 t_V commute (needed for joint eigenvectors).

Construction (generalising theorem_59_attack.py of agent Pink, byrohan/wonder@2c89a8b, which
does spin 1/2 only): everything is built from the Chevalley generators f_0, f_1, k_1 and the
coproduct Delta(f_i) = f_i (x) k_i^-1 + 1 (x) f_i, with the U_q(sl2) evaluation map
f_1 -> F, f_0 -> E / c, k_0 -> K^-1 on the (R+1)-dim irreducible module. Then
  h_{-1} = q^2 f_0 f_1 - f_1 f_0, x+_{-1} = f_0 k^-1, x+_{-r-1} = [h_{-1}, x+_{-r}]/[2],
  phi^-_{-m} = -(q-1/q)[x+_{-m}, x-_0], h_{-m} from log(k phi^-(z)),
  T_1(z) = exp(sum_m z^m h_{-m}/([m](q^m+q^-m))),
  t_V(z,u) = sum_r ((q-1/q) z)^r/[r]! sum_{m>=r} u^{2m}[m r] q^{r(3-r)/2-rm} (x-_0)^r T_1(z)(x+_{-1}k)^r k^-m
(the paper's last example). All matrices are exact over Q (python-flint). The q-Serre
relations of f_0, f_1 and the h_{-1} cross-check are asserted on every chain.

The KR parameter b_j of a site is not assumed: it is read off from the highest-weight
eigenvalue of k phi^-(z) (exact series), by matching it with a product of R spin-1/2 factors
(whose identification L(Y_{c/q}) is Pink's, checked by them against (5.24) for R=1).
Roots of Q are computed numerically with mpmath at 60 digits; (5.24) residuals are reported.
"""
import sys, random
from functools import reduce
from flint import fmpq, fmpq_mat
import mpmath as mp

mp.mp.dps = 60
ORDER = int(sys.argv[1]) if len(sys.argv) > 1 else 7


def Q(x):
    if isinstance(x, fmpq):
        return x
    if isinstance(x, str) and "/" in x:
        a, b = x.split("/")
        return fmpq(int(a), int(b))
    return fmpq(int(x))


def zeros(n):
    return fmpq_mat(n, n)


def eye(n):
    m = fmpq_mat(n, n)
    for i in range(n):
        m[i, i] = 1
    return m


def iszero(m):
    return all(m[i, j] == 0 for i in range(m.nrows()) for j in range(m.ncols()))


def kron(a, b):
    ra, ca, rb, cb = a.nrows(), a.ncols(), b.nrows(), b.ncols()
    m = fmpq_mat(ra * rb, ca * cb)
    for i in range(ra):
        for j in range(ca):
            x = a[i, j]
            if x == 0:
                continue
            for k in range(rb):
                for l in range(cb):
                    y = b[k, l]
                    if y != 0:
                        m[i * rb + k, j * cb + l] = x * y
    return m


def scal(x, m):
    return m * x


def qnum(q, m):
    return (q**m - q**(-m)) / (q - 1 / q)


def site(R, c, q):
    """(R+1)-dim U_q(sl2) irrep, basis e_0..e_R, F e_j = e_{j+1}, K e_j = q^{R-2j} e_j."""
    n = R + 1
    E, F, K, Ki = zeros(n), zeros(n), zeros(n), zeros(n)
    for j in range(n):
        K[j, j] = q**(R - 2 * j)
        Ki[j, j] = q**(2 * j - R)
    for j in range(R):
        F[j + 1, j] = 1
        E[j, j + 1] = qnum(q, j + 1) * qnum(q, R - j)
    # sanity: [E,F] = (K-K^-1)/(q-q^-1)
    assert E * F - F * E == (K - Ki) * (1 / (q - 1 / q))
    return E, F, K, Ki, E * (1 / c)   # Jimbo evaluation map; satisfies q-Serre (E*K^a does not for R>=2)


def build(q, Rs, cs, v):
    sites = [site(R, c, q) for R, c in zip(Rs, cs)]
    dims = [R + 1 for R in Rs]
    n = len(Rs)
    N = reduce(lambda a, b: a * b, dims)
    I = [eye(d) for d in dims]
    f1, f0 = zeros(N), zeros(N)
    for i in range(n):
        f1 += reduce(kron, I[:i] + [sites[i][1]] + [s[3] for s in sites[i + 1:]])
        f0 += reduce(kron, I[:i] + [sites[i][4]] + [s[2] for s in sites[i + 1:]])
    Kt = reduce(kron, [s[2] for s in sites])
    Kti = reduce(kron, [s[3] for s in sites])
    D = q - 1 / q
    q3 = qnum(q, 3)
    for a, b in ((f1, f0), (f0, f1)):   # q-Serre relations (Cartan entry -2)
        ser = a * a * a * b - a * a * b * a * q3 + a * b * a * a * q3 - b * a * a * a
        assert iszero(ser), "Serre relation fails"
    h1 = f0 * f1 * q**2 - f1 * f0
    xp = [None, f0 * Kti]
    for r in range(1, ORDER):
        xp.append((h1 * xp[r] - xp[r] * h1) * (1 / (q + 1 / q)))
    phi = [Kti] + [(xp[m] * f1 - f1 * xp[m]) * (-D) for m in range(1, ORDER + 1)]

    def mul(A, B):
        C = [zeros(N) for _ in range(ORDER + 1)]
        for i, a in enumerate(A):
            if iszero(a):
                continue
            for j, b in enumerate(B):
                if i + j <= ORDER:
                    C[i + j] += a * b
        return C
    X = [zeros(N)] + [Kt * p for p in phi[1:]]
    L = [zeros(N) for _ in range(ORDER + 1)]
    P = [eye(N)] + [zeros(N) for _ in range(ORDER)]
    for k in range(1, ORDER + 1):
        P = mul(P, X)
        L = [l + p * fmpq((-1)**(k + 1), k) for l, p in zip(L, P)]
    h = [None] + [L[m] * (-1 / D) for m in range(1, ORDER + 1)]
    assert h[1] == h1, "h_{-1} cross-check failed"
    Ex = [zeros(N)] + [h[m] * (1 / (qnum(q, m) * (q**m + q**(-m)))) for m in range(1, ORDER + 1)]
    T = [eye(N)] + [zeros(N) for _ in range(ORDER)]
    P = [eye(N)] + [zeros(N) for _ in range(ORDER)]
    fact = 1
    for k in range(1, ORDER + 1):
        fact *= k
        P = mul(P, Ex)
        T = [t + p * fmpq(1, fact) for t, p in zip(T, P)]
    g = [t[0, 0] for t in T]
    ginv = [fmpq(1)]
    for k in range(1, ORDER + 1):
        ginv.append(-sum((g[i] * ginv[k - i] for i in range(1, k + 1)), fmpq(0)))
    Tn = [sum((T[k - i] * ginv[i] for i in range(k + 1)), zeros(N)) for k in range(ORDER + 1)]
    # highest-weight eigenvalue series of k phi^-(z) (for parameter calibration)
    hw = [fmpq(1)] + [X[m][0, 0] for m in range(1, ORDER + 1)]

    def geom(x, r):                       # sum_{m>=r} [m choose r]_q x^m
        den = fmpq(1)
        for i in range(r + 1):
            den *= (1 - x * q**(r - 2 * i))
        return x**r / den
    A = xp[1] * Kt
    S = [zeros(N) for _ in range(ORDER + 1)]
    f1p = eye(N); Ap = eye(N); qf = fmpq(1)
    for r in range(0, sum(Rs) + 1):
        if r > 0:
            f1p = f1p * f1; Ap = Ap * A; qf *= qnum(q, r)
        G = zeros(N)
        for i in range(N):
            G[i, i] = geom(v * q**(-r) / Kt[i, i], r)
        right = Ap * G
        pref = D**r / qf * (q**(r * (3 - r) // 2) if (r * (3 - r)) % 2 == 0 else None)
        for k in range(ORDER + 1 - r):
            S[k + r] += f1p * Tn[k] * right * pref
    # height grading
    def height(idx):
        hgt = 0
        for d in reversed(dims):
            hgt += idx % d; idx //= d
        return hgt
    hts = [height(i) for i in range(N)]
    return S, hts, hw


def extract(m, idx):
    r = fmpq_mat(len(idx), len(idx))
    for a, i in enumerate(idx):
        for b, j in enumerate(idx):
            r[a, b] = m[i, j]
    return r


def series_mul(a, b, order):
    c = [fmpq(0)] * (order + 1)
    for i in range(order + 1):
        for j in range(order + 1 - i):
            c[i + j] += a[i] * b[j]
    return c


def calibrate(q, R, c):
    """Find s with: hw eigenvalue of spin-R site(c) == prod_{l<R} spin-1/2 site(c q^s q^{2l}).
    Pink's spin-1/2 site f_0 -> E K/c' is L(Y_{c'/q}); here f_0 -> E/c = E K/(c/q) on spin 1/2,
    so our spin-1/2 site with parameter c is L(Y_{c/q^2}). The KR string then starts at
    c q^{s-2}, i.e. W^{(1)}_{R, b q^{1-R}} with b = c q^{s+R-3}."""
    target = build(q, [R], [c], fmpq(1, 7))[2]
    for s in range(-2 * R - 2, 2 * R + 3):
        prod = [fmpq(1)] + [fmpq(0)] * ORDER
        for l in range(R):
            prod = series_mul(prod, build(q, [1], [c * q**(s + 2 * l)], fmpq(1, 7))[2], ORDER)
        if prod == target:
            return c * q**(s + R - 3), s
    raise RuntimeError("no calibration found for R=%d" % R)


def to_mp(m):
    return mp.matrix([[mp.mpf(int(m[i, j].p)) / int(m[i, j].q) for j in range(m.ncols())] for i in range(m.nrows())])


# Negative controls: deliberately wrong variants of (5.24). The test has teeth only if
# these FAIL (min residual over all roots > 1e-10) wherever they differ from (5.24).
CONTROLS = {
    "spin ignored (q^{R_j} -> q)": lambda Rs, d: any(R > 1 for R in Rs),
    "no q^2 on RHS": lambda Rs, d: d >= 2,
    "no magnon coupling (RHS = 1)": lambda Rs, d: d >= 2,
    "v -> v q": lambda Rs, d: True,
}
CONTROL_KILLS = {name: [0, 0] for name in CONTROLS}


def bethe_ratio(w, k, roots, Rs, bm, qq, vm, variant=None):
    lhs = vm * (qq if variant == "v -> v q" else 1)
    for R, b in zip(Rs, bm):
        Re = 1 if variant == "spin ignored (q^{R_j} -> q)" else R
        lhs *= qq**Re * (w - b * qq**(-Re)) / (w - b * qq**Re)
    rhs = mp.mpf(1)
    if variant != "no magnon coupling (RHS = 1)":
        for s, ws in enumerate(roots):
            if s != k:
                rhs *= (1 if variant == "no q^2 on RHS" else qq**2) * (w - ws * qq**-2) / (w - ws * qq**2)
    return lhs / rhs


def run(qv, Rs, cs, vv, bethe=True):
    q, v = Q(qv), Q(vv)
    cs = [Q(c) for c in cs]
    S, hts, _ = build(q, Rs, cs, v)
    bs = [calibrate(q, R, c)[0] for R, c in zip(Rs, cs)]
    ok = True
    worst = mp.mpf(0)
    for d in range(sum(Rs) + 1):
        idx = [i for i in range(len(hts)) if hts[i] == d]
        B = [extract(s, idx) for s in S]
        high = all(iszero(b) for b in B[d + 1:])
        top = not iszero(B[d])
        comm = all(B[i] * B[j] == B[j] * B[i] for i in range(d + 1) for j in range(i + 1, d + 1))
        ok = ok and high and top and comm
        msg = ""
        if bethe and d >= 1:
            # joint eigenvectors of the commuting family: eigenvectors of a generic combination
            z0 = mp.mpf(random.randint(3, 97)) / random.randint(101, 199)
            M = sum((to_mp(B[k]) * z0**k for k in range(d + 1)), mp.zeros(len(idx)))
            ev, V = mp.eig(M)
            res_eq = mp.mpf(0)
            nvec = 0
            ctrl = {name: mp.mpf(10)**9 for name in CONTROLS}
            qq, vm = mp.mpf(int(q.p)) / int(q.q), mp.mpf(int(v.p)) / int(v.q)
            bm = [mp.mpf(int(b.p)) / int(b.q) for b in bs]
            for col in range(len(idx)):
                vec = V[:, col]
                i0 = max(range(len(idx)), key=lambda i: abs(vec[i]))
                lam = [(to_mp(B[k]) * vec)[i0] / vec[i0] for k in range(d + 1)]
                # eigenvector check for every coefficient
                for k in range(d + 1):
                    e = mp.norm(to_mp(B[k]) * vec - lam[k] * vec) / mp.norm(vec)
                    assert e < mp.mpf(10)**-30, "not a joint eigenvector"
                if abs(lam[d]) < mp.mpf(10)**-30:
                    msg += " [eigenvalue degree < d]"
                    ok = False
                    continue
                roots = mp.polyroots(list(reversed(lam)), maxsteps=200, extraprec=200)
                for k, w in enumerate(roots):
                    res_eq = max(res_eq, abs(bethe_ratio(w, k, roots, Rs, bm, qq, vm) - 1))
                    for name in CONTROLS:
                        ctrl[name] = min(ctrl[name], abs(bethe_ratio(w, k, roots, Rs, bm, qq, vm, name) - 1))
                nvec += 1
            worst = max(worst, res_eq)
            beq = res_eq < mp.mpf(10)**-25
            ok = ok and beq
            msg += " ; (5.24) on %d eigenvectors, max |LHS/RHS-1| = %s -> %s" % (nvec, mp.nstr(res_eq, 3), beq)
            for name in CONTROLS:
                if CONTROLS[name](Rs, d):
                    killed = ctrl[name] > mp.mpf(10)**-10
                    CONTROL_KILLS[name][0] += killed; CONTROL_KILLS[name][1] += 1
        print("  q=%s R=%s c=%s v=%s  ht=%d dim=%d: poly deg<=ht %s, deg=ht %s, B_k commute %s%s"
              % (qv, Rs, [str(c) for c in cs], vv, d, len(idx), high, top, comm, msg), flush=True)
    return ok, bs


CASES = [
    # (q, spins R_j, evaluation parameters c_j, v=u^2)
    ("2", [1], ["1"], "1/5"),              # control: spin 1/2, one magnon (Pink's case)
    ("2", [2], ["1"], "1/5"),              # single spin-1 site (proved case R4/R6; calibration control)
    ("2", [3], ["3"], "2/9"),              # single spin-3/2
    ("2", [2, 1], ["1", "5"], "1/7"),      # mixed spin-1 x spin-1/2
    ("3", [1, 2], ["2", "1/3"], "1/5"),    # mixed, other order
    ("2", [2, 2], ["1", "7"], "1/9"),      # spin-1 x spin-1, generic
    ("3/2", [2, 2], ["1", "3"], "2/7"),
    ("2", [1, 1, 1], ["1", "3", "7"], "1/5"),  # three magnons on spin-1/2 chain (multi-magnon)
    ("2", [3, 1], ["1", "5"], "1/11"),     # spin-3/2 x spin-1/2
    ("2", [2, 1, 1], ["1", "3", "11"], "1/7"),
    ("2", [2, 2], ["1", "4"], "1/9"),      # resonant c2 = q^2 c1 (non-generic, poly test only)
    ("2", [2, 1], ["1", "2"], "1/7"),      # resonant
]


def main():
    random.seed(1)
    allok = True
    for qv, Rs, cs, vv in CASES:
        resonant = any(Q(a) / Q(b) in [Q(qv)**k for k in range(-6, 7)] for i, a in enumerate(cs) for b in cs[i + 1:])
        ok, bs = run(qv, Rs, cs, vv, bethe=not resonant)
        print("  -> calibrated KR centres b_j =", [str(b) for b in bs], "| case passes:", ok, flush=True)
        allok = allok and ok
    for name, (k, t) in CONTROL_KILLS.items():
        print("  negative control %-32s rejected on %d of %d applicable weight spaces" % (name, k, t))
        allok = allok and k == t
    print("Theorems 5.9/5.11 and (5.24) hold in every tested higher-spin / multi-magnon case:", allok)
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
