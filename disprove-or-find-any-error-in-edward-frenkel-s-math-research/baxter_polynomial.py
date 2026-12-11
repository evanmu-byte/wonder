"""Test the polynomial in FH section 5.7 against (5.23) without estimating roots."""
from fractions import Fraction as F
from math import prod


def add(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def multiply(a, b):
    out = [F(0)] * (len(a)+len(b)-1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i+j] += ai*bj
    return out


def remainder(a, b):
    """Euclidean remainder over the rational numbers, ascending coefficients."""
    a = list(a)
    while len(a) >= len(b):
        factor = a[-1]/b[-1]
        shift = len(a)-len(b)
        for i, bi in enumerate(b):
            a[i+shift] -= factor*bi
        assert a.pop() == 0
    return a


def qfact(q, n):
    return prod(((q**i - q**-i)/(q-1/q) for i in range(1, n+1)), start=F(1))


def gaussian(q, n, r):
    return qfact(q,n)/(qfact(q,r)*qfact(q,n-r))


def polynomial(q, v, N, j):
    total = []
    for r in range(j+1):
        factor = ((q-1/q)**r * qfact(q, N-j+r) / qfact(q, N-j)
                  * gaussian(q,j,r) * q**(r*N-r*(r+1)//2))
        # Sum over m>=r of [m choose r]_q x^m.
        x = v*q**(-r-N+2*j)
        factor *= x**r/prod(1-x*q**(r-2*i) for i in range(r+1))
        term = [F(0)]*r + [factor]
        for i in range(j-r):
            term = multiply(term, [1, -q**(2*i)])
        total = add(total, term)
    return total


def pole_remainder(q, v, N, j, Q):
    lower = [c*q**(-2*i) for i,c in enumerate(Q)]
    upper = [c*q**(2*i) for i,c in enumerate(Q)]
    first = multiply([-q**(-2*N), 1], lower)
    second = multiply([-1, 1], upper)
    return remainder(add([v*q**(N+2*j)*c for c in first], second), Q)


def recurrence_polynomial(q, v, N, j):
    """Monomial coefficients forced by the pole-cancellation identity."""
    coeffs = [1 / (1-v*q**(2*j-N))]
    for i in range(1, j+1):
        ratio = ((v*q**N - q**(2*i-2)) * (1-q**(2*(j-i+1)))
                 / ((1-q**(2*i))*(1-v*q**(2*j-N-2*i))))
        coeffs.append(coeffs[-1]*ratio)
    return coeffs


def main():
    sectors = 0
    for q in (F(1,2), F(2), F(3,2)):
        for v in (F(1,11), F(-2,7), F(5,13)):
            for N in range(1, 9):
                for j in range(N+1):
                    explicit = polynomial(q,v,N,j)
                    assert explicit == recurrence_polynomial(q,v,N,j)
                    assert len(explicit) == j+1 and explicit[-1] != 0
                    assert not any(pole_remainder(q,v,N,j,explicit))
                    sectors += 1
    print(f"{sectors} exact single-site cases agree coefficient by coefficient.")
    print("Every pole-cancellation remainder is zero.")


if __name__ == "__main__":
    main()
