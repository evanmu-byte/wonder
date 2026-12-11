"""Compare the modes in (6.28) with the finite KR module of Example 3.12."""
from fractions import Fraction as F
from itertools import product


def q_number(q, n):
    return (q**n - q**(-n)) / (q - 1/q)


def shift_bracket(q, a, k, j, m):
    """Apply x+_{-m} and x-_{0} to w_j in both orders."""
    r = -m

    def plus(index):
        return a**r * q**(2*r*(1-index)) if index > 0 else 0

    def minus(index):
        return q_number(q, index+1) * q_number(q, k-index) if index < k else 0

    forward = minus(j)*plus(j+1) if j < k else 0
    backward = plus(j)*minus(j-1) if j > 0 else 0
    return forward - backward


def series_coefficient(num, den, n):
    """Coefficient at zero of num(z)/den(z), arrays in ascending powers."""
    c = []
    for t in range(n+1):
        residual = num[t] if t < len(num) else F(0)
        for i in range(1, min(t, len(den)-1)+1):
            residual -= den[i]*c[t-i]
        c.append(residual / den[0])
    return c[n]


def current_modes(q, a, k, j, n):
    """Pair (phi+_n, phi-_n), expanded at zero and infinity respectively."""
    def quadratic(b, c):
        return [F(1), -(b+c), b*c]

    num = [q**(k-2*j)*c for c in quadratic(q**(-2*k)*a, q**2*a)]
    den = quadratic(q**(2-2*j)*a, q**(-2*j)*a)
    positive = series_coefficient(num, den, n) if n >= 0 else 0
    negative = series_coefficient(num[::-1], den[::-1], -n) if n <= 0 else 0
    return positive, negative


def compare(q, a, k, j, m):
    positive, negative = current_modes(q, a, k, j, -m)
    d = q - 1/q
    printed = ((q**(k-2*j) if m == 0 else 0) - negative) / d
    full = (positive - negative) / d
    return shift_bracket(q, a, k, j, m), printed, full


def main():
    actual, printed, full = compare(F(2), F(1), 1, 0, -1)
    print(f"k=1, j=0, m=-1, q=2, a=1: bracket={actual}, (6.28)={printed}, full={full}")
    assert (actual, printed, full) == (1, 0, 1)
    total = negative_failures = 0
    for q, a, k, m in product(map(F, [2, '2/3']), map(F, [1, '-3/5']),
                                range(1, 6), range(-4, 5)):
        for j in range(k+1):
            actual, printed, full = compare(q, a, k, j, m)
            assert actual == full
            if m >= 0:
                assert actual == printed
            elif actual != printed:
                negative_failures += 1
            total += 1
    print(f"Full current commutator agrees in {total} cases.")
    print(f"Printed formula disagrees in {negative_failures} negative-index cases.")


if __name__ == "__main__":
    main()
